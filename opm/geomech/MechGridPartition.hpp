/*
  Copyright 2026 Equinor ASA.

  This file is part of the Open Porous Media project (OPM).

  OPM is free software: you can redistribute it and/or modify
  it under the terms of the GNU General Public License as published by
  the Free Software Foundation, either version 3 of the License, or
  (at your option) any later version.

  OPM is distributed in the hope that it will be useful,
  but WITHOUT ANY WARRANTY; without even the implied warranty of
  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  GNU General Public License for more details.

  You should have received a copy of the GNU General Public License
  along with OPM.  If not, see <http://www.gnu.org/licenses/>.
*/
#ifndef OPM_MECH_GRID_PARTITION_HPP
#define OPM_MECH_GRID_PARTITION_HPP

#include <opm/common/ErrorMacros.hpp>
#include <opm/grid/CpGrid.hpp>
#include <opm/input/eclipse/Schedule/Schedule.hpp>
#include <opm/input/eclipse/Schedule/ScheduleState.hpp>
#include <opm/input/eclipse/Schedule/Well/Connection.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Schedule/Well/WellConnections.hpp>

#include <algorithm>
#include <array>
#include <fstream>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

namespace Opm
{

/// Partitioning for a run with a mechanics grid of its own: the mechanics cells
/// are partitioned, and every flow cell follows its mechanics cell. Both grids
/// then have the same rank boundaries.
namespace MechPartition
{

namespace detail
{

/// Recursive coordinate bisection over the coarse index box.
inline void bisect(std::vector<int>& cells, const std::array<int,3>& dims,
                   const std::vector<double>& weight, int firstRank, int numRanks,
                   std::vector<int>& part)
{
    if (numRanks <= 1) {
        for (const int c : cells) {
            part[c] = firstRank;
        }
        return;
    }

    const auto coord = [&dims](int c, int axis) {
        switch (axis) {
        case 0:  return c % dims[0];
        case 1:  return (c/dims[0]) % dims[1];
        default: return c/(dims[0]*dims[1]);
        }
    };

    int axis = 0;
    int widest = -1;
    for (int a = 0; a < 3; ++a) {
        int lo = std::numeric_limits<int>::max(), hi = std::numeric_limits<int>::min();
        for (const int c : cells) {
            lo = std::min(lo, coord(c, a));
            hi = std::max(hi, coord(c, a));
        }
        if (hi - lo > widest) {
            widest = hi - lo;
            axis = a;
        }
    }

    std::sort(cells.begin(), cells.end(), [&](int a, int b) {
        const int ca = coord(a, axis), cb = coord(b, axis);
        return (ca != cb) ? (ca < cb) : (a < b);
    });

    const int leftRanks = numRanks/2;
    double total = 0.0;
    for (const int c : cells) {
        total += weight[c];
    }

    // Split at the weighted median, but leave every rank at least one cell.
    const double target = total*leftRanks/numRanks;
    std::size_t split = 0;
    double acc = 0.0;
    while (split < cells.size() && acc + weight[cells[split]] <= target) {
        acc += weight[cells[split]];
        ++split;
    }
    const std::size_t minLeft = static_cast<std::size_t>(leftRanks);
    const std::size_t maxLeft = cells.size() - static_cast<std::size_t>(numRanks - leftRanks);
    split = std::clamp(split, minLeft, maxLeft);

    std::vector<int> left(cells.begin(), cells.begin() + split);
    std::vector<int> right(cells.begin() + split, cells.end());
    bisect(left, dims, weight, firstRank, leftRanks, part);
    bisect(right, dims, weight, firstRank + leftRanks, numRanks - leftRanks, part);
}

} // namespace detail

/// Rank of each coarse Cartesian cell. Cells with zero weight carry no flow
/// cells and are left out of the balance; they follow their neighbours.
inline std::vector<int> partitionCoarseCells(const std::array<int,3>& coarseDims,
                                             const std::vector<double>& weight,
                                             const int numRanks)
{
    std::vector<int> part(weight.size(), 0);
    if (numRanks <= 1) {
        return part;
    }

    std::vector<int> cells;
    cells.reserve(weight.size());
    for (std::size_t c = 0; c < weight.size(); ++c) {
        if (weight[c] > 0.0) {
            cells.push_back(static_cast<int>(c));
        }
    }
    if (static_cast<int>(cells.size()) < numRanks) {
        throw std::runtime_error("Fewer coarse mechanics cells than MPI ranks");
    }
    detail::bisect(cells, coarseDims, weight, 0, numRanks, part);

    // An empty cell takes the rank of the nearest one along the Cartesian
    // ordering, so the mechanics grid has no rank without cells either.
    int last = part[cells.front()];
    for (std::size_t c = 0; c < part.size(); ++c) {
        if (weight[c] > 0.0) {
            last = part[c];
        } else {
            part[c] = last;
        }
    }
    return part;
}

/// Rank of each mechanics-sector column, chosen with the flow partition.
class SectorColumns
{
public:
    static void set(std::vector<int> partOfColumn) { instance() = std::move(partOfColumn); }
    static const std::vector<int>& get() { return instance(); }

private:
    static std::vector<int>& instance()
    {
        static std::vector<int> part;
        return part;
    }
};

/// Wells the sector partition keeps on one rank, captured from the schedule
/// before the grid is distributed.
class SectorWells
{
public:
    struct Well
    {
        std::vector<std::array<int,2>> ij; // deck columns of its connections, zero-based
        bool fracturing = false;           // has WSEED at some report step
    };
    static void capture(const Schedule& schedule)
    {
        auto& wells = instance();
        wells.clear();
        for (const auto& well : schedule.getWellsatEnd()) {
            Well w;
            for (const auto& c : well.getConnections()) {
                if (c.get_lgr_level() <= 0) {
                    w.ij.push_back({c.getI(), c.getJ()});
                }
            }
            for (std::size_t step = 0; step < schedule.size() && !w.fracturing; ++step) {
                w.fracturing = schedule[step].wseed.has(well.name());
            }
            wells.push_back(std::move(w));
        }
    }
    static const std::vector<Well>& get() { return instance(); }

private:
    static std::vector<Well>& instance()
    {
        static std::vector<Well> wells;
        return wells;
    }
};

/// Flow partition for a mechanics sector, by mechanics columns balanced by mechanics
/// cells; rank 0, serial grid. Defined in MechGridContext.hpp.
std::vector<int> sectorFlowPartition(const Dune::CpGrid& grid, const std::string& sectorFile);

/// The value of a command-line option, or empty. Read straight from argv because the partition has to be chosen before the
/// parameter system is up and the grid is built.
inline std::string argFromArgs(int argc, char** argv, const std::string& flag)
{
    for (int a = 1; a < argc; ++a) {
        const std::string arg(argv[a]);
        if (arg.rfind(flag + "=", 0) == 0) {
            return arg.substr(flag.size() + 1);
        }
        if (arg == flag && a + 1 < argc) {
            return argv[a + 1];
        }
    }
    return {};
}

} // namespace MechPartition
} // namespace Opm

#endif // OPM_MECH_GRID_PARTITION_HPP
