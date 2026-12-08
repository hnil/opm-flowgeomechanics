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
#ifndef OPM_MECH_COARSEN_PARTITION_HPP
#define OPM_MECH_COARSEN_PARTITION_HPP

#include <opm/geomech/MechGridPartition.hpp>

#include <opm/grid/cpgrid/coarsening/CornerPointCoarsening.hpp>

namespace Opm::MechPartition
{

/// COARSEN records, one per line: I1 I2 J1 J2 K1 K2 NX NY NZ, 1-based and
/// inclusive. '--' and '#' start a comment.
inline std::vector<Coarsening::CoarsenRequest> readRecords(const std::string& filename)
{
    std::ifstream is(filename);
    if (!is) {
        OPM_THROW(std::runtime_error, "Cannot open mechanics coarsening file " + filename);
    }

    std::vector<Coarsening::CoarsenRequest> requests;
    std::string line;
    while (std::getline(is, line)) {
        const auto comment = line.find_first_of("-#");
        if (comment != std::string::npos
            && (line[comment] == '#' || line.compare(comment, 2, "--") == 0)) {
            line.erase(comment);
        }
        std::istringstream ls(line);
        std::vector<int> v;
        for (int x; ls >> x;) {
            v.push_back(x);
        }
        if (v.empty()) {
            continue;
        }
        if (v.size() != 9) {
            OPM_THROW(std::runtime_error,
                      "A coarsening record needs 9 numbers (I1 I2 J1 J2 K1 K2 NX NY NZ): " + line);
        }
        Coarsening::CoarsenRequest r;
        for (int d = 0; d < 3; ++d) {
            r.startIJK[d] = v[2*d] - 1;
            r.endIJK[d] = v[2*d + 1];
            r.cellsPerDim[d] = v[6 + d];
        }
        requests.push_back(r);
    }
    return requests;
}


/// The rank of each cell of the flow grid's Cartesian space, computed once by
/// the load balancer and read back when the mechanics grid is distributed, so
/// the two cannot disagree.
class Registry
{
public:
    static void set(std::vector<int> partOfCoarseCell)
    { instance() = std::move(partOfCoarseCell); }

    static const std::vector<int>& get() { return instance(); }

    static bool empty() { return instance().empty(); }

private:
    static std::vector<int>& instance()
    {
        static std::vector<int> part;
        return part;
    }
};

/// The rank of every flow cell: the rank of the coarse cell it belongs to.
/// Install with GenericCpGridVanguard::setExternalLoadBalancer so that flow is
/// partitioned this way from the start.
template <class Grid>
std::vector<int> flowPartition(const Grid& grid,
                               const std::vector<Coarsening::CoarsenRequest>& requests)
{
    const auto size = grid.logicalCartesianSize();
    const std::array<int,3> dims{size[0], size[1], size[2]};
    // The blocks, not the coarse grid: this has to work for a coarsening the
    // mechanics builds by merging cells as well as for one written as
    // COORD/ZCORN.
    const auto layout = Coarsening::blockLayout(dims, requests);

    const auto anchor = [&layout, &dims](int cartesian) {
        const auto& box = layout.boxes[layout.blockOfCartesian[cartesian]];
        return box[0] + dims[0]*(box[1] + static_cast<std::size_t>(dims[1])*box[2]);
    };

    // Each block is weighted where its first corner sits, so the bisection
    // runs over the Cartesian box as usual.
    const auto& globalCell = grid.globalCell();
    std::vector<double> weight(layout.blockOfCartesian.size(), 0.0);
    for (const int cartesian : globalCell) {
        weight[anchor(cartesian)] += 1.0;
    }

    const auto partOfAnchor = partitionCoarseCells(dims, weight, grid.comm().size());

    // Rank of every Cartesian cell, which the mechanics grid reads back.
    std::vector<int> partOfCartesian(layout.blockOfCartesian.size(), 0);
    for (std::size_t c = 0; c < partOfCartesian.size(); ++c) {
        partOfCartesian[c] = partOfAnchor[anchor(static_cast<int>(c))];
    }
    Registry::set(partOfCartesian);

    std::vector<int> flowPart(globalCell.size(), 0);
    for (std::size_t c = 0; c < globalCell.size(); ++c) {
        flowPart[c] = partOfCartesian[globalCell[c]];
    }
    return flowPart;
}

} // namespace Opm::MechPartition

#endif // OPM_MECH_COARSEN_PARTITION_HPP
