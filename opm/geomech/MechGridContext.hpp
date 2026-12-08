#ifndef OPM_MECH_GRID_CONTEXT_HPP
#define OPM_MECH_GRID_CONTEXT_HPP

#include <opm/geomech/MechFlowMap.hpp>
#include <opm/geomech/MechGridPartition.hpp>
#include <opm/geomech/MechSector.hpp>

#include <opm/grid/CpGrid.hpp>
#include <opm/grid/common/CartesianIndexMapper.hpp>
#include <opm/grid/cpgrid/RetainedCornerPointInput.hpp>

#include <opm/input/eclipse/EclipseState/Grid/EclipseGrid.hpp>
#include <opm/input/eclipse/EclipseState/Grid/FaceDir.hpp>
#include <opm/input/eclipse/EclipseState/Grid/LgrCollection.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>
#include <opm/common/ErrorMacros.hpp>

#include <dune/grid/common/mcmgmapper.hh>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <utility>
#include <type_traits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace Opm::Parameters {
    struct MechGridCheck {
        inline static std::string value{"error"};
    };
}

namespace Opm
{

/// The mechanics grid when it is not the flow grid, and the map to the flow
/// cells. This class builds the mechanics sector (a padded box of the deck's
/// grid); MechGridCoarsened builds a coarsening of the flow grid.
class MechGridContext
{
public:
    struct Sector {};

    /// The mechanics sector as rank 0 builds it from the corner-point input.
    struct SectorBuild
    {
        MechSector::Spec spec;          // box resolved
        MechSector::Result built;
        std::vector<int> actnum;        // of built.grid
        std::vector<int> toMech;        // deck Cartesian -> mechanics Cartesian, -1 outside
        std::vector<int> deckActive;
        std::vector<double> deckZ;
    };

    /// `flowBox` is the flow cells' bounding box (I1 I2 J1 J2 K1 K2, end exclusive).
    static SectorBuild buildSector(const RetainedCornerPointInput& processed,
                                   const MechSector::Spec& given, const std::array<int,3>& dd,
                                   const std::array<int,6>& flowBox, const EclipseGrid* deckGrid)
    {
        SectorBuild s;
        s.spec = given;
        auto& spec = s.spec;
        if (spec.boxFromFlow) {
            for (int a = 0; a < 3; ++a) {
                spec.box[2*a] = std::max(0, flowBox[2*a] - spec.margin[a]);
                spec.box[2*a + 1] = std::min(dd[a], flowBox[2*a + 1] + spec.margin[a]);
            }
        }
        // Mechanics needs the rock as the deck gives it: flow's MINPV/PINCH processing
        // moves ZCORN and can leave gaps. Every cell with volume is a mechanics cell.
        RetainedCornerPointInput input(processed);
        if (deckGrid != nullptr) {
            if (deckGrid->getZCORN().size() != input.zcorn.size()
                || deckGrid->getCOORD().size() != input.coord.size()) {
                OPM_THROW(std::runtime_error, "Mechanics sector: deck grid and flow grid differ in size");
            }
            input.coord = deckGrid->getCOORD();
            input.zcorn = deckGrid->getZCORN();
        }
        // Active before MINPV/PINCH; the flow grid's own ACTNUM no longer says.
        s.deckActive = input.actnum;
        if (s.deckActive.size() != static_cast<std::size_t>(dd[0])*dd[1]*dd[2]) {
            s.deckActive.assign(static_cast<std::size_t>(dd[0])*dd[1]*dd[2], 1);
        }
        const auto& deckActive = s.deckActive;
        input.actnum.clear();
        closeVerticalGaps_(input);
        s.deckZ = input.zcorn;
        // Optional: slivers make the mechanics grid costly.
        std::vector<int> absorber;
        if (spec.wedgeMerge > 0.0) {
            input.actnum.clear();
            // Pore and rock cells stay apart, so no mechanics cell mixes the two.
            absorber = collapseThinCells_(input, spec.wedgeMerge, /*fillHoles*/ false,
                                          LgrCollection{}, {}, /*byThinnestCorner*/ true,
                                          deckActive);
        }
        if (spec.columnMerge > 0.0) {
            // Kept cells form their own group, so nothing merges across the keep box.
            const auto& kb = spec.columnKeep;
            std::vector<int> group(deckActive.size());
            std::vector<char> keep(deckActive.size(), 0);
            for (int k = 0; k < dd[2]; ++k)
            for (int j = 0; j < dd[1]; ++j)
            for (int i = 0; i < dd[0]; ++i) {
                const std::size_t c = i + dd[0]*(j + static_cast<std::size_t>(dd[1])*k);
                keep[c] = i >= kb[0] && i < kb[1] && j >= kb[2] && j < kb[3] && k >= kb[4] && k < kb[5];
                group[c] = (deckActive[c] != 0) + 2*keep[c];
            }
            input.actnum.clear();
            const auto second = collapseThinCells_(input, spec.columnMerge, /*fillHoles*/ false,
                                                   LgrCollection{}, keep, /*byThinnestCorner*/ false,
                                                   group);
            if (absorber.empty()) {
                absorber = second;
            } else {
                for (auto& a : absorber) {
                    a = second[a];
                }
            }
        }
        const MechSector::Grdecl deck{dd, input.coord, input.zcorn};
        s.built = MechSector::build(deck, spec);
        const auto& g = s.built.grid;
        s.actnum = withVolume(g.dims, g.zcorn);

        const auto& b = spec.box;
        const auto& o = s.built.origin;
        auto& toMech = s.toMech;
        toMech.assign(static_cast<std::size_t>(dd[0])*dd[1]*dd[2], -1);
        for (int k = b[4]; k < b[5]; ++k)
        for (int j = b[2]; j < b[3]; ++j)
        for (int i = b[0]; i < b[1]; ++i) {
            toMech[i + dd[0]*(j + dd[1]*k)] =
                (i - b[0] + o[0]) + g.dims[0]*((j - b[2] + o[1]) + g.dims[1]*(k - b[4] + o[2]));
        }
        // A merged cell belongs to the cell that took it over.
        for (std::size_t f = 0; f < absorber.size(); ++f) {
            int a = static_cast<int>(f);
            while (absorber[a] != a) {
                a = absorber[a];
            }
            if (toMech[a] >= 0) {
                toMech[f] = toMech[a];
            }
        }
        return s;
    }

    /// Rank of each mechanics column (I + NI*J), balanced by mechanics cells. Merges only
    /// join cells of one column, so a column keeps its flow cells and its vertical lines.
    static std::vector<int> partitionSectorColumns(const SectorBuild& s, const int numRanks)
    {
        const auto& d = s.built.grid.dims;
        std::vector<double> weight(static_cast<std::size_t>(d[0])*d[1], 0.0);
        for (int k = 0; k < d[2]; ++k)
        for (int c = 0; c < d[0]*d[1]; ++c) {
            weight[c] += s.actnum[c + static_cast<std::size_t>(d[0])*d[1]*k] != 0;
        }
        return MechPartition::partitionCoarseCells({d[0], d[1], 1}, weight, numRanks);
    }

    /// Mechanics column of a deck column; deck columns beside the box take the nearest.
    static int sectorColumnOfDeck(const SectorBuild& s, const int i, const int j)
    {
        const auto& d = s.built.grid.dims;
        const auto& b = s.spec.box;
        const auto& o = s.built.origin;
        const int I = std::clamp(i - b[0] + o[0], 0, d[0] - 1);
        const int J = std::clamp(j - b[2] + o[1], 0, d[1] - 1);
        return I + d[0]*J;
    }

    /// The mechanics grid is a box of the deck's grid with padding around it
    /// (MechSector). Box cells map to deck cells by offset; padding cells take
    /// the properties of the nearest box cell. In parallel, rank 0 builds it and
    /// distributes it by the columns MechPartition::sectorFlowPartition chose for flow.
    template <class FlowGrid, class CartesianMapper>
    MechGridContext(Sector, const RetainedCornerPointInput* processed,
                    const MechSector::Spec& given,
                    const FlowGrid& flowGrid,
                    const CartesianMapper& flowCartesianMapper,
                    const EclipseGrid* deckGrid = nullptr)
        : sector_(true)
    {
        const auto& comm = flowGrid.comm();
        const bool isRoot = comm.rank() == 0;
        const bool parallel = comm.size() > 1;
        // Decided on rank 0 and thrown on all, so no rank is left in a collective call.
        int problem = 0;
        if (isRoot) {
            problem = (processed == nullptr) ? 1
                    : (parallel && MechPartition::SectorColumns::get().empty()) ? 2 : 0;
        }
        problem = comm.max(problem);
        if (problem == 1) {
            OPM_THROW_NOLOG(std::runtime_error, "The mechanics sector needs the corner-point input "
                            "the flow grid was built from (RetainCornerPointInput)");
        }
        if (problem == 2) {
            OPM_THROW_NOLOG(std::runtime_error, "In parallel the flow grid must be partitioned by "
                            "the mechanics sector: install MechPartition::installFlowPartition in "
                            "main() before the simulator is created.");
        }
        const auto size = flowGrid.logicalCartesianSize();
        const std::array<int,3> dd{size[0], size[1], size[2]};
        std::array<int,6> flowBox{dd[0], 0, dd[1], 0, dd[2], 0};
        if (given.boxFromFlow) {
            const auto& view = flowGrid.leafGridView();
            for (const auto& cell : elements(view)) {
                int c = flowCartesianMapper.cartesianIndex(view.indexSet().index(cell));
                for (int a = 0; a < 3; ++a) {
                    const int x = c % dd[a];
                    c /= dd[a];
                    flowBox[2*a] = std::min(flowBox[2*a], x);
                    flowBox[2*a + 1] = std::max(flowBox[2*a + 1], x + 1);
                }
            }
            for (int a = 0; a < 3; ++a) {
                flowBox[2*a] = comm.min(flowBox[2*a]);
                flowBox[2*a + 1] = comm.max(flowBox[2*a + 1]);
            }
        }

        SectorBuild s;
        std::vector<double> flowZ;
        std::vector<int> partOfMech;
        int mismatch = 0;
        if (isRoot) {
            flowZ = processed->zcorn; // building the mech grid replaces *processed
            s = buildSector(*processed, given, dd, flowBox, deckGrid);
            const auto& g = s.built.grid;
            if (!s.spec.dump.empty()) {
                // Written again below with FLOWCELL; this copy survives a failing grid build.
                MechSector::writeGrdecl(s.spec.dump, g, s.actnum, {});
            }
            if (parallel) {
                const auto& column = MechPartition::SectorColumns::get();
                const std::size_t nc = static_cast<std::size_t>(g.dims[0])*g.dims[1];
                mismatch = column.size() != nc;
                if (!mismatch) {
                    partOfMech.resize(nc*g.dims[2]);
                    for (std::size_t c = 0; c < partOfMech.size(); ++c) {
                        partOfMech[c] = column[c % nc];
                    }
                }
            }
        }
        if (comm.max(mismatch) != 0) {
            OPM_THROW_NOLOG(std::runtime_error, "Mechanics sector: the grid differs from the one "
                            "the flow partition was made for");
        }
        grid_ = std::make_unique<Dune::CpGrid>(comm);
        // Corner-point processing is a rank-0 job with collective steps.
        if (isRoot) {
            const auto& g = s.built.grid;
            const EclipseGrid mechInput(g.dims, g.coord, g.zcorn, s.actnum.data());
            grid_->processEclipseFormat(&mechInput, /*ecl_state*/ nullptr,
                                        /*periodic_extension*/ false, /*turn_normals*/ false,
                                        /*clip_z*/ false, /*pinchActive*/ false,
                                        /*edge_conformal*/ true, /*merge_tolerance*/ 0.0, g.bend);
        } else {
            grid_->processEclipseFormat(nullptr, /*ecl_state*/ nullptr,
                                        /*periodic_extension*/ false, /*turn_normals*/ false,
                                        /*clip_z*/ false, /*pinchActive*/ false,
                                        /*edge_conformal*/ true, /*merge_tolerance*/ 0.0, {});
        }

        std::array<int,3> mdims = s.built.grid.dims;
        std::array<int,3> o = s.built.origin;
        std::array<int,6> b = s.spec.box;
        if (parallel) {
            distribute(partOfMech);
            const auto bcast = [&comm](auto& v) {
                std::size_t n = v.size();
                comm.broadcast(&n, 1, 0);
                v.resize(n);
                comm.broadcast(v.data(), static_cast<int>(n), 0);
            };
            comm.broadcast(mdims.data(), 3, 0);
            comm.broadcast(o.data(), 3, 0);
            comm.broadcast(b.data(), 6, 0);
            bcast(s.toMech);
            bcast(s.deckActive);
            bcast(s.deckZ);
            bcast(flowZ);
        }
        buildMap(s.toMech, mdims, flowGrid, flowCartesianMapper);

        const Dune::CartesianIndexMapper<Dune::CpGrid> mechMapper(*grid_);
        setDonors_(s.toMech, s.deckZ, flowZ, s.deckActive, dd, mdims, mechMapper, flowGrid,
                   flowCartesianMapper);
        padding_.assign(fine_of_mech_.size(), 0);
        std::size_t padding = 0;
        for (std::size_t m = 0; m < fine_of_mech_.size(); ++m) {
            if (!fine_of_mech_[m].empty()) {
                continue;
            }
            int c = mechMapper.cartesianIndex(static_cast<int>(m));
            std::array<int,3> ijk;
            for (int a = 0; a < 3; ++a) {
                ijk[a] = c % mdims[a];
                c /= mdims[a];
                ijk[a] = std::clamp(ijk[a] - o[a], 0, b[2*a + 1] - b[2*a] - 1) + b[2*a];
            }
            fine_of_mech_[m].push_back(ijk[0] + dd[0]*(ijk[1] + dd[1]*ijk[2]));
            padding_[m] = 1;
            ++padding;
        }
        if (!isRoot) {
            return;
        }
        const auto& spec = s.spec;
        const auto& built = s.built;
        const auto& g = built.grid;
        std::ostringstream os;
        os << "Mechanics sector: box " << b[1] - b[0] << "x" << b[3] - b[2] << "x" << b[5] - b[4]
           << " at (" << b[0] + 1 << "," << b[2] + 1 << "," << b[4] + 1 << "), padded to "
           << g.dims[0] << "x" << g.dims[1] << "x" << g.dims[2] << "; " << padding
           << " padding cells" << (parallel ? " on rank 0" : "");
        if (spec.straighten) {
            os << "; pillars straightened, corners moved up to " << built.moved << " m";
        }
        if (spec.bendPillars) {
            os << "; pillars bent at the box top and bottom (" << built.evened
               << " moved to unfold a column)";
        }
        OpmLog::info(os.str());
        if (built.folded > 0) {
            OpmLog::warning("Mechanics sector: " + std::to_string(built.folded) + " of "
                            + std::to_string(g.dims[0]*g.dims[1]) + " columns have pillars that "
                            "cross or fold within their depths");
        }

        if (!spec.dump.empty() && parallel) {
            OpmLog::info("Mechanics sector: grid written to " + spec.dump
                         + " without PADDING/FLOWCELL (serial only)");
        } else if (!spec.dump.empty()) {
            const std::size_t nc = static_cast<std::size_t>(g.dims[0])*g.dims[1]*g.dims[2];
            std::vector<int> pad(nc, 1), flow(nc, 0);
            for (int k = 0; k < g.dims[2]; ++k)
            for (int j = 0; j < g.dims[1]; ++j)
            for (int i = 0; i < g.dims[0]; ++i) {
                const bool inBox = i >= o[0] && i < o[0] + b[1] - b[0]
                                && j >= o[1] && j < o[1] + b[3] - b[2]
                                && k >= o[2] && k < o[2] + b[5] - b[4];
                pad[i + g.dims[0]*(j + g.dims[1]*k)] = inBox ? 0 : 1;
            }
            for (std::size_t m = 0; m < fine_of_mech_.size(); ++m) {
                flow[mechMapper.cartesianIndex(static_cast<int>(m))] = map_.hasFlowCells(m) ? 1 : 0;
            }
            MechSector::writeGrdecl(spec.dump, g, s.actnum, {{"PADDING", pad}, {"FLOWCELL", flow}});
            OpmLog::info("Mechanics sector: grid written to " + spec.dump
                         + (g.bend.empty() ? "" : " (straight pillars; GRDECL cannot hold the bends)"));
        }
    }

    virtual ~MechGridContext() = default;

    bool isSector() const { return sector_; }

    //! Deck (Cartesian) cells a mechanics cell is made of; for padding, the box cell it copies.
    const std::vector<int>& deckCells(std::size_t mechCell) const { return fine_of_mech_[mechCell]; }
    bool isPadding(std::size_t mechCell) const
    { return !padding_.empty() && padding_[mechCell] != 0; }

    const Dune::CpGrid& grid() const { return *grid_; }
    /// Built from the flow grid's corner points: BCCON boxes, in the flow
    /// grid's Cartesian space, are found with cellOfFineFace().
    bool fromCornerPoints() const { return fromCornerPoints_; }
    const std::array<int,3>& fineDims() const { return fineDims_; }

    /// The unrefined mechanics cell whose face carries the given face of flow
    /// Cartesian cell `fineCart`; only for a grid built fromCornerPoints().
    virtual int cellOfFineFace(int /*fineCart*/, FaceDir::DirEnum /*dir*/) const { return -1; }

    /// The leaf grid as VTK hexahedra (8 corners per cell, unshared), with
    /// each cell's level and number of flow cells; for looking at the grid.
    void writeVtu(const std::string& filename) const
    {
        const auto& gv = grid_->leafGridView();
        std::vector<int> flowCells(gv.size(0), 0);
        for (std::size_t f = 0; f < map_.numFlowCells(); ++f) {
            if (const int m = map_.mechCell(f); m >= 0) {
                ++flowCells[m];
            }
        }
        std::ofstream os(filename);
        os.precision(12);
        const auto n = gv.size(0);
        os << "<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"0.1\""
           << " byte_order=\"LittleEndian\">\n"
           << "<UnstructuredGrid><Piece NumberOfPoints=\"" << 8*n << "\" NumberOfCells=\"" << n
           << "\">\n";
        // ResInsight's reader needs a displacement field.
        os << "<PointData Vectors=\"disp\">\n<DataArray type=\"Float32\" Name=\"disp\" "
           << "NumberOfComponents=\"3\" format=\"ascii\">\n";
        for (std::size_t p = 0; p < 8*n; ++p) {
            os << "0 0 0\n";
        }
        os << "</DataArray>\n</PointData>\n<Points><DataArray type=\"Float64\" Name=\"Coordinates\" NumberOfComponents=\"3\" format=\"ascii\">\n";
        // Dune's corner order to VTK's hexahedron order.
        constexpr int toVtk[8] = {0, 1, 3, 2, 4, 5, 7, 6};
        std::vector<int> level(n), index(n);
        for (const auto& cell : elements(gv)) {
            const int c = gv.indexSet().index(cell);
            level[c] = cell.level();
            for (const int k : toVtk) {
                os << cell.geometry().corner(k) << "\n";
            }
        }
        os << "</DataArray></Points>\n<Cells><DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
        for (std::size_t p = 0; p < 8*n; ++p) {
            os << p << ((p % 8 == 7) ? "\n" : " ");
        }
        os << "</DataArray><DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
        for (std::size_t c = 1; c <= n; ++c) {
            os << 8*c << "\n";
        }
        os << "</DataArray><DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
        for (std::size_t c = 0; c < n; ++c) {
            os << "12\n";
        }
        os << "</DataArray></Cells>\n<CellData>\n<DataArray type=\"Float32\" Name=\"LEVEL\" format=\"ascii\">\n";
        for (const int v : level) {
            os << v << "\n";
        }
        os << "</DataArray>\n<DataArray type=\"Float32\" Name=\"FLOWCELLS\" format=\"ascii\">\n";
        for (const int v : flowCells) {
            os << v << "\n";
        }
        // Logical (parent) IJK, for slicing in ResInsight.
        os << "</DataArray>\n<DataArray type=\"Float32\" Name=\"ijk\" NumberOfComponents=\"3\" "
           << "format=\"ascii\">\n";
        const Dune::CartesianIndexMapper<Dune::CpGrid> mapper(*grid_);
        for (std::size_t c = 0; c < n; ++c) {
            std::array<int,3> ijk{};
            mapper.cartesianCoordinate(static_cast<int>(c), ijk);
            os << ijk[0] << " " << ijk[1] << " " << ijk[2] << "\n";
        }
        os << "</DataArray>\n</CellData>\n</Piece></UnstructuredGrid>\n</VTKFile>\n";
    }
    Dune::CpGrid& grid() { return *grid_; }
    const MechFlowMap& map() const { return map_; }

    /// Mechanics cells without flow cells take the mean deck values of their own
    /// cells. Deck cells without values (YMODULE <= 0, i.e. inactive in the deck)
    /// are skipped, and cells left with none take the mean of their neighbours.
    /// Returns {cells filled from the deck, cells filled from neighbours}.
    template <class Vector>
    std::pair<std::size_t, std::size_t>
    fillMaterial(const std::vector<double>& ymoduleCartesian,
                 const std::vector<double>& pratioCartesian,
                 Vector& ymodule, Vector& pratio) const
    {
        const std::size_t n = fine_of_mech_.size();
        std::vector<char> missing(n, 0);
        std::size_t fromDeck = 0;
        for (std::size_t m = 0; m < n; ++m) {
            if (map_.hasFlowCells(m)) {
                continue;
            }
            double e = 0.0, nu = 0.0;
            int count = 0;
            for (const int f : fine_of_mech_[m]) {
                if (ymoduleCartesian[f] > 0.0) {
                    e += ymoduleCartesian[f];
                    nu += pratioCartesian[f];
                    ++count;
                }
            }
            if (count > 0) {
                ymodule[m] = e / count;
                pratio[m] = nu / count;
                ++fromDeck;
            } else {
                missing[m] = 1;
            }
        }

        std::size_t fromNeighbours = 0;
        if (std::find(missing.begin(), missing.end(), 1) == missing.end()) {
            return {fromDeck, fromNeighbours};
        }
        const auto& view = grid_->leafGridView();
        std::vector<std::vector<int>> neighbours(n);
        for (const auto& cell : elements(view)) {
            const int m = view.indexSet().index(cell);
            for (const auto& is : intersections(view, cell)) {
                if (is.neighbor()) {
                    neighbours[m].push_back(view.indexSet().index(is.outside()));
                }
            }
        }
        // One layer per sweep, so a value spreads at the same pace in every direction.
        for (bool progress = true; progress;) {
            progress = false;
            std::vector<std::size_t> done;
            for (std::size_t m = 0; m < n; ++m) {
                if (!missing[m]) {
                    continue;
                }
                double e = 0.0, nu = 0.0;
                int count = 0;
                for (const int o : neighbours[m]) {
                    if (!missing[o]) {
                        e += ymodule[o];
                        nu += pratio[o];
                        ++count;
                    }
                }
                if (count > 0) {
                    ymodule[m] = e / count;
                    pratio[m] = nu / count;
                    done.push_back(m);
                }
            }
            for (const auto m : done) {
                missing[m] = 0;
            }
            fromNeighbours += done.size();
            progress = !done.empty();
        }
        return {fromDeck, fromNeighbours};
    }

    /// Fill the overlap cells of a mechanics-cell vector from their owners.
    /// Restriction only fills cells whose flow children are local.
    template <class Vector>
    void communicate(Vector& mechCellData) const
    {
        if (grid_->comm().size() == 1) {
            return;
        }
        const auto& indexSet = grid_->leafGridView().indexSet();
        VectorHandle<Vector, std::decay_t<decltype(indexSet)>> handle(mechCellData, indexSet);
        grid_->communicate(handle, Dune::InteriorBorder_All_Interface,
                           Dune::ForwardCommunication);
    }

protected:
    MechGridContext() = default;

    /// A deck-active box cell without a flow cell takes the nearest flow cells above and below:
    /// interpolated by deck depth if they share a face, else the covering, else the nearer one.
    template <class FlowGrid, class CartesianMapper>
    void setDonors_(const std::vector<int>& toMech, const std::vector<double>& deckZ,
                    const std::vector<double>& flowZ, const std::vector<int>& deckActive,
                    const std::array<int,3>& dd, const std::array<int,3>& mechDims,
                    const Dune::CartesianIndexMapper<Dune::CpGrid>& mechMapper,
                    const FlowGrid& flowGrid, const CartesianMapper& flowCartesianMapper)
    {
        const std::size_t nm = map_.numMechCells();
        std::vector<int> mechOfCart(static_cast<std::size_t>(mechDims[0])*mechDims[1]*mechDims[2], -1);
        for (std::size_t m = 0; m < nm; ++m) {
            mechOfCart[mechMapper.cartesianIndex(static_cast<int>(m))] = static_cast<int>(m);
        }
        std::vector<int> flowOf(toMech.size(), -1);
        const auto& view = flowGrid.leafGridView();
        for (const auto& cell : elements(view)) {
            const int f = view.indexSet().index(cell);
            flowOf[flowCartesianMapper.cartesianIndex(f)] = f;
        }
        const int nx = dd[0], ny = dd[1], nz = dd[2];
        const auto meanZ = [nx, ny](const std::vector<double>& z, int i, int j, int k, int dk) {
            double s = 0.0;
            for (int c = 0; c < 4; ++c) {
                s += z[static_cast<std::size_t>((2*k + dk)*4*nx*ny + (2*j + (c >> 1))*2*nx + 2*i + (c & 1))];
            }
            return s/4.0;
        };
        const auto centre = [&](int i, int j, int k) {
            return 0.5*(meanZ(deckZ, i, j, k, 0) + meanZ(deckZ, i, j, k, 1));
        };
        const auto mechOf = [&](std::size_t c) {
            return toMech[c] < 0 ? -1 : mechOfCart[toMech[c]];
        };
        struct Candidate { int m, fa, fb, ma, mb, cover; double w; };
        std::vector<Candidate> cand;
        std::vector<char> seen(nm, 0);
        for (int j = 0; j < ny; ++j)
        for (int i = 0; i < nx; ++i) {
            const auto cart = [&](int k) { return i + static_cast<std::size_t>(nx)*(j + static_cast<std::size_t>(ny)*k); };
            const auto source = [&](int k) {
                const int m = mechOf(cart(k));
                return (flowOf[cart(k)] >= 0 && m >= 0 && map_.hasFlowCells(m)) ? m : -1;
            };
            for (int k = 0; k < nz; ++k) {
                const int m = mechOf(cart(k));
                // Inactive in the deck: rock, as without the processing.
                if (m < 0 || map_.hasFlowCells(m) || seen[m] || deckActive[cart(k)] == 0) {
                    continue;
                }
                seen[m] = 1;
                int above = k - 1, below = k + 1;
                while (above >= 0 && source(above) < 0) --above;
                while (below < nz && source(below) < 0) ++below;
                Candidate c{m, -1, -1, -1, -1, -1, 0.0};
                if (above >= 0) { c.fa = flowOf[cart(above)]; c.ma = source(above); }
                if (below < nz) { c.fb = flowOf[cart(below)]; c.mb = source(below); }
                const double zc = centre(i, j, k);
                for (const int kk : {above, below}) {
                    if (kk >= 0 && kk < nz && meanZ(flowZ, i, j, kk, 0) <= zc
                        && zc <= meanZ(flowZ, i, j, kk, 1)) {
                        c.cover = source(kk);
                    }
                }
                if (c.fa < 0 && c.fb < 0) {
                    continue;
                }
                if (c.fa >= 0 && c.fb >= 0) {
                    const double za = centre(i, j, above), zb = centre(i, j, below);
                    c.w = zb > za ? std::clamp((centre(i, j, k) - za)/(zb - za), 0.0, 1.0) : 0.5;
                }
                cand.push_back(c);
            }
        }
        std::set<std::pair<int,int>> wanted, connected;
        for (const auto& c : cand) {
            if (c.fa >= 0 && c.fb >= 0) {
                wanted.emplace(c.fa, c.fb);
            }
        }
        for (const auto& cell : elements(view)) {
            const int f = view.indexSet().index(cell);
            for (const auto& is : intersections(view, cell)) {
                if (is.neighbor()) {
                    const std::pair<int,int> p{f, view.indexSet().index(is.outside())};
                    if (wanted.count(p) > 0) {
                        connected.insert(p);
                    }
                }
            }
        }
        std::vector<MechFlowMap::Donor> donor(nm);
        std::size_t interpolated = 0, covered = 0, nearer = 0;
        for (const auto& c : cand) {
            auto& d = donor[c.m];
            if (c.fa >= 0 && c.fb >= 0 && connected.count({c.fa, c.fb}) > 0) {
                d = {c.ma, c.mb, c.w};
                ++interpolated;
            } else if (c.cover >= 0) {
                d = {c.cover, c.cover, 0.0};
                ++covered;
            } else {
                const bool up = c.fb < 0 || (c.fa >= 0 && c.w <= 0.5);
                d = up ? MechFlowMap::Donor{c.ma, c.ma, 0.0} : MechFlowMap::Donor{c.mb, c.mb, 0.0};
                ++nearer;
            }
        }
        if (!cand.empty()) {
            OpmLog::info("Mechanics sector: " + std::to_string(cand.size())
                         + " cells without a flow cell take the state of the flow cells above and"
                         " below, interpolated across a shared face (" + std::to_string(interpolated)
                         + "), of the flow cell covering them (" + std::to_string(covered)
                         + ") or of the nearer one (" + std::to_string(nearer) + ")");
        }
        map_.setDonors(std::move(donor));
    }

    /// Without edge-conformal processing MINPV leaves its removed cells'
    /// volume as a gap in the column; the next cell below takes it as rock.
    static void closeVerticalGaps_(RetainedCornerPointInput& input)
    {
        const int nx = input.dims[0], ny = input.dims[1], nz = input.dims[2];
        auto& z = input.zcorn;
        const auto zi = [nx, ny](int i, int j, int k, int c, int dk) {
            return static_cast<std::size_t>((2*k + dk)*4*nx*ny + (2*j + (c >> 1))*2*nx + 2*i + (c & 1));
        };
        const auto solid = [&](int i, int j, int k) {
            if (!input.actnum.empty() && input.actnum[i + nx*(j + ny*k)] == 0) {
                return false;
            }
            for (int c = 0; c < 4; ++c) {
                if (z[zi(i, j, k, c, 1)] != z[zi(i, j, k, c, 0)]) {
                    return true;
                }
            }
            return false;
        };
        double gapVolumeProxy = 0.0;
        int closed = 0;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                int above = -1;
                for (int k = 0; k < nz; ++k) {
                    if (!solid(i, j, k)) {
                        continue;
                    }
                    // Only gaps with nothing of volume in between: active
                    // cells with volume and ACTNUM=0 holes are left alone.
                    bool empty = above >= 0;
                    for (int kk = above + 1; empty && kk < k; ++kk) {
                        for (int c = 0; c < 4; ++c) {
                            empty = empty && z[zi(i, j, kk, c, 1)] == z[zi(i, j, kk, c, 0)];
                        }
                    }
                    bool moved = false;
                    for (int c = 0; empty && c < 4; ++c) {
                        const double bottom = z[zi(i, j, above, c, 1)];
                        if (z[zi(i, j, k, c, 0)] > bottom) {
                            gapVolumeProxy += z[zi(i, j, k, c, 0)] - bottom;
                            z[zi(i, j, k, c, 0)] = bottom;
                            moved = true;
                        }
                        for (int kk = above + 1; kk < k; ++kk) {
                            z[zi(i, j, kk, c, 0)] = z[zi(i, j, kk, c, 1)] = bottom;
                        }
                    }
                    closed += moved;
                    above = k;
                }
            }
        }
        if (closed > 0) {
            OpmLog::info("Mechanics grid: closed " + std::to_string(closed)
                         + " vertical gaps left by removed cells (sum of corner gaps "
                         + std::to_string(gapVolumeProxy) + " m)");
        }
    }

    /// Collapse thin active cells, and with `fillHoles` inactive cells that
    /// have volume, into the touching active cell below (above if none);
    /// returns, for every Cartesian cell, the cell that took it over.
    static std::vector<int> collapseThinCells_(RetainedCornerPointInput& input,
                                               const double thickness,
                                               const bool fillHoles,
                                               const LgrCollection& lgrs,
                                               const std::vector<char>& keep = {},
                                               const bool byThinnestCorner = false,
                                               const std::vector<int>& group = {})
    {
        const int nx = input.dims[0], ny = input.dims[1], nz = input.dims[2];
        auto& z = input.zcorn;
        const auto zi = [nx, ny](int i, int j, int k, int c, int dk) {
            return static_cast<std::size_t>((2*k + dk)*4*nx*ny + (2*j + (c >> 1))*2*nx + 2*i + (c & 1));
        };
        const auto active = [&input, nx, ny](int i, int j, int k) {
            return input.actnum.empty() || input.actnum[i + nx*(j + ny*k)] != 0;
        };
        const auto inLgr = [&lgrs](int i, int j, int k) {
            for (std::size_t l = 0; l < lgrs.size(); ++l) {
                const auto& b = lgrs.getLgr(l);
                if (i >= b.I1() && i <= b.I2() && j >= b.J1() && j <= b.J2()
                    && k >= b.K1() && k <= b.K2()) {
                    return true;
                }
            }
            return false;
        };
        const auto meanThickness = [&](int i, int j, int k) {
            double mean = 0.0;
            for (int c = 0; c < 4; ++c) {
                mean += 0.25*(z[zi(i, j, k, c, 1)] - z[zi(i, j, k, c, 0)]);
            }
            return mean;
        };
        // Bottom of `upper` on top of `lower` at all four corners.
        const auto touches = [&](int i, int j, int upper, int lower) {
            for (int c = 0; c < 4; ++c) {
                if (z[zi(i, j, upper, c, 1)] != z[zi(i, j, lower, c, 0)]) {
                    return false;
                }
            }
            return true;
        };

        // A cell merges only into a cell of its own group.
        const auto sameGroup = [&group](int a, int b) {
            return group.empty() || group[a] == group[b];
        };
        std::vector<int> absorber(static_cast<std::size_t>(nx)*ny*nz);
        std::iota(absorber.begin(), absorber.end(), 0);
        int thin = 0, holes = 0, skipped = 0;
        for (int j = 0; j < ny; ++j) {
            for (int i = 0; i < nx; ++i) {
                const auto absorbable = [&](int k) {
                    const double t = meanThickness(i, j, k);
                    double tc = t;
                    for (int c = 0; byThinnestCorner && c < 4; ++c) {
                        tc = std::min(tc, z[zi(i, j, k, c, 1)] - z[zi(i, j, k, c, 0)]);
                    }
                    return t > 0.0 && (active(i, j, k) ? tc < thickness : fillHoles);
                };
                for (int k = 0; k < nz; ++k) {
                    if (!absorbable(k)) {
                        continue;
                    }
                    const int self = i + nx*(j + ny*k);
                    if (!keep.empty() && keep[self]) {
                        continue;
                    }
                    if (!inLgr(i, j, k)) {
                        // Down, also into a hole that is absorbed in its turn.
                        if (k + 1 < nz && meanThickness(i, j, k + 1) > 0.0
                            && (active(i, j, k + 1) || fillHoles)
                            && !inLgr(i, j, k + 1) && touches(i, j, k, k + 1)
                            && sameGroup(self, self + nx*ny)) {
                            for (int c = 0; c < 4; ++c) {
                                const double top = z[zi(i, j, k, c, 0)];
                                z[zi(i, j, k, c, 1)] = top;
                                z[zi(i, j, k + 1, c, 0)] = top;
                            }
                            absorber[self] = self + nx*ny;
                            (active(i, j, k) ? thin : holes) += 1;
                            continue;
                        }
                        // Up, past cells already collapsed.
                        int a = k - 1;
                        while (a >= 0 && meanThickness(i, j, a) <= 0.0) {
                            --a;
                        }
                        if (a >= 0 && active(i, j, a) && !inLgr(i, j, a) && touches(i, j, a, k)
                            && sameGroup(self, i + nx*(j + ny*a))) {
                            for (int c = 0; c < 4; ++c) {
                                const double bottom = z[zi(i, j, k, c, 1)];
                                for (int kk = a + 1; kk <= k; ++kk) {
                                    z[zi(i, j, kk, c, 0)] = z[zi(i, j, kk, c, 1)] = bottom;
                                }
                                z[zi(i, j, a, c, 1)] = bottom;
                            }
                            absorber[self] = i + nx*(j + ny*a);
                            (active(i, j, k) ? thin : holes) += 1;
                            continue;
                        }
                    }
                    ++skipped;
                }
            }
        }
        // A run of collapsed cells ends in the last one's absorber.
        for (auto& a : absorber) {
            while (absorber[a] != a) {
                a = absorber[a];
            }
        }
        if (thin + holes + skipped == 0) {
            return absorber;
        }
        std::ostringstream os;
        os << "Mechanics grid: merged " << thin << " cells "
           << (byThinnestCorner ? "with a corner thinner than " : "thinner than ") << thickness
           << " m and " << holes << " inactive cells into a vertical neighbour";
        if (skipped > 0) {
            os << "; kept " << skipped << " (no touching active neighbour, or in an LGR box)";
        }
        OpmLog::info(os.str());
        return absorber;
    }

    /// 1 for every cell whose top and bottom differ at some corner.
    static std::vector<int> withVolume(const std::array<int,3>& dims,
                                       const std::vector<double>& zcorn)
    {
        const std::size_t nx = dims[0], ny = dims[1], nz = dims[2];
        std::vector<int> active(nx*ny*nz, 0);
        for (std::size_t k = 0; k < nz; ++k) {
            for (std::size_t j = 0; j < ny; ++j) {
                for (std::size_t i = 0; i < nx; ++i) {
                    for (std::size_t c = 0; c < 4; ++c) {
                        const std::size_t top = 2*i + (c & 1) + 2*nx*(2*j + (c >> 1)) + 4*nx*ny*(2*k);
                        if (zcorn[top + 4*nx*ny] != zcorn[top]) {
                            active[i + nx*(j + ny*k)] = 1;
                            break;
                        }
                    }
                }
            }
        }
        return active;
    }

    /// `partOfMechCartesian` gives the rank of each cell of the mechanics
    /// grid's own Cartesian space.
    void distribute(const std::vector<int>& partOfMechCartesian)
    {
        std::vector<int> parts;
        if (grid_->comm().rank() == 0) {
            const Dune::CartesianIndexMapper<Dune::CpGrid> mapper(*grid_);
            parts.resize(grid_->leafGridView().size(0));
            for (std::size_t c = 0; c < parts.size(); ++c) {
                parts[c] = partOfMechCartesian[mapper.cartesianIndex(static_cast<int>(c))];
            }
        }
        // VEM rows need every cell touching a node, not only neighbours of neighbours.
        grid_->setCornerCellsByVertex(true);
        grid_->loadBalance(parts, /*ownersFirst*/ false, /*addCornerCells*/ true,
                           /*overlapLayers*/ 1);
    }

    /// `toMech` takes a fine Cartesian index to the mechanics grid's own
    /// Cartesian index: the coarse index for the grdecl route, the block's
    /// anchor for the merge, which keeps the fine index space.
    template <class FlowGrid, class CartesianMapper, class ToMech>
    void buildMap(const ToMech& toMech, const std::array<int,3>& mechDims,
                  const FlowGrid& flowGrid, const CartesianMapper& flowCartesianMapper)
    {
        const Dune::CartesianIndexMapper<Dune::CpGrid> mechMapper(*grid_);
        const auto& mechView = grid_->leafGridView();
        std::vector<int> cartesianToMech(static_cast<std::size_t>(mechDims[0])
                                         * mechDims[1]*mechDims[2], -1);
        for (const auto& cell : elements(mechView)) {
            const int idx = mechView.indexSet().index(cell);
            cartesianToMech[mechMapper.cartesianIndex(idx)] = idx;
        }

        fine_of_mech_.assign(mechView.size(0), {});
        for (std::size_t f = 0; f < toMech.size(); ++f) {
            const int mc = toMech[f];
            if (mc >= 0 && cartesianToMech[mc] >= 0) {
                fine_of_mech_[cartesianToMech[mc]].push_back(static_cast<int>(f));
            }
        }

        const auto& flowView = flowGrid.leafGridView();

        const std::size_t numFlowCells = flowView.size(0);
        std::vector<int> flowToMech(numFlowCells, -1);
        std::vector<double> weight(numFlowCells, 0.0);

        std::size_t unmappedInterior = 0, unmappedOverlap = 0;
        for (const auto& cell : elements(flowView)) {
            const int f = flowView.indexSet().index(cell);
            weight[f] = cell.geometry().volume();
            const int coarseCartesian = toMech[flowCartesianMapper.cartesianIndex(f)];
            const int m = (coarseCartesian < 0) ? -1 : cartesianToMech[coarseCartesian];
            flowToMech[f] = m;
            if (m < 0) {
                if (cell.partitionType() == Dune::InteriorEntity) {
                    ++unmappedInterior;
                } else {
                    ++unmappedOverlap;
                }
            }
        }
        if (unmappedInterior > 0 && sector_) {
            // A mechanics sector may be smaller than the flow grid, e.g. around one
            // well of a full-field run.
            OpmLog::info("Mechanics sector: " + std::to_string(unmappedInterior)
                         + " flow cells lie outside it and take no part in the mechanics");
        } else if (unmappedInterior > 0) {
            // In parallel this means the partitions disagree: an interior flow
            // cell must always be on the rank that owns its mechanics cell.
            OPM_THROW(std::runtime_error,
                      std::to_string(unmappedInterior) + " interior flow cells have no "
                      "mechanics cell on this rank; the mechanics grid must cover the flow "
                      "grid, and the two partitions must correspond.");
        }
        if (unmappedOverlap > 0) {
            OpmLog::info("Mechanics grid: " + std::to_string(unmappedOverlap)
                         + " overlap flow cells have no local mechanics cell; they take no "
                         "part in the mechanics.");
        }

        map_ = MechFlowMap(std::move(flowToMech), std::move(weight), mechView.size(0));

        std::ostringstream os;
        os << "Mechanics grid: " << mechView.size(0) << " cells for " << numFlowCells
           << " flow cells on this rank";
        OpmLog::info(os.str());
    }

    std::unique_ptr<Dune::CpGrid> grid_;
    MechFlowMap map_;
    std::vector<std::vector<int>> fine_of_mech_;
    std::vector<char> padding_;
    bool sector_{false};
    bool fromCornerPoints_{false};
    std::array<int,3> fineDims_{};

private:
    /// Copies one value per cell, owner to copy.
    template <class Vector, class IndexSet>
    class VectorHandle
    {
    public:
        VectorHandle(Vector& data, const IndexSet& indexSet)
            : data_(data), index_set_(indexSet) {}

        using DataType = double;
        bool contains(int /*dim*/, int codim) const { return codim == 0; }
        bool fixedSize(int /*dim*/, int /*codim*/) const { return true; }
        template <class Entity> std::size_t size(const Entity&) const { return 1; }

        template <class Buffer, class Entity>
        void gather(Buffer& buffer, const Entity& e) const
        { buffer.write(value(data_[index_set_.index(e)])); }

        template <class Buffer, class Entity>
        void scatter(Buffer& buffer, const Entity& e, std::size_t)
        {
            double v;
            buffer.read(v);
            data_[index_set_.index(e)] = v;
        }

    private:
        template <class T>
        static double value(const T& v)
        {
            if constexpr (std::is_arithmetic_v<T>) {
                return v;
            } else {
                return v[0];
            }
        }

        Vector& data_;
        const IndexSet& index_set_;
    };
};

namespace MechPartition
{

inline std::vector<int> sectorFlowPartition(const Dune::CpGrid& grid, const std::string& sectorFile)
{
    const auto* processed = RetainCornerPointInput::get();
    if (processed == nullptr) {
        OPM_THROW(std::runtime_error, "Mechanics sector partition: no corner-point input retained");
    }
    const auto size = grid.logicalCartesianSize();
    const std::array<int,3> dd{size[0], size[1], size[2]};
    const auto spec = MechSector::readSpec(sectorFile, dd);
    std::array<int,6> flowBox{dd[0], 0, dd[1], 0, dd[2], 0};
    for (int c : grid.globalCell()) {
        for (int a = 0; a < 3; ++a) {
            const int x = c % dd[a];
            c /= dd[a];
            flowBox[2*a] = std::min(flowBox[2*a], x);
            flowBox[2*a + 1] = std::max(flowBox[2*a + 1], x + 1);
        }
    }
    // Without the deck's own corners (not reachable here): the columns and their
    // cell counts are what matter, and they follow the same build.
    const auto s = MechGridContext::buildSector(*processed, spec, dd, flowBox, nullptr);
    const int ranks = grid.comm().size();
    auto column = MechGridContext::partitionSectorColumns(s, ranks);
    // A fracture finds its cells on its well's rank only, so a well and the zone
    // its fracture can reach go to one rank.
    const auto& d0 = s.built.grid.dims;
    const auto& coord = s.built.grid.coord;
    auto centre = [&](const int c) {
        const int I = c % d0[0], J = c / d0[0];
        std::array<double,2> x{0.0, 0.0};
        for (const int p : {J*(d0[0]+1) + I, J*(d0[0]+1) + I + 1,
                            (J+1)*(d0[0]+1) + I, (J+1)*(d0[0]+1) + I + 1}) {
            x[0] += 0.25 * coord[6*p];
            x[1] += 0.25 * coord[6*p + 1];
        }
        return x;
    };
    std::size_t zoneColumns = 0;
    for (const auto& w : SectorWells::get()) {
        std::vector<int> cols;
        for (const auto& ij : w.ij) {
            cols.push_back(MechGridContext::sectorColumnOfDeck(s, ij[0], ij[1]));
        }
        if (cols.empty()) {
            continue;
        }
        const int rank = column[cols.front()];
        if (w.fracturing && spec.wellZone > 0.0) {
            const auto own = cols;
            for (int c = 0; c < d0[0]*d0[1]; ++c) {
                const auto xc = centre(c);
                for (const int o : own) {
                    const auto xo = centre(o);
                    if (std::hypot(xc[0] - xo[0], xc[1] - xo[1]) <= spec.wellZone) {
                        cols.push_back(c);
                        break;
                    }
                }
            }
        }
        for (const int c : cols) {
            zoneColumns += column[c] != rank;
            column[c] = rank;
        }
    }
    std::vector<int> part(grid.globalCell().size());
    std::vector<double> flowCells(ranks, 0.0), mechCells(ranks, 0.0);
    for (std::size_t f = 0; f < part.size(); ++f) {
        const int c = grid.globalCell()[f];
        part[f] = column[MechGridContext::sectorColumnOfDeck(s, c % dd[0], (c / dd[0]) % dd[1])];
        flowCells[part[f]] += 1.0;
    }
    const auto& d = s.built.grid.dims;
    for (std::size_t c = 0; c < s.actnum.size(); ++c) {
        mechCells[column[c % (static_cast<std::size_t>(d[0])*d[1])]] += s.actnum[c] != 0;
    }
    std::ostringstream os;
    os << "Mechanics sector partition by " << d[0]*d[1] << " columns (" << zoneColumns
       << " moved to keep wells and fracture zones whole); mechanics / flow cells per rank:";
    for (int r = 0; r < ranks; ++r) {
        os << " " << mechCells[r] << "/" << flowCells[r];
    }
    OpmLog::info(os.str());
    SectorColumns::set(std::move(column));
    return part;
}

} // namespace MechPartition

} // namespace Opm

#endif // OPM_MECH_GRID_CONTEXT_HPP