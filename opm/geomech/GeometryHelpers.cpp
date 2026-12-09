/*
  Copyright 2025 Equinor ASA.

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

#include "config.h"

#include "GeometryHelpers.hpp"
#include <opm/geomech/CgalHelper.hpp>
#include <opm/common/OpmLog/OpmLog.hpp>

#include <CGAL/exceptions.h>
#include <fmt/format.h>

namespace external
{
std::vector<size_t>
findCloseCellIndices(const cvf::ref<cvf::BoundingBoxTree>& m_cellSearchTree, cvf::BoundingBox& bb)
{
    std::vector<size_t> closeCells;
    m_cellSearchTree->findIntersections(bb, &closeCells);
    return closeCells;
}
void
buildBoundingBoxTree(cvf::ref<cvf::BoundingBoxTree>& m_cellSearchTree, std::vector<Dune::CpGrid::Codim<0>::Entity::EntitySeed>& entity_seeds, const Dune::CpGrid& grid)
{
    using GridView = Dune::CpGrid::LeafGridView;
    const auto& gv = grid.leafGridView();
    size_t cellCount = gv.size(0);
    std::vector<size_t> cellIndicesForBoundingBoxes;
    std::vector<cvf::BoundingBox> cellBoundingBoxes;

    using ElementMapper = Dune::MultipleCodimMultipleGeomTypeMapper<GridView>;
    ElementMapper mapper(gv, Dune::mcmgElementLayout()); // used id sets interally
    entity_seeds.resize(cellCount);
    for (const auto& element : Dune::elements(gv)) {
        int index = mapper.index(element);
        entity_seeds[index] = element.seed();
        auto geom = element.geometry();
        assert(geom.corners() == 8);
        cvf::BoundingBox cellBB;
        cvf::Vec3d cornerPoint;
        // NB order should not matter when adding to bounding box: dune ordring and resinsight ordering
        // is different
        //  dune 0 1 2 3 4 5 6 7 is resinsight 0 1 3 2 4 5 7 6 (i think)
        for (std::size_t l = 0; l < 8; l++) {
            auto cornerPointArray = geom.corner(l);
            cornerPoint = cvf::Vec3d(cornerPointArray[0], cornerPointArray[1], cornerPointArray[2]);
            cellBB.add(cornerPoint);
        }
        cellIndicesForBoundingBoxes.emplace_back(index);
        cellBoundingBoxes.emplace_back(cellBB);
    }
    m_cellSearchTree = new cvf::BoundingBoxTree;
    m_cellSearchTree->buildTreeFromBoundingBoxes(cellBoundingBoxes, &cellIndicesForBoundingBoxes);
    // check bounding box tree
    for (const auto& element : Dune::elements(gv)) {
         int index = mapper.index(element);
        auto geom = element.geometry();
        using Vec3d = external::cvf::Vec3d;
        auto vertex = geom.center();
        Vec3d point(vertex[0], vertex[1], vertex[2]);
        if (element.partitionType() == Dune::InteriorEntity){
            int cell = external::cellOfPoint(m_cellSearchTree, grid, entity_seeds, point);
            assert(cell == index);
        }else{
            // may get the neares cell in partition
        }
    }
}

int cellOfPoint(const cvf::ref<cvf::BoundingBoxTree>& m_cellSearchTree,
                const Dune::CpGrid& grid,
                const std::vector<Dune::CpGrid::Codim<0>::Entity::EntitySeed>& entity_seed,
                const cvf::Vec3d& point,
                const cvf::Vec3d* tie_ref){
        external::cvf::BoundingBox bb;
        bb.add(point);
        std::vector<size_t> cells = external::findCloseCellIndices(m_cellSearchTree, bb);
        int outcell = -1;
        double min_distance =1e99;
        double min_ref = 1e99;
        long long min_id = 0;
        for(const auto& cell: cells){
            auto element = grid.entity(entity_seed[cell]);
            if (element.partitionType() != Dune::InteriorEntity){
                // outside of parition is considered outside model
                continue;
            }
            auto geom = element.geometry();
            auto center = geom.center();
            Dune::FieldVector<double,3> vec;
            vec[0] = point[0];
            vec[1] = point[1];
            vec[2] = point[2];
            const double d = (vec - center).two_norm();
            // a point on a shared face goes to the cell nearest tie_ref, then the lowest
            // global id: independent of the partition and of the search order
            double ref = 0.0;
            if (tie_ref) {
                Dune::FieldVector<double,3> r{(*tie_ref)[0], (*tie_ref)[1], (*tie_ref)[2]};
                ref = (r - center).two_norm();
            }
            const auto id = static_cast<long long>(grid.globalIdSet().id(element));
            if (d < min_distance
                || (d == min_distance && (ref < min_ref || (ref == min_ref && id < min_id)))) {
                min_distance = d;
                min_ref = ref;
                min_id = id;
                outcell = cell;
            }
            //NB should probably point is inside model
     }
     if(outcell>=0){
        return outcell;
     }else{
        Opm::OpmLog::debug("Point outside bounding box or overlap cells?");
        return -1;
     }
}

bool nearNonInteriorCell(const cvf::ref<cvf::BoundingBoxTree>& m_cellSearchTree,
                         const Dune::CpGrid& grid,
                         const std::vector<Dune::CpGrid::Codim<0>::Entity::EntitySeed>& entity_seed,
                         const cvf::Vec3d& point)
{
    external::cvf::BoundingBox bb;
    bb.add(point);
    for (const auto& cell : external::findCloseCellIndices(m_cellSearchTree, bb)) {
        if (grid.entity(entity_seed[cell]).partitionType() != Dune::InteriorEntity) {
            return true;
        }
    }
    return false;
}

void
cellsOfTri(std::vector<int>& cells,
           std::vector<double>& areas,
           std::vector<Dune::FieldVector<double,3>>& centroids,
           const cvf::ref<cvf::BoundingBoxTree>& m_cellSearchTree,
           const Dune::CpGrid& grid,
           const std::vector<Dune::CpGrid::Codim<0>::Entity::EntitySeed>& entity_seed,
           const std::vector<std::array<double, 3>>& tri_corners,
           const bool fast_area)
{
    external::cvf::BoundingBox bb;
    for (const auto& tpoint : tri_corners) {
        cvf::Vec3d point(tpoint[0], tpoint[1], tpoint[2]);
        bb.add(point);
    }
    cells.resize(0);
    areas.resize(0);
    std::vector<size_t> cells_tmp = external::findCloseCellIndices(m_cellSearchTree, bb);
    int outcell = -1;
    double min_distance = 1e99;
    Dune::FieldVector<double, 3> local;
    for (const auto& cell : cells_tmp) {
        auto element = grid.entity(entity_seed[cell]);
        if (element.partitionType() != Dune::InteriorEntity) {
            // outside of parition is considered outside model
            continue;
        }
        std::vector<std::array<double, 3>> hex_corners;
        {
            auto geom_hex = entity_seed[cell].geometry();
            for (size_t i = 0; i < size_t(geom_hex.corners()); ++i) {
                auto corner = geom_hex.corner(i);
                std::array<double, 3> tmp({corner[0], corner[1], corner[2]});
                hex_corners.push_back(tmp);
            }
        }
        double area = 0.0;
        if (fast_area) {
            area = area_of_intersection_fast(hex_corners, tri_corners);
        } else {
            try {
                area = area_of_intersection(hex_corners, tri_corners);
            } catch (const CGAL::Failure_exception& e) {
                // the exact clip rejects a self-overlapping cross-section that round-off can produce
                Opm::OpmLog::debug(fmt::format("cellsOfTri: CGAL failed on cell {}, using the double clip: {}",
                                               cell, e.expression()));
                area = area_of_intersection_fast(hex_corners, tri_corners);
            }
        }
        if (area > 1e-12) {
            cells.push_back(cell);
            areas.push_back(area);
            auto centroid = element.geometry().center();
            centroids.push_back(centroid);
        }
    }
}





void
buildBoundingBoxTree(cvf::ref<cvf::BoundingBoxTree>& m_cellSearchTree, const Opm::EclipseGrid& m_grid)
{

    auto nx = m_grid.getNX();
    auto ny = m_grid.getNY();
    auto nz = m_grid.getNZ();

    size_t cellCount = nx * ny * nz;
    std::vector<size_t> cellIndicesForBoundingBoxes;
    std::vector<cvf::BoundingBox> cellBoundingBoxes;

    size_t threadCellCount = cellCount;

    std::vector<size_t> threadIndicesForBoundingBoxes;
    std::vector<cvf::BoundingBox> threadBoundingBoxes;

    threadIndicesForBoundingBoxes.reserve(threadCellCount);
    threadBoundingBoxes.reserve(threadCellCount);

    std::array<double, 3> cornerPointArray;
    cvf::Vec3d cornerPoint;

    for (int cIdx = 0; cIdx < (int)cellCount; ++cIdx) {
        const auto [i, j, k] = m_grid.getIJK(cIdx);
        cvf::BoundingBox cellBB;
        for (std::size_t l = 0; l < 8; l++) {
            cornerPointArray = m_grid.getCornerPos(i, j, k, l);
            cornerPoint = cvf::Vec3d(cornerPointArray[0], cornerPointArray[1], cornerPointArray[2]);
            cellBB.add(cornerPoint);
        }

        if (cellBB.isValid()) {
            threadIndicesForBoundingBoxes.emplace_back(cIdx);
            threadBoundingBoxes.emplace_back(cellBB);
        }
    }

    threadIndicesForBoundingBoxes.shrink_to_fit();
    threadBoundingBoxes.shrink_to_fit();
    cellIndicesForBoundingBoxes.insert(cellIndicesForBoundingBoxes.end(),
                                       threadIndicesForBoundingBoxes.begin(),
                                       threadIndicesForBoundingBoxes.end());

    cellBoundingBoxes.insert(
        cellBoundingBoxes.end(), threadBoundingBoxes.begin(), threadBoundingBoxes.end());
    m_cellSearchTree = new cvf::BoundingBoxTree;
    m_cellSearchTree->buildTreeFromBoundingBoxes(cellBoundingBoxes, &cellIndicesForBoundingBoxes);
}
} // namespace external
namespace Opm
{


}
