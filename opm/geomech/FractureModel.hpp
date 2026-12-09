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

#pragma once

#include "Fracture.hpp"
#include "FractureWell.hpp"
#include "GeometryHelpers.hpp"
#include "LgrLookup.hpp"

#include <opm/grid/common/CartesianIndexMapper.hpp>
#include <opm/grid/utility/compressedToCartesian.hpp>
#include <opm/grid/utility/cartesianToCompressed.hpp>

#include <opm/input/eclipse/Schedule/Well/Connection.hpp>
#include <opm/input/eclipse/Schedule/Well/Well.hpp>
#include <opm/input/eclipse/Schedule/Well/WellFractureSeeds.hpp>
#include <opm/input/eclipse/Schedule/Well/WellConnections.hpp>

#include <opm/simulators/linalg/PropertyTree.hpp>

#include <functional>
#include <opm/simulators/utils/DeferredLogger.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

namespace Opm {
    class RuntimePerforation;

    class ScheduleState;
class EclipseGrid;

  template <typename Scalar,typename IndexTraits>
    class WellState;
} // namespace Opm

namespace Opm{
    PropertyTree makeDefaultFractureParam(bool rate_control = false);
class FractureModel{
public:
    using Point3D = Dune::FieldVector<double,3>;
    using Segment = std::array<unsigned int,2>;
    using EntitySeed = Dune::CpGrid::Codim<0>::Entity::EntitySeed;

    //! Optional resolver mapping a well connection to its compressed leaf
    //! cell.  Needed for connections completed inside an LGR (COMPDATL),
    //! whose global_index() is LGR-local and must not be interpreted as a
    //! level-zero Cartesian index; may return -1 for non-interior cells
    //! (skipped).  When empty, the level-zero Cartesian mapping is used.
    using ConnCellResolver = std::function<int(const Well&, const Connection&)>;

    template<class Grid>
    FractureModel(const Grid& grid,
                  const std::vector<Well>& wells,
                  const PropertyTree&,
                  const ConnCellResolver& connCellResolver = {});

    /// Initialise fracture objects.
    ///
    /// Initialisation method selected by the property tree's "type" node,
    /// which defaults to the "well_seed" method (WSEED keyword).
    ///
    /// \param[in] sched Dynamic objects in current run, especially
    /// including well fracturing seed points and fracturing plane normal
    /// vectors in addition to all current well objects.
    void addFractures(const ScheduleState& sched,
                      const LgrLookup* lgrs = nullptr);

     void updateFractureReservoirCells(const Dune::CpGrid& cpgrid);
    int numPartitionClipped() const;
    //! Collective: elements that another rank's interior cells contain count as clipped.
    void claimPartitionElements(const Dune::CpGrid& grid);
    std::string partitionClippedReport() const;
    //! One `--fracture-partition-regions` line per fracture on this rank, its extent times margin.
    std::string partitionRegionLines(const std::array<int, 3>& dims, double margin) const;
    void resetPartitionClipped();
    //! Fracture cells outside the flow grid take their stress from this mechanics grid.
    void setMechGrid(const Dune::CpGrid& mechGrid)
    {
        mech_grid_ = &mechGrid;
        external::buildBoundingBoxTree(mech_search_tree_, mech_seeds_, mechGrid);
    }



    void addWell(const std::string& name,
                 const std::vector<FractureWell::Connection>& conns,
                 const std::vector<Point3D>& points,
                 const std::vector<std::array<unsigned,2>>& segments);

    void write(int ReportStep = -1) const;
    void writemulti(double time) const;

    template<class wseed_collection>
    void updateActive(const wseed_collection& current_wseed);

    template <class TypeTag, class Simulator>
    void solve(const Simulator& simulator, Fracture::SolveMode mode = Fracture::SolveMode::Full);
    // One growth round on every active fracture; true if any of them grew.
    template <class TypeTag, class Simulator>
    bool growOnly(const Simulator& simulator);

    template <class TypeTag, class Simulator>
    void updateFilterCakeProperties(const Simulator& simulator);

    template <class TypeTag, class Simulator>
    double maxFlowTimeStep(const Simulator& simulator) const;

    // Per-step growth guard: first violation message across all active
    // fractures (empty = none). Not MPI-reduced; caller decides.
    std::string growthGuardViolation() const;
    //! true when any active fracture's last solve ended unconverged
    bool anyLastSolveUnconverged() const;
    //! Max over active fractures of Fracture::drivingStateChange; not MPI-reduced.
    template <class TypeTag, class Simulator>
    std::pair<double, double> drivingStateChange(const Simulator& simulator, bool record);
    void setAreaChangeFactorOverride(double fac);
    //! all active fractures' last solves settled (Fracture::growthSettled); not MPI-reduced
    bool growthSettled(double rel_tol) const;
    //! largest relative area growth since the step checkpoint; not MPI-reduced
    double maxRelativeStepGrowth() const;
    //! any active fracture's last solve stopped on its growth cap; not MPI-reduced
    bool anyLastGrowthCapped() const;
    void markBurstStep();
    // Method-aware dt controller (fractureparam.solver.method_dt_controller), see
    // GeoMechModel::updateMethodDtCap_. Getters are not MPI-reduced.
    void setStepGrowthRounds(int rounds) { step_growth_rounds_ = rounds; }
    int stepGrowthRounds() const { return step_growth_rounds_; }
    double maxLastFrontScore() const;
    double maxRelativeStepRateChange() const;
    double maxRelativeStepVolumeChange() const;
    //! largest Fracture::relativeStepOpenChange; not MPI-reduced
    double maxRelativeStepOpenChange() const;
    void setMethodDtCap(double cap) { method_dt_cap_ = cap; }
    double methodDtCap() const { return method_dt_cap_; }
    void writeIterationSnapshots(int step, int round, const std::string& tag) const;

        void updateReservoirProperties(); // for testing without simulator
        void initFractureStates();

        template <class TypeTag, class Simulator>
        void initReservoirProperties(const Simulator& simulator);
        template <class TypeTag, class Simulator>
        void updateReservoirAndWellProperties(const Simulator& simulator);
        template <class TypeTag, class Simulator>
        void resetFractures(const Simulator& simulator);
        void moveForwardInTime(double dt_last = -1.0);

        template <class TypeTag, class Simulator>
        void updateReservoirWellProperties(const Simulator& simulator);


        std::vector<RuntimePerforation> getExtraWellIndices(const std::string& wellname) const;
        //! What the wells get: with require_converged_fracture_for_flow, the last converged solve's.
        std::vector<RuntimePerforation> getFlowWellIndices(const std::string& wellname) const;
        bool flowSeesConvergedFractureOnly() const
        { return prm_.get<bool>("require_converged_fracture_for_flow", false); }

        template <typename Scalar, typename IndexTraits>
        void assignGeoMechWellState(WellState<Scalar, IndexTraits> & wellState) const;

        //! Wells first: a loading run makes its fractures from them, see FractureMechHost.
        template <class Serializer>
        void serializeWells(Serializer& serializer)
        {
            std::size_t num_wells = wells_.size();
            serializer(num_wells);
            for (std::size_t i = 0; i < num_wells; ++i) {
                std::string name;
                std::vector<FractureWell::Connection> conns;
                std::vector<Point3D> points;
                std::vector<Segment> segments;
                if (serializer.isSerializing()) {
                    name = wells_[i].name();
                    conns = wells_[i].connections();
                    points = wells_[i].definingPoints();
                    segments = wells_[i].definingSegments();
                }
                serializer(name);
                serializer(conns);
                GeomechCheckpoint::fieldVectors(serializer, points);
                serializer(segments);
                if (!serializer.isSerializing()) {
                    this->addWell(name, conns, points, segments);
                }
                wells_[i].serializeState(serializer);
            }
        }

        template <class Serializer>
        void serializeFractures(Serializer& serializer)
        {
            for (auto& fractures : well_fractures_) {
                std::size_t num_fractures = fractures.size();
                serializer(num_fractures);
                if (num_fractures != fractures.size()) {
                    OPM_THROW(std::runtime_error, "Checkpoint and fracture seeds disagree on the number of fractures.");
                }
                for (auto& fracture : fractures) {
                    fracture.serializeState(serializer);
                }
            }
        }

        // probably this should be collected in one loop since all do full loop over fracture ++ well
        Dune::FieldVector<double, 6> stress(Dune::FieldVector<double, 3> obs) const;
        Dune::FieldVector<double, 6> strain(Dune::FieldVector<double, 3> obs) const;
        Dune::FieldVector<double, 3> disp(Dune::FieldVector<double, 3> obs) const;
        const FractureSolveStats& lastSolveStats() const;
        const FractureSolveStats& totalSolveStats() const;
        static Opm::DeferredLogger fractureLogger;

        //! The fractures of each well, in well order.
        const std::vector<std::vector<Fracture>>& wellFractures() const
        { return well_fractures_; }
        std::vector<std::vector<Fracture>>& wellFractures()
        { return well_fractures_; }


        /*!
         * \brief Bring every fracture's leak-off in step with its grid.
         *
         * Called before the embedded flow representation reads the fractures, so that a
         * propagation attempt rolled back after the last leak-off update does not leave
         * a stale array behind.  Returns whether every fracture is now consistent.
         */
        bool ensureFlowDescriptionCurrent()
        {
            bool ok = true;
            for (auto& well_fracture : well_fractures_) {
                for (auto& fracture : well_fracture) {
                    ok = fracture.ensureLeakoffCurrent() && ok;
                }
            }
            return ok;
        }

    private:
        template <class TypeTag, class Simulator>
        void refreshAfterReset_(const Simulator& simulator);
        std::vector<RuntimePerforation> wellIndicesOf_(const std::string& wellname, bool convergedOnly) const;
        bool vtkwritewells_ = false; // write wells to VTK files
        template <class TypeTag, class Simulator>
        void updateReservoirProperties(const Simulator& simulator);

        template <class TypeTag, class Simulator>
        void updateWellProperties(const Simulator& simulator); // update all well related properties

        std::vector<FractureWell> wells_;
        std::vector<std::vector<Fracture>> well_fractures_;
        Opm::PropertyTree prm_;
        double json_min_width_ = -1.0; // config.min_width as read from the parameter file; negative until read
        FractureSolveStats last_solve_stats_{};
        FractureSolveStats total_solve_stats_{};
        int step_growth_rounds_{0};
        double method_dt_cap_{std::numeric_limits<double>::max()};
        external::cvf::ref<external::cvf::BoundingBoxTree> cell_search_tree_;
        std::vector<EntitySeed> cell_seeds_;
        const Dune::CpGrid* mech_grid_ = nullptr;
        external::cvf::ref<external::cvf::BoundingBoxTree> mech_search_tree_;
        std::vector<EntitySeed> mech_seeds_;
        Fracture::MechLookup mechLookup_() const
        {
            if (mech_grid_ == nullptr) {
                return {};
            }
            return {&mech_search_tree_, mech_grid_, &mech_seeds_};
        }
        /// Initialise fractures in each seed identified in the WSEED keyword.
        ///
        /// \param[in] sched Dynamic objects in current run, especially
        /// including well fracturing seed points and fracturing plane normal
        /// vectors in addition to all current well objects.
        void addFracturesWellSeed(const ScheduleState& sched,
                                  const LgrLookup* lgrs = nullptr);

    };
}
#include "FractureModel_impl.hpp"
