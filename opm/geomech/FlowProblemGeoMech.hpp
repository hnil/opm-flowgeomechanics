/*
  Copyright 2023 Equinor ASA.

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

#ifndef OPM_FLOW_PROBLEM_GEOMECH_HPP
#define OPM_FLOW_PROBLEM_GEOMECH_HPP

#include <algorithm>
#include <array>
#include <filesystem>
#include <opm/common/ErrorMacros.hpp>
#include <fmt/format.h>

#include <opm/common/utility/Serializer.hpp>

#include <opm/input/eclipse/EclipseState/Phase.hpp>
#include <opm/input/eclipse/Units/Units.hpp>

#include <opm/geomech/FlowGeoMechLinearSolverParameters.hpp>
#include <opm/geomech/FlowProblemMech.hpp>
#if HAVE_GEOMECH_EMBEDDED
#include <opm/geomech/FractureAuxCells.hpp>
#endif
#include <opm/models/io/vtkmultiwriter.hh>
#include <opm/simulators/flow/flux/FluxActivation.hpp>
#include <opm/simulators/wells/PerforationData.hpp>
#include <opm/geomech/BoundaryUtils.hpp>
#include <opm/geomech/MechanicalConstraintValidation.hpp>
#include <opm/geomech/GeoMechModel.hpp>
#if HAVE_GEOMECH_MECH_COARSENING
#include <opm/geomech/MechGridCoarsened.hpp>
#endif
#include <opm/geomech/VtkGeoMechModule.hpp>

#include <opm/material/densead/Evaluation.hpp>
#include <opm/material/densead/Math.hpp>

#include <opm/grid/common/CommunicationUtils.hpp>


#include <opm/simulators/flow/FlowProblem.hpp>
#include <opm/simulators/flow/SimulatorFullyImplicit.hpp>
#include <opm/simulators/flow/Transmissibility.hpp>
#include <opm/simulators/linalg/PropertyTree.hpp>
#include <opm/simulators/utils/MPIPacker.hpp>
#include <opm/simulators/utils/NonRetryableError.hpp>
#include <opm/simulators/utils/ParallelCommunication.hpp>
#include <opm/simulators/wells/RuntimePerforation.hpp>

#include <array>
#include <cmath>
#include <optional>
#include <cstddef>
#include <fstream>
#include <functional>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>

namespace Opm::Parameters {
struct FracturePartitionStop { static constexpr bool value = true; };
struct FracturePartitionMargin { static constexpr double value = 1.5; };
struct FracturePartitionWriteRegions { static constexpr bool value = false; };
}

namespace Opm{

    template <class TypeTag> class FractureAuxCells;

    template<typename TypeTag>
    class FlowProblemGeoMech: public FlowProblemMech<TypeTag, FlowProblemBlackoil<TypeTag>, FlowProblemGeoMech<TypeTag>>{
    public:
        using MechParent = FlowProblemMech<TypeTag, FlowProblemBlackoil<TypeTag>, FlowProblemGeoMech<TypeTag>>;
        using Parent = FlowProblemBlackoil<TypeTag>;
        using Simulator = GetPropType<TypeTag, Properties::Simulator>;
        using TimeStepper = AdaptiveTimeStepping<TypeTag>;
        using Scalar = GetPropType<TypeTag, Properties::Scalar>;
        using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
        using Evaluation = GetPropType<TypeTag, Properties::Evaluation>;
        using GridView = GetPropType<TypeTag, Properties::GridView>;
        using Grid = GetPropType<TypeTag, Properties::Grid>;
        using Vanguard = GetPropType<TypeTag, Properties::Vanguard>;
        enum { dim = GridView::dimension };
        enum { dimWorld = GridView::dimensionworld };
        using Toolbox = MathToolbox<Evaluation>;
        using SymTensor = Dune::FieldVector<double,6>;

        FlowProblemGeoMech(Simulator& simulator):
            MechParent(simulator),
            geoMechModel_(simulator)
        {
            if(this->simulator().vanguard().eclState().runspec().mech()){
              this->model().addOutputModule(std::make_unique<VtkGeoMechModule<TypeTag>>(simulator));
            }
        }

    private:
        //! Owned by the base problem; this is the typed handle onto it.
        FractureAuxCells<TypeTag>* fractureAuxCells_ = nullptr;
        double embeddedCouplingChange_ = 0.0;
        bool embeddedStatic_ = false;
        // Opt-in (solver.embedded_satnum, 1-based): saturation-function region for
        // the fracture cells instead of the partner's rock table (a fracture has
        // straight-line kr and no capillary pressure). Resolved lazily to the first
        // grid cell of that region, which the material-law lookup is redirected to.
        int embeddedSatnum_ = 0;
        int embeddedCellDump_ = 0; // solver.embedded_cell_dump: worst-N aux cells per report
        bool embeddedInventoryLog_ = false; // solver.embedded_inventory_log
        // Per aux DOF (index - numGridDof): donor inventory a remap could not express in
        // the cell's start-of-step state; added as a source over the step, cleared at its end.
        std::vector<GetPropType<TypeTag, Properties::EqVector>> embeddedInventoryExtra_{};
        mutable int embeddedSatProxyCell_ = -1;
        std::vector<std::size_t> lastSeenFractureLayout_ {}; // see bindFractureAuxCells
        bool embeddedLeakoffReport_ = false;
        bool embeddedRestructuredMidStep_ = false; // see embeddedRestructuredMidStep()
        bool embeddedLayoutPending_ = false;
        bool partitionClipWarned_ = false;
        bool embeddedHoldOuterLoop_ = false;
        int embeddedPendingRounds_ = 0; // per step, see takeEmbeddedPendingRound()
        // see checkEmbeddedOpening_()
        std::optional<std::set<std::string>> openWellsAtStepEnd_{};
        std::string embeddedOpenedWell_{};
        double embeddedOpenedTime_ = -1.0;
        int embeddedOpenedTries_ = 0;
        int embeddedOpenMaxTries_ = 3;

        // Same well rebuild as at the step boundary, for perforations re-registered mid-step.
        void rebuildWellsAroundFracture_()
        {
            this->wellModel().beginTimeStep();
            auto& helper = this->wellModel().groupStateHelper();
            auto guard = helper.pushLogger();
            this->wellModel().prepareTimeStep(helper.deferredLogger());
        }

    public:

        /*!
         * \brief Claim degrees of freedom for the fracture cells, if they are to have any.
         *
         * The model calls this before it sizes anything, which is the only moment at
         * which degrees of freedom can still be added -- and long before any fracture
         * exists, since the fracture model is built at the first report step that seeds
         * one.  So a fixed number is reserved here and handed out as cells appear.
         */
        using MaterialLawParams = typename Parent::MaterialLawParams;

        template <class Context>
        const MaterialLawParams& materialLawParams(const Context& context,
                                                   unsigned spaceIdx, unsigned timeIdx) const
        { return this->materialLawParams(context.globalSpaceIndex(spaceIdx, timeIdx)); }

        const MaterialLawParams& materialLawParams(unsigned globalDofIdx) const
        {
            const int proxy = embeddedSatProxy_(globalDofIdx);
            return (proxy >= 0) ? this->materialLawManager().materialLawParams(proxy)
                                : Parent::materialLawParams(globalDofIdx);
        }

        const MaterialLawParams& materialLawParams(unsigned globalDofIdx, FaceDir::DirEnum facedir) const
        {
            const int proxy = embeddedSatProxy_(globalDofIdx);
            return (proxy >= 0) ? this->materialLawManager().materialLawParams(proxy, facedir)
                                : Parent::materialLawParams(globalDofIdx, facedir);
        }

        unsigned saturationFunctionCell(unsigned globalDofIdx) const
        {
            const int proxy = embeddedSatProxy_(globalDofIdx);
            return (proxy >= 0) ? static_cast<unsigned>(proxy) : Parent::saturationFunctionCell(globalDofIdx);
        }

        // relperms go through this rather than materialLawParams(), so the
        // fracture-cell redirect has to be applied here as well
        template <class FluidState, class... Args>
        void updateRelperms(std::array<GetPropType<TypeTag, Properties::Evaluation>, GetPropType<TypeTag, Properties::FluidSystem>::numPhases>& mobility,
                            typename Parent::DirectionalMobilityPtr& dirMob,
                            FluidState& fluidState,
                            unsigned globalSpaceIdx) const
        {
            const int proxy = embeddedSatProxy_(globalSpaceIdx);
            if (proxy < 0) {
                Parent::template updateRelperms<FluidState, Args...>(mobility, dirMob, fluidState, globalSpaceIdx);
                return;
            }
            using ContainerT = std::array<GetPropType<TypeTag, Properties::Evaluation>, GetPropType<TypeTag, Properties::FluidSystem>::numPhases>;
            GetPropType<TypeTag, Properties::MaterialLaw>::template relativePermeabilities<ContainerT, FluidState, Args...>
                (mobility, this->materialLawManager().materialLawParams(proxy), fluidState);
        }

        // The embedded fracture needs the well outside the matrix and a pressure
        // stage solved to a tolerance (best_practice/fg_cprw.json).
        static void warnEmbeddedSolverSetup_()
        {
            if (Parameters::Get<Parameters::MatrixAddWellContributions>()) {
                OpmLog::warning("Embedded fracture flow with the wells in the matrix: the "
                                "linear solve is known to fail once the fracture remeshes. "
                                "Run with --matrix-add-well-contributions=false.");
            }
            const std::string solver = Parameters::Get<Parameters::LinearSolver>();
            bool pressureToTolerance = false;
            if (solver.size() > 5 && solver.compare(solver.size() - 5, 5, ".json") == 0) {
                try {
                    const Opm::PropertyTree tree(solver);
                    pressureToTolerance =
                        tree.get<std::string>("solver", "") == "flexgmres"
                        && tree.get_child_optional("preconditioner.coarsesolver.solver").has_value();
                } catch (const std::exception&) {
                    // Unreadable here; the linear solver setup will report it.
                    pressureToTolerance = true;
                }
            }
            if (!pressureToTolerance) {
                OpmLog::warning("Embedded fracture flow with linear solver '" + solver
                                + "': a single AMG cycle as pressure stage is known to fail on "
                                  "a small fed fracture. Use a flexible outer solver with the "
                                  "pressure system solved to a tolerance, e.g. "
                                  "--linear-solver=<opm-flowgeomechanics>/data/best_practice/fg_cprw.json.");
            }
        }

        void registerAuxiliaryCellModules()
        {
            MechParent::registerAuxiliaryCellModules();

            if (!this->hasFractures()) {
                return;
            }

            const Opm::PropertyTree prm = this->getFractureParam();
            if (prm.get<std::string>("solver.fracture_flow_mode", std::string {"wi_upscaling"})
                != "embedded")
            {
                return;
            }
#if !HAVE_GEOMECH_EMBEDDED
            OPM_THROW(std::runtime_error, "solver.fracture_flow_mode=embedded needs a build with "
                      "-DGEOMECH_EMBEDDED_FRACTURES=ON");
#else
            this->warnEmbeddedSolverSetup_();

            const auto capacity = prm.get<int>("solver.embedded_capacity", 5000);

            // Well index of the fracture-cell perforations: "fracture" (default) reuses the
            // fracture pressure solve's factor; "estimate" is radial flow through a fixed aperture.
            const auto perfWiModeName =
                prm.get<std::string>("solver.embedded_perf_wi_mode", std::string {"fracture"});
            const auto perfWiMode = (perfWiModeName == "estimate")
                ? FractureAuxCells<TypeTag>::PerfWiMode::Estimate
                : FractureAuxCells<TypeTag>::PerfWiMode::Fracture;
            const auto perfWidth = prm.get<double>("solver.embedded_perf_width", 5e-3);
            const auto perfRw = prm.get<double>("solver.embedded_perf_rw", 0.1);

            // Static gate: bind the fracture once, when it first appears, and keep that
            // description; for validating conductances without growth feedback.
            embeddedStatic_ = prm.get<bool>("solver.embedded_static", false);
            embeddedSatnum_ = prm.get<int>("solver.embedded_satnum", 0);
            embeddedCellDump_ = prm.get<int>("solver.embedded_cell_dump", 0);
            embeddedInventoryLog_ = prm.get<bool>("solver.embedded_inventory_log", false);
            embeddedLeakoffReport_ = prm.get<bool>("solver.embedded_leakoff_report", false);
            embeddedOpenMaxTries_ = prm.get<int>("solver.embedded_open_max_tries", 3);

            // Aperture floor for cell volume and cubic-law transmissibility; not
            // config.min_width, which may be zero and would leave a zero oil row.
            // Much below 1e-4 the block inverter's |det| < 1e-40 cutoff (matrixblock.hh)
            // is hit, since a fracture row scales with aperture^3.
            const auto minWidth = prm.get<double>("solver.embedded_min_aperture", 1e-3);

            fractureAuxCells_ = &this->registerAuxCellModule_
                (std::make_unique<FractureAuxCells<TypeTag>>(this->simulator(),
                                                             static_cast<unsigned>(capacity),
                                                             static_cast<Scalar>(minWidth),
                                                             perfWiMode,
                                                             static_cast<Scalar>(perfWidth),
                                                             static_cast<Scalar>(perfRw)));
            // The well model's flow split resets fracture rates; set them after it.
            this->wellModel_.setEndTimeStepHook([this] {
                if (this->geoMechModel_.fractureModelActive()) {
                    this->assignEmbeddedFractureRates_();
                }
            });

            const auto flowGrid = prm.get<std::string>("solver.embedded_flow_grid", "triangles");
            if (flowGrid == "reservoir_cells") {
                // the pieces have no prolongation to the triangles' pressure unknowns yet
                if (prm.get<bool>("solver.pressure_from_flow", false)
                    || prm.get<bool>("solver.well_joint_solve", false)) {
                    OPM_THROW(std::invalid_argument, "solver.embedded_flow_grid=reservoir_cells "
                              "needs pressure_from_flow=false and well_joint_solve=false");
                }
                fractureAuxCells_->setReservoirCellPieces(
                    true, prm.get<double>("solver.embedded_min_piece_pv_fraction", 0.0));
            } else if (flowGrid != "triangles") {
                OPM_THROW(std::invalid_argument,
                          "solver.embedded_flow_grid must be triangles or reservoir_cells, not " + flowGrid);
            }
            fractureAuxCells_->setRemapState(prm.get<bool>("solver.embedded_remap_state", false));
            fractureAuxCells_->setRemapInventory(prm.get<bool>("solver.embedded_remap_inventory", false));
            fractureAuxCells_->setNewbornOwnPressure(
                prm.get<bool>("solver.embedded_newborn_own_pressure", true));
            fractureAuxCells_->setLeakoffTotalMobility(
                prm.get<std::string>("solver.embedded_leakoff_mobility", "upwind") == "reservoir_total");
            fractureAuxCells_->setResidualCheck(prm.get<bool>("solver.embedded_residual_check", false));
            // Fracture cells are outside CNV: bound their local Newton step; <= 0 disables.
            fractureAuxCells_->setLocalStepTolerance(
                {std::max(0.0, prm.get<double>("solver.embedded_max_dp", 1.0)) * unit::barsa,
                 std::max(0.0, prm.get<double>("solver.embedded_max_ds", 0.01)),
                 std::max(0.0, prm.get<double>("solver.embedded_max_dt", 1.0))});
            // Fracture temperatures follow their flow, not their storage: 20 K/iteration
            // instead of the global 5 K; unlimited overshoots (M2S, exact solve).
            fractureAuxCells_->setMaxTemperatureChange(
                prm.get<double>("solver.embedded_max_temp_change", 20.0));

            if (this->simulator().gridView().comm().rank() == 0) {
                OpmLog::info(fmt::format("Embedded fracture flow: {} degrees of freedom "
                                         "reserved for fracture cells", capacity));
            }
#endif
        }

        /*!
         * \brief Hand the fracture's cells their degrees of freedom.
         *
         * Called once the fracture model has been built or has moved, so that what the
         * reservoir sees matches what the fracture is.
         */
        // grid cell whose saturation functions an auxiliary DOF borrows, -1 = partner
        int embeddedSatProxy_(unsigned globalDofIdx) const
        {
            if ((embeddedSatnum_ <= 0) || (globalDofIdx < this->model().numGridDof())) {
                return -1;
            }
            if (embeddedSatProxyCell_ < 0) {
                const unsigned want = static_cast<unsigned>(embeddedSatnum_ - 1);
                const unsigned n = this->model().numGridDof();
                for (unsigned c = 0; c < n; ++c) {
                    if (this->satnumRegionIndex(c) == want) { embeddedSatProxyCell_ = static_cast<int>(c); break; }
                }
                if (embeddedSatProxyCell_ < 0) {
                    OPM_THROW(std::runtime_error, "solver.embedded_satnum=" + std::to_string(embeddedSatnum_)
                              + ": no grid cell carries that SATNUM region");
                }
            }
            return embeddedSatProxyCell_;
        }

        /*!
         * \brief Hand the fracture's cells their degrees of freedom.
         *
         * \param allowTopologyChange whether the set of cells may change here.
         * \param requireStableLayout only restructure if the fracture asked for
         *        the same shape as at the previous call.  A fracture solve
         *        re-grids while it searches for its propagation front, so a bind
         *        inside the step that followed every one of those would chase a
         *        moving target and the coupling residual would never settle.
         */
        void bindFractureAuxCells(const bool allowTopologyChange = true,
                                  const bool requireStableLayout = false)
        {
            if ((fractureAuxCells_ == nullptr) || !this->geoMechModel().fractureModelActive()) {
                return;
            }
#if HAVE_GEOMECH_EMBEDDED

            // In the static configuration the first successful bind is also the last:
            // the flow keeps the fracture exactly as it first appeared.
            if (embeddedStatic_ && (fractureAuxCells_->numActive() > 0)) {
                embeddedCouplingChange_ = 0.0;
                return;
            }

            // A propagation attempt the fracture rolled back leaves its leak-off sized
            // for the grid that was tried; recompute it so real growth is not mistaken
            // for an inconsistent state and silently refused, step boundary after step
            // boundary.
            if (allowTopologyChange) {
                this->geoMechModel().fractureModel().ensureFlowDescriptionCurrent();
            }

            // Inside a time step the topology stays fixed (sequentially implicit contract):
            // unchanged shape -> refresh values only; shape change allowed -> rebind;
            // shape change not allowed -> keep the old binding (a regrid renumbers cells).
            auto& fractureModel = this->geoMechModel().fractureModel();

            // What shape is the fracture asking for now, and is it the same one
            // it asked for last time?
            std::vector<std::size_t> layoutNow;
            for (const auto& wellFractures : fractureModel.wellFractures()) {
                for (const auto& fracture : wellFractures) {
                    layoutNow.push_back(fracture.numCells());
                }
            }
            const bool layoutStable = (layoutNow == lastSeenFractureLayout_);
            lastSeenFractureLayout_ = layoutNow;

            // Mid-step only a fracture that is already bound may grow into new cells;
            // a seed appears at the step boundary (bound mid-step it fails on model2).
            const bool midStepAllowed = !requireStableLayout || (fractureAuxCells_->numActive() > 0);
            const bool mayRestructure = allowTopologyChange && midStepAllowed
                && (layoutStable || !requireStableLayout);
            if (allowTopologyChange && requireStableLayout && midStepAllowed && !layoutStable
                && !fractureAuxCells_->layoutMatches(fractureModel)) {
                embeddedLayoutPending_ = true; // grown, but asked for only once so far
            }

            if (!mayRestructure) {
                if (fractureAuxCells_->updateValues(fractureModel)) {
                    embeddedCouplingChange_ = fractureAuxCells_->lastBindChange();
                    this->refreshAuxCellModules_(/*topologyChanged=*/false);
                    if (this->getFractureParam().template get<bool>("solver.embedded_refresh_trans", true)) {
                        this->model().linearizer().updateDiscretizationParameters();
                    }
                    // both time levels: the pore volume moved with the aperture,
                    // and the start-of-step state is stored as a volume too
                    this->model().updateAuxiliaryIntQuants(/*timeIdx=*/0);
                    this->model().updateAuxiliaryIntQuants(/*timeIdx=*/1);
                    this->checkFractureCouplingIfRequested_();
                    return;
                }
                if (embeddedCellDump_ > 0) {
                    OpmLog::info("Embedded fracture flow: the fracture changed shape "
                                 "mid-step; keeping the previous binding until it may "
                                 "be rebuilt");
                }
                embeddedCouplingChange_ = 0.0;
                return;
            }

            // A topology change copies current aux state into the previous-time state.
            // Mid-step that would erase the start-of-step reference of existing cells,
            // so keep theirs.
            auto& previous = this->model().solution(/*timeIdx=*/1);
            const auto firstAux = this->model().numGridDof();
            const auto numTotalDof = this->model().numTotalDof();
            std::vector<typename std::decay_t<decltype(previous)>::block_type> previousAux;
            previousAux.reserve(numTotalDof - firstAux);
            for (unsigned dof = firstAux; dof < numTotalDof; ++dof) {
                previousAux.push_back(previous[dof]);
            }

            const auto inventoryBefore = embeddedInventoryLog_
                ? this->embeddedOldInventory_(/*remappedFromCurrent=*/false)
                : std::vector<std::array<Scalar, 2>>{};
            if (fractureAuxCells_->remapInventory()) {
                fractureAuxCells_->setSlotOldInventory(this->embeddedSlotOldInventory_());
            }
            const bool topologyChanged = fractureAuxCells_->bind(fractureModel);
            if (fractureAuxCells_->layoutMatches(fractureModel)) {
                for (auto& wellFractures : fractureModel.wellFractures()) {
                    for (auto& fracture : wellFractures) {
                        fracture.markFlowStateBound();
                    }
                }
            }

            this->refreshAuxCellModules_(topologyChanged);
            if (!topologyChanged
                && this->getFractureParam().template get<bool>("solver.embedded_refresh_trans", true)) {
                this->model().linearizer().updateDiscretizationParameters();
            }

            if (topologyChanged) {
                const auto& newborn = fractureAuxCells_->newbornDofs();
                for (unsigned dof = firstAux; dof < numTotalDof; ++dof) {
                    const bool isNewborn
                        = std::find(newborn.begin(), newborn.end(), dof) != newborn.end();
                    if (!isNewborn) {
                        previous[dof] = previousAux[dof - firstAux];
                    }
                }
                // refreshAuxCellModules_ set previous = current; remapped cells need their donor's old state
                for (const auto& [dof, state] : fractureAuxCells_->remappedOldStates()) {
                    previous[dof] = state;
                }
            }
            // newborn cells were assigned at both time levels; refresh their cached
            // intensive quantities so the first linearization sees that state
            this->model().updateAuxiliaryIntQuants(/*timeIdx=*/0);
            this->model().updateAuxiliaryIntQuants(/*timeIdx=*/1);
            if (topologyChanged && fractureAuxCells_->remapInventory()) {
                this->updateEmbeddedInventoryExtra_();
            }
            if (embeddedInventoryLog_ && topologyChanged) {
                this->logEmbeddedInventory_(inventoryBefore);
            }
            embeddedCouplingChange_ = fractureAuxCells_->lastBindChange();
            if (topologyChanged && requireStableLayout) {
                // A restructure inside the step handed the fracture different
                // degrees of freedom; the well's perforations of them are stale
                // and must be re-registered, or the well silently loses its
                // fracture (zero connection factor, no rate through it).
                this->addFracturePerforationsToWells();
                this->rebuildWellsAroundFracture_();
                embeddedRestructuredMidStep_ = true;
            }
            if (mayRestructure) {
                fractureAuxCells_->cellDump(this->geoMechModel().fractureModel(), "after-bind", embeddedCellDump_);
            }
            this->checkFractureCouplingIfRequested_();
#endif
        }

        // Start-of-step inventory per bound slot: storage(old state) * V_old + carried extra.
        std::vector<GetPropType<TypeTag, Properties::EqVector>> embeddedSlotOldInventory_() const
        {
            using LocalResidual = GetPropType<TypeTag, Properties::LocalResidual>;
            using EqVector = GetPropType<TypeTag, Properties::EqVector>;
            const auto& model = this->model();
            const auto firstAux = model.numGridDof();
            std::vector<EqVector> inventory;
            for (const auto& [first, cells] : fractureAuxCells_->boundLayout()) {
                for (std::size_t c = 0; c < cells; ++c) {
                    const auto slot = static_cast<unsigned>(first + c);
                    if (inventory.size() <= slot) {
                        inventory.resize(slot + 1, EqVector(0.0));
                    }
                    if (!fractureAuxCells_->isActive(slot)) {
                        continue;
                    }
                    const auto dof = static_cast<unsigned>(fractureAuxCells_->localToGlobalDof(slot));
                    EqVector storage;
                    LocalResidual::template computeStorage<Scalar>(storage, model.intensiveQuantities(dof, 1));
                    storage *= model.dofTotalVolumeOld(dof);
                    if (dof - firstAux < embeddedInventoryExtra_.size()) {
                        storage += embeddedInventoryExtra_[dof - firstAux];
                    }
                    inventory[slot] = storage;
                }
            }
            return inventory;
        }

        // After a remapping bind: the part of each remapped cell's donor inventory that
        // its start-of-step state does not hold. Other cells keep theirs by DOF, as their
        // start-of-step state is kept by DOF; newborn cells start with none.
        void updateEmbeddedInventoryExtra_()
        {
            using LocalResidual = GetPropType<TypeTag, Properties::LocalResidual>;
            using EqVector = GetPropType<TypeTag, Properties::EqVector>;
            const auto& model = this->model();
            const auto firstAux = model.numGridDof();
            embeddedInventoryExtra_.resize(model.numTotalDof() - firstAux, EqVector(0.0));
            for (const auto dof : fractureAuxCells_->newbornDofs()) {
                embeddedInventoryExtra_[dof - firstAux] = 0.0;
            }
            for (const auto& [dof, target] : fractureAuxCells_->remappedInventory()) {
                EqVector storage;
                LocalResidual::template computeStorage<Scalar>(storage, model.intensiveQuantities(dof, 1));
                storage *= model.dofTotalVolumeOld(dof);
                auto extra = target;
                extra -= storage;
                embeddedInventoryExtra_[dof - firstAux] = extra;
            }
        }

        // Start-of-step water and energy per fracture: storage(old state) * V_old. With
        // remappedFromCurrent, remapped cells use their current state instead.
        std::vector<std::array<Scalar, 2>> embeddedOldInventory_(const bool remappedFromCurrent) const
        {
            using LocalResidual = GetPropType<TypeTag, Properties::LocalResidual>;
            using EqVector = GetPropType<TypeTag, Properties::EqVector>;
            using Indices = GetPropType<TypeTag, Properties::Indices>;
            const auto& model = this->model();
            const unsigned waterEq = Indices::conti0EqIdx
                + FluidSystem::canonicalToActiveCompIdx(FluidSystem::waterCompIdx);
            const auto& remapped = fractureAuxCells_->remappedOldStates();
            std::vector<std::array<Scalar, 2>> inventory;
            for (const auto& [first, cells] : fractureAuxCells_->boundLayout()) {
                std::array<Scalar, 2> sum {0.0, 0.0};
                for (std::size_t c = 0; c < cells; ++c) {
                    const auto slot = static_cast<unsigned>(first + c);
                    if (!fractureAuxCells_->isActive(slot)) {
                        continue;
                    }
                    const auto dof = static_cast<unsigned>(fractureAuxCells_->localToGlobalDof(slot));
                    const bool fromCurrent = remappedFromCurrent
                        && std::any_of(remapped.begin(), remapped.end(),
                                       [dof](const auto& r) { return r.first == dof; });
                    EqVector storage;
                    LocalResidual::template computeStorage<Scalar>
                        (storage, model.intensiveQuantities(dof, fromCurrent ? 0 : 1));
                    const Scalar volume = model.dofTotalVolumeOld(dof);
                    storage *= volume;
                    const auto aux = dof - model.numGridDof();
                    if (!fromCurrent && aux < embeddedInventoryExtra_.size()) {
                        storage += embeddedInventoryExtra_[aux];
                    }
                    sum[0] += storage[waterEq];
                    if constexpr (getPropValue<TypeTag, Properties::EnableEnergy>()) {
                        sum[1] += storage[Indices::contiEnergyEqIdx];
                    }
                }
                inventory.push_back(sum);
            }
            return inventory;
        }

        void logEmbeddedInventory_(const std::vector<std::array<Scalar, 2>>& before) const
        {
            const auto after = this->embeddedOldInventory_(false);
            const auto ifCurrent = this->embeddedOldInventory_(true);
            for (std::size_t f = 0; f < after.size(); ++f) {
                const auto b = (f < before.size()) ? before[f] : std::array<Scalar, 2>{0.0, 0.0};
                OpmLog::info(fmt::format("EMBINV fracture {} remapped {} old water {:.6e} -> {:.6e} "
                                         "(from current {:.6e}) old energy {:.6e} -> {:.6e} "
                                         "(from current {:.6e})",
                                         f, fractureAuxCells_->remappedOldStates().size(),
                                         b[0], after[f][0], ifCurrent[f][0],
                                         b[1], after[f][1], ifCurrent[f][1]));
            }
            if (!fractureAuxCells_->remapInventory()) {
                return;
            }
            // Old inventory of cells new to the layout (not remapped): "after" minus this is the carried part.
            using LocalResidual = GetPropType<TypeTag, Properties::LocalResidual>;
            using EqVector = GetPropType<TypeTag, Properties::EqVector>;
            using Indices = GetPropType<TypeTag, Properties::Indices>;
            const unsigned waterEq = Indices::conti0EqIdx
                + FluidSystem::canonicalToActiveCompIdx(FluidSystem::waterCompIdx);
            const auto& remapped = fractureAuxCells_->remappedInventory();
            std::array<Scalar, 2> fresh {0.0, 0.0};
            for (const auto dof : fractureAuxCells_->newbornDofs()) {
                if (std::any_of(remapped.begin(), remapped.end(),
                                [dof](const auto& r) { return r.first == dof; })) {
                    continue;
                }
                EqVector storage;
                LocalResidual::template computeStorage<Scalar>(storage, this->model().intensiveQuantities(dof, 1));
                storage *= this->model().dofTotalVolumeOld(dof);
                fresh[0] += storage[waterEq];
                if constexpr (getPropValue<TypeTag, Properties::EnableEnergy>()) {
                    fresh[1] += storage[Indices::contiEnergyEqIdx];
                }
            }
            OpmLog::info(fmt::format("EMBINV all fractures: new cells (not remapped) water {:.6e} energy {:.6e}",
                                     fresh[0], fresh[1]));
        }

        /*!
         * \brief Verify the fracture <-> mechanics coupling blocks against finite
         *        differences (opt-in, fractureparam.solver.check_coupling_fd).
         *
         * The blocks themselves are built with AD; this differentiates the same
         * residual kernels numerically and compares. check_coupling_fd_columns
         * keeps the cost bounded by checking only that many columns per
         * fracture, spread over the matrix; -1 checks every one.
         */
        void checkFractureCouplingIfRequested_()
        {
            if ((fractureAuxCells_ == nullptr) || !this->geoMechModel().fractureModelActive()) {
                return;
            }
#if HAVE_GEOMECH_EMBEDDED
            const PropertyTree prm = this->getFractureParam();
            CouplingCheckOptions opt;
            opt.enabled = prm.get<bool>("solver.check_coupling_fd", false);
            if (!opt.enabled) {
                return;
            }
            opt.max_columns = prm.get<int>("solver.check_coupling_fd_columns", 4);
            opt.tolerance = prm.get<double>("solver.check_coupling_fd_tolerance", 1e-5);
            opt.perturbation = prm.get<double>("solver.check_coupling_fd_perturbation", 1e-6);
            opt.verbosity = prm.get<int>("solver.check_coupling_fd_verbosity", 0);
            const bool ok = fractureAuxCells_->checkCoupling(
                this->geoMechModel().fractureModel(), opt, this->simulator().timeStepSize());
            if (!ok) {
                OpmLog::warning("Fracture coupling matrices disagree with finite differences; "
                                "see the per-fracture reports above");
            }
#endif
        }

        /*!
         * \brief The coupling residual of the embedded representation.
         *
         * The relative change, over the last rebind, of what the flow is actually fed:
         * total fracture-to-reservoir conductance and total fracture pore volume.  The
         * outer loop watches this in embedded mode instead of the well-index change
         * list, which is computed but never applied there.
         */
        //! Whether a bind restructured the binding since clearEmbeddedRestructured().
        bool embeddedRestructuredMidStep() const { return embeddedRestructuredMidStep_; }
        //! A grown layout waits for a second fracture solve before it may be bound.
        bool embeddedLayoutPending() const { return embeddedLayoutPending_; }
        void clearEmbeddedRestructured()
        {
            embeddedRestructuredMidStep_ = false;
            embeddedLayoutPending_ = false;
            embeddedHoldOuterLoop_ = false;
        }
        //! Set by the outer loop when the flow must be solved again before accepting.
        bool embeddedHoldOuterLoop() const { return embeddedHoldOuterLoop_; }
        void holdEmbeddedOuterLoop() { embeddedHoldOuterLoop_ = true; }
        //! At most this many extra rounds per step to let a grown layout settle.
        bool takeEmbeddedPendingRound(const int maxRounds)
        { return embeddedPendingRounds_++ < maxRounds; }

        double embeddedCouplingChange() const
        { return embeddedCouplingChange_; }

        const FractureAuxCells<TypeTag>* fractureAuxCells() const
        { return fractureAuxCells_; }

        /*!
         * \brief Hand the flow's fracture pressures to the fractures (opt-in
         *        fractureparam.solver.pressure_from_flow).
         *
         * Each bound fracture is switched to external-pressure mode and given the
         * water pressure of its aux cells plus the well's BHP for its well DOF, so
         * its next solve does mechanics, contact and propagation at the pressure
         * the flow (and the well) actually hold. Unbound fractures (seed phase, or
         * a grid the binding has not caught up with) keep solving their own pressure.
         */
        void pushAuxPressuresToFractures()
        {
            if ((fractureAuxCells_ == nullptr) || !this->geoMechModel().fractureModelActive()) {
                return;
            }
            const PropertyTree prm = this->getFractureParam();
            if (!prm.get<bool>("solver.pressure_from_flow", false)) {
                return;
            }
            const double minWidthFactor =
                prm.get<double>("solver.pressure_from_flow_min_width_factor", 2.0);
            auto& fractures = this->geoMechModel().fractureModel();
            const auto& wellState = this->wellModel().wellState();
            std::size_t fidx = 0;
            for (auto& wellFractures : fractures.wellFractures()) {
                for (auto& fracture : wellFractures) {
                    const auto p = fractureAuxCells_->cellPressures(fidx);
                    ++fidx;
                    if (p.size() != fracture.numCells()) {
                        // binding older than the fracture (it grew mid-step): let it
                        // solve its own pressure rather than freeze a stale one
                        fracture.clearExternalPressure();
                        continue;
                    }
                    double bhp = -1.0;
                    if (const auto wi = wellState.index(fracture.wellInfo().name); wi.has_value()) {
                        bhp = wellState.well(*wi).bhp;
                    }
                    if (bhp <= 0.0 && !p.empty()) {
                        bhp = p.front();
                    }
                    // Only hand over the pressure of a fracture that is already
                    // open: while it is establishing, its aperture is at the
                    // cubic-law floor and the flow's pressure is the pressure of a
                    // closed fracture, so pinning it there removes the
                    // width-pressure feedback that opens and propagates it.
                    const auto& w = fracture.fractureWidth();
                    double wmax = 0.0;
                    for (std::size_t i = 0; i < w.size(); ++i) {
                        wmax = std::max(wmax, w[i][0]);
                    }
                    const bool established = wmax > minWidthFactor * fracture.cubicLawMinWidth();
                    if (!established || !fracture.setExternalPressure(p, bhp)) {
                        fracture.clearExternalPressure();
                    }
                }
            }
        }

        //! Thermoelastic porosity reference (STCOND); only read by the TPSA porosity term.
        Scalar rockReferenceTemperature() const
        { return this->simulator().vanguard().eclState().getTableManager().stCond().temperature; }

        //! Whether the fracture flows through degrees of freedom of its own.
        //! require_converged_fracture_for_flow: an unconverged fracture solve is not bound.
        bool keepsConvergedBinding() const
        {
            if (!this->geoMechModel().fractureModelActive()) {
                return false;
            }
            const auto& fractureModel = this->geoMechModel().fractureModel();
            return fractureModel.flowSeesConvergedFractureOnly()
                && !this->gridView().comm().min(fractureModel.lastSolveStats().converged);
        }

        bool fractureFlowIsEmbedded() const
        { return fractureAuxCells_ != nullptr; }

        /*!
         * \brief Perforate the fracture's own cells from the well.
         *
         * The upscaled representation gives the well an extra index on each reservoir
         * cell the fracture reaches, which is how the fluid got from the well into the
         * formation without the fracture being part of the flow problem.  Here it is, so
         * the well connects to the fracture and the fracture connects to the formation --
         * each conductance appearing once, and none of them an upscaled q/dp.
         */
        void addFracturePerforationsToWells()
        {
            if (fractureAuxCells_ == nullptr) {
                return;
            }
#if HAVE_GEOMECH_EMBEDDED

            // Registered as real perforations, sized into the wells' state and
            // equations by the well model's own dynamic-structure rebuild -- the same
            // path an ACTIONX-driven COMPDAT takes.  Registering identical lists is a
            // no-op, so calling this every step costs nothing when nothing moved.
            using PerfData = PerforationData<Scalar>;

            for (const auto& wname : this->wellModel().schedule().wellNames(this->episodeIndex())) {
                const auto runtime = fractureAuxCells_->wellPerforations(wname);

                std::vector<PerfData> perfs;
                perfs.reserve(runtime.size());
                for (const auto& rp : runtime) {
                    auto& pd = perfs.emplace_back();
                    pd.cell_index = rp.cell;
                    pd.connection_transmissibility_factor = static_cast<Scalar>(rp.ctf);
                    pd.segment = rp.segment;
                }

                this->wellModel().setAuxiliaryPerforations(wname, std::move(perfs));
            }
#endif
        }

        static void registerParameters(){
            MechParent::registerParameters();
            VtkGeoMechModule<TypeTag>::registerParameters();
            FlowLinearSolverParametersGeoMech::registerParameters<TypeTag>();
	    Parameters::Register<Parameters::FracturePartitionStop>
	        ("Stop a parallel run when a fracture reaches cells owned by another rank; false warns once and continues");
	    Parameters::Register<Parameters::FracturePartitionMargin>
	        ("Factor on each fracture's extent in the <CASE>.FRACREGIONS file");
	    Parameters::Register<Parameters::FracturePartitionWriteRegions>
	        ("Write <CASE>.FRACREGIONS (input to --fracture-partition-regions) at every report step; "
	         "it is always written when a fracture reaches another rank");
	    Parameters::Register<Parameters::MechPorosityCoupling>
	        ("Feed the geomechanical pore-volume change back into the flow "
	         "equations");
	    Opm::Parameters::SetDefault<Opm::Parameters::MechPorosityCoupling>(false);
	    Opm::Parameters::SetDefault<Opm::Parameters::EnableOpmRstFile>(true);
	    Opm::Parameters::SetDefault<Opm::Parameters::EnableVtkOutput>(true);
	    Opm::Parameters::SetDefault<Opm::Parameters::ThreadsPerProcess>(1);
	    Opm::Parameters::SetDefault<Opm::Parameters::EnableAsyncVtkOutput>(false);
	    Opm::Parameters::SetDefault<Opm::Parameters::EnableAsyncEclOutput>(false);
	    // VEM needs closed cells without hanging nodes, also on a refined leaf.
	    Opm::Parameters::SetDefault<Opm::Parameters::EdgeConformal>(true);
            // Owned VEM rows require all cells incident to each owned vertex.
            Opm::Parameters::SetDefault<Opm::Parameters::AddCorners>(true);
            Opm::Parameters::SetDefault<Opm::Parameters::AddCornersByVertex>(true);
	    Opm::Parameters::SetDefault<Opm::Parameters::LgrBackend>("conforming");
	    // Fracture connections are only placed in an LGR refined after distribution.
	    Opm::Parameters::SetDefault<Opm::Parameters::RefineBeforeRedistribute>("false");
        }

        void finishInit(){
            OPM_TIMEBLOCK(finishInit);
            MechParent::finishInit();
            const auto& simulator = this->simulator();
            const auto& eclState = simulator.vanguard().eclState();
            if(eclState.runspec().mech()){
                const double thin = Parameters::Get<Parameters::MechThinCellThickness>();
                const std::string mechGrid = Parameters::Get<Parameters::MechGrid>();
                if (mechGrid != "flow" && mechGrid != "separate") {
                    OPM_THROW(std::runtime_error, "--mech-grid must be flow or separate, not " + mechGrid);
                }
                const bool separate = mechGrid == "separate" || thin > 0.0;
                const bool ownGrid = separate
                    || Parameters::Get<Parameters::MechSectorFile>() != "none";
                // A mechanics grid of its own is edge-conformal whatever flow is.
                const bool flowOk = ownGrid ? true : Parameters::Get<Parameters::EdgeConformal>();
                if (!flowOk || (eclState.getLgrs().size() > 0 &&
                                Parameters::Get<Parameters::LgrBackend>() != std::string("conforming"))) {
                    OPM_THROW(std::runtime_error,
                              "Geomechanics on the flow grid needs --edge-conformal=true, and LGRs "
                              "need --lgr-backend=conforming; --mech-grid=separate lifts the first.");
                }
                const auto& initconfig = eclState.getInitConfig();
                const std::string coarsen_file = Parameters::Get<Parameters::MechCoarsenFile>();
                const std::string sector_file = Parameters::Get<Parameters::MechSectorFile>();
                if(sector_file != "none"){
                    if(coarsen_file != "none" || separate){
                        OPM_THROW(std::runtime_error,
                                  "--mech-sector-file builds its own mechanics grid; drop "
                                  "--mech-coarsen-file, --mech-grid=separate and --mech-thin-cell-thickness");
                    }
                    const auto size = simulator.vanguard().grid().logicalCartesianSize();
                    mechGridContext_ = std::make_unique<MechGridContext>(
                        MechGridContext::Sector{},
                        RetainCornerPointInput::get(),
                        MechSector::readSpec(sector_file, {size[0], size[1], size[2]}),
                        simulator.vanguard().grid(),
                        simulator.vanguard().cartesianIndexMapper(),
                        simulator.vanguard().grid().comm().rank() == 0 ? &eclState.getInputGrid()
                                                                       : nullptr);
                    geoMechModel_.setMechGrid(*mechGridContext_);
                }
#if !HAVE_GEOMECH_MECH_COARSENING
                else if (coarsen_file != "none" || separate) {
                    OPM_THROW(std::runtime_error, "--mech-coarsen-file, --mech-grid=separate and "
                              "--mech-thin-cell-thickness need a build with -DGEOMECH_MECH_COARSENING=ON");
                }
#else
                else if(coarsen_file != "none" && !separate){
                    // What the flow grid was built from; rank 0 only.
                    mechGridContext_ = std::make_unique<MechGridCoarsened>(
                        RetainCornerPointInput::get(),
                        MechGridCoarsened::readRecords(coarsen_file),
                        simulator.vanguard().grid(),
                        simulator.vanguard().cartesianIndexMapper(),
                        MechGridCoarsened::method(
                            Parameters::Get<Parameters::MechCoarsenMethod>()));
                    geoMechModel_.setMechGrid(*mechGridContext_);
                } else if (separate) {
                    const auto& flowGrid = simulator.vanguard().grid();
                    // An LGR deck keeps its own copy; otherwise argv asked for one.
                    auto retained = Opm::Refinement::GridStateWriter::retainedCornerPointInput(
                        *flowGrid.currentData().front());
                    auto coarsened = std::make_unique<MechGridCoarsened>(
                        retained ? retained.get() : RetainCornerPointInput::get(),
                        thin, Parameters::Get<Parameters::MechFillHoles>(),
                        coarsen_file != "none" ? MechGridCoarsened::readRecords(coarsen_file)
                                               : std::vector<Coarsening::CoarsenRequest>{},
                        MechGridCoarsened::method(Parameters::Get<Parameters::MechCoarsenMethod>()),
                        eclState.getLgrs(), flowGrid,
                        simulator.vanguard().cartesianIndexMapper());
                    if (const std::string vtu = Parameters::Get<Parameters::MechGridVtu>(); !vtu.empty()) {
                        coarsened->writeVtu(vtu);
                        coarsened->writeCoarseningGrdecl(vtu + ".MECHCOARSE.grdecl");
                    }
                    mechGridContext_ = std::move(coarsened);
                    geoMechModel_.setMechGrid(*mechGridContext_);
                }
#endif
                geoMechModel_.init(initconfig.restartRequested());
                // read mechanical boundary conditions
                const auto& vanguard = simulator.vanguard();
                const auto& bcconfigs = vanguard.eclState().getSimulationConfig().bcconfig();
                const auto& bcprops = this->simulator().vanguard().schedule()[this->episodeIndex()].bcstate;
                const auto& gv = this->gridView();
                const auto& cartesianIndexMapper = vanguard.cartesianIndexMapper();
                if(mechGridContext_ && mechGridContext_->fromCornerPoints()){
                    const auto& ctx = *mechGridContext_;
                    std::vector<std::tuple<size_t,MechBCValue>> bc_nodes;
                    Opm::Elasticity::nodesAtBoundary(bc_nodes,
                                                     bcconfigs,
                                                     bcprops,
                                                     ctx.grid().leafGridView(),
                                                     ctx.fineDims(),
                                                     [&ctx](int cart, Opm::FaceDir::DirEnum dir) {
                                                         return ctx.cellOfFineFace(cart, dir);
                                                     });
                    bc_nodes_ = Opm::Elasticity::toNodeConstraints(bc_nodes);
                } else if(mechGridContext_){
                    // BCCON describes the flow grid's boundary, not this one:
                    // constrain the mechanics grid's own outer boundary.
                    const std::string bc = this->getFractureParam()
                        .template get<std::string>("mech_grid_bc", "roller_free_top");
                    using OuterBoundary = Opm::Elasticity::OuterBoundary;
                    const auto mode = (bc == "fixed")  ? OuterBoundary::Fixed
                                    : (bc == "roller") ? OuterBoundary::Roller
                                                       : OuterBoundary::RollerFreeTop;
                    if(bc != "fixed" && bc != "roller" && bc != "roller_free_top"){
                        OPM_THROW(std::runtime_error,
                                  "mech_grid_bc must be fixed, roller or roller_free_top, not " + bc);
                    }
                    Opm::Elasticity::nodesAtOuterBoundary(bc_nodes_,
                                                          mechGridContext_->grid(),
                                                          mode);
                } else {
                    std::vector<std::tuple<size_t,MechBCValue>> bc_nodes;
                    Opm::Elasticity::nodesAtBoundary(bc_nodes,
                                                     bcconfigs,
                                                     bcprops,
                                                     gv,
                                                     cartesianIndexMapper);
                    bc_nodes_ = Opm::Elasticity::toNodeConstraints(bc_nodes);
                }

                const auto components = Opm::Elasticity::mechanicalConstraintRanks(
                    geoMechModel_.mechGrid(), bc_nodes_);
                bool unconstrained = components.empty();
                for (const auto& component : components) {
                    if (component.rank < 6) {
                        unconstrained = true;
                        if (gv.comm().rank() == 0) {
                            OpmLog::error("Mechanical BC configuration: component "
                                + std::to_string(component.id) + " constrains "
                                + std::to_string(component.rank) + "/6 rigid-body modes");
                        }
                    }
                }
                if (unconstrained) {
                    OPM_THROW_NOLOG(std::runtime_error,
                        "Mechanical boundary conditions leave rigid-body motion unconstrained; "
                        "each connected mechanical body must constrain all six modes.");
                }
                if (gv.comm().rank() == 0) {
                    OpmLog::info("Mechanical constraints: " + std::to_string(components.size())
                        + " connected component(s), all six rigid-body modes constrained");
                }
            }
        }

        // ///
        // Backend hooks for the shared initial-stress handling
        // ///
        void prepareMechForInit() override{
            // Mechanics cells outside the flow grid take deck values: the ones a
            // USEFLUX run kept, else the deck's own for a mechanics sector.
            const auto* ymodule = retainedBeforeUseFlux("YMODULE");
            const auto* pratio = retainedBeforeUseFlux("PRATIO");
            std::vector<double> ymoduleDeck, pratioDeck;
            const auto& comm = this->gridView().comm();
            // Only rank 0 retains the arrays; get_global_double is collective.
            if (comm.size() > 1 && mechGridContext_ && mechGridContext_->isSector()) {
                int retained = (ymodule && pratio) ? 1 : 0;
                comm.broadcast(&retained, 1, 0);
                if (retained) {
                    if (comm.rank() == 0) {
                        ymoduleDeck = *ymodule;
                        pratioDeck = *pratio;
                    }
                    std::size_t n = ymoduleDeck.size();
                    comm.broadcast(&n, 1, 0);
                    ymoduleDeck.resize(n);
                    pratioDeck.resize(n);
                    comm.broadcast(ymoduleDeck.data(), n, 0);
                    comm.broadcast(pratioDeck.data(), n, 0);
                    ymodule = &ymoduleDeck;
                    pratio = &pratioDeck;
                } else {
                    ymodule = nullptr;
                }
            }
            if (!ymodule && mechGridContext_ && mechGridContext_->isSector()) {
                const auto& fp = this->simulator().vanguard().eclState().fieldProps();
                ymoduleDeck = fp.get_global_double("YMODULE");
                pratioDeck = fp.get_global_double("PRATIO");
                ymodule = &ymoduleDeck;
                pratio = &pratioDeck;
            }
            this->geoMechModel_.setMaterial(this->ymodule_, this->pratio_, ymodule, pratio);
            this->geoMechModel_.updatePotentialForces();//Neede only of output
        }

        void initializeStressFromMechSolve() override{
            if (!geoMechModel_.solveGeomechanics(/*use_body_force*/ true, /*relative_solve*/ false).converged) {
                geoMechModel_.keepUnconvergedMech("Initial-stress");
            }
            for (size_t i = 0; i < this->initstress_.size(); ++i) {
                this->initstress_[i] = geoMechModel_.stress(i);
            }
            this->writeMechGridVtk_(0.0);
        }

        void applyInitialOutputStress() override{
            this->geoMechModel_.setOutputPutStress(this->initstress_);
            this->writeMechGridVtk_(0.0);
        }

        void timeIntegration()
        {
            if (this->gridView().comm().rank() == 0){
                OpmLog::debug("----------------------Start TimeIntegration-------------------");
            }
            Parent::timeIntegration();
        }
        void addToSourceDense(GetPropType<TypeTag, Properties::RateVector>& rate,
                              unsigned globalDofIdx,
                              unsigned timeIdx) const override
        {
            Parent::addToSourceDense(rate, globalDofIdx, timeIdx);
            const auto firstAux = this->model().numGridDof();
            if (globalDofIdx < firstAux || globalDofIdx - firstAux >= embeddedInventoryExtra_.size()) {
                return;
            }
            const Scalar volume = this->model().dofTotalVolume(globalDofIdx);
            const Scalar dt = this->simulator().timeStepSize();
            if (volume <= 0.0 || dt <= 0.0) {
                return;
            }
            // storage units per volume and time; the energy source is scaled again by the caller
            auto extra = embeddedInventoryExtra_[globalDofIdx - firstAux];
            if constexpr (getPropValue<TypeTag, Properties::EnergyModuleType>()
                          == EnergyModules::FullyImplicitThermal) {
                using Indices = GetPropType<TypeTag, Properties::Indices>;
                extra[Indices::contiEnergyEqIdx]
                    /= getPropValue<TypeTag, Properties::BlackOilEnergyScalingFactor>();
            }
            for (unsigned eq = 0; eq < extra.size(); ++eq) {
                rate[eq] += extra[eq] / (volume * dt);
            }
        }

        // The sequential mech/fracture coupling re-solves flow inside a step with
        // the Newton iteration context reset (SetupIterationContextGuard), so the
        // parent's first-iteration storage recycling would rebase the start-of-step
        // storage onto a mid-step iterate and silently destroy mass.  Same reason
        // the parent already disables it for TPSA.
        bool recycleFirstIterationStorage() const
        {
            if (this->simulator().vanguard().eclState().runspec().mech()) {
                return false;
            }
            return Parent::recycleFirstIterationStorage();
        }

        template <class Serializer>
        void serializeOp(Serializer& serializer)
        {
            serializer(static_cast<MechParent&>(*this));
            serializer(geoMechModel_);
#if HAVE_GEOMECH_EMBEDDED
            if (this->fractureFlowIsEmbedded()) {
                serializer(*fractureAuxCells_);
                serializer(lastSeenFractureLayout_);
            }
#endif
        }

        void beginTimeStep() override{
            if (this->gridView().comm().rank() == 0){
                OpmLog::debug("----------------------Start beginTimeStep-------------------");
            }
            Parent::beginTimeStep();
            OPM_BEGIN_PARALLEL_TRY_CATCH();
            if(this->simulator().vanguard().eclState().runspec().mech()){
                if(this->hasFractures()){
                  if(!(int(this->cstress_.size()) == int(this->gridView().size(0)))){
                        OPM_THROW(std::runtime_error,"CSTRESS not set but fractures exists");
                    }
                }
                geoMechModel_.beginTimeStep();
                embeddedPendingRounds_ = 0;
                if(this->hasFractures()){
                    if (this->fractureFlowIsEmbedded()) {
                        // The fracture is part of the flow problem in its own right, so
                        // the reservoir has to be told what it now looks like.
                        if (this->keepsConvergedBinding()) {
                            OpmLog::info("Last fracture solve did not converge; the flow keeps "
                                         "the fracture of the last converged solve");
                        } else {
                            this->bindFractureAuxCells();
                        }

                        // The well perforates the fracture, not the reservoir cells the
                        // fracture leaks into.  Registered before the well model starts
                        // the step, so its dynamic-structure rebuild sizes the wells,
                        // their state and their equations around the new perforations.
                        this->addFracturePerforationsToWells();
                        this->wellModel().beginTimeStep();

                        // After the well model has rebuilt around them: what the wells
                        // now carry at the fracture's degrees of freedom.  Reported here
                        // as well as at the end of the step so that a step which never
                        // converges still says whether the fracture was connected.
#if HAVE_GEOMECH_EMBEDDED
                        if (embeddedLeakoffReport_) {
                            fractureAuxCells_->perforationReport();
                        }
#endif
                    }
                    else {
                        this->wellModel().beginTimeStep();// just to be sure well conteiner is reinitialized
                        this->addConnectionsToWell(); // modify wells WI wiht fracture well
                    }
                }

            }
            OPM_END_PARALLEL_TRY_CATCH("Begin time step geomech failed:",this->simulator().vanguard().grid().comm());
            this->emptyFractureLogger();
            this->checkEmbeddedOpening_();
        }

        std::set<std::string> openWells_() const
        {
            std::set<std::string> open;
            const auto& ws = this->wellModel_.wellState();
            for (std::size_t w = 0; w < ws.size(); ++w) {
                if (ws[w].status == ::Opm::WellStatus::OPEN) {
                    open.insert(ws.name(w));
                }
            }
            return open;
        }

        // A well that opens onto an embedded fracture can diverge from the first Newton
        // update; stop with a clear message instead of chopping to the minimum step.
        void checkEmbeddedOpening_()
        {
            if ((fractureAuxCells_ == nullptr) || !this->geoMechModel().fractureModelActive()
                || embeddedOpenMaxTries_ <= 0 || !openWellsAtStepEnd_.has_value()) {
                return;
            }
#if HAVE_GEOMECH_EMBEDDED
            const double t = this->simulator().time();
            if (!embeddedOpenedWell_.empty() && t == embeddedOpenedTime_) {
                if (++embeddedOpenedTries_ > embeddedOpenMaxTries_) {
                    throw NonRetryableError(fmt::format(
                        "Well {} opened onto an embedded fracture at report step {} (day {:.4g}) "
                        "and the step failed {} times. A well opening onto an embedded fracture "
                        "is not supported yet; stopping (fractureparam.solver.embedded_open_max_tries).",
                        embeddedOpenedWell_, this->episodeIndex(), t / 86400.0, embeddedOpenMaxTries_));
                }
                return;
            }
            embeddedOpenedWell_.clear();
            for (const auto& name : this->openWells_()) {
                if (openWellsAtStepEnd_->count(name) == 0
                    && !fractureAuxCells_->wellPerforations(name).empty()) {
                    embeddedOpenedWell_ = name;
                    embeddedOpenedTime_ = t;
                    embeddedOpenedTries_ = 1;
                    break;
                }
            }
#endif
        }
        // Thrown before this step's output, so the written results end with the last unclipped step.
        void checkFracturePartition_()
        {
            if (!this->simulator().vanguard().eclState().runspec().mech() || !this->hasFractures()
                || !this->geoMechModel().fractureModelActive()) {
                return;
            }
            const auto& comm = this->gridView().comm();
            this->geoMechModel_.fractureModel().claimPartitionElements(this->simulator().vanguard().grid());
            const auto& model = this->geoMechModel().fractureModel();
            const int clipped = comm.sum(model.numPartitionClipped());
            const std::string own = model.partitionClippedReport();
            this->geoMechModel_.fractureModel().resetPartitionClipped();
            if (clipped == 0) {
                return;
            }
            // Fixed width so a plain allgather carries every rank's report.
            constexpr int width = 256;
            std::array<char, width> mine{};
            std::copy_n(own.begin(), std::min<std::size_t>(own.size(), width - 1), mine.begin());
            std::vector<char> all(static_cast<std::size_t>(width) * comm.size());
            comm.allgather(mine.data(), width, all.data());
            std::string where;
            for (int r = 0; r < comm.size(); ++r) {
                const std::string s(all.data() + static_cast<std::size_t>(r) * width);
                if (!s.empty()) {
                    where += " Rank " + std::to_string(r) + ": " + s + " reached the edge of rank "
                        + std::to_string(r) + "'s partition.";
                }
            }
            const double day = 86400.0;
            const double t0 = this->simulator().time() / day;
            const double t1 = t0 + this->simulator().timeStepSize() / day;
            const std::string msg = "Fracture partition: " + std::to_string(clipped)
                + " fracture elements reach cells owned by another MPI rank in the step "
                + fmt::format("{:.1f} -> {:.1f}", t0, t1) + " days."
                + " Those elements get no flow coupling and no well index (or are removed when"
                + " extended_fractures is off), so results from here on depend on the partition." + where;
            if (Parameters::Get<Parameters::FracturePartitionStop>()) {
                const std::string regions = writeFractureRegions_();
                const std::string stop = msg + " Stopping before this step is written; output up to day "
                    + fmt::format("{:.1f}", t0) + " is unaffected. Repartition and rerun: use another"
                    + " partition method or keep the fractured well's region on one rank (or run serial)."
                    + " The current fracture extents are in " + regions + "; rerun with"
                    + " --fracture-partition-regions=" + regions + " to keep them on one rank."
                    + " --fracture-partition-stop=false continues instead.";
                OPM_THROW(std::runtime_error, stop);
            }
            if (!partitionClipWarned_) {
                OpmLog::warning(msg + " Continuing because --fracture-partition-stop=false.");
                partitionClipWarned_ = true;
            }
        }

        //! Collective: rank 0 writes one line per seed (largest extent of its fractures) and
        //! returns the file name on every rank.
        std::string writeFractureRegions_()
        {
            const auto& comm = this->gridView().comm();
            const auto& grid = this->simulator().vanguard().grid();
            const auto dims = grid.logicalCartesianSize();
            const std::string mine = this->geoMechModel().fractureModel().partitionRegionLines(
                {dims[0], dims[1], dims[2]}, Parameters::Get<Parameters::FracturePartitionMargin>());
            const int n = static_cast<int>(mine.size());
            std::vector<int> counts(comm.size());
            comm.allgather(&n, 1, counts.data());
            std::vector<int> displ(comm.size() + 1, 0);
            for (int r = 0; r < comm.size(); ++r) {
                displ[r + 1] = displ[r] + counts[r];
            }
            std::vector<char> all(std::max(displ.back(), 1));
            comm.allgatherv(mine.data(), n, all.data(), counts.data(), displ.data());
            const std::string file = Parameters::Get<Parameters::OutputDir>() + "/"
                + this->simulator().vanguard().caseName() + ".FRACREGIONS";
            if (comm.rank() == 0) {
                std::map<std::string, std::array<double, 5>> merged;
                std::istringstream in(std::string(all.data(), displ.back()));
                std::string well, i, j, k;
                std::array<double, 5> e{};
                while (in >> well >> i >> j >> k >> e[0] >> e[1] >> e[2] >> e[3] >> e[4]) {
                    auto& m = merged.try_emplace(well + " " + i + " " + j + " " + k, e).first->second;
                    for (int a = 0; a < 5; ++a) {
                        m[a] = std::max(m[a], e[a]);
                    }
                }
                std::ofstream out(file);
                out << "# WELL I J K strike- strike+ dip- dip+ normal [m]; strike = n x e_z, dip = n x strike\n";
                for (const auto& [key, m] : merged) {
                    out << fmt::format("{} {:.1f} {:.1f} {:.1f} {:.1f} {:.1f}\n", key, m[0], m[1], m[2], m[3], m[4]);
                }
            }
            return file;
        }

        void endTimeStep() override{
            if (fractureAuxCells_ != nullptr) {
                openWellsAtStepEnd_ = this->openWells_();
            }
            embeddedOpenedWell_.clear();
            // the converged state now holds the carried inventory
            std::fill(embeddedInventoryExtra_.begin(), embeddedInventoryExtra_.end(), 0.0);
            // The state the step just converged on is still bound; compare the two
            // representations' view of the leak-off before anything moves.
#if HAVE_GEOMECH_EMBEDDED
            if (embeddedLeakoffReport_ && (fractureAuxCells_ != nullptr)
                && this->geoMechModel().fractureModelActive())
            {
                fractureAuxCells_->leakoffReport(this->geoMechModel().fractureModel());
            }
            if ((fractureAuxCells_ != nullptr) && this->geoMechModel().fractureModelActive()) {
                fractureAuxCells_->cellDump(this->geoMechModel().fractureModel(), "step-end", embeddedCellDump_);
            }
#endif

            if (this->gridView().comm().rank() == 0){
                OpmLog::debug("----------------------Start endTimeStep-------------------");
            }
            OPM_BEGIN_PARALLEL_TRY_CATCH();
            if(this->simulator().vanguard().eclState().runspec().mech()){
                geoMechModel_.endTimeStep();
                if(this->hasFractures() && this->geoMechModel().fractureModelActive()){
                        if (!this->fractureFlowIsEmbedded()) {
                            // In the embedded representation the schedule owns no fracture
                            // completions: the well perforates the fracture's degrees of
                            // freedom directly, refreshed each time the fracture is bound.
                            this->addConnectionsToSchedual();
                        }
                        this->gridView().comm().barrier();

                    this->geoMechModel_.fractureModel().
                        assignGeoMechWellState(this->wellModel_.wellState());
                }
            }
            OPM_END_PARALLEL_TRY_CATCH("End time step geomech failed: ", this->simulator().vanguard().grid().comm());
            this->emptyFractureLogger();
            checkFracturePartition_();
            if (Parameters::Get<Parameters::FracturePartitionWriteRegions>()
                && this->simulator().episodeWillBeOver()
                && this->simulator().vanguard().eclState().runspec().mech() && this->hasFractures()
                && this->geoMechModel().fractureModelActive()) {
                writeFractureRegions_();
            }
            Parent::endTimeStep();
            if(this->simulator().vanguard().eclState().runspec().mech()){
                if(this->hasFractures() ){
                    this->geoMechModel_.updateFilterCakePropertiesOnFractures();
                }
            }
            if (this->simulator().episodeWillBeOver() && mechGridVtkDue_()) {
                this->writeMechGridVtk_(this->simulator().time() + this->simulator().timeStepSize());
            }
            if(Parameters::Get<Parameters::EnableWriteAllSolutions>()){
                geoMechModel_.writeFractureSolution();
            }
        }

        const GeoMechModel<TypeTag>& geoMechModel() const
        { return geoMechModel_; }

    private:
        //! Injected-phase rate into each fracture's cells, stored on the seed connection,
        //! which also carries the fracture's area and WI.
        void assignEmbeddedFractureRates_()
        {
            auto& wellState = this->wellModel_.wellState();
            const int np = wellState.numPhases();
            std::size_t fidx = 0;
            for (const auto& wellFractures : this->geoMechModel_.fractureModel().wellFractures()) {
                for (const auto& fracture : wellFractures) {
                    const auto dofs = fractureAuxCells_->cellDofs(fidx++);
                    const auto wsIx = wellState.index(fracture.wellInfo().name);
                    if (!wsIx.has_value()) {
                        continue;
                    }
                    const unsigned phase = fracture.injectedPhaseIdx();
                    if (!FluidSystem::phaseIsActive(phase)) {
                        continue;
                    }
                    const int pos = FluidSystem::canonicalToActivePhaseIdx(phase);
                    auto& pd = wellState[*wsIx].perf_data;
                    const std::set<int> fractureDofs(dofs.begin(), dofs.end());
                    Scalar rate = 0.0;
                    for (std::size_t perf = 0; perf < pd.size(); ++perf) {
                        if (fractureDofs.count(pd.cell_index[perf]) > 0) {
                            rate += pd.phase_rates[perf * np + pos];
                        }
                    }
                    const auto seed = std::find(pd.cell_index.begin(), pd.cell_index.end(),
                                                fracture.wellInfo().well_cell);
                    if (seed != pd.cell_index.end()) {
                        if (pd.fracture_data.injected_rate.size() != pd.size()) {
                            pd.fracture_data.resize(pd.size());
                        }
                        pd.fracture_data.injected_rate[seed - pd.cell_index.begin()] = rate;
                        pd.fracture_data.injected_phase = static_cast<int>(phase);
                    }
                }
            }
        }

        bool mechGridVtkDue_() const
        {
            const int n = Parameters::Get<Parameters::VtkMechGridInterval>();
            const int ep = this->episodeIndex();
            const int last = static_cast<int>(this->simulator().vanguard().schedule().size()) - 2;
            return n <= 1 || ep % n == 0 || ep >= last;
        }

        //! The mechanics grid as a geomechanical VTK case: total stress (compression positive,
        //! as on the flow grid), strain, displacement, and the flow quantities.
        void writeMechGridVtk_(double time)
        {
            const auto* ctx = geoMechModel_.mechContext();
            if (ctx == nullptr || !Parameters::Get<Parameters::VtkWriteMechGrid>()) {
                return;
            }
            if (this->gridView().comm().size() > 1) {
                OpmLog::warning("VTK on the mechanics grid is written in serial runs only");
                return;
            }
            const auto& map = geoMechModel_.mechFlowMap();
            const auto& gv = ctx->grid().leafGridView();
            const std::size_t nm = gv.size(0), nf = this->model().numGridDof();

            // Flow cell values, restricted onto the mechanics cells.
            enum { P, T, SW, SO, SG, PORO, P0, T0, NF };
            std::vector<std::vector<double>> flow(NF, std::vector<double>(nf, 0.0));
            std::array<std::vector<double>, 6> s0;
            s0.fill(std::vector<double>(nf, 0.0));
            std::vector<double> fdepth(nf);
            for (std::size_t f = 0; f < nf; ++f) {
                const auto& fs = this->model().intensiveQuantities(f, 0).fluidState();
                flow[P][f] = geoMechModel_.pressure(f);
                flow[T][f] = getValue(fs.temperature(0));
                using FS = GetPropType<TypeTag, Properties::FluidSystem>;
                if (FS::phaseIsActive(FS::waterPhaseIdx)) flow[SW][f] = getValue(fs.saturation(FS::waterPhaseIdx));
                if (FS::phaseIsActive(FS::oilPhaseIdx))   flow[SO][f] = getValue(fs.saturation(FS::oilPhaseIdx));
                if (FS::phaseIsActive(FS::gasPhaseIdx))   flow[SG][f] = getValue(fs.saturation(FS::gasPhaseIdx));
                flow[PORO][f] = this->porosity(f, 0);
                flow[P0][f] = this->initPressure(f);
                flow[T0][f] = this->initTemperature(f);
                fdepth[f] = this->dofCenterDepth(f);
                for (int c = 0; c < 6; ++c) {
                    s0[c][f] = this->initStress(f)[c];
                }
            }
            std::vector<std::vector<double>> mech(NF);
            for (int q = 0; q < NF; ++q) {
                map.restrict(flow[q], mech[q]);
            }
            std::array<std::vector<double>, 6> s0m;
            for (int c = 0; c < 6; ++c) {
                map.restrict(s0[c], s0m[c]);
            }
            // Outside the flow cells the state is the initial one: pressure and temperature
            // follow the depth trend of the flow cells' initial values.
            const auto trend = [&](const std::vector<double>& v) {
                double sz = 0, sv = 0, szz = 0, szv = 0;
                for (std::size_t f = 0; f < nf; ++f) {
                    sz += fdepth[f]; sv += v[f]; szz += fdepth[f]*fdepth[f]; szv += fdepth[f]*v[f];
                }
                const double den = nf*szz - sz*sz;
                const double b = (den != 0.0) ? (nf*szv - sz*sv)/den : 0.0;
                return std::pair{(sv - b*sz)/nf, b};
            };
            const auto [pa, pb] = trend(flow[P0]);
            const auto [ta, tb] = trend(flow[T0]);

            const auto& lin = geoMechModel_.mechCellLinStress();
            const auto& eps = geoMechModel_.mechCellStrain();
            const auto& load = geoMechModel_.mechLoad();
            const Dune::CartesianIndexMapper<Dune::CpGrid> mapper(ctx->grid());
            const auto rows = [](std::vector<double>& out, std::size_t m, const Dune::FieldVector<double,6>& s) {
                const double t[9] = {s[0], s[5], s[4], s[5], s[1], s[3], s[4], s[3], s[2]};
                for (int k = 0; k < 9; ++k) {
                    out[9*m + k] = t[k];
                }
            };
            std::vector<double> stress(9*nm), delstress(9*nm), strain(9*nm), ijk(3*nm);
            std::vector<double> pres(nm), temp(nm), sw(nm), so(nm), sg(nm), poro(nm), dp(nm);
            std::vector<double> flowcell(nm), padding(nm);
            for (const auto& e : elements(gv)) {
                const std::size_t m = gv.indexSet().index(e);
                const double z = e.geometry().center()[2];
                const bool has = map.hasFlowState(m);
                Dune::FieldVector<double,6> d(0.0);
                for (int c = 0; c < 6; ++c) {
                    d[c] = -lin[m][c];
                }
                for (int c = 0; c < 3; ++c) {
                    d[c] += load[m][0];
                }
                Dune::FieldVector<double,6> s = d;
                if (has) {
                    for (int c = 0; c < 6; ++c) {
                        s[c] += s0m[c][m];
                    }
                } else {
                    s += this->stressEquilAt(z, 1);
                }
                rows(stress, m, s);
                rows(delstress, m, d);
                rows(strain, m, eps[m]);
                pres[m] = has ? mech[P][m] : pa + pb*z;
                temp[m] = has ? mech[T][m] : ta + tb*z;
                sw[m] = mech[SW][m]; so[m] = mech[SO][m]; sg[m] = mech[SG][m];
                poro[m] = mech[PORO][m];
                dp[m] = has ? mech[P][m] - mech[P0][m] : 0.0;
                flowcell[m] = map.hasFlowCells(m) ? 1.0 : (has ? 0.5 : 0.0);
                padding[m] = ctx->isPadding(m) ? 1.0 : 0.0;
                std::array<int,3> c3;
                mapper.cartesianCoordinate(static_cast<int>(m), c3);
                for (int a = 0; a < 3; ++a) {
                    ijk[3*m + a] = c3[a];
                }
            }

            // Node pore pressure, the mean of the cells around each node: POR in ResInsight.
            const std::size_t nv = gv.size(3);
            std::vector<double> por(nv, 0.0), count(nv, 0.0), disp(3*nv);
            for (const auto& e : elements(gv)) {
                const std::size_t m = gv.indexSet().index(e);
                for (int c = 0; c < 8; ++c) {
                    const auto v = gv.indexSet().index(e.template subEntity<3>(c));
                    por[v] += pres[m];
                    count[v] += 1.0;
                }
            }
            const auto& u = geoMechModel_.mechVertexDisplacement();
            for (std::size_t v = 0; v < nv; ++v) {
                por[v] /= std::max(count[v], 1.0);
                for (int a = 0; a < 3; ++a) {
                    disp[3*v + a] = u[v][a];
                }
            }

            if (!mechVtkWriter_) {
                const std::string dir = Parameters::Get<Parameters::OutputDir>() + "/mech";
                std::filesystem::create_directories(dir);
                mechVtkWriter_ = std::make_unique<MechVtkWriter>(
                    /*asyncWriting=*/false, gv, dir,
                    this->simulator().vanguard().eclState().getIOConfig().getBaseName());
            }
            mechVtkWriter_->beginWrite(time);

            using Writer = MechVtkWriter;
            const auto tensors = [nm](const std::vector<double>& rowMajor) {
                typename Writer::TensorBuffer t(nm, typename Writer::Tensor(3, 3));
                for (std::size_t m = 0; m < nm; ++m) {
                    for (int r = 0; r < 3; ++r) {
                        for (int c = 0; c < 3; ++c) {
                            t[m][r][c] = rowMajor[9*m + 3*r + c];
                        }
                    }
                }
                return t;
            };
            const auto vectors = [](const std::vector<double>& flat) {
                typename Writer::VectorBuffer v(flat.size() / 3, typename Writer::Vector(3));
                for (std::size_t i = 0; i < v.size(); ++i) {
                    for (int a = 0; a < 3; ++a) {
                        v[i][a] = flat[3*i + a];
                    }
                }
                return v;
            };
            // The writer reads these when endWrite() writes the file.
            mechVtkTensors_ = {tensors(stress), tensors(strain), tensors(delstress)};
            mechVtkVectors_ = {vectors(disp), vectors(ijk)};
            mechVtkScalars_ = {por, pres, dp, temp, sw, so, sg, poro,
                               geoMechModel_.mechCellYModule(), geoMechModel_.mechCellPRatio(),
                               flowcell, padding};

            // "disp" first among the point data: ResInsight takes the displacement from there.
            mechVtkWriter_->attachVectorVertexData(mechVtkVectors_[0], "disp");
            mechVtkWriter_->attachScalarVertexData(mechVtkScalars_[0], "pressure");
            mechVtkWriter_->attachTensorElementData(mechVtkTensors_[0], "stress");
            mechVtkWriter_->attachTensorElementData(mechVtkTensors_[1], "strain");
            mechVtkWriter_->attachTensorElementData(mechVtkTensors_[2], "delstress");
            const char* names[] = {"pressure", "pressureDiff", "temperature", "saturation_water",
                                   "saturation_oil", "saturation_gas", "porosity", "ymodule",
                                   "pratio", "FLOWCELL", "PADDING"};
            for (int q = 0; q < 11; ++q) {
                mechVtkWriter_->attachScalarElementData(mechVtkScalars_[q + 1], names[q]);
            }
            mechVtkWriter_->attachVectorElementData(mechVtkVectors_[1], "ijk");
            mechVtkWriter_->endWrite(/*onlyDiscard=*/false);
        }

        using MechVtkWriter = VtkMultiWriter<Dune::CpGrid::LeafGridView,
                                             getPropValue<TypeTag, Properties::VtkOutputFormat>()>;
        std::unique_ptr<MechVtkWriter> mechVtkWriter_;
        std::vector<typename MechVtkWriter::TensorBuffer> mechVtkTensors_;
        std::vector<typename MechVtkWriter::VectorBuffer> mechVtkVectors_;
        std::vector<typename MechVtkWriter::ScalarBuffer> mechVtkScalars_;

    public:

        //! The fracture-driving host used by the shared problem layer and
        //! the coupling loop (for the VEM backend this is the GeoMechModel).
        GeoMechModel<TypeTag>& fractureHost()
        { return geoMechModel_; }

        const GeoMechModel<TypeTag>& fractureHost() const
        { return geoMechModel_; }

        GeoMechModel<TypeTag>& geoMechModel()
        { return geoMechModel_; }

        //! Mechanical pore-volume change fed back into the flow equations.
        //! Off by default for the VEM backend (historic behaviour); when the
        //! common MechPorosityCoupling parameter is enabled the feedback is
        //! biot * tr(eps) from the last mechanics solve, mirroring the TPSA
        //! backend's native coupling.
        Scalar rockMechPoroChange(unsigned elementIdx, unsigned /*timeIdx*/) const
        {
            if (!Parameters::Get<Parameters::MechPorosityCoupling>()) {
                return 0.0;
            }
            const auto& eps = geoMechModel_.strain(elementIdx);
            return this->biotCoef(elementIdx) * (eps[0] + eps[1] + eps[2]);
        }

        const std::vector<Opm::Elasticity::NodeConstraint>& bcNodes() const{
            return bc_nodes_;
        }

        Dune::FieldVector<double,6> stress(size_t globalIdx) const{
            return geoMechModel_.stress(globalIdx);
        }
        Dune::FieldVector<double,6> mechCellStress(int mechIdx) const{
            return geoMechModel_.mechCellStress(mechIdx);
        }
        void advanceTimeLevel(){
            Parent::advanceTimeLevel();
        }

    private:
        GeoMechModel<TypeTag> geoMechModel_;

        std::vector<Opm::Elasticity::NodeConstraint> bc_nodes_;
        // Only set when the mechanics runs on a grid of its own.
        std::unique_ptr<MechGridContext> mechGridContext_;
    };
}
#endif
