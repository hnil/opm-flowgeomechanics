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
#include <algorithm>
#include <cmath>
#include <algorithm>
#include <array>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <opm/common/ErrorMacros.hpp>
#include <fmt/format.h>
#include <opm/common/Exceptions.hpp>
#include <opm/geomech/FractureCouplingOuterLoop.hpp>
#if HAVE_GEOMECH_EMBEDDED
#include <opm/geomech/WellFractureJointSolver.hpp>
#include <opm/geomech/WellLocalSolver.hpp>
#endif
#include <opm/simulators/flow/NewtonIterationContext.hpp>
#include <opm/simulators/flow/NonlinearSystemBlackOilReservoir.hpp>
#include <opm/simulators/utils/NonRetryableError.hpp>
namespace Opm
{
    template<class TypeTag>
    class NonlinearSystemBlackOilReservoirGeoMech
        : public NonlinearSystemBlackOilReservoir<TypeTag>
        , public FractureCouplingOuterLoop<TypeTag, NonlinearSystemBlackOilReservoirGeoMech<TypeTag>>
    {
        public:
        using Parent = NonlinearSystemBlackOilReservoir<TypeTag>;
        using CouplingLoop = FractureCouplingOuterLoop<TypeTag, NonlinearSystemBlackOilReservoirGeoMech<TypeTag>>;
        friend CouplingLoop;
        using Simulator = typename Parent::Simulator;
        using Scalar = typename Parent::Scalar;
        using ModelParameters = typename Parent::ModelParameters;
        using EqVector = GetPropType<TypeTag, Properties::EqVector>;
        using SolutionVector = GetPropType<TypeTag, Properties::SolutionVector>;

        NonlinearSystemBlackOilReservoirGeoMech(Simulator& simulator,
                  const ModelParameters& param,
                  GetPropType<TypeTag, Properties::WellModel>& well_model,
                  const bool terminal_output):
                    Parent(simulator, param, well_model, terminal_output)
                  {

                  }

        // One nonlinear iteration of the flow parent, used by the coupling
        // loop for its setup passes.
        template <class NonlinearSolverType>
        SimulatorReportSingle flowNonlinearIteration(const SimulatorTimerInterface& timer,
                                                     NonlinearSolverType& nonlinear_solver)
        {
            return Parent::nonlinearIteration(timer, nonlinear_solver);
        }

        // Hook called by the coupling loop after a fracture-driven well
        // connection update; nothing to do for the end-of-step VEM solve.
        void onConnectionsUpdated()
        {
        }

        // Opt-in (solver.well_local_solve = none | fractured | all): before every
        // global iteration after the first, solve each selected well together
        // with its fracture cells (and solver.well_local_ring rings of grid
        // neighbours) with the rest of the reservoir frozen. The global Newton
        // still decides convergence, so only the iteration count can change.
        void wellLocalPreSolve([[maybe_unused]] const SimulatorTimerInterface& timer)
        {
            auto& problem = this->simulator_.problem();
            const PropertyTree& prm = problem.getGeoMechParam();
            const auto mode = prm.get<std::string>("solver.well_local_solve", "none");
            if (mode == "none" || problem.iterationContext().inLocalSolve()) {
                return;
            }
#if !HAVE_GEOMECH_EMBEDDED
            OPM_THROW(std::runtime_error, "solver.well_local_solve needs a build with "
                      "-DGEOMECH_EMBEDDED_FRACTURES=ON");
#else
            // Opt-in: the local solve owns the control of wells with fracture cells, so the
            // switch is made with well and fracture coupled and the global Newton does not undo it.
            const bool switchControls = prm.get<bool>("solver.well_local_switch_controls", false);
            const int maxSwitches = prm.get<int>("solver.well_local_max_switches", 2);
            const auto* aux = problem.fractureAuxCells();
            if (switchControls) {
                // refreshed every iteration: fracture cells may be bound after the first one
                if (problem.iterationContext().iteration() < 1) {
                    localSwitches_.clear();
                }
                std::set<std::string> frozen;
                for (const auto& well : problem.wellModel().wellContainer()) {
                    if (aux != nullptr && !aux->wellPerforations(well->name()).empty()) {
                        frozen.insert(well->name());
                    }
                }
                problem.wellModel().setControlFrozenWells(std::move(frozen));
            }
            if (problem.iterationContext().iteration() < 1) {
                return;
            }
            using Solver = WellLocalSolver<TypeTag>;
            typename Solver::Settings settings;
            settings.ring = prm.get<int>("solver.well_local_ring", -1);
            settings.maxIter = prm.get<int>("solver.well_local_max_iter", 20);
            settings.reduction = prm.get<double>("solver.well_local_reduction", 1e-4);
            settings.verbosity = prm.get<int>("solver.well_local_verbosity", 0);
            settings.innerWellIterations =
                prm.get<bool>("solver.well_local_inner_well_iterations", false);
            Solver solver(this->simulator_);
            for (const auto& well : problem.wellModel().wellContainer()) {
                const auto domain = solver.buildDomain(well->name(), aux, settings);
                if (domain.cells.empty() || (mode == "fractured" && domain.numAux == 0)) {
                    continue;
                }
                auto& used = localSwitches_[well->name()];
                settings.maxSwitches = (switchControls && well->controlFrozen())
                    ? std::max(0, maxSwitches - used) : 0;
                const auto rep = solver.solve(domain, timer.currentStepLength(), settings);
                if (!rep.rolledBack) {
                    used += rep.switches;
                }
                // an unconverged local solve has not decided the control: the global Newton may
                if (!rep.converged) {
                    well->setControlFrozen(false);
                }
                if (settings.verbosity > 0 || !rep.converged) {
                    OpmLog::info(fmt::format("WellLocalSolver {}: {} cells ({} fracture), {} iterations, "
                                             "residual {:.3e} -> {:.3e}, bhp {:.4f} bar, {} switches, {}",
                                             well->name(), domain.cells.size(), domain.numAux,
                                             rep.iterations, rep.residual0, rep.residual,
                                             rep.bhp / 1e5, rep.switches,
                                             rep.converged ? "converged" : "not converged"));
                }
            }
#endif
        }

        // W4: fracture pressure from the flow. Alternates, within the fracture
        // stage of one outer iteration, (1) push the aux-cell pressures into the
        // fractures, (2) fracture solve = mechanics/contact/propagation at that
        // pressure, (3) bind the new widths, (4) local well+fracture-cell solve
        // for the new pressures - until the fracture pressure stops moving. The
        // width-pressure feedback of the cubic law needs this inner loop; one
        // pressure update per outer iteration is not enough to open a fracture.
        void wellFracturePicard([[maybe_unused]] const SimulatorTimerInterface& timer)
        {
#if HAVE_GEOMECH_EMBEDDED
            auto& problem = this->simulator_.problem();
            const PropertyTree& prm = problem.getGeoMechParam();
            const int maxIt = prm.get<int>("fractureparam.solver.pressure_from_flow_iterations", 10);
            const double tolBar = prm.get<double>("fractureparam.solver.pressure_from_flow_tolerance", 0.1);
            const int verbosity = prm.get<int>("fractureparam.solver.pressure_from_flow_verbosity", 0);
            const bool requireConverged =
                prm.get<bool>("fractureparam.require_converged_fracture_for_flow", false);
            using Solver = WellLocalSolver<TypeTag>;
            typename Solver::Settings settings;
            settings.ring = prm.get<int>("solver.well_local_ring", 1);
            settings.maxIter = prm.get<int>("solver.well_local_max_iter", 20);
            settings.reduction = prm.get<double>("solver.well_local_reduction", 1e-4);
            settings.verbosity = prm.get<int>("solver.well_local_verbosity", 0);
            settings.innerWellIterations =
                prm.get<bool>("solver.well_local_inner_well_iterations", false);
            Solver solver(this->simulator_);
            const auto* aux = problem.fractureAuxCells();

            auto pressures = [&]() {
                std::vector<double> p;
                std::size_t fidx = 0;
                for (const auto& wf : problem.fractureHost().fractureModel().wellFractures()) {
                    for (const auto& f : wf) {
                        static_cast<void>(f);
                        const auto pf = aux->cellPressures(fidx++);
                        p.insert(p.end(), pf.begin(), pf.end());
                    }
                }
                return p;
            };

            bool settled = false;
            for (int it = 0; it < maxIt; ++it) {
                const auto pBefore = pressures();
                problem.pushAuxPressuresToFractures();
                problem.fractureHost().solveFractures();
                if (requireConverged
                    && !this->simulator_.gridView().comm().min(
                        problem.fractureHost().fractureModel().lastSolveStats().converged)) {
                    OpmLog::info(fmt::format("WellFracturePicard it {}: fracture solve did not converge; "
                                             "keeping the last converged binding", it));
                    break;
                }
                problem.bindFractureAuxCells(
                    /*allowTopologyChange=*/prm.get<bool>(
                        "fractureparam.solver.rebind_after_growth", true),
                    /*requireStableLayout=*/true);
                for (const auto& well : problem.wellModel().wellContainer()) {
                    const auto domain = solver.buildDomain(well->name(), aux, settings);
                    if (domain.numAux == 0) {
                        continue;
                    }
                    solver.solve(domain, timer.currentStepLength(), settings);
                }
                const auto pAfter = pressures();
                double dp = 0.0;
                for (std::size_t i = 0; i < pBefore.size() && i < pAfter.size(); ++i) {
                    if (std::isfinite(pBefore[i]) && std::isfinite(pAfter[i])) {
                        dp = std::max(dp, std::abs(pAfter[i] - pBefore[i]));
                    }
                }
                const double dbind = problem.embeddedCouplingChange();
                if (verbosity > 0) {
                    OpmLog::info(fmt::format("WellFracturePicard it {}: max |dp| {:.3f} bar, binding change {:.3e}",
                                             it, dp / 1e5, dbind));
                }
                if (dp / 1e5 < tolBar && it > 0) {
                    settled = true;
                    break;
                }
            }
            if (requireConverged && !settled) {
                this->picard_converged_ = false;
            }
#endif
        }

        // Width, flow pressure and well of each well's fractures in one Newton. The fracture's
        // own solve only sets up a fracture the flow has not bound yet.
        void wellFractureJointSolve([[maybe_unused]] const SimulatorTimerInterface& timer)
        {
#if HAVE_GEOMECH_EMBEDDED
            auto& problem = this->simulator_.problem();
            const PropertyTree& prm = problem.getGeoMechParam();
            auto& fractures = problem.fractureHost().fractureModel();
            const auto* aux = problem.fractureAuxCells();
            if (!aux->layoutMatches(fractures)) {
                problem.fractureHost().solveFractures();
                problem.bindFractureAuxCells(/*allowTopologyChange=*/true,
                                             /*requireStableLayout=*/false);
            }
            using Solver = WellFractureJointSolver<TypeTag>;
            typename Solver::Settings settings;
            settings.local.ring = prm.get<int>("solver.well_local_ring", 1);
            settings.local.maxIter = prm.get<int>("fractureparam.solver.well_joint_max_iter", 50);
            settings.local.verbosity = prm.get<int>("fractureparam.solver.well_joint_verbosity", 0);
            settings.toleranceFb = prm.get<double>("fractureparam.solver.well_joint_tolerance_fb", 1e-6);
            settings.toleranceAux = prm.get<double>("fractureparam.solver.well_joint_tolerance_aux", 1e-3);
            settings.fbMu = prm.get<double>("fractureparam.solver.fb_mu", 0.0);
            settings.maxDwidth = prm.get<double>("fractureparam.solver.well_joint_max_dwidth", 1e-2);
            settings.relativeDwidth = prm.get<double>("fractureparam.solver.well_joint_relative_dwidth", 50.0);
            settings.fdColumns = prm.get<int>("fractureparam.solver.well_joint_fd_columns", 0);
            settings.oneSidedFloor = prm.get<bool>("fractureparam.solver.well_joint_one_sided_floor", false);
            settings.uniformStep = prm.get<bool>("fractureparam.solver.well_joint_uniform_step", true);
            WellLocalSolver<TypeTag> locator(this->simulator_);
            Solver solver(this->simulator_);
            fractures.template updateReservoirAndWellProperties<TypeTag, Simulator>(this->simulator_);
            const auto& schedule = this->simulator_.vanguard().schedule();
            fractures.updateActive(schedule[this->simulator_.episodeIndex()].wseed);

            const int maxRounds = prm.get<int>("fractureparam.solver.well_joint_max_growth_rounds", 20);
            for (int round = 0; round <= maxRounds; ++round) {
                bool converged = true;
                for (const auto& well : problem.wellModel().wellContainer()) {
                    const auto domain = locator.buildDomain(well->name(), aux, settings.local);
                    if (domain.numAux == 0) {
                        continue;
                    }
                    const auto rep = solver.solve(domain, fractures, *aux, timer.currentStepLength(), settings);
                    converged = converged && rep.converged;
                    if (settings.local.verbosity > 0 || !rep.converged) {
                        OpmLog::info(fmt::format("WellFractureJoint {}: {} iterations, residual {:.3e} -> {:.3e}, "
                                                 "bhp {:.4f} bar, {}", well->name(), rep.iterations,
                                                 rep.residual0, rep.residual, rep.bhp / 1e5,
                                                 rep.converged ? "converged" : "not converged"));
                    }
                }
                // growth is irreversible: only off a converged state
                if (!converged || round == maxRounds) {
                    break;
                }
                const bool grew = fractures.template growOnly<TypeTag, Simulator>(this->simulator_);
                if (grew && settings.local.verbosity > 0) {
                    for (const auto& wellFractures : fractures.wellFractures()) {
                        for (const auto& fracture : wellFractures) {
                            if (fracture.grewInLastSolve()) {
                                OpmLog::info(fmt::format("WellFractureJoint growth round {}: {} now {} cells",
                                                         round, fracture.name(), fracture.numCells()));
                            }
                        }
                    }
                }
                if (!grew) {
                    break;
                }
                // the second request is what restructures a changed layout mid-step
                problem.bindFractureAuxCells(/*allowTopologyChange=*/true, /*requireStableLayout=*/true);
                problem.bindFractureAuxCells(/*allowTopologyChange=*/true, /*requireStableLayout=*/true);
            }
#endif
        }

        template <class NonlinearSolverType>
        SimulatorReportSingle nonlinearIteration(const SimulatorTimerInterface& timer,
                                                 NonlinearSolverType& nonlinear_solver){
                SimulatorReportSingle report;
                const PropertyTree& prm = this->simulator_.problem().getGeoMechParam();
                this->wellLocalPreSolve(timer);
                std::string method = prm.get<std::string>("solver.method");
                const bool seq_fallback = prm.get<bool>("solver.postsolve_seq_fallback", false)
                    && !this->simulator_.problem().fractureFlowIsEmbedded();
                if (method == "PostSolve" && seq_fallback
                    && this->simulator_.problem().geoMechModel().seqFallbackActive()) {
                    report = this->nonlinearIterationSeqMechFrac(timer, nonlinear_solver);
                } else if (method == "PostSolve") {
                    report = Parent::nonlinearIteration(timer, nonlinear_solver);
                    // embedded fractures are bound to the flow problem: keep their end-of-step solve
                    if (report.converged && this->simulator_.vanguard().eclState().runspec().mech()
                        && (seq_fallback || prm.get<bool>("solver.unconverged_fracture_dt_cut", true))
                        && !this->simulator_.problem().fractureFlowIsEmbedded()) {
                        this->postSolveInStep_(timer, prm);
                    }
                } else if (method == "SeqMechFrac") {
                    report = this->nonlinearIterationSeqMechFrac(timer, nonlinear_solver);
                } else if (method == "SeqMech") {
                    report = this->nonlinearIterationSeqMech(timer, nonlinear_solver);
                } else {
                    // NonRetryable: a timestep chop cannot fix a configuration error
                    throw NonRetryableError("solver.method '" + method + "' is not supported; "
                                            "use PostSolve, SeqMechFrac or SeqMech");
                }
                return report;
        }

        //! PostSolve on the converged flow state, still inside the retry scope: an
        //! unconverged fracture (or, opt-in, mechanics) solve cuts dt, at most
        //! solver.unconverged_fracture_max_cuts times per step and not below
        //! solver.area_growth_guard_min_dt; after that the step is accepted as before.
        void postSolveInStep_(const SimulatorTimerInterface& timer, const PropertyTree& prm)
        {
            auto& geomech = this->simulator_.problem().geoMechModel();
            const auto result = geomech.solveGeoMechAndFractureInStep();
            const auto& comm = this->simulator_.vanguard().grid().comm();
            const bool fracture_bad = comm.max(result.fracture_converged ? 0 : 1) > 0;
            // opt-in: reject a step whose fracture opened or closed wholesale since the last accepted step
            const double flip_limit = prm.get<double>("solver.postsolve_flip_fraction", 0.0);
            double flip = 0.0;
            double flip_volume = 0.0;
            bool flipped = false;
            if (flip_limit > 0.0 && geomech.fractureModelActive()) {
                flip = comm.max(geomech.fractureModel().maxRelativeStepOpenChange());
                flip_volume = comm.max(geomech.fractureModel().maxRelativeStepVolumeChange());
                flipped = flip > flip_limit || flip_volume > prm.get<double>("solver.postsolve_flip_volume", 0.3);
            }
            if (prm.get<bool>("solver.postsolve_seq_fallback", false) && geomech.fractureModelActive()) {
                // growth that hit the cap or exceeded the limit ran on a pressure the flow has not seen
                const auto& fm = geomech.fractureModel();
                const bool capped = comm.max(fm.anyLastGrowthCapped() ? 1 : 0) > 0;
                const double growth = comm.max(fm.maxRelativeStepGrowth());
                const double volume_change = comm.max(fm.maxRelativeStepVolumeChange());
                const bool grew = growth > prm.get<double>("solver.postsolve_seq_growth", 0.1);
                // closing changes the volume, not the area
                const bool volume_jump = volume_change > prm.get<double>("solver.postsolve_seq_volume", 0.3);
                if (fracture_bad || capped || grew || volume_jump || flipped) {
                    geomech.requestSeqFallback(fracture_bad ? std::string("fracture solve unconverged")
                                               : capped ? std::string("growth capped")
                                               : grew   ? fmt::format("area growth {:.3g}", growth)
                                               : volume_jump ? fmt::format("volume change {:.3g}", volume_change)
                                                        : fmt::format("open area change {:.3g}", flip));
                    OPM_THROW_NOLOG(NumericalProblem, "PostSolve: retrying the step sequentially");
                }
            }
            const bool mech_unconverged = comm.max(result.mech_converged ? 0 : 1) > 0;
            const bool mech_bad = prm.get<bool>("solver.unconverged_mech_dt_cut", false) && mech_unconverged;
            if (!fracture_bad && !mech_bad && !flipped) {
                if (mech_unconverged) {
                    geomech.keepUnconvergedMech("PostSolve");
                }
                return;
            }
            const double step_start = timer.simulationTimeElapsed();
            if (step_start != postsolve_cut_step_start_) {
                postsolve_cut_step_start_ = step_start;
                postsolve_cuts_this_step_ = 0;
            }
            const std::string what = fracture_bad ? "fracture solve unconverged"
                : mech_bad ? "mechanics solve unconverged"
                : fmt::format("open area change {:.3g}, volume change {:.3g}", flip, flip_volume);
            const double min_dt = prm.get<double>("solver.area_growth_guard_min_dt", 0.05) * 86400.0;
            const int max_cuts = prm.get<int>("solver.unconverged_fracture_max_cuts", 3);
            if (timer.currentStepLength() <= min_dt || postsolve_cuts_this_step_ >= max_cuts) {
                OpmLog::warning(fmt::format("PostSolve: {} after {} dt cuts "
                                            "(dt {:.4g} days) - accepting the step",
                                            what, postsolve_cuts_this_step_,
                                            timer.currentStepLength() / 86400.0));
                if (mech_unconverged) {
                    geomech.keepUnconvergedMech("PostSolve");
                }
                return;
            }
            ++postsolve_cuts_this_step_;
            ++postsolve_cuts_total_;
            OpmLog::warning(fmt::format("PostSolve: {} - cutting dt {:.4g} days "
                                        "(cut {} this step, {} in total)",
                                        what, timer.currentStepLength() / 86400.0,
                                        postsolve_cuts_this_step_, postsolve_cuts_total_));
            OPM_THROW_NOLOG(NumericalProblem, "PostSolve " + what + ": dt cut requested");
        }

        //! An unconverged mechanics solve inside a step cuts the step: the fracture
        //! and the next flow iterate would otherwise act on a stale displacement.
        void solveGeomechanicsInStep_()
        {
            if (!this->simulator_.problem().geoMechModel().solveGeomechanics().converged) {
                OPM_THROW_NOLOG(NumericalProblem, "mechanical linear solve did not converge");
            }
        }

        // A step that grew more than solver.area_burst_growth is cut once. If the
        // retry grows at least area_burst_ratio as much, growth does not scale with
        // dt (a burst): accept it and let the area dt controller hold dt.
        void areaBurstTest_(const SimulatorTimerInterface& timer, const PropertyTree& prm)
        {
            auto& fractures = this->simulator_.problem().geoMechModel().fractureModel();
            const double growth =
                this->simulator_.vanguard().grid().comm().max(fractures.maxRelativeStepGrowth());
            const double limit = prm.get<double>("fractureparam.solver.area_burst_growth", 1.0);
            if (growth <= limit) {
                this->burst_attempt_valid_ = false;
                return;
            }
            const double t0 = timer.simulationTimeElapsed();
            const double dt = timer.currentStepLength();
            const bool retry = this->burst_attempt_valid_ && std::abs(this->burst_attempt_time_ - t0) < 1.0
                && dt < this->burst_attempt_dt_;
            const double ratio = prm.get<double>("fractureparam.solver.area_burst_ratio", 0.7);
            const double dt_min = prm.get<double>("fractureparam.solver.area_dt_min", 0.1) * 86400.0;
            if (retry && growth >= ratio * this->burst_attempt_growth_) {
                OpmLog::info(fmt::format("Fracture burst: relative area growth {:.3g} at dt {:.3g} d "
                                         "vs {:.3g} at {:.3g} d; accepting", growth, dt / 86400.0,
                                         this->burst_attempt_growth_, this->burst_attempt_dt_ / 86400.0));
                fractures.markBurstStep();
                this->burst_attempt_valid_ = false;
            } else if (dt <= dt_min) {
                OpmLog::warning(fmt::format("Fracture area growth {:.3g} at minimum dt; accepting",
                                            growth));
                this->burst_attempt_valid_ = false;
            } else {
                this->burst_attempt_valid_ = true;
                this->burst_attempt_time_ = t0;
                this->burst_attempt_dt_ = dt;
                this->burst_attempt_growth_ = growth;
                OpmLog::info(fmt::format("Fracture area growth {:.3g} in one step: cutting dt "
                                         "to test for a burst", growth));
                OPM_THROW_NOLOG(NumericalProblem, "fracture area burst test: dt cut");
            }
        }

        template <class NonlinearSolverType>
        SimulatorReportSingle nonlinearIterationSeqMechFrac(const SimulatorTimerInterface& timer,
                                            NonlinearSolverType& nonlinear_solver){
            const PropertyTree& prm = this->simulator_.problem().getGeoMechParam();
            // The parent iteration advances the problem's iteration context, so
            // capture the current outer iteration number up front.
            const int iteration = this->simulator_.problem().iterationContext().iteration();
            if (iteration == 0) {
                this->topology_pending_counter_ = 0;
                this->topology_cooldown_counter_ = 0;
                // First outer iteration of a step always solves mechanics.
                this->last_coupling_composite_norm_ = std::numeric_limits<double>::max();
                this->mech_solves_this_step_ = 0;
                this->growth_rounds_this_step_ = 0;
                this->reconverge_flow_pending_ = false;
            }
            bool implicit_flow = prm.get<bool>("solver.implicit_flow");
            SimulatorReportSingle report;
            {
                std::stringstream os;
                os << "Geomech nonlinearIterationSeqMechFrac with mechanical and fracture solve: " << iteration << std::endl;
                report = Parent::nonlinearIteration(timer, nonlinear_solver);
                os << "Flow solve report converged: " << report.converged;
                OpmLog::info(os.str());
                const int cnvAfter = prm.get<int>("solver.cnv_report_after", -1);
                if (!report.converged && cnvAfter >= 0 && iteration >= cnvAfter) {
                    this->cnvReport_(timer.currentStepLength());
                }
            }
            if (this->reconverge_flow_pending_) {
                if (report.converged) {
                    this->reconverge_flow_pending_ = false;
                    OpmLog::info("Flow re-converged with the accepted fracture coupling");
                }
                return report;
            }
            this->flow_state_modified_by_setup_ = false;
            bool do_mech = true;
            bool do_fracture = true;
            if(implicit_flow){
                do_mech = report.converged;
                do_fracture = report.converged;
                int mech_max_it = prm.get<int>("solver.max_mech_it",10);
                if(iteration >= mech_max_it){
                    do_mech = false;
                }
                int frac_max_it = prm.get<int>("solver.max_frac_it",10);
                if(iteration >= frac_max_it){
                    do_fracture = false;
                }
            }

            // Mech-skip (opt-in): skip the mechanics solve when the previous outer
            // iteration's fracture->well coupling change was below threshold; the well
            // flow is the only path by which the fracture affects mechanics. A purely
            // thermal stress transient is not detected: keep the threshold conservative.
            const double mech_skip_threshold =
                prm.get<double>("solver.mech_skip_coupling_threshold", 0.0);
            // Opt-in per-step cap (default 0 = unlimited = legacy behavior): once this
            // many mechanics solves have been performed within the current timestep,
            // further outer iterations reuse the stress and only re-solve the
            // fracture. The next timestep always starts with a fresh mech solve, so
            // the stress lags at most one step.
            const int max_mech_solves_per_step =
                prm.get<int>("solver.max_mech_solves_per_step", 0);
            const bool mech_cap_reached = (max_mech_solves_per_step > 0)
                && (this->mech_solves_this_step_ >= max_mech_solves_per_step);
            const bool mech_skippable = ((mech_skip_threshold > 0.0) && (iteration > 0)
                && (this->last_coupling_composite_norm_ < mech_skip_threshold))
                || mech_cap_reached;
            if(do_mech || do_fracture){
                if (mech_skippable) {
                    ++this->mech_solves_skipped_;
                    if (mech_cap_reached) {
                        OpmLog::info("Skipping mechanics solve (per-step cap "
                                     + std::to_string(max_mech_solves_per_step)
                                     + " reached); reusing stress. "
                                     + "mech solves performed/skipped: "
                                     + std::to_string(this->mech_solves_performed_) + "/"
                                     + std::to_string(this->mech_solves_skipped_));
                    } else {
                        OpmLog::info("Skipping mechanics solve (prev coupling change "
                                     + std::to_string(this->last_coupling_composite_norm_) + " < "
                                     + std::to_string(mech_skip_threshold) + "); reusing stress. "
                                     + "mech solves performed/skipped: "
                                     + std::to_string(this->mech_solves_performed_) + "/"
                                     + std::to_string(this->mech_solves_skipped_));
                    }
                } else {
                    OpmLog::info("Solve Geomechanics:");
                    this->solveGeomechanicsInStep_();
                    ++this->mech_solves_performed_;
                    ++this->mech_solves_this_step_;
                }
            }
            // hasFractures() only says the deck has FRAC; a deck with no WSEED
            // has no fracture model, and then this whole block is a no-op.
            bool have_fracture = this->simulator_.problem().hasFractures()
                && this->simulator_.problem().fractureHost().fractureModelActive();
            if(do_fracture && this->simulator_.problem().hasFractures()){
                this->fractureOuterBlock(report, timer, nonlinear_solver);
                // fractureOuterBlock may have created the fracture model.
                have_fracture = this->simulator_.problem().fractureHost().fractureModelActive();
                if (have_fracture)
                    this->simulator_.problem().geoMechModel().fractureModel()
                        .writeIterationSnapshots(timer.currentStepNum(), iteration, "outer");

                // Opt-in growth sub-iterations (default 0 = off): during fracture
                // establishment the coupling legitimately changes every round, so
                // iterate flow+mech+fracture here, inside one outer Newton
                // iteration, instead of burning the flow Newton budget (whose
                // exhaustion chops dt, which cannot help: the required growth is
                // a ratio per solve, not per unit time).
                const int max_growth_it = prm.get<int>("solver.max_growth_iterations", 0);
                // Growth-driven switch (opt-in): keep iterating only while a
                // fracture is growing "faster than the timestep" — i.e. it hit
                // its per-solve growth cap (finite maxFlowTimeStep). When growth
                // is small the lagged (PostSolve-style) coupling of this round is
                // accepted, which is what PostSolve does on every step; the
                // sequential-implicit rounds are spent only where they matter.
                const bool growth_switch = prm.get<bool>("solver.growth_driven_switch", false);
                auto fracture_at_growth_cap = [&]() {
                    if (!have_fracture)
                        return false;
                    return this->simulator_.problem().geoMechModel().fractureModel()
                        .template maxFlowTimeStep<TypeTag, Simulator>(this->simulator_)
                        < std::numeric_limits<double>::max();
                };
                // growth_stop=criterion: accept once the last fracture solve stopped on
                // the front criterion and changed the area by less than growth_stop_tol.
                const std::string growth_stop = prm.get<std::string>("solver.growth_stop", "cap");
                if (growth_stop != "cap" && growth_stop != "criterion") {
                    OPM_THROW(std::runtime_error,
                              "solver.growth_stop must be 'cap' or 'criterion', got '" + growth_stop + "'");
                }
                const bool stop_on_criterion = (growth_stop == "criterion");
                const double area_dt_target = prm.get<double>("fractureparam.solver.area_dt_target", 0.0);
                if (area_dt_target > 0.0 && growth_switch && !stop_on_criterion) {
                    OPM_THROW(std::runtime_error,
                              "fractureparam.solver.area_dt_target replaces the dt_limit signal that "
                              "growth_driven_switch reads; use it with solver.growth_stop=criterion");
                }
                auto accept_lagged = [&]() {
                    if (!stop_on_criterion)
                        return growth_switch && !fracture_at_growth_cap();
                    if (!have_fracture)
                        return true;
                    const double tol = prm.get<double>("solver.growth_stop_tol", 0.01);
                    const int settled = this->simulator_.problem().geoMechModel().fractureModel()
                        .growthSettled(tol) ? 1 : 0;
                    return this->simulator_.vanguard().grid().comm().min(settled) == 1;
                };
                const std::string accept_msg = stop_on_criterion
                    ? "Fracture growth settled (growth_stop=criterion): accepting the coupling"
                    : "Fracture coupling change accepted lagged (growth_driven_switch: "
                      "no fracture at its growth cap this round)";
                if (!report.converged && accept_lagged()
                    && !this->simulator_.problem().embeddedHoldOuterLoop()) {
                    OpmLog::info(accept_msg);
                    report.converged = true;
                }
                while (max_growth_it > 0 && implicit_flow && !report.converged
                       && this->growth_rounds_this_step_ < max_growth_it) {
                    const int growth_round = ++this->growth_rounds_this_step_;
                    // Re-solve flow to convergence without advancing the outer
                    // Newton counter; after a connection update this needs
                    // several iterations, exactly like a fresh timestep.
                    SimulatorReportSingle flow_report;
                    bool flow_ok = false;
                    {
                        const SetupIterationContextGuard guard{this->simulator_.problem()};
                        const int max_flow_it =
                            prm.get<int>("solver.growth_flow_iterations", 12);
                        for (int fit = 0; fit < max_flow_it; ++fit) {
                            flow_report = Parent::nonlinearIteration(timer, nonlinear_solver);
                            report += flow_report;
                            if (flow_report.converged) {
                                flow_ok = true;
                                break;
                            }
                        }
                    }
                    if (!flow_ok) {
                        // genuine flow trouble: hand back to the outer Newton loop
                        report.converged = false;
                        OpmLog::info("Fracture growth sub-iteration "
                                     + std::to_string(growth_round)
                                     + ": flow did not reconverge, returning to outer loop");
                        break;
                    }
                    const bool growth_mech_cap_reached = (max_mech_solves_per_step > 0)
                        && (this->mech_solves_this_step_ >= max_mech_solves_per_step);
                    if (growth_mech_cap_reached) {
                        ++this->mech_solves_skipped_;
                    } else {
                        this->solveGeomechanicsInStep_();
                        ++this->mech_solves_performed_;
                        ++this->mech_solves_this_step_;
                    }
                    SimulatorReportSingle round_report = flow_report;
                    this->fractureOuterBlock(round_report, timer, nonlinear_solver);
                    if (have_fracture)
                        this->simulator_.problem().geoMechModel().fractureModel()
                            .writeIterationSnapshots(timer.currentStepNum(), 1000 + growth_round, "growth");
                    report.converged = round_report.converged;
                    if (!report.converged && accept_lagged()
                    && !this->simulator_.problem().embeddedHoldOuterLoop()) {
                        OpmLog::info(stop_on_criterion
                                     ? accept_msg
                                     : "Fracture growth stopped; accepting lagged coupling "
                                       "(growth_driven_switch)");
                        report.converged = true;
                    }
                    OpmLog::info("Fracture growth sub-iteration "
                                 + std::to_string(growth_round) + "/"
                                 + std::to_string(max_growth_it)
                                 + (round_report.converged ? ": coupling settled"
                                                           : ": still growing"));
                }
                if (have_fracture)
                    this->simulator_.problem().geoMechModel().fractureModel()
                        .setStepGrowthRounds(this->growth_rounds_this_step_);
                // Per-step growth guard (opt-in): a fracture that grew more than
                // allowed within this step propagated on a pressure the flow had
                // not yet responded to. Raised here, inside the retry scope, so
                // the timestepper chops dt and re-solves from the checkpoint.
                // Unconverged-fracture dt cut (opt-in): the conservative gates
                // rightly refuse to grow off an unconverged contact solve, but
                // refusing forever SUPPRESSES growth. Cut the step instead so
                // the retry can converge and grow legitimately; at the floor,
                // accept with a warning (same pattern as the growth guard).
                if (report.converged && have_fracture
                    && prm.get<bool>("solver.unconverged_fracture_dt_cut", false)
                    && this->simulator_.problem().geoMechModel()
                           .fractureModel().anyLastSolveUnconverged()) {
                    const double floor_dt =
                        prm.get<double>("solver.area_growth_guard_min_dt", 0.05) * 86400.0;
                    if (timer.currentStepLength() <= floor_dt) {
                        OpmLog::warning("Fracture solve unconverged at minimum dt - "
                                        "accepting the step");
                    } else {
                        OpmLog::warning("Fracture solve unconverged - cutting the "
                                        "timestep to let contact converge before growth");
                        OPM_THROW_NOLOG(NumericalProblem,
                                        "fracture solve unconverged: dt cut requested");
                    }
                }
                if (report.converged && have_fracture) {
                    const std::string violation = this->simulator_.problem()
                        .geoMechModel().fractureModel().growthGuardViolation();
                    const int any_violation =
                        this->simulator_.vanguard().grid().comm().max(violation.empty() ? 0 : 1);
                    if (any_violation) {
                        // Growth-per-solve is a ratio independent of dt, so on decks
                        // where any step would burst (e.g. pressure-controlled onset)
                        // rejection alone cascades dt to the floor without ever
                        // passing. At/below the guard's own dt floor, accept the
                        // oversized step with a warning instead.
                        const double guard_min_dt =
                            prm.get<double>("solver.area_growth_guard_min_dt", 0.05) * 86400.0;
                        if (timer.currentStepLength() <= guard_min_dt) {
                            OpmLog::warning("Fracture growth guard: accepting oversized growth "
                                            "at minimum dt ("
                                            + (violation.empty() ? std::string("violation on another rank")
                                                                 : violation) + ")");
                        } else {
                            OpmLog::warning("Fracture growth guard: "
                                            + (violation.empty() ? std::string("violation on another rank")
                                                                 : violation));
                            OPM_THROW_NOLOG(NumericalProblem, "fracture growth guard: " + violation);
                        }
                    }
                }
                if (report.converged && have_fracture && area_dt_target > 0.0) {
                    this->areaBurstTest_(timer, prm);
                }
            }

            // Never end a step on the unconverged iterate left by the legacy setup iteration.
            if (report.converged && this->flow_state_modified_by_setup_) {
                OpmLog::info("Fracture coupling accepted after a connection update; "
                             "re-converging flow before ending the step");
                report.converged = false;
                this->reconverge_flow_pending_ = true;
            }

            return report;

        }

        template <class NonlinearSolverType>
        SimulatorReportSingle nonlinearIterationSeqMech(const SimulatorTimerInterface& timer,
                                            NonlinearSolverType& nonlinear_solver){
            const PropertyTree& prm = this->simulator_.problem().getGeoMechParam();
            const int iteration = this->simulator_.problem().iterationContext().iteration();
            bool implicit_flow = prm.get<bool>("solver.implicit_flow");
            SimulatorReportSingle report;
            if(implicit_flow){
                // Never implemented; assert(false) meant a release build walked
                // straight into undefined behaviour instead of saying so.
                OPM_THROW(std::runtime_error,
                          "solver.method=SeqMech with solver.implicit_flow=true is not "
                          "implemented - use SeqMechFrac, PostSolve, or set implicit_flow=false");
            }else{
                report = Parent::nonlinearIteration(timer, nonlinear_solver);
            }
            int mech_max_it = prm.get<int>("solver.max_mech_it");
            if(iteration < mech_max_it){
                this->solveGeomechanicsInStep_();
                OpmLog::debug("Geomech nonlinearIteration with mechanical solve:");
                // TODO check convergence properly
                report.converged = false;
            }
            return report;

        }

    private:
        // Diagnostic: the three degrees of freedom with the largest oil-equation CNV
        // (dt B |R| / pv) and their state; aux cells are those at or above numGridDof.
        void cnvReport_(const double dt) const
        {
            using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
            using Indices = GetPropType<TypeTag, Properties::Indices>;
            const auto& model = this->simulator_.model();
            const auto& residual = model.linearizer().residual();
            const auto nGrid = model.numGridDof();
            const auto nTotal = model.numTotalDof();
            const auto oil = FluidSystem::oilPhaseIdx;
            if (!FluidSystem::phaseIsActive(oil)) {
                return;
            }
            const unsigned oilComp = FluidSystem::canonicalToActiveCompIdx(
                FluidSystem::solventComponentIndex(oil));
            std::vector<std::pair<double, unsigned>> worst;
            for (unsigned dof = 0; dof < nTotal; ++dof) {
                const auto& iq = model.intensiveQuantities(dof, 0);
                const double pv = getValue(iq.porosity()) * model.dofTotalVolume(dof);
                if (!(pv > 0.0)) {
                    continue;
                }
                const double B = 1.0 / getValue(iq.fluidState().invB(oil));
                worst.emplace_back(dt * B * std::abs(residual[dof][oilComp]) / pv, dof);
            }
            const auto k = std::min<std::size_t>(3, worst.size());
            std::partial_sort(worst.begin(), worst.begin() + k, worst.end(), std::greater<>());
            const auto& cartMapper = this->simulator_.vanguard().cartesianIndexMapper();
            for (std::size_t i = 0; i < k; ++i) {
                const auto dof = worst[i].second;
                const auto& iq = model.intensiveQuantities(dof, 0);
                const auto& fs = iq.fluidState();
                std::string where = fmt::format("aux dof {}", dof);
                if (dof < nGrid) {
                    std::array<int, 3> ijk{};
                    cartMapper.cartesianCoordinate(dof, ijk);
                    where = fmt::format("cell {} ({},{},{})", dof, ijk[0] + 1, ijk[1] + 1, ijk[2] + 1);
                }
                std::string res;
                for (unsigned eq = 0; eq < Indices::numEq; ++eq) {
                    res += fmt::format(" {:.3e}", residual[dof][eq]);
                }
                const auto sat = [&](unsigned ph) {
                    return FluidSystem::phaseIsActive(ph) ? getValue(fs.saturation(ph)) : 0.0;
                };
                OpmLog::info(fmt::format(
                    "CNV-REPORT {}: {} pv {:.4g} m3  CNV(O) {:.3e}  p {:.3f} bar  Sw {:.6f} So {:.6f} "
                    "Sg {:.6f}  T {:.2f} K  Rs {:.4g}  meaning {}  R[eq]{}",
                    i, where, getValue(iq.porosity()) * model.dofTotalVolume(dof), worst[i].first,
                    getValue(fs.pressure(oil)) / 1e5, sat(FluidSystem::waterPhaseIdx), sat(oil),
                    sat(FluidSystem::gasPhaseIdx), getValue(fs.temperature(0)), getValue(fs.Rs()),
                    static_cast<int>(model.solution(0)[dof].primaryVarsMeaningGas()), res));
            }
        }

        double postsolve_cut_step_start_{-1.0};
        int postsolve_cuts_this_step_{0};
        int postsolve_cuts_total_{0};
        std::map<std::string, int> localSwitches_{}; // per well, this step attempt
    };
}
