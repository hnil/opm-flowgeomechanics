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

#ifndef OPM_FRACTURE_MECH_HOST_HPP
#define OPM_FRACTURE_MECH_HOST_HPP

// Fracture-driving host, extracted verbatim from the VEM GeoMechModel so
// that any mechanics backend (VEM, TPSA, ...) can own and drive the same
// fracture machinery.  Everything the fracture solve needs it reaches via
// simulator.problem(); the host itself only owns the FractureModel.

#include <opm/common/OpmLog/OpmLog.hpp>
#include <opm/common/TimingMacros.hpp>

#include <opm/geomech/FractureModel.hpp>

#include <opm/simulators/utils/DeferredLoggingErrorHelpers.hpp>
#include <opm/simulators/wells/RuntimePerforation.hpp>

#include <sys/resource.h>

#include <array>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace Opm{
// Peak resident set size of this process (ru_maxrss is bytes on macOS, KiB on Linux).
inline long peakRssMb()
{
    rusage ru {};
    getrusage(RUSAGE_SELF, &ru);
#ifdef __APPLE__
    return ru.ru_maxrss / (1024 * 1024);
#else
    return ru.ru_maxrss / 1024;
#endif
}

    template<typename TypeTag>
    class FractureMechHost
    {
        using Simulator = GetPropType<TypeTag, Properties::Simulator>;

    public:
        explicit FractureMechHost(Simulator& simulator)
            : simulator_(simulator)
        {}

        //! Called at the start of each time step.
        void beginTimeStep(){
            solves_this_step_ = 0;
            if(fracturemodel_){
                fracturemodel_->moveForwardInTime(simulator_.timeStepSize());
            }
        }

        //! Loading makes the model as solveFractures would and fills in the saved state,
        //! so no seed is created anew and the fractures keep their mesh.
        template <class Serializer>
        void serializeOp(Serializer& serializer)
        {
            bool has_model = fracturemodel_ != nullptr;
            serializer(has_model);
            serializer(include_fracture_contributions_);
            serializer(model_creation_step_);
            if (!has_model) {
                return;
            }
            if (!serializer.isSerializing()) {
                Opm::PropertyTree param = simulator_.problem().getFractureParam();
                param.put("outputdir", Parameters::Get<Parameters::OutputDir>());
                param.put("casename", simulator_.vanguard().caseName());
                fracturemodel_ = std::make_unique<FractureModel>(simulator_.vanguard().grid(),
                                                                 std::vector<Opm::Well>{},
                                                                 param);
            }
            if (!serializer.isSerializing()) {
                attachMechGrid_();
            }
            fracturemodel_->serializeWells(serializer);
            if (!serializer.isSerializing()) {
                const LgrLookup lookup(simulator_.vanguard().eclState().getLgrs(),
                                       simulator_.vanguard().cartesianDimensions());
                fracturemodel_->addFractures(simulator_.vanguard().schedule()[model_creation_step_], &lookup);
            }
            fracturemodel_->serializeFractures(serializer);
        }

        //! Whether the fracture model adds contributions to disp/strain/
        //! stress output (include_fracture_contributions parameter; set when
        //! the fracture model is created).
        bool includeFractureContributions() const{
            return include_fracture_contributions_;
        }

        //! Raw access for output-side null checks; may be null before the
        //! first fracture solve.
        const FractureModel* fractureModelPtr() const{
            return fracturemodel_.get();
        }

       void solveFractures(){
            OPM_TIMEBLOCK(solveFractures);
            OPM_BEGIN_PARALLEL_TRY_CATCH();
            int reportStepIdx = simulator_.episodeIndex();
            const auto& schedule =  this->simulator_.vanguard().schedule();
            int end_step = schedule.size() - 1;
            bool no_seeds = schedule[end_step].wseed().empty();
            const auto& prm = this->simulator_.problem().getFractureParam();
            int verbosity = prm.get("fractureparam.verbosity",1);
            if (simulator_.gridView().comm().rank() == 0) {
                std::stringstream os;
                if (!no_seeds) {
                    if(verbosity > 1){
                        os << "Fracture seeds found, on this step " << std::endl;
                    }
                } else {
                    if(verbosity > 1){
                        os << "No fracture seeds found, on this step " << std::endl;
                    }
                }
                if (fracturemodel_ && (verbosity > 1)) {
                    os << "Fracture model already initialized, solving fractures using previous "
                          "fractures"
                       << std::endl;
                }
                OpmLog::info(os.str());
            }
            if(!no_seeds && !fracturemodel_){
                    if(simulator_.gridView().comm().rank() == 0 && verbosity > 1){
                        std::stringstream os;
                        os << "Fracture model not initialized, initializing now. report step" <<  reportStepIdx << std::endl;
                        OpmLog::info(os.str());
                    }
                    const auto& problem = simulator_.problem();
                    //NB could probably be moved to some initialization
                    // let fracture contain all wells
                    Opm::PropertyTree param = problem.getFractureParam();
                    include_fracture_contributions_ = param.get<bool>("include_fracture_contributions");
                    model_creation_step_ = end_step;
                    // take all wells and perforations
                    const std::vector<Opm::Well>& wells = problem.wellModel().getLocalWells(end_step);
                    const auto& grid = simulator_.vanguard().grid();
                    std::string outputDir = Parameters::Get<Parameters::OutputDir>();
                    std::string caseName  = simulator_.vanguard().caseName();
                    param.put("outputdir", outputDir);
                    param.put("casename", caseName);


                    // LGR-aware connection-to-cell resolution: COMPDATL
                    // connections carry LGR-local global indices which must
                    // be mapped through the vanguard's LGR machinery, not the
                    // level-zero Cartesian mapper.
                    const LgrLookup lgrs(simulator_.vanguard().eclState().getLgrs(),
                                         simulator_.vanguard().cartesianDimensions());
                    FractureModel::ConnCellResolver connCellResolver =
                        [this, lgrs](const Opm::Well&, const Opm::Connection& conn) -> int {
                            if (conn.get_lgr_level() > 0) {
                                const auto tag = lgrs.name(conn.get_lgr_level());
                                return simulator_.vanguard().compressedIndexForInteriorLGR(tag, conn);
                            }
                            return simulator_.vanguard().compressedIndexForInterior(conn.global_index());
                        };
                    try{
                        fracturemodel_ = std::make_unique<FractureModel>(grid,
                                                                     wells,
                                                                     param,
                                                                     connCellResolver
                        );
                    }catch (...){
                       fracturemodel_ = nullptr;
                       OPM_THROW(std::runtime_error,"Error in initialising fracture model");
                    }
                    // not to get the reservoir properties along the well before initialising the well
                    // most important stress
                    fracturemodel_->updateReservoirWellProperties<TypeTag,Simulator>(simulator_);
                    // add fractures along the wells
                    fracturemodel_->addFractures(
                        schedule[end_step],
                        &lgrs);

                    attachMechGrid_();
                    fracturemodel_->updateFractureReservoirCells(grid);
                    fracturemodel_->initReservoirProperties<TypeTag,Simulator>(simulator_);
                    fracturemodel_->updateReservoirAndWellProperties<TypeTag,Simulator>(simulator_);
                    fracturemodel_->updateActive(schedule[reportStepIdx].wseed);
                    fracturemodel_->initFractureStates();
                    this->writeFractureSolutionFirst();
            }
            // get reservoir properties on fractures
            // simulator need

            if(fracturemodel_ && !schedule[reportStepIdx].wseed().empty()){
                const auto& current_wseed = schedule[reportStepIdx].wseed;
                if(simulator_.gridView().comm().rank() == 0){
                    if(verbosity > 1){
                        std::ostringstream os;
                        os << "Frac modelfound, updating reservoir properties and solving fractures";
                        OpmLog::info(os.str());
                    }
                }
                fracturemodel_->updateReservoirAndWellProperties<TypeTag,Simulator>(simulator_);// set all fractures active if well is active
                fracturemodel_->updateActive(current_wseed);//only set fracture active if seed is active
                fracturemodel_->solve<TypeTag, Simulator>(simulator_);
                ++solves_this_step_;
                if (prm.template get<std::string>("solver.end_of_step_fracture", "always") != "always") {
                    fracturemodel_->drivingStateChange<TypeTag, Simulator>(simulator_, /*record*/ true);
                }
                if(simulator_.gridView().comm().rank() == 0){
                    const auto& last_stats = fracturemodel_->lastSolveStats();
                    const auto& total_stats = fracturemodel_->totalSolveStats();
                    std::ostringstream os;
                    os << "Fracture solve stats: fractures_solved=" << last_stats.fractures_solved
                       << " (total " << total_stats.fractures_solved << ")"
                       << ", nonlinear_iterations=" << last_stats.nonlinear_iterations
                       << " (total " << total_stats.nonlinear_iterations << ")"
                       << ", linear_solves=" << last_stats.linear_solves
                       << " (total " << total_stats.linear_solves << ")"
                       << ", linear_iterations=" << last_stats.linear_iterations
                       << " (total " << total_stats.linear_iterations << ")"
                       << ", closed_cell_toggles=" << last_stats.closed_cell_toggles
                       << " (total " << total_stats.closed_cell_toggles << ")"
                       << ", linear_solve_failures=" << last_stats.linear_solve_failures
                       << " (total " << total_stats.linear_solve_failures << ")"
                       << ", ladder_rescues=" << last_stats.ladder_rescues
                       << " (total " << total_stats.ladder_rescues << ")"
                       << ", mech_factorizations=" << last_stats.mech_factorizations
                       << " (total " << total_stats.mech_factorizations << ")"
                       << ", mech_factor_s=" << last_stats.mech_factor_seconds
                       << " (total " << total_stats.mech_factor_seconds << ")"
                       << ", krylov_s=" << last_stats.linear_solve_seconds
                       << " (total " << total_stats.linear_solve_seconds << ")"
                       << ", precond_apply_s=" << last_stats.precond_apply_seconds
                       << " (total " << total_stats.precond_apply_seconds << ")"
                       << ", solve_time_s=" << last_stats.solve_time_seconds
                       << " (total " << total_stats.solve_time_seconds << ")"
                       << ", converged=" << (last_stats.converged ? "true" : "false")
                       << ", peak_rss_mb=" << peakRssMb();
                    OpmLog::info(os.str());
                }
            }else{
                if(simulator_.gridView().comm().rank() == 0){
                    std::ostringstream os;
                    os << "Fracture model not initialized, not solving fractures";
                    OpmLog::info(os.str());
                }
            }
                // copy from apply action
            OPM_END_PARALLEL_TRY_CATCH("Solving fracture failed: ", simulator_.vanguard().grid().comm());
       }


        void writeFractureSolutionFirst(){
            const auto& problem = simulator_.problem();
            if(problem.hasFractures() && fracturemodel_){
                // write first solution in standard format
                // this may ad some extra output of static variables
                    // hack to get correct number of fracture output
                    setFractureOutputFields_();
                    fracturemodel_->writemulti(0.0);
            }
        }

        void writeFractureSolution(){
            const auto& problem = simulator_.problem();
            if(problem.hasFractures() && fracturemodel_){
                // write first solution in standard format
                // this may ad some extra output of static variables
                double time = simulator_.time();
                setFractureOutputFields_();
                fracturemodel_->writemulti(time);
            }

        }


        std::vector<RuntimePerforation> getExtraWellIndices(const std::string& wellname){
            if(fracturemodel_){
                return fracturemodel_->getExtraWellIndices(wellname);
            }else{
                return std::vector<RuntimePerforation>();
            }
        }

        std::vector<RuntimePerforation> getFlowWellIndices(const std::string& wellname){
            return fracturemodel_ ? fracturemodel_->getFlowWellIndices(wellname)
                                  : std::vector<RuntimePerforation>();
        }

        bool fractureModelActive() const{
            if(!fracturemodel_){
                return false;
            }else{
                return true;
            }
        }

      void updateFilterCakePropertiesOnFractures(){
        if(this->fractureModelActive()){
          fracturemodel_->updateFilterCakeProperties<TypeTag,Simulator>(simulator_);
        }
      }

      FractureModel& fractureModel() {
            assert(fracturemodel_);
            return *fracturemodel_;
      }
      const FractureModel& fractureModel() const{
            if(!fracturemodel_){
                OpmLog::error("Fracture model not initialized, returning nullptr");
                throw std::runtime_error("Fracture model not initialized");
            }
            return *fracturemodel_;
        }
        void resetFractureModel(){
            if(fracturemodel_){
                fracturemodel_->resetFractures<TypeTag, Simulator>(simulator_);
            }
        }

        //! Fracture solves since the start of the current time step.
        int solvesThisStep() const { return solves_this_step_; }

    private:
        //! Flow state of each fracture's reservoir cells and, for embedded fractures, of its aux cells, for the VTU.
        void setFractureOutputFields_()
        {
            using FluidSystem = GetPropType<TypeTag, Properties::FluidSystem>;
            const auto& problem = simulator_.problem();
            const auto& model = simulator_.model();
            const auto numFlowCells = simulator_.gridView().size(0);
            const double nan = std::numeric_limits<double>::quiet_NaN();
            const std::array<std::pair<unsigned, const char*>, 3> sat {{
                {FluidSystem::waterPhaseIdx, "ReservoirSw"},
                {FluidSystem::oilPhaseIdx, "ReservoirSo"},
                {FluidSystem::gasPhaseIdx, "ReservoirSg"}}};
            std::size_t fidx = 0;
            for (auto& wellFractures : fracturemodel_->wellFractures()) {
                for (auto& fracture : wellFractures) {
                    std::map<std::string, std::vector<double>> fields;
                    const auto& cells = fracture.reservoirCells();
                    auto& temp = fields["ReservoirTemperature"];
                    temp.assign(cells.size(), nan);
                    for (const auto& [phase, name] : sat) {
                        if (FluidSystem::phaseIsActive(phase)) {
                            fields[name].assign(cells.size(), nan);
                        }
                    }
                    for (std::size_t i = 0; i < cells.size(); ++i) {
                        if (cells[i] < 0 || cells[i] >= numFlowCells) {
                            continue;
                        }
                        const auto& fs = model.intensiveQuantities(cells[i], /*timeIdx*/ 0).fluidState();
                        temp[i] = getValue(fs.temperature(0));
                        for (const auto& [phase, name] : sat) {
                            if (FluidSystem::phaseIsActive(phase)) {
                                fields[name][i] = getValue(fs.saturation(phase));
                            }
                        }
                    }
#if HAVE_GEOMECH_EMBEDDED
                    if constexpr (requires { problem.fractureAuxCells(); }) {
                        if (const auto* aux = problem.fractureAuxCells(); aux != nullptr && aux->numActive() > 0) {
                            fields.merge(aux->cellOutputFields(fidx));
                        }
                    }
#endif
                    ++fidx;
                    fracture.setExtraOutputFields(std::move(fields));
                }
            }
        }

        Simulator& simulator_;
        int solves_this_step_{0};
        bool include_fracture_contributions_{false};

        // Opt-in (reservoir.mech_cells_beyond_flow): fracture cells outside the flow grid
        // take stress from the separate mechanics grid instead of a closing wall.
        void attachMechGrid_()
        {
            if (!simulator_.problem().getFractureParam().template get<bool>(
                    "reservoir.mech_cells_beyond_flow", false)) {
                return;
            }
            if constexpr (requires { simulator_.problem().geoMechModel().mechContext(); }) {
                const auto* ctx = simulator_.problem().geoMechModel().mechContext();
                if (ctx == nullptr) {
                    return;
                }
                if (simulator_.gridView().comm().size() > 1) {
                    OpmLog::warning("reservoir.mech_cells_beyond_flow is serial only; ignored");
                    return;
                }
                fracturemodel_->setMechGrid(ctx->grid());
                OpmLog::info("Fracture cells outside the flow grid take stress from the mechanics grid");
            }
        }
        int model_creation_step_{0};
        std::unique_ptr<FractureModel> fracturemodel_;
    };
}
#endif
