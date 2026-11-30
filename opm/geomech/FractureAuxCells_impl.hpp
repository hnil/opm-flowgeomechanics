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
#ifndef OPM_FRACTURE_AUX_CELLS_IMPL_HPP
#define OPM_FRACTURE_AUX_CELLS_IMPL_HPP

#include <opm/geomech/FractureModel.hpp>

#include <opm/simulators/utils/NonRetryableError.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>

namespace Opm {

template <class TypeTag>
bool
FractureAuxCells<TypeTag>::bind(const FractureModel& fractures)
{
    if (this->pieceMode_) {
        return this->bindPieces_(fractures);
    }
    const auto previousConnections = this->connections_.size();
    const auto previousActive = this->numActive();

    // The fracture's per-cell arrays need not agree mid-propagation; binding against
    // such a state attaches connections to the wrong DOFs, which is worse than being
    // one solve behind. Keep the previous description and say so.
    for (const auto& wellFractures : fractures.wellFractures()) {
        for (const auto& fracture : wellFractures) {
            const auto n = fracture.numCells();

            std::string bad;
            if (fracture.reservoirCells().size() != n) { bad = "reservoir cells"; }
            else if (fracture.leakOf().size() != n) { bad = "leak-off"; }
            else if (fracture.leakoffMobility().size() != n) { bad = "leak-off mobility"; }
            else if (fracture.reservoirMobility().size() != n) { bad = "mobility"; }
            else if (static_cast<std::size_t>(fracture.fractureWidth().size()) != n) { bad = "width"; }

            if (!bad.empty()) {
                OpmLog::info(fmt::format("Embedded fracture flow: fracture state "
                                         "inconsistent ({} vs {} cells); keeping the "
                                         "previous binding", bad, n));
                return false;
            }
        }
    }

    this->connections_.clear();
    this->slotOf_.clear();
    this->wellPerforations_.clear();
    this->wellCells_.clear();

    // Which slots already held a cell.  A slot that did keeps the state it has solved
    // its way to; only a slot that has just been handed out needs one made up for it.
    const auto wasActive = this->active_;

    // Every slot starts dormant: a rebuilt grid can be smaller, and a stale active slot
    // would keep its volume with no connections.
    std::fill(this->active_.begin(), this->active_.end(), false);
    std::fill(this->bulkVolume_.begin(), this->bulkVolume_.end(), 0.0);

    const auto numGridDof = this->simulator_.model().numGridDof();
    unsigned nextSlot = 0;

    // A slot is claimed once and never moves, so that a cell keeps its unknown from one
    // report step to the next.  Walking the fractures in the order the model holds them
    // is what makes that stable.
    std::vector<std::pair<unsigned, std::size_t>> newLayout;
    std::size_t fractureIdx = 0;
    for (const auto& wellFractures : fractures.wellFractures()) {
        for (const auto& fracture : wellFractures) {
            const auto numCells = fracture.numCells();

            const auto& reservoirCells = fracture.reservoirCells();
            const auto& leakOf = fracture.leakOf();
            const auto& leakMobility = fracture.leakoffMobility();
            const auto& width = fracture.fractureWidth();
            const auto areas = fracture.cellAreas();
            const auto depths = fracture.cellDepths();

            if (nextSlot + numCells > this->capacity_) {
                const auto msg = fmt::format("The fracture cells need more degrees of freedom than "
                                             "were reserved for them: {} in use, {} more wanted, {} "
                                             "reserved. Raise "
                                             "fractureparam.solver.embedded_capacity.",
                                             nextSlot, numCells, this->capacity_);
                if (!this->capacityErrorLogged_) {
                    OpmLog::error(msg);
                    this->capacityErrorLogged_ = true;
                }
                // a smaller time step cannot help, so stop instead of retrying
                throw NonRetryableError(msg);
            }

            const auto firstSlot = nextSlot;

            // A newborn cell fills with the fluid already in the fracture, not the rock's.
            Scalar meanT = -1.0;
            if constexpr (getPropValue<TypeTag, Properties::EnableEnergy>()) {
                if (this->simulator_.problem().getFractureParam().template get<bool>(
                        "solver.embedded_newborn_fracture_temperature", false)) {
                    Scalar sumT = 0.0;
                    int nT = 0;
                    for (std::size_t cell = 0; cell < numCells && firstSlot + cell < wasActive.size(); ++cell) {
                        if (wasActive[firstSlot + cell]) {
                            const auto dof = static_cast<unsigned>(this->localToGlobalDof(firstSlot + cell));
                            sumT += getValue(this->simulator_.model().intensiveQuantities(dof, 0)
                                                 .fluidState().temperature(0));
                            ++nT;
                        }
                    }
                    if (nT > 0) {
                        meanT = sumT / nT;
                    }
                }
            }

            // A newborn cell starts at the fracture's own pressure, shifted to the flow's
            // level by the mean offset over the cells that were already bound.
            const auto& ownPressure = fracture.fracturePressure();
            const bool haveOwn = ownPressure.size() == numCells;
            auto ownAt = [&](const std::size_t cell) {
                const double p = haveOwn ? ownPressure[cell][0] : -1.0;
                return (std::isfinite(p) && p > 0.0) ? static_cast<Scalar>(p) : Scalar{-1};
            };
            Scalar offset = 0.0;
            if (haveOwn) {
                Scalar sum = 0.0;
                int n = 0;
                for (std::size_t cell = 0; cell < numCells && firstSlot + cell < wasActive.size(); ++cell) {
                    const auto slot = firstSlot + cell;
                    if (!wasActive[slot] || ownAt(cell) < 0) {
                        continue;
                    }
                    const auto dof = static_cast<unsigned>(this->localToGlobalDof(slot));
                    const auto& fs = this->simulator_.model().intensiveQuantities(dof, 0).fluidState();
                    sum += getValue(fs.pressure(FluidSystem::waterPhaseIdx)) - ownAt(cell);
                    ++n;
                }
                offset = (n > 0) ? sum / n : Scalar{0};
            }

            for (std::size_t cell = 0; cell < numCells; ++cell) {
                const auto slot = firstSlot + cell;
                this->slotOf_.emplace_back(fractureIdx, cell);
                this->newbornPressure_[slot] = (ownAt(cell) > 0) ? ownAt(cell) + offset : Scalar{-1};
                this->newbornTemperature_[slot] = meanT;
                this->phase_[slot] = fracture.injectedPhaseIdx();

                // The aperture is the volume; below the floor a cell is treated as having
                // the floor's aperture, exactly as the fracture's own pressure solve does,
                // so that a closed cell still has a well-defined -- if tiny -- volume.
                const auto aperture = std::max(static_cast<Scalar>(width[cell][0]), this->minWidth_);

                this->bulkVolume_[slot] = static_cast<Scalar>(areas[cell]) * aperture;
                this->depth_[slot] = static_cast<Scalar>(depths[cell]);

                const auto reservoirCell = reservoirCells[cell];
                if (reservoirCell < 0) {
                    // Outside this rank's grid, or not mapped: the cell exists as an
                    // unknown but exchanges nothing.
                    this->active_[slot] = false;
                    continue;
                }

                this->partner_[slot] = static_cast<unsigned>(reservoirCell);
                this->active_[slot] = true;
                this->wellCells_[fracture.wellInfo().name].push_back(static_cast<int>(this->localToGlobalDof(slot)));

                // leakOf() carries a mobility, which the reservoir's own local residual
                // applies again from the upwind cell.  Divide back out the one the
                // fracture actually used -- which is not reservoirMobility() under
                // solver.leakoff_mobility=upwind -- so the connection is a
                // transmissibility and nothing else.
                const auto trans = this->leakoffTrans_(fracture, cell, leakOf[cell],
                                                       leakMobility[cell]);
                const auto [alphaFrac, alphaRock]
                    = this->wallConduction_(fracture, cell, static_cast<Scalar>(areas[cell]),
                                            static_cast<Scalar>(width[cell][0]));

                this->connections_.push_back({static_cast<unsigned>(this->localToGlobalDof(slot)),
                                              static_cast<unsigned>(reservoirCell),
                                              trans, alphaFrac, alphaRock});
            }

            // Fracture-to-fracture: cubic law over the two half transmissibilities, as in
            // FracturePressureAssemblerAD. Computed from the grid, not the fracture's cache,
            // which can lag a regrid with in-range indices and leave a singular row.
            const auto freshHalfTrans = fracture.currentHalfTrans();

            // Width floor in the cubic law is config.min_width, NOT the (larger) volume
            // floor: flooring aperture^3 there short-circuits the fracture and over-drives
            // the leak-off. Both representations must apply the same law to the same apertures.
            const auto cubicFloor = static_cast<Scalar>(fracture.cubicLawMinWidth());

            for (const auto& [i, j, t1, t2] : freshHalfTrans) {
                const auto slotI = firstSlot + i;
                const auto slotJ = firstSlot + j;

                const auto h1 = std::max(static_cast<Scalar>(width[i][0]), cubicFloor);
                const auto h2 = std::max(static_cast<Scalar>(width[j][0]), cubicFloor);

                const auto invTrans = 12.0 / (h1 * h1 * h1 * t1)
                                    + 12.0 / (h2 * h2 * h2 * t2);

                this->connections_.push_back({static_cast<unsigned>(this->localToGlobalDof(slotI)),
                                              static_cast<unsigned>(this->localToGlobalDof(slotJ)),
                                              static_cast<Scalar>(1.0 / invTrans), 0.0, 0.0});
            }

            // perfinj_ (fracture cell, well index) becomes perforations of the cells' DOFs.
            // The WI either carries over as-is or is estimated as radial flow through a
            // fixed prescribed aperture.
            auto& perfs = this->wellPerforations_[fracture.wellInfo().name];
            for (const auto& [cell, wellIndex] : fracture.wellPerforations()) {
                const auto slot = firstSlot + static_cast<std::size_t>(cell);

                RuntimePerforation perf;
                perf.cell = static_cast<int>(this->localToGlobalDof(slot));
                perf.depth = this->depth_[slot];
                perf.segment = fracture.wellInfo().segment;

                if (this->perfWiMode_ == PerfWiMode::Estimate) {
                    // Radial flow in the fracture plane towards the wellbore:
                    // WI = 2 pi k_f w / ln(r_e/r_w), with the cubic-law
                    // permeability k_f = w^2/12 and r_e from the cell's area.
                    const auto w = this->perfWidth_;
                    const auto re = std::sqrt(static_cast<Scalar>(areas[cell]) / M_PI);
                    const auto lnTerm = std::log(std::max(re / this->perfRw_, Scalar{1.1}));

                    perf.ctf = 2.0 * M_PI * (w * w * w / 12.0) / lnTerm;
                }
                else {
                    perf.ctf = wellIndex;
                }

                perfs.push_back(perf);
            }

            newLayout.emplace_back(firstSlot, numCells);
            nextSlot = firstSlot + numCells;
            ++fractureIdx;
        }
    }

    // A newly handed-out cell gets its partner rock's state at its own depth; an existing
    // slot keeps its state, or the fracture could never hold a pressure of its own.
    // Both time levels: a newborn cell has no history, so accumulation starts from zero.
    auto& solution = this->simulator_.model().solution(/*timeIdx=*/0);
    auto& solutionOld = this->simulator_.model().solution(/*timeIdx=*/1);
    this->newbornDofs_.clear();
    this->remappedOld_.clear();
    this->remappedInventory_.clear();
    const auto initNewborn = [&](const unsigned slot) {
        const auto p = this->newbornPressureMode_ ? this->newbornPressure_[slot] : Scalar{-1};
        this->assignStateFromPartner(solution, slot, /*useCurrentState=*/true, p);
        this->assignStateFromPartner(solutionOld, slot, /*useCurrentState=*/true, p);
        if constexpr (getPropValue<TypeTag, Properties::EnableEnergy>()) {
            if (this->newbornTemperature_[slot] > 0) {
                const auto dof = static_cast<unsigned>(this->localToGlobalDof(slot));
                solution[dof][Indices::temperatureIdx] = this->newbornTemperature_[slot];
                solutionOld[dof][Indices::temperatureIdx] = this->newbornTemperature_[slot];
            }
        }
        this->newbornDofs_.push_back(static_cast<unsigned>(this->localToGlobalDof(slot)));
        // Its old state is its current one, so its old volume is too; otherwise the
        // storage term would read the birth as a volume change and inject mass.
        this->simulator_.model().setDofTotalVolumeOld(
            static_cast<unsigned>(this->localToGlobalDof(slot)), this->bulkVolume_[slot]);
    };
    for (unsigned slot = 0; slot < nextSlot; ++slot) {
        if (this->active_[slot] && !wasActive[slot]) {
            initNewborn(slot);
        }
    }

    // A regrid renumbers the fracture's cells; hand each its geometric predecessor's
    // state rather than whatever its slot held.
    if (this->remapState_) {
        const auto prevNow = solution;
        const auto prevOld = solutionOld;
        std::size_t fIdx = 0;
        std::size_t remapDiagCount = 0, skipInactive = 0, skipNoDonor = 0, skipRange = 0, skipWasInactive = 0;
        for (const auto& wellFractures : fractures.wellFractures()) {
            for (const auto& fracture : wellFractures) {
                const bool known = fIdx < this->boundLayout_.size();
                OpmLog::debug(fmt::format("REMAPDIAG fracture {} remapped={} donor={} cells={} known={}",
                    fIdx, fracture.flowStateRemapped(), fracture.flowStateDonor().size(),
                    newLayout[fIdx].second, known));
                if (known && fracture.flowStateRemapped()
                    && fracture.flowStateDonor().size() == newLayout[fIdx].second) {
                    const auto [oldFirst, oldCells] = this->boundLayout_[fIdx];
                    const auto& donor = fracture.flowStateDonor();
                    for (std::size_t cell = 0; cell < donor.size(); ++cell) {
                        const auto slot = newLayout[fIdx].first + cell;
                        if (!this->active_[slot]) { ++skipInactive; continue; }
                        if (donor[cell] < 0) {
                            // a reused slot with no geometric predecessor would keep a stranger's state
                            if (this->remapInventory() && wasActive[slot]) {
                                initNewborn(static_cast<unsigned>(slot));
                            }
                            ++skipNoDonor;
                            continue;
                        }
                        if (static_cast<std::size_t>(donor[cell]) >= oldCells) { ++skipRange; continue; }
                        if (!wasActive[oldFirst + donor[cell]]) { ++skipWasInactive; continue; }
                        const auto dof = static_cast<unsigned>(this->localToGlobalDof(slot));
                        const auto from = this->localToGlobalDof(oldFirst + donor[cell]);
                        ++remapDiagCount;
                        solution[dof] = prevNow[from];
                        solutionOld[dof] = prevOld[from];
                        this->remappedOld_.emplace_back(dof, prevOld[from]);
                        this->simulator_.model().setDofTotalVolumeOld(dof, this->bulkVolume_[slot]);
                        if (std::find(this->newbornDofs_.begin(), this->newbornDofs_.end(), dof)
                            == this->newbornDofs_.end()) {
                            this->newbornDofs_.push_back(dof);
                        }
                    }
                    const auto& weights = fracture.flowStateWeights();
                    if (this->remapInventory() && weights.size() == donor.size()) {
                        const auto firstTarget = this->remappedInventory_.size();
                        for (std::size_t cell = 0; cell < weights.size(); ++cell) {
                            const auto slot = newLayout[fIdx].first + cell;
                            if (!this->active_[slot]) { continue; }
                            EqVector target(0.0);
                            bool any = false;
                            for (const auto& [from, w] : weights[cell]) {
                                const auto oldSlot = oldFirst + static_cast<std::size_t>(from);
                                if (from < 0 || static_cast<std::size_t>(from) >= oldCells
                                    || oldSlot >= this->slotOldInventory_.size() || !wasActive[oldSlot]) {
                                    continue;
                                }
                                for (unsigned eq = 0; eq < target.size(); ++eq) {
                                    target[eq] += w * this->slotOldInventory_[oldSlot][eq];
                                }
                                any = true;
                            }
                            if (any) {
                                this->remappedInventory_.emplace_back(
                                    static_cast<unsigned>(this->localToGlobalDof(slot)), target);
                            }
                        }
                        // donors the new mesh does not cover (a shrink) spread over the fracture
                        EqVector donorSum(0.0);
                        EqVector targetSum(0.0);
                        for (std::size_t c = 0; c < oldCells; ++c) {
                            const auto oldSlot = oldFirst + c;
                            if (wasActive[oldSlot] && oldSlot < this->slotOldInventory_.size()) {
                                donorSum += this->slotOldInventory_[oldSlot];
                            }
                        }
                        for (auto k = firstTarget; k < this->remappedInventory_.size(); ++k) {
                            targetSum += this->remappedInventory_[k].second;
                        }
                        for (auto k = firstTarget; k < this->remappedInventory_.size(); ++k) {
                            for (unsigned eq = 0; eq < targetSum.size(); ++eq) {
                                if (targetSum[eq] != 0.0) {
                                    this->remappedInventory_[k].second[eq] *= donorSum[eq] / targetSum[eq];
                                }
                            }
                        }
                    }
                }
                ++fIdx;
            }
        }
        OpmLog::debug(fmt::format("REMAPDIAG copied {} cell states; skipped inactive {} nodonor {} range {} wasinactive {}", remapDiagCount, skipInactive, skipNoDonor, skipRange, skipWasInactive));
    }
    this->boundLayout_ = newLayout;

    static_cast<void>(numGridDof);

    // Aggregate measures of what this binding feeds the flow, for the outer loop's
    // coupling residual.
    {
        Scalar totalTrans = 0.0;
        const auto gridDofLimit = this->simulator_.model().numGridDof();
        for (const auto& conn : this->connections_) {
            if (conn.dof1 < gridDofLimit || conn.dof2 < gridDofLimit) {
                totalTrans += conn.trans;
            }
        }

        Scalar totalPv = 0.0;
        for (unsigned slot = 0; slot < this->capacity_; ++slot) {
            totalPv += this->bulkVolume_[slot];
        }

        const auto rel = [](const Scalar now, const Scalar before) {
            if (before <= 0.0) {
                return (now > 0.0) ? Scalar{1} : Scalar{0};
            }
            return std::abs(now - before) / before;
        };

        this->lastBindChange_ = std::max(rel(totalTrans, this->lastTotalTrans_),
                                         rel(totalPv, this->lastTotalPv_));
        this->lastTotalTrans_ = totalTrans;
        this->lastTotalPv_ = totalPv;
    }

    const auto active = this->numActive();
    if (this->simulator_.gridView().comm().rank() == 0) {
        OpmLog::info(fmt::format("Embedded fracture flow: {} of {} reserved cells in use, "
                                 "{} connections",
                                 active, this->capacity_, this->connections_.size()));
    }

    // Only a changed connection list needs the sparsity pattern rebuilt; apertures moving
    // is a change of values.
    return (this->connections_.size() != previousConnections) || (active != previousActive);
}

template <class TypeTag>
bool
FractureAuxCells<TypeTag>::updateValues(const FractureModel& fractures)
{
    if (this->pieceMode_) {
        return this->updatePieceValues_(fractures);
    }
    if (!this->layoutMatches(fractures)) {
        return false;
    }

    const auto previousConnections = this->connections_.size();
    std::vector<Connection> connections;
    connections.reserve(previousConnections);
    std::map<std::string, std::vector<RuntimePerforation>> perforations;

    std::size_t nextSlot = 0;
    std::size_t fractureIdx = 0;
    for (const auto& wellFractures : fractures.wellFractures()) {
        for (const auto& fracture : wellFractures) {
            const auto numCells = fracture.numCells();
            const auto& reservoirCells = fracture.reservoirCells();
            const auto& leakOf = fracture.leakOf();
            const auto& leakMobility = fracture.leakoffMobility();
            const auto& width = fracture.fractureWidth();
            const auto areas = fracture.cellAreas();

            if ((reservoirCells.size() != numCells) || (leakOf.size() != numCells)
                || (leakMobility.size() != numCells)
                || (static_cast<std::size_t>(width.size()) != numCells))
            {
                return false; // the fracture is mid-regrid; keep what we have
            }

            const auto firstSlot = nextSlot;
            for (std::size_t cell = 0; cell < numCells; ++cell) {
                const auto slot = firstSlot + cell;
                const auto aperture
                    = std::max(static_cast<Scalar>(width[cell][0]), this->minWidth_);
                this->bulkVolume_[slot] = static_cast<Scalar>(areas[cell]) * aperture;
                this->phase_[slot] = fracture.injectedPhaseIdx();

                if (!this->active_[slot]) {
                    continue;
                }
                const auto trans = this->leakoffTrans_(fracture, cell, leakOf[cell],
                                                       leakMobility[cell]);
                const auto [alphaFrac, alphaRock]
                    = this->wallConduction_(fracture, cell, static_cast<Scalar>(areas[cell]),
                                            static_cast<Scalar>(width[cell][0]));
                connections.push_back({static_cast<unsigned>(this->localToGlobalDof(slot)),
                                       static_cast<unsigned>(this->partner_[slot]),
                                       trans, alphaFrac, alphaRock});
            }

            const auto freshHalfTrans = fracture.currentHalfTrans();
            const auto cubicFloor = static_cast<Scalar>(fracture.cubicLawMinWidth());
            for (const auto& [i, j, t1, t2] : freshHalfTrans) {
                const auto slotI = firstSlot + i;
                const auto slotJ = firstSlot + j;
                const auto h1 = std::max(static_cast<Scalar>(width[i][0]), cubicFloor);
                const auto h2 = std::max(static_cast<Scalar>(width[j][0]), cubicFloor);
                const auto invTrans
                    = 12.0 / (h1 * h1 * h1 * t1) + 12.0 / (h2 * h2 * h2 * t2);
                connections.push_back({static_cast<unsigned>(this->localToGlobalDof(slotI)),
                                       static_cast<unsigned>(this->localToGlobalDof(slotJ)),
                                       static_cast<Scalar>(1.0 / invTrans), 0.0, 0.0});
            }

            auto& perfs = perforations[fracture.wellInfo().name];
            for (const auto& [cell, wellIndex] : fracture.wellPerforations()) {
                const auto slot = firstSlot + static_cast<std::size_t>(cell);
                RuntimePerforation perf;
                perf.cell = static_cast<int>(this->localToGlobalDof(slot));
                perf.depth = this->depth_[slot];
                perf.segment = fracture.wellInfo().segment;
                if (this->perfWiMode_ == PerfWiMode::Estimate) {
                    const auto w = this->perfWidth_;
                    const auto re = std::sqrt(static_cast<Scalar>(areas[cell]) / M_PI);
                    const auto lnTerm = std::log(std::max(re / this->perfRw_, Scalar{1.1}));
                    perf.ctf = 2.0 * M_PI * (w * w * w / 12.0) / lnTerm;
                }
                else {
                    perf.ctf = wellIndex;
                }
                perfs.push_back(perf);
            }

            nextSlot = firstSlot + numCells;
            ++fractureIdx;
        }
    }

    // A value update that changed the connection list is not a value update;
    // refuse rather than hand the flow a pattern its matrix was not built for.
    if (connections.size() != previousConnections) {
        return false;
    }
    this->connections_ = std::move(connections);
    this->wellPerforations_ = std::move(perforations);

    Scalar totalTrans = 0.0;
    const auto gridDofLimit = this->simulator_.model().numGridDof();
    for (const auto& conn : this->connections_) {
        if (conn.dof1 < gridDofLimit || conn.dof2 < gridDofLimit) {
            totalTrans += conn.trans;
        }
    }
    Scalar totalPv = 0.0;
    for (unsigned slot = 0; slot < this->capacity_; ++slot) {
        totalPv += this->bulkVolume_[slot];
    }
    const auto rel = [](const Scalar now, const Scalar before) {
        if (before <= 0.0) {
            return (now > 0.0) ? Scalar{1} : Scalar{0};
        }
        return std::abs(now - before) / before;
    };
    this->lastBindChange_ = std::max(rel(totalTrans, this->lastTotalTrans_),
                                     rel(totalPv, this->lastTotalPv_));
    this->lastTotalTrans_ = totalTrans;
    this->lastTotalPv_ = totalPv;
    return true;
}

template <class TypeTag>
bool
FractureAuxCells<TypeTag>::layoutMatches(const FractureModel& fractures) const
{
    if (this->pieceMode_) {
        std::size_t f = 0;
        for (const auto& wellFractures : fractures.wellFractures()) {
            for (const auto& fracture : wellFractures) {
                if (f >= this->pieceSlot_.size() || fracture.numCells() != this->pieceSlot_[f].size()) {
                    return false;
                }
                ++f;
            }
        }
        return f == this->pieceSlot_.size();
    }
    // Cell counts per fracture, in binding order, reconstructed from the slot registry.
    std::vector<std::size_t> bound;
    for (const auto& [fractureIdx, cell] : this->slotOf_) {
        if (fractureIdx >= bound.size()) {
            bound.resize(fractureIdx + 1, 0);
        }
        bound[fractureIdx] = std::max(bound[fractureIdx], cell + 1);
    }

    std::size_t fractureIdx = 0;
    for (const auto& wellFractures : fractures.wellFractures()) {
        for (const auto& fracture : wellFractures) {
            if (fractureIdx >= bound.size() || fracture.numCells() != bound[fractureIdx]) {
                return false;
            }
            ++fractureIdx;
        }
    }

    return fractureIdx == bound.size();
}

template <class TypeTag>
void
FractureAuxCells<TypeTag>::leakoffReport(const FractureModel& fractures) const
{
    if constexpr (!Linearizer::assemblesAuxiliaryDofEquations) {
        return;
    }
    else {
        // Reads only the well state, so "is the fracture connected" does not depend on
        // the binding still describing the fracture.
        this->perforationReport();
        if (this->pieceMode_) {
            this->pieceReport_(fractures, "leakoff-report");
            return;
        }

        if (!this->layoutMatches(fractures)) {
            OpmLog::info("LEAKOFF-CHECK skipped: binding layout differs from fracture state");
            return;
        }

        const auto& model = this->simulator_.model();
        const auto& problem = this->simulator_.problem();
        const auto& neighborInfo = model.linearizer().getNeighborInfo();
        if (neighborInfo.size() < model.numTotalDof()) {
            OpmLog::info("LEAKOFF-CHECK skipped: no linearization since the last restructure");
            return;
        }
        // injected phase filling the fracture, set per fracture below
        unsigned injPos = FluidSystem::waterPhaseIdx;

        Scalar qEmb = 0.0;      // reservoir's injected-phase rate over the aux connections [sm3/s]
        Scalar qFrac = 0.0;     // fracture solver's own leak-off opinion [m3/s]
        Scalar condEmb = 0.0;   // sum of trans * upwind injected-phase mobility
        Scalar condFrac = 0.0;  // sum of the fracture's leakof_ (trans * total mobility)
        // The conductances differ only in the mobility on the same transmissibility:
        // the flow upwinds the fracture cell's, updateLeakoff() uses solver.leakoff_mobility.
        Scalar mobFracSum = 0.0, mobResTotSum = 0.0;
        Scalar pFracSum = 0.0, pResSum = 0.0;
        Scalar dFracSum = 0.0, dResSum = 0.0, dZgSum = 0.0, dpotSum = 0.0;
        Scalar pMin = 1e30, pMax = -1e30, pPerfSum = 0.0;
        unsigned n = 0, nPerf = 0;

        // The same cell's pressure as the fracture's own solver holds it.  The two
        // representations solve for the same unknown; a difference here is the
        // coupling failing, not a difference of conductance.
        Scalar pOwnSum = 0.0, dpOwnMax = 0.0, pOwnAtMax = 0.0, pEmbAtMax = 0.0;
        std::size_t cellAtMax = 0;

        // Slots the well perforates, by global degree of freedom.
        std::vector<unsigned> perfDofs;
        for (const auto& [wname, perfs] : this->wellPerforations_) {
            static_cast<void>(wname);
            for (const auto& p : perfs) {
                perfDofs.push_back(static_cast<unsigned>(p.cell));
            }
        }

        std::size_t firstSlot = 0;
        for (const auto& wellFractures : fractures.wellFractures()) {
            for (const auto& fracture : wellFractures) {
                const auto numCells = fracture.numCells();
                const auto& leakOf = fracture.leakOf();
                const auto internalRate = fracture.leakOfRate();
                const auto areas = fracture.cellAreas();
                const auto& pOwn = fracture.fracturePressure();
                const auto& widths = fracture.fractureWidth();

                // Aperture statistics: what the cubic law actually works with, and how
                // many cells sit below the volume floor -- each of those is a cell whose
                // conductivity a floor at that level would inflate by (floor/width)^3.
                injPos = fracture.injectedPhaseIdx();
                Scalar wMin = 1e30, wMax = 0.0, wSum = 0.0;
                unsigned nBelowVolumeFloor = 0;
                for (std::size_t cell = 0; cell < numCells && cell < widths.size(); ++cell) {
                    const auto w = static_cast<Scalar>(widths[cell][0]);
                    wMin = std::min(wMin, w);
                    wMax = std::max(wMax, w);
                    wSum += w;
                    if (w < this->minWidth_) {
                        ++nBelowVolumeFloor;
                    }
                }
                OpmLog::info(fmt::format(
                    "LEAKOFF-CHECK apertures: min {:.3g} mean {:.3g} max {:.3g} m  "
                    "cubic-law floor {:.3g} m  volume floor {:.3g} m  "
                    "cells below volume floor {} of {}",
                    wMin, (numCells > 0) ? wSum / numCells : Scalar{0}, wMax,
                    fracture.cubicLawMinWidth(), this->minWidth_,
                    nBelowVolumeFloor, numCells));

                for (std::size_t cell = 0; cell < numCells; ++cell) {
                    const auto slot = firstSlot + cell;
                    if (!this->active_[slot]) {
                        continue;
                    }

                    const auto g = static_cast<unsigned>(this->localToGlobalDof(slot));
                    const auto partner = this->partner_[slot];
                    const auto& iqF = model.intensiveQuantities(g, 0);
                    const auto& iqR = model.intensiveQuantities(partner, 0);

                    pFracSum += getValue(iqF.fluidState().pressure(injPos));
                    pResSum += getValue(iqR.fluidState().pressure(injPos));
                    dFracSum += problem.dofCenterDepth(g);
                    dResSum += problem.dofCenterDepth(partner);

                    const auto pF = getValue(iqF.fluidState().pressure(injPos));
                    pMin = std::min(pMin, pF);
                    pMax = std::max(pMax, pF);
                    if (std::find(perfDofs.begin(), perfDofs.end(), g) != perfDofs.end()) {
                        pPerfSum += pF;
                        ++nPerf;
                    }

                    if (cell < pOwn.size()) {
                        const auto pO = static_cast<Scalar>(pOwn[cell][0]);
                        pOwnSum += pO;
                        if (std::abs(pO - pF) > dpOwnMax) {
                            dpOwnMax = std::abs(pO - pF);
                            pOwnAtMax = pO;
                            pEmbAtMax = pF;
                            cellAtMax = cell;
                        }
                    }

                    for (const auto& nbInfo : neighborInfo[g]) {
                        if (nbInfo.neighbor != partner) {
                            continue;
                        }

                        condEmb += nbInfo.res_nbinfo.trans
                            * getValue(iqF.mobility(injPos));
                        mobFracSum += getValue(iqF.mobility(injPos));
                        for (unsigned ph = 0; ph < FluidSystem::numPhases; ++ph) {
                            if (FluidSystem::phaseIsActive(ph)) {
                                mobResTotSum += getValue(iqR.mobility(ph));
                            }
                        }
                        dZgSum += nbInfo.res_nbinfo.dZg;
                        dpotSum += getValue(iqF.fluidState().pressure(injPos))
                                 - getValue(iqR.fluidState().pressure(injPos))
                                 - nbInfo.res_nbinfo.dZg
                                   * getValue(iqF.fluidState().density(injPos));

                        RateVector flux(0.0);
                        RateVector darcy(0.0);
                        LocalResidual::computeFlux(flux, darcy, g, partner,
                                                   iqF, iqR, nbInfo.res_nbinfo,
                                                   problem.moduleParams());

                        const auto& fsys = iqF.fluidState().fluidSystem();
                        const auto injEqIdx = Indices::conti0EqIdx
                            + fsys.canonicalToActiveCompIdx(
                                  fsys.solventComponentIndex(injPos));

                        Scalar rate = getValue(flux[injEqIdx])
                            * nbInfo.res_nbinfo.faceArea;
                        if constexpr (!getPropValue<TypeTag,
                                      Properties::BlackoilConserveSurfaceVolume>()) {
                            rate /= fsys.referenceDensity(injPos,
                                                          problem.pvtRegionIndex(g));
                        }
                        qEmb += rate;
                        break;
                    }

                    if (cell < leakOf.size()) {
                        condFrac += static_cast<Scalar>(leakOf[cell]);
                    }
                    if (cell < internalRate.size()) {
                        qFrac += static_cast<Scalar>(internalRate[cell] * areas[cell]);
                    }
                    ++n;
                }

                firstSlot += numCells;
            }
        }

        const Scalar day = 86400.0;
        OpmLog::info(fmt::format(
            "LEAKOFF-CHECK cells {}  qEmb {:.6g} sm3/day  qFracInternal {:.6g} m3/day  "
            "condEmb {:.6g}  condFrac(leakof) {:.6g}  cond ratio emb/frac {:.4g}  "
            "mean pFrac {:.6g} bar  mean pRes {:.6g} bar  "
            "mean depthFrac {:.6g} m  mean depthRes {:.6g} m  "
            "mean dZg {:.6g}  mean dpot {:.6g} bar  "
            "pFrac min {:.6g} max {:.6g} bar  wellPerfs {} meanPatPerf {:.6g} bar  "
            "mean mobInjFrac {:.6g} mean mobTotalRes {:.6g}",
            n, qEmb * day, qFrac * day, condEmb, condFrac,
            (condFrac > 0.0) ? condEmb / condFrac : Scalar{0},
            (n > 0) ? pFracSum / n / 1e5 : Scalar{0},
            (n > 0) ? pResSum / n / 1e5 : Scalar{0},
            (n > 0) ? dFracSum / n : Scalar{0},
            (n > 0) ? dResSum / n : Scalar{0},
            (n > 0) ? dZgSum / n : Scalar{0},
            (n > 0) ? dpotSum / n / 1e5 : Scalar{0},
            pMin / 1e5, pMax / 1e5, nPerf,
            (nPerf > 0) ? pPerfSum / nPerf / 1e5 : Scalar{0},
            (n > 0) ? mobFracSum / n : Scalar{0},
            (n > 0) ? mobResTotSum / n : Scalar{0}));

        OpmLog::info(fmt::format(
            "LEAKOFF-CHECK pressure vs fracture solver: mean own {:.6g} bar  "
            "mean embedded {:.6g} bar  max |diff| {:.6g} bar at cell {} "
            "(own {:.6g}, embedded {:.6g})",
            (n > 0) ? pOwnSum / n / 1e5 : Scalar{0},
            (n > 0) ? pFracSum / n / 1e5 : Scalar{0},
            dpOwnMax / 1e5, cellAtMax, pOwnAtMax / 1e5, pEmbAtMax / 1e5));
    }
}

template <class TypeTag>
void
FractureAuxCells<TypeTag>::cellDump(const FractureModel& fractures,
                                    const std::string& where,
                                    const int nWorst) const
{
    if (nWorst <= 0) {
        return;
    }
    if (this->pieceMode_) {
        this->pieceReport_(fractures, where);
        return;
    }
    const auto& model = this->simulator_.model();
    const unsigned numGridDof = model.numGridDof();
    const auto offset = static_cast<unsigned>(this->dofOffset());

    std::vector<unsigned> nConn(this->capacity_, 0);
    std::vector<Scalar> transGrid(this->capacity_, 0.0), transIntra(this->capacity_, 0.0);
    for (const auto& c : this->connections_) {
        for (const auto [me, other] : {std::pair{c.dof1, c.dof2}, std::pair{c.dof2, c.dof1}}) {
            if (me < numGridDof) continue;
            const unsigned slot = me - offset;
            if (slot >= this->capacity_) continue;
            ++nConn[slot];
            if (other < numGridDof) transGrid[slot] += c.trans; else transIntra[slot] += c.trans;
        }
    }
    std::map<int, Scalar> perfCtf;
    for (const auto& [wname, perfs] : this->wellPerforations_) {
        static_cast<void>(wname);
        for (const auto& p : perfs) perfCtf[p.cell] += p.ctf;
    }
    std::vector<const Fracture*> fracs;
    for (const auto& wf : fractures.wellFractures()) for (const auto& f : wf) fracs.push_back(&f);

    struct Row { unsigned slot, dof, partner; std::size_t fidx, cell; unsigned nc;
                 Scalar p, pPart, pOwn, sw, sg, t, depth, vol, tg, ti, ctf; };
    std::vector<Row> rows;
    const auto wPos = FluidSystem::waterPhaseIdx;
    for (unsigned slot = 0; slot < this->slotOf_.size() && slot < this->capacity_; ++slot) {
        if (!this->active_[slot]) continue;
        const auto [fidx, cell] = this->slotOf_[slot];
        const auto dof = static_cast<unsigned>(this->localToGlobalDof(slot));
        const auto& fs = model.intensiveQuantities(dof, 0).fluidState();
        const auto partner = this->partner_[slot];
        const auto& fsP = model.intensiveQuantities(partner, 0).fluidState();
        Scalar pOwn = std::numeric_limits<Scalar>::quiet_NaN();
        if (fidx < fracs.size() && cell < fracs[fidx]->fracturePressure().size())
            pOwn = static_cast<Scalar>(fracs[fidx]->fracturePressure()[cell][0]);
        Scalar sg = 0.0;
        if (FluidSystem::phaseIsActive(FluidSystem::gasPhaseIdx))
            sg = getValue(fs.saturation(FluidSystem::gasPhaseIdx));
        rows.push_back({slot, dof, partner, fidx, cell, nConn[slot],
                        getValue(fs.pressure(wPos)), getValue(fsP.pressure(wPos)), pOwn,
                        getValue(fs.saturation(wPos)), sg, getValue(fs.temperature(0)),
                        this->depth_[slot], this->bulkVolume_[slot], transGrid[slot], transIntra[slot],
                        perfCtf.count(static_cast<int>(dof)) ? perfCtf.at(static_cast<int>(dof)) : Scalar{0}});
    }

    // layout: bound cells per fracture vs the fracture's current cell count
    std::vector<std::size_t> bound;
    for (const auto& [fidx, cell] : this->slotOf_) {
        if (fidx >= bound.size()) bound.resize(fidx + 1, 0);
        bound[fidx] = std::max(bound[fidx], cell + 1);
    }
    std::string layout;
    for (std::size_t f = 0; f < fracs.size(); ++f) {
        // the fracture's own aperture array as it stands right now: what the
        // binding reads, and what the mechanics coupling is built from
        const auto& fw = fracs[f]->fractureWidth();
        Scalar wmax = 0.0;
        for (std::size_t c = 0; c < fw.size(); ++c) {
            wmax = std::max(wmax, static_cast<Scalar>(fw[c][0]));
        }
        layout += fmt::format(" f{}:{}/{} (w[{}] max {:.3g} m)", f,
                              (f < bound.size()) ? bound[f] : 0, fracs[f]->numCells(),
                              fw.size(), wmax);
    }

    unsigned isolated = 0, noGrid = 0; Scalar pMin = 1e30, pMax = -1e30, dPartMax = 0, dOwnMax = 0;
    for (const auto& r : rows) {
        if (r.nc == 0) ++isolated;
        if (r.tg <= 0.0) ++noGrid;
        pMin = std::min(pMin, r.p); pMax = std::max(pMax, r.p);
        dPartMax = std::max(dPartMax, std::abs(r.p - r.pPart));
        if (std::isfinite(r.pOwn)) dOwnMax = std::max(dOwnMax, std::abs(r.p - r.pOwn));
    }
    OpmLog::info(fmt::format("AUXDUMP [{}] active {}  isolated {}  no-grid-connection {}  "
                             "p [{:.4g},{:.4g}] bar  max|p-pPartner| {:.4g} bar  max|p-pOwn| {:.4g} bar  "
                             "layout(bound/fracture):{}",
                             where, rows.size(), isolated, noGrid, pMin / 1e5, pMax / 1e5,
                             dPartMax / 1e5, dOwnMax / 1e5, layout));
    auto line = [&](const Row& r) {
        OpmLog::info(fmt::format("AUXDUMP   slot {} dof {} f{} cell {} partner {} depth {:.2f} vol {:.3g}  "
                                 "p {:.4f} pPart {:.4f} pOwn {:.4f} bar  Sw {:.4f} Sg {:.4f} T {:.2f}  "
                                 "nconn {} transGrid {:.3g} transIntra {:.3g} ctf {:.3g} pvSol {:.4f}",
                                 r.slot, r.dof, r.fidx, r.cell, r.partner, r.depth, r.vol,
                                 r.p / 1e5, r.pPart / 1e5, r.pOwn / 1e5, r.sw, r.sg, r.t,
                                 r.nc, r.tg, r.ti, r.ctf,
                                 this->simulator_.model().solution(0)[r.dof][Indices::pressureSwitchIdx] / 1e5));
    };
    std::sort(rows.begin(), rows.end(), [](const Row& a, const Row& b)
              { return std::abs(a.p - a.pPart) > std::abs(b.p - b.pPart); });
    for (std::size_t k = 0; k < rows.size() && k < static_cast<std::size_t>(nWorst); ++k) line(rows[k]);
    int printed = 0;
    for (const auto& r : rows) {
        if ((r.nc == 0 || r.tg <= 0.0) && printed < nWorst) { line(r); ++printed; }
    }
}

template <class TypeTag>
void
FractureAuxCells<TypeTag>::perforationReport() const
{
    if (this->wellPerforations_.empty()) {
        OpmLog::info("PERF-CHECK no fracture perforations registered");
        return;
    }

    const auto& model = this->simulator_.model();
    const auto& wellModel = this->simulator_.problem().wellModel();
    const auto& wellState = wellModel.wellState();
    const auto numPhases = wellState.numPhases();
    const Scalar day = 86400.0;
    const auto& schedule = this->simulator_.vanguard().schedule();
    const auto step = this->simulator_.episodeIndex();

    for (const auto& [wname, perfs] : this->wellPerforations_) {
        if (perfs.empty() || !wellState.has(wname)) {
            continue;
        }

        const auto& ws = wellState[wname];
        const auto& pd = ws.perf_data;

        // the phase the well injects through the fracture
        unsigned injPos = FluidSystem::waterPhaseIdx;
        if (step >= 0 && static_cast<std::size_t>(step) < schedule.size()
            && schedule[step].wells.has(wname))
        {
            using IndexTraits = typename FluidSystem::IndexTraitsType;
            const auto& well = schedule[step].wells(wname);
            if (well.isInjector()) {
                const auto ph = injectedCanonicalPhaseIdx<IndexTraits>(well.injectorType());
                if (ph.has_value() && FluidSystem::phaseIsActive(*ph))
                    injPos = *ph;
            }
        }
        const auto injActive = FluidSystem::canonicalToActivePhaseIdx(injPos);

        // The perforations of the fracture are the tail of the well's list, but match
        // on the degree of freedom rather than assuming that: the whole point is to
        // find out whether they are in the list at all.
        std::set<std::size_t> auxDofs;
        for (const auto& p : perfs) {
            auxDofs.insert(static_cast<std::size_t>(p.cell));
        }

        Scalar qAux = 0.0, ctfAux = 0.0, pPerfSum = 0.0;
        Scalar qTotal = 0.0;
        std::size_t nFound = 0;

        for (std::size_t perf = 0; perf < pd.size(); ++perf) {
            const auto rate = (injActive < numPhases)
                ? pd.phase_rates[perf * numPhases + injActive] : Scalar{0};
            qTotal += rate;

            if (auxDofs.count(pd.cell_index[perf]) == 0) {
                continue;
            }

            ++nFound;
            qAux += rate;
            ctfAux += pd.connection_transmissibility_factor[perf];
            pPerfSum += pd.pressure[perf];
        }

        // What the flow problem holds at those degrees of freedom, for the drawdown.
        Scalar pCellSum = 0.0;
        for (const auto& p : perfs) {
            const auto& iq = model.intensiveQuantities(static_cast<unsigned>(p.cell), 0);
            pCellSum += getValue(iq.fluidState().pressure(injPos));
        }

        OpmLog::info(fmt::format(
            "PERF-CHECK {}: registered {}  found in well {} of {} perforations  "
            "bhp {:.6g} bar  mean perf pressure {:.6g} bar  mean cell pressure {:.6g} bar  "
            "sum CTF {:.6g}  {} rate through fracture {:.6g} of {:.6g} sm3/day",
            wname, perfs.size(), nFound, pd.size(),
            ws.bhp / 1e5,
            (nFound > 0) ? pPerfSum / nFound / 1e5 : Scalar{0},
            pCellSum / perfs.size() / 1e5,
            ctfAux, FluidSystem::phaseName(injPos), qAux * day, qTotal * day));
    }
}

template <class TypeTag>
std::vector<RuntimePerforation>
FractureAuxCells<TypeTag>::wellPerforations(const std::string& wellName) const
{
    auto pos = this->wellPerforations_.find(wellName);

    return (pos == this->wellPerforations_.end())
        ? std::vector<RuntimePerforation> {}
        : pos->second;
}

template <class TypeTag>
struct FractureAuxCells<TypeTag>::PieceBinding
{
    struct Slot
    {
        unsigned slot;
        unsigned partner;
        unsigned phase;
        Scalar pv;
        Scalar depth;
        Scalar pOwn; // area-weighted fracture pressure, <= 0 if unknown
    };
    std::vector<Slot> slots;
    std::vector<Connection> connections;
    std::map<std::string, std::vector<RuntimePerforation>> perfs;
    std::map<std::string, std::vector<int>> wellCells;
    std::vector<std::vector<int>> pieceSlot;
    std::map<std::tuple<std::size_t, int, int>, unsigned> keySlot;
};

template <class TypeTag>
std::optional<typename FractureAuxCells<TypeTag>::PieceBinding>
FractureAuxCells<TypeTag>::buildPieces_(const FractureModel& fractures, const bool allowNewSlots) const
{
    using Vec3 = FractureMesh::Vec3;
    struct Piece
    {
        int rc = -1;
        Scalar area = 0, pv = 0, depthPv = 0, wArea = 0, pArea = 0, pAreaW = 0;
        Vec3 centroid = Vec3(0.0);
        std::map<int, std::array<Scalar, 3>> leak; // reservoir cell -> trans, alphaFrac, alphaRock
    };
    struct FracturePieces
    {
        const Fracture* fracture = nullptr;
        std::vector<int> root; // triangle -> piece, -1 none
        std::vector<Piece> pieces;
        std::vector<int> roots;
        std::vector<std::tuple<std::size_t, int, int>> key; // per piece
        std::vector<int> slot; // per piece
    };

    // cubic law over the two half transmissibilities, as for the triangles
    auto pairTrans = [](const Scalar h1, const Scalar t1, const Scalar h2, const Scalar t2) {
        return static_cast<Scalar>(1.0 / (12.0 / (h1 * h1 * h1 * t1) + 12.0 / (h2 * h2 * h2 * t2)));
    };

    // Sums of fine-edge half transmissibilities between pieces, each from its piece centroid.
    auto edgeTrans = [](const FractureMesh& mesh, const std::vector<int>& root,
                        const std::vector<Piece>& pieces) {
        std::map<std::pair<int, int>, std::pair<double, double>> ht;
        for (int t = 0; t < mesh.numCells(); ++t) {
            const int a = root[t];
            if (a < 0) {
                continue;
            }
            const auto nbs = mesh.cellNeighbours(t);
            for (int j = 0; j < static_cast<int>(nbs.size()); ++j) {
                const int nb = nbs[j];
                if (nb <= t || root[nb] < 0 || root[nb] == a) {
                    continue;
                }
                const int b = root[nb];
                const auto& mid = mesh.cellFaceCentroid(t, j);
                const double len = mesh.cellFaceLength(t, j);
                auto da = pieces[a].centroid;
                da -= mid;
                auto db = pieces[b].centroid;
                db -= mid;
                // a centroid on the edge itself (concave piece) must not short-circuit it
                const double ta = len / std::max(da.two_norm(), 0.01 * len);
                const double tb = len / std::max(db.two_norm(), 0.01 * len);
                auto& h = ht[{std::min(a, b), std::max(a, b)}];
                h.first += (a < b) ? ta : tb;
                h.second += (a < b) ? tb : ta;
            }
        }
        return ht;
    };

    std::vector<FracturePieces> all;
    std::size_t fractureIdx = 0;
    for (const auto& wellFractures : fractures.wellFractures()) {
        for (const auto& fracture : wellFractures) {
            const auto n = fracture.numCells();
            const auto& mesh = fracture.cellMesh();
            const auto& rc = fracture.reservoirCells();
            const auto& leakOf = fracture.leakOf();
            const auto& leakMobility = fracture.leakoffMobility();
            const auto& width = fracture.fractureWidth();
            const auto areas = fracture.cellAreas();
            const auto depths = fracture.cellDepths();
            const auto& ownPressure = fracture.fracturePressure();

            if (rc.size() != n || leakOf.size() != n || leakMobility.size() != n
                || fracture.reservoirMobility().size() != n
                || static_cast<std::size_t>(width.size()) != n
                || static_cast<std::size_t>(mesh.numCells()) != n) {
                OpmLog::info(fmt::format("Embedded fracture flow: fracture state inconsistent "
                                         "({} cells); keeping the previous binding", n));
                return std::nullopt;
            }

            FracturePieces fp;
            fp.fracture = &fracture;
            std::vector<int> comp(n, -1);
            for (std::size_t c = 0; c < n; ++c) {
                if (comp[c] >= 0 || rc[c] < 0) {
                    continue;
                }
                const int id = static_cast<int>(fp.pieces.size());
                fp.pieces.emplace_back();
                auto& P = fp.pieces.back();
                P.rc = rc[c];
                std::vector<int> stack {static_cast<int>(c)};
                comp[c] = id;
                while (!stack.empty()) {
                    const int t = stack.back();
                    stack.pop_back();
                    const auto a = static_cast<Scalar>(areas[t]);
                    const auto w = static_cast<Scalar>(width[t][0]);
                    const auto pv = a * std::max(w, this->minWidth_);
                    P.area += a;
                    P.pv += pv;
                    P.depthPv += pv * static_cast<Scalar>(depths[t]);
                    P.wArea += a * w;
                    P.centroid.axpy(a, mesh.cellCentroid(t));
                    if (static_cast<std::size_t>(ownPressure.size()) == n) {
                        const double p = ownPressure[t][0];
                        if (std::isfinite(p) && p > 0.0) {
                            P.pArea += a * static_cast<Scalar>(p);
                            P.pAreaW += a;
                        }
                    }
                    auto& L = P.leak[rc[t]];
                    L[0] += this->leakoffTrans_(fracture, t, leakOf[t], leakMobility[t]);
                    const auto [alphaFrac, alphaRock] = this->wallConduction_(fracture, t, a, w);
                    L[1] += alphaFrac;
                    L[2] += alphaRock;
                    for (const int nb : mesh.cellNeighbours(t)) {
                        if (nb >= 0 && comp[nb] < 0 && rc[nb] == rc[t]) {
                            comp[nb] = id;
                            stack.push_back(nb);
                        }
                    }
                }
                if (P.area > 0) {
                    P.centroid /= P.area;
                }
            }

            const auto cubicFloor = static_cast<Scalar>(fracture.cubicLawMinWidth());
            auto meanW = [&](const Piece& P) {
                return std::max((P.area > 0) ? P.wArea / P.area : Scalar{0}, cubicFloor);
            };

            // Lower limit: a small piece joins the neighbour it is best connected to.
            std::vector<int> parent(fp.pieces.size());
            std::iota(parent.begin(), parent.end(), 0);
            auto find = [&](int i) {
                while (parent[i] != i) {
                    i = parent[i] = parent[parent[i]];
                }
                return i;
            };
            fp.root.assign(n, -1);
            auto rootOfTriangles = [&] {
                for (std::size_t t = 0; t < n; ++t) {
                    fp.root[t] = (comp[t] >= 0) ? find(comp[t]) : -1;
                }
            };
            rootOfTriangles();
            if (this->minPieceFraction_ > 0 && fp.pieces.size() > 1) {
                std::vector<Scalar> pvs;
                for (const auto& P : fp.pieces) {
                    pvs.push_back(P.pv);
                }
                std::nth_element(pvs.begin(), pvs.begin() + pvs.size() / 2, pvs.end());
                const auto threshold = this->minPieceFraction_ * pvs[pvs.size() / 2];
                std::vector<int> order(fp.pieces.size());
                std::iota(order.begin(), order.end(), 0);
                std::stable_sort(order.begin(), order.end(), [&](int a, int b)
                                 { return fp.pieces[a].pv < fp.pieces[b].pv; });
                for (const int i : order) {
                    if (find(i) != i || !(fp.pieces[i].pv < threshold)) {
                        continue;
                    }
                    int best = -1;
                    Scalar bestT = 0;
                    for (const auto& [ab, h] : edgeTrans(mesh, fp.root, fp.pieces)) {
                        if (ab.first != i && ab.second != i) {
                            continue;
                        }
                        const int other = (ab.first == i) ? ab.second : ab.first;
                        const auto T = pairTrans(meanW(fp.pieces[ab.first]), h.first,
                                                 meanW(fp.pieces[ab.second]), h.second);
                        if (T > bestT) {
                            bestT = T;
                            best = other;
                        }
                    }
                    if (best < 0) {
                        continue;
                    }
                    auto& S = fp.pieces[i];
                    auto& R = fp.pieces[best];
                    const auto areaSum = R.area + S.area;
                    if (areaSum > 0) {
                        R.centroid *= R.area / areaSum;
                        R.centroid.axpy(S.area / areaSum, S.centroid);
                    }
                    R.area = areaSum;
                    R.pv += S.pv;
                    R.depthPv += S.depthPv;
                    R.wArea += S.wArea;
                    R.pArea += S.pArea;
                    R.pAreaW += S.pAreaW;
                    for (const auto& [cell, L] : S.leak) {
                        for (int k = 0; k < 3; ++k) {
                            R.leak[cell][k] += L[k];
                        }
                    }
                    parent[i] = best;
                    rootOfTriangles();
                }
            }

            // key (fracture, reservoir cell, rank by area within that cell)
            for (int i = 0; i < static_cast<int>(fp.pieces.size()); ++i) {
                if (find(i) == i) {
                    fp.roots.push_back(i);
                }
            }
            fp.key.assign(fp.pieces.size(), {});
            fp.slot.assign(fp.pieces.size(), -1);
            std::map<int, std::vector<int>> byCell;
            for (const int r : fp.roots) {
                byCell[fp.pieces[r].rc].push_back(r);
            }
            for (auto& [cell, list] : byCell) {
                std::stable_sort(list.begin(), list.end(), [&](int a, int b)
                                 { return fp.pieces[a].area > fp.pieces[b].area; });
                for (int k = 0; k < static_cast<int>(list.size()); ++k) {
                    fp.key[list[k]] = {fractureIdx, cell, k};
                }
            }
            all.push_back(std::move(fp));
            ++fractureIdx;
        }
    }

    // A piece keeps its slot; a new one takes a slot that was dormant in the last binding,
    // so it never inherits another piece's state.
    PieceBinding out;
    std::vector<bool> taken(this->capacity_, false);
    for (auto& fp : all) {
        for (const int r : fp.roots) {
            if (const auto it = this->pieceKeySlot_.find(fp.key[r]); it != this->pieceKeySlot_.end()) {
                fp.slot[r] = static_cast<int>(it->second);
                taken[it->second] = true;
            }
            else if (!allowNewSlots) {
                return std::nullopt;
            }
        }
    }
    unsigned next = 0;
    std::size_t numPieces = 0;
    for (auto& fp : all) {
        numPieces += fp.roots.size();
        for (const int r : fp.roots) {
            if (fp.slot[r] >= 0) {
                continue;
            }
            while (next < this->capacity_ && (taken[next] || this->active_[next])) {
                ++next;
            }
            if (next >= this->capacity_) {
                OPM_THROW(std::runtime_error,
                          fmt::format("The fracture pieces need more degrees of freedom than were "
                                      "reserved for them ({} pieces, {} reserved). Raise "
                                      "fractureparam.solver.embedded_capacity.",
                                      numPieces, this->capacity_));
            }
            fp.slot[r] = static_cast<int>(next);
            taken[next] = true;
        }
    }

    for (auto& fp : all) {
        const auto& fracture = *fp.fracture;
        const auto& mesh = fracture.cellMesh();
        const auto& wellName = fracture.wellInfo().name;
        const auto cubicFloor = static_cast<Scalar>(fracture.cubicLawMinWidth());
        auto meanW = [&](const Piece& P) {
            return std::max((P.area > 0) ? P.wArea / P.area : Scalar{0}, cubicFloor);
        };
        auto dof = [&](const int piece) {
            return static_cast<unsigned>(this->localToGlobalDof(fp.slot[piece]));
        };

        auto roots = fp.roots;
        std::sort(roots.begin(), roots.end(), [&](int a, int b) { return fp.slot[a] < fp.slot[b]; });
        for (const int r : roots) {
            const auto& P = fp.pieces[r];
            out.keySlot[fp.key[r]] = static_cast<unsigned>(fp.slot[r]);
            out.slots.push_back({static_cast<unsigned>(fp.slot[r]), static_cast<unsigned>(P.rc),
                                 static_cast<unsigned>(fracture.injectedPhaseIdx()), P.pv,
                                 (P.pv > 0) ? P.depthPv / P.pv : Scalar{0},
                                 (P.pAreaW > 0) ? P.pArea / P.pAreaW : Scalar{-1}});
            out.wellCells[wellName].push_back(static_cast<int>(dof(r)));
            for (const auto& [cell, L] : P.leak) {
                out.connections.push_back({dof(r), static_cast<unsigned>(cell), L[0], L[1], L[2]});
            }
        }

        std::vector<std::tuple<unsigned, unsigned, Scalar>> ff;
        for (const auto& [ab, h] : edgeTrans(mesh, fp.root, fp.pieces)) {
            const auto T = pairTrans(meanW(fp.pieces[ab.first]), h.first,
                                     meanW(fp.pieces[ab.second]), h.second);
            const auto d1 = dof(ab.first), d2 = dof(ab.second);
            ff.emplace_back(std::min(d1, d2), std::max(d1, d2), T);
        }
        std::sort(ff.begin(), ff.end());
        for (const auto& [d1, d2, T] : ff) {
            out.connections.push_back({d1, d2, T, 0.0, 0.0});
        }

        // perfinj_ summed per piece, in the order the well first meets the pieces
        auto& perfs = out.perfs[wellName];
        std::map<int, std::size_t> perfOf;
        const auto areas = fracture.cellAreas();
        for (const auto& [cell, wellIndex] : fracture.wellPerforations()) {
            const int r = fp.root[cell];
            if (r < 0) {
                continue;
            }
            Scalar ctf = wellIndex;
            if (this->perfWiMode_ == PerfWiMode::Estimate) {
                const auto w = this->perfWidth_;
                const auto re = std::sqrt(static_cast<Scalar>(areas[cell]) / M_PI);
                const auto lnTerm = std::log(std::max(re / this->perfRw_, Scalar{1.1}));
                ctf = 2.0 * M_PI * (w * w * w / 12.0) / lnTerm;
            }
            if (const auto it = perfOf.find(r); it != perfOf.end()) {
                perfs[it->second].ctf += ctf;
                continue;
            }
            const auto& P = fp.pieces[r];
            RuntimePerforation perf;
            perf.cell = static_cast<int>(dof(r));
            perf.depth = (P.pv > 0) ? P.depthPv / P.pv : Scalar{0};
            perf.segment = fracture.wellInfo().segment;
            perf.ctf = ctf;
            perfOf[r] = perfs.size();
            perfs.push_back(perf);
        }

        std::vector<int> triSlot(fp.root.size(), -1);
        for (std::size_t t = 0; t < fp.root.size(); ++t) {
            if (fp.root[t] >= 0) {
                triSlot[t] = fp.slot[fp.root[t]];
            }
        }
        out.pieceSlot.push_back(std::move(triSlot));
    }
    return out;
}

template <class TypeTag>
bool
FractureAuxCells<TypeTag>::bindPieces_(const FractureModel& fractures)
{
    auto built = this->buildPieces_(fractures, /*allowNewSlots=*/true);
    if (!built) {
        return false;
    }
    const auto previousActive = this->numActive();
    const auto previousPieceSlot = this->pieceSlot_;
    std::vector<std::pair<unsigned, unsigned>> previousPairs;
    for (const auto& c : this->connections_) {
        previousPairs.emplace_back(c.dof1, c.dof2);
    }
    const auto wasActive = this->active_;
    std::fill(this->active_.begin(), this->active_.end(), false);
    std::fill(this->bulkVolume_.begin(), this->bulkVolume_.end(), 0.0);

    // newborn pieces start at the fracture's pressure shifted to the flow's level
    const auto& model = this->simulator_.model();
    Scalar dpSum = 0.0, tSum = 0.0;
    int nDp = 0, nT = 0;
    for (const auto& s : built->slots) {
        if (!wasActive[s.slot]) {
            continue;
        }
        const auto& fs = model.intensiveQuantities(
            static_cast<unsigned>(this->localToGlobalDof(s.slot)), 0).fluidState();
        if (s.pOwn > 0) {
            dpSum += getValue(fs.pressure(FluidSystem::waterPhaseIdx)) - s.pOwn;
            ++nDp;
        }
        if constexpr (getPropValue<TypeTag, Properties::EnableEnergy>()) {
            tSum += getValue(fs.temperature(0));
            ++nT;
        }
    }
    const Scalar offset = (nDp > 0) ? dpSum / nDp : Scalar{0};
    const bool fractureT = this->simulator_.problem().getFractureParam().template get<bool>(
        "solver.embedded_newborn_fracture_temperature", false);
    for (const auto& s : built->slots) {
        this->active_[s.slot] = true;
        this->bulkVolume_[s.slot] = s.pv;
        this->depth_[s.slot] = s.depth;
        this->partner_[s.slot] = s.partner;
        this->phase_[s.slot] = s.phase;
        this->newbornPressure_[s.slot] = (s.pOwn > 0) ? s.pOwn + offset : Scalar{-1};
        this->newbornTemperature_[s.slot] = (fractureT && nT > 0) ? tSum / nT : Scalar{-1};
    }
    this->connections_ = std::move(built->connections);
    this->wellPerforations_ = std::move(built->perfs);
    this->wellCells_ = std::move(built->wellCells);
    this->pieceSlot_ = std::move(built->pieceSlot);
    this->pieceKeySlot_ = std::move(built->keySlot);
    this->slotOf_.clear();
    this->boundLayout_.clear();

    auto& solution = this->simulator_.model().solution(/*timeIdx=*/0);
    auto& solutionOld = this->simulator_.model().solution(/*timeIdx=*/1);
    this->newbornDofs_.clear();
    for (unsigned slot = 0; slot < this->capacity_; ++slot) {
        if (!this->active_[slot] || wasActive[slot]) {
            continue;
        }
        const auto p = this->newbornPressureMode_ ? this->newbornPressure_[slot] : Scalar{-1};
        this->assignStateFromPartner(solution, slot, /*useCurrentState=*/true, p);
        this->assignStateFromPartner(solutionOld, slot, /*useCurrentState=*/true, p);
        const auto dof = static_cast<unsigned>(this->localToGlobalDof(slot));
        if constexpr (getPropValue<TypeTag, Properties::EnableEnergy>()) {
            if (this->newbornTemperature_[slot] > 0) {
                solution[dof][Indices::temperatureIdx] = this->newbornTemperature_[slot];
                solutionOld[dof][Indices::temperatureIdx] = this->newbornTemperature_[slot];
            }
        }
        this->newbornDofs_.push_back(dof);
        this->simulator_.model().setDofTotalVolumeOld(dof, this->bulkVolume_[slot]);
    }

    this->updateBindChange_();

    const auto active = this->numActive();
    std::size_t numTriangles = 0;
    for (const auto& ps : this->pieceSlot_) {
        numTriangles += ps.size();
    }
    if (this->simulator_.gridView().comm().rank() == 0) {
        OpmLog::info(fmt::format("Embedded fracture flow: {} pieces from {} triangles, {} of {} "
                                 "reserved cells in use, {} connections",
                                 active, numTriangles, active, this->capacity_,
                                 this->connections_.size()));
    }

    std::vector<std::pair<unsigned, unsigned>> pairs;
    for (const auto& c : this->connections_) {
        pairs.emplace_back(c.dof1, c.dof2);
    }
    // a grown fracture inside the same pieces still needs the flow re-solved on it
    return (pairs != previousPairs) || (active != previousActive)
        || (this->pieceSlot_ != previousPieceSlot);
}

template <class TypeTag>
bool
FractureAuxCells<TypeTag>::updatePieceValues_(const FractureModel& fractures)
{
    if (!this->layoutMatches(fractures)) {
        return false;
    }
    auto built = this->buildPieces_(fractures, /*allowNewSlots=*/false);
    if (!built || built->pieceSlot != this->pieceSlot_
        || built->connections.size() != this->connections_.size()) {
        return false;
    }
    for (std::size_t k = 0; k < this->connections_.size(); ++k) {
        if (built->connections[k].dof1 != this->connections_[k].dof1
            || built->connections[k].dof2 != this->connections_[k].dof2) {
            return false;
        }
    }
    for (const auto& s : built->slots) {
        this->bulkVolume_[s.slot] = s.pv;
        this->phase_[s.slot] = s.phase;
    }
    this->connections_ = std::move(built->connections);
    this->wellPerforations_ = std::move(built->perfs);
    this->updateBindChange_();
    return true;
}

template <class TypeTag>
void
FractureAuxCells<TypeTag>::updateBindChange_()
{
    Scalar totalTrans = 0.0;
    const auto gridDofLimit = this->simulator_.model().numGridDof();
    for (const auto& conn : this->connections_) {
        if (conn.dof1 < gridDofLimit || conn.dof2 < gridDofLimit) {
            totalTrans += conn.trans;
        }
    }
    Scalar totalPv = 0.0;
    for (unsigned slot = 0; slot < this->capacity_; ++slot) {
        totalPv += this->bulkVolume_[slot];
    }
    const auto rel = [](const Scalar now, const Scalar before) {
        if (before <= 0.0) {
            return (now > 0.0) ? Scalar{1} : Scalar{0};
        }
        return std::abs(now - before) / before;
    };
    this->lastBindChange_ = std::max(rel(totalTrans, this->lastTotalTrans_),
                                     rel(totalPv, this->lastTotalPv_));
    this->lastTotalTrans_ = totalTrans;
    this->lastTotalPv_ = totalPv;
}

// Per fracture: piece count and pore volumes, and the flow's piece pressure against the
// area-weighted pressure of the fracture's own solve (the accepted error of the piece grid).
template <class TypeTag>
void
FractureAuxCells<TypeTag>::pieceReport_(const FractureModel& fractures, const std::string& where) const
{
    this->perforationReport();
    if (!this->layoutMatches(fractures)) {
        OpmLog::info(fmt::format("PIECE-CHECK [{}] skipped: binding layout differs from "
                                 "fracture state", where));
        return;
    }
    const auto& model = this->simulator_.model();
    std::size_t f = 0;
    for (const auto& wellFractures : fractures.wellFractures()) {
        for (const auto& fracture : wellFractures) {
            const auto& ps = this->pieceSlot_[f];
            const auto areas = fracture.cellAreas();
            const auto& pOwn = fracture.fracturePressure();
            std::map<int, std::pair<Scalar, Scalar>> fine; // slot -> sum a p, sum a
            for (std::size_t t = 0; t < ps.size(); ++t) {
                if (ps[t] < 0 || t >= static_cast<std::size_t>(pOwn.size())) {
                    continue;
                }
                auto& [ap, a] = fine[ps[t]];
                ap += static_cast<Scalar>(areas[t] * pOwn[t][0]);
                a += static_cast<Scalar>(areas[t]);
            }
            std::vector<Scalar> pvs;
            Scalar diffArea = 0.0, areaSum = 0.0, maxDiff = 0.0;
            int slotAtMax = -1;
            for (const auto& [slot, s] : fine) {
                pvs.push_back(this->bulkVolume_[slot]);
                if (!(s.second > 0)) {
                    continue;
                }
                const auto dof = static_cast<unsigned>(this->localToGlobalDof(slot));
                const auto pAux = getValue(model.intensiveQuantities(dof, 0).fluidState()
                                               .pressure(this->phase_[slot]));
                const auto d = pAux - s.first / s.second;
                diffArea += d * s.second;
                areaSum += s.second;
                if (std::abs(d) > std::abs(maxDiff)) {
                    maxDiff = d;
                    slotAtMax = slot;
                }
            }
            std::sort(pvs.begin(), pvs.end());
            OpmLog::info(fmt::format(
                "PIECE-CHECK [{}] fracture {}: {} pieces from {} triangles, pv min {:.3g} "
                "median {:.3g} max {:.3g} m3; flow minus fracture pressure: area mean {:.4g} "
                "bar, largest {:.4g} bar (slot {})",
                where, f, pvs.size(), ps.size(),
                pvs.empty() ? 0.0 : pvs.front(), pvs.empty() ? 0.0 : pvs[pvs.size() / 2],
                pvs.empty() ? 0.0 : pvs.back(),
                (areaSum > 0) ? diffArea / areaSum / 1e5 : Scalar{0}, maxDiff / 1e5, slotAtMax));
            ++f;
        }
    }
}

} // namespace Opm

#endif // OPM_FRACTURE_AUX_CELLS_IMPL_HPP
