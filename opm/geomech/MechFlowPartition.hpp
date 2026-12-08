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
#ifndef OPM_MECH_FLOW_PARTITION_HPP
#define OPM_MECH_FLOW_PARTITION_HPP

#include <opm/geomech/MechGridPartition.hpp>
#if HAVE_GEOMECH_MECH_COARSENING
#include <opm/geomech/MechCoarsenPartition.hpp>
#endif

#include <opm/grid/cpgrid/RetainedCornerPointInput.hpp>
#include <opm/models/utils/basicproperties.hh>
#include <opm/models/utils/propertysystem.hh>

namespace Opm::MechPartition
{

/// Partition the flow grid by the mechanics coarsening, when one is asked for.
/// Call from main(), before the simulator is created.
template <class TypeTag>
void installFlowPartition(int argc, char** argv)
{
    const auto thin = argFromArgs(argc, argv, "--mech-thin-cell-thickness");
    if ((!thin.empty() && std::stod(thin) > 0.0)
        || argFromArgs(argc, argv, "--mech-grid") == "separate"
        || (!argFromArgs(argc, argv, "--mech-sector-file").empty()
            && argFromArgs(argc, argv, "--mech-sector-file") != "none")) {
        // The mechanics grid is rebuilt from the corner-point input.
        RetainCornerPointInput::enable();
    }
    const auto sector = argFromArgs(argc, argv, "--mech-sector-file");
    if (!sector.empty() && sector != "none") {
        using Vanguard = GetPropType<TypeTag, Properties::Vanguard>;
        Vanguard::setExternalLoadBalancer(
            [sector](const Dune::CpGrid& grid) { return sectorFlowPartition(grid, sector); });
        return;
    }
    const auto file = argFromArgs(argc, argv, "--mech-coarsen-file");
    if (file.empty() || file == "none") {
        return;
    }
#if !HAVE_GEOMECH_MECH_COARSENING
    OPM_THROW(std::runtime_error, "--mech-coarsen-file needs a build with -DGEOMECH_MECH_COARSENING=ON");
#else
    const auto requests = readRecords(file);
    // The mechanics grid is a coarsening of what flow was built from, so the
    // processing has to keep that description.
    RetainCornerPointInput::enable();
    using Vanguard = GetPropType<TypeTag, Properties::Vanguard>;
    Vanguard::setExternalLoadBalancer(
        [requests](const Dune::CpGrid& grid) { return flowPartition(grid, requests); });
#endif
}

} // namespace Opm::MechPartition

#endif // OPM_MECH_FLOW_PARTITION_HPP
