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

#ifndef OPM_GEOMECH_BUILTIN_MECH_SOLVER_HPP
#define OPM_GEOMECH_BUILTIN_MECH_SOLVER_HPP

#include <opm/simulators/linalg/PropertyTree.hpp>

#include <string>

namespace Opm::Detail {

bool isBuiltinMechSolverAlias(const std::string& name);

//! The tree depends on the number of ranks sharing the mechanics grid.
PropertyTree builtinMechSolver(const std::string& name, int num_ranks);

//! As builtinMechSolver, with the inner AMG chosen explicitly (ILU0 when has_hypre is false).
PropertyTree builtinMechSolver(const std::string& name, int num_ranks, bool has_hypre);

} // namespace Opm::Detail

#endif
