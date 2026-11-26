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

#include <config.h>

#include <opm/geomech/BuiltinMechSolver.hpp>

#include <opm/common/ErrorMacros.hpp>

#include <stdexcept>
#include <string>

namespace {
// data/best_practice/mech_lines.json without the inner preconditioner
const char* mechLinesHead = R"opmjson(
{
 "solver": "cg",
 "tol": "7e-6",
 "maxiter": "400",
 "tol_relative_to_load": "true",
 "verbosity": "1",
 "preconditioner": {
  "type": "mech_lines",
  "plane_theta": 0.3,
  "plane_comps": 3,
  "plane_cap": 200,
)opmjson";

const char* hypreInner = R"opmjson(
  "inner": {
   "type": "hypre",
   "max_levels": 25,
   "print_level": 0,
   "coarsen_type": 8,
   "strong_threshold": 0.7,
   "agg_num_levels": 0,
   "agg_interp_levels": 0,
   "max_row_sum": 0.8,
   "interp_type": 6,
   "relax_type": 6,
   "relax_order": 1,
   "max_coarse_size": 500,
   "num_sweeps": 1,
   "nodal": 0,
   "interp_vec_variant": 2,
   "num_functions": 3
  }
)opmjson";

const char* iluInner = R"opmjson(
  "inner": {
   "type": "ilu0"
  }
)opmjson";

// the multiplicative sweep degrades with the number of rank cuts; additive does not
const char* additiveMode = R"opmjson(
  "mode": "additive",
  "cheb_degree": 3,
)opmjson";
} // namespace

namespace Opm::Detail {

bool isBuiltinMechSolverAlias(const std::string& name)
{
    return name == "mech_lines";
}

PropertyTree builtinMechSolver(const std::string& name, int num_ranks, bool has_hypre)
{
    if (!isBuiltinMechSolverAlias(name)) {
        OPM_THROW(std::invalid_argument, "Unknown built-in mechanics solver: " + name);
    }
    std::string json = mechLinesHead;
    if (num_ranks > 2) {
        json += additiveMode;
    }
    json += has_hypre ? hypreInner : iluInner;
    json += " }\n}\n";
    return PropertyTree::fromJsonString(json);
}

PropertyTree builtinMechSolver(const std::string& name, int num_ranks)
{
#if HAVE_HYPRE
    return builtinMechSolver(name, num_ranks, true);
#else
    return builtinMechSolver(name, num_ranks, false);
#endif
}

} // namespace Opm::Detail
