/*
  Copyright 2015, 2020 SINTEF Digital, Mathematics and Cybernetics.
  Copyright 2015 IRIS AS
  Copyright 2015 Dr. Blatt - HPC-Simulation-Software & Services
  Copyright 2015 NTNU
  Copyright 2015 Statoil AS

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

#ifndef OPM_FLOW_GEOMECH_LINEARSOLVERPARAMETERS_HEADER_INCLUDED
#define OPM_FLOW_GEOMECH_LINEARSOLVERPARAMETERS_HEADER_INCLUDED

#include "opm/simulators/linalg/FlowLinearSolverParameters.hpp"


namespace Opm::Parameters {


struct LinearSolverMechReduction {
  using type = double;
    static constexpr type value = 1e-6;
};

struct LinearSolverMechMaxIter {
    static constexpr int value = 200;
};

struct LinearSolverMechVerbosity{
    static constexpr int value = 0;
};

struct LinearSolverMech{
    static constexpr auto value = "mech_lines";
};

struct MechMaxUnconvergedSolves {
    static constexpr int value = 0;
};

struct LinearSolverMechPrintJsonDefinition {
    static constexpr auto value = true;
};

}

namespace Opm {

    /// This class carries all parameters for the NewtonIterationBlackoilInterleaved class.
    struct FlowLinearSolverParametersGeoMech : public FlowLinearSolverParameters
    {
        template <class TypeTag>
        void init()
        {
            // TODO: these parameters have undocumented non-trivial dependencies
            linear_solver_reduction_ = Parameters::Get< Parameters::LinearSolverMechReduction>();
            linear_solver_maxiter_ = Parameters::Get< Parameters::LinearSolverMechMaxIter>();
            linear_solver_verbosity_ = Parameters::Get< Parameters::LinearSolverMechVerbosity>();
            linsolver_ = Parameters::Get< Parameters::LinearSolverMech>();
            linear_solver_print_json_definition_ = Parameters::Get< Parameters::LinearSolverMechPrintJsonDefinition>();
            linsolver_ = Parameters::Get< Parameters::LinearSolverMech>();
        }

        template <class TypeTag>
        static void registerParameters()
        {
          Parameters::Register< Parameters::LinearSolverMechReduction>("The minimum reduction of the residual which the mechanics linear solver must achieve. "
                                                                     "Used by ilu0, amg and umfpack only; mech_lines and JSON files set their own tol");
          Parameters::Register< Parameters::LinearSolverMechMaxIter>("The maximum number of iterations of the mechanics linear solver. "
                                                                   "Used by ilu0, amg and umfpack only; mech_lines and JSON files set their own maxiter");
          Parameters::Register< Parameters::LinearSolverMechVerbosity>("The verbosity level of the mechanics linear solver (0: off, 2: all). "
                                                                     "Used by ilu0, amg and umfpack only; mech_lines and JSON files set their own verbosity");
          Parameters::Register< Parameters::LinearSolverMech>("Mechanics linear solver: mech_lines (default; CG with line/plane blocks, multiplicative "
                                                         "on up to 2 ranks, additive Chebyshev degree 3 on more, ILU0 inner without HYPRE), "
                                                         "ilu0, amg, umfpack, or a JSON file ending in '.json'");
          Parameters::Register< Parameters::MechMaxUnconvergedSolves>("Number of unconverged mechanics solves the run may continue on "
                                                                    "(where the time step cannot be cut); one more stops the run. -1: no limit");
          Parameters::Register< Parameters::LinearSolverMechPrintJsonDefinition>("Write the JSON definition of the linear solver setup to the DBG file.");
        }

        FlowLinearSolverParametersGeoMech() { reset(); }

        // set default values
        void reset()
        {
            linear_solver_reduction_  = 1e-6;
            linear_solver_maxiter_    = 200;
            linsolver_                = "mech_lines";
        }
    };


} // namespace Opm

#endif // OPM_FLOW_GEOMECH_LINEARSOLVERPARAMETERS_HEADER_INCLUDED
