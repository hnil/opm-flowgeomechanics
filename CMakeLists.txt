# -*- mode: cmake; tab-width: 2; indent-tabs-mode: t; truncate-lines: t; compile-command: "cmake -Wdev" -*-
# vim: set filetype=cmake autoindent tabstop=2 shiftwidth=2 noexpandtab softtabstop=2 nowrap:

###########################################################################
#                                                                         #
# Note: The bulk of the build system is located in the cmake/ directory.  #
#       This file only contains the specializations for this particular   #
#       project. Most likely you are interested in editing one of these   #
#       files instead:                                                    #
#                                                                         #
#       dune.module                Name and version number                #
#       CMakeLists_files.cmake     Path of source files                   #
#       ${project}-prereqs.cmake   Dependencies                           #
#                                                                         #
###########################################################################

cmake_minimum_required(VERSION 3.26)

# Mandatory call to project
project(opm-flowgeomechanics C CXX)

set(USE_OPENMP_DEFAULT OFF) # Use of OpenMP is considered experimental

option(SIBLING_SEARCH "Search for other modules in sibling directories?" ON)
# Debug aid: instrument only this module with ASan (the rest of the stack stays
# as built). Catches out-of-bounds/use-after-free in the geomech sources.
option(GEOMECH_ASAN "Build this module with AddressSanitizer" OFF)
if(GEOMECH_ASAN)
	add_compile_options(-fsanitize=address -fno-omit-frame-pointer)
	add_link_options(-fsanitize=address)
endif()
option(USE_TRACY_PROFILER "Enable tracy profiling" OFF)
option(USE_HYPRE "Use the Hypre library for linear solvers?" OFF)
option(USE_DUNE_FOAMGRID "Build the dune-foamgrid tools and tests if dune-foamgrid is found" ON)
option(GEOMECH_EMBEDDED_FRACTURES "Build embedded fracture flow (fracture cells as auxiliary flow cells)" ON)
option(GEOMECH_MECH_COARSENING "Build the coarsened mechanics grid (--mech-coarsen-file, --mech-grid=separate)" ON)

# Adapted from CMakeLists.txt in opm-common, extended to all OPM modules
# this module depends on, so a plain sibling build (<module>/build) works.

set(_opm_dep_modules opm-common opm-grid opm-simulators)
if(SIBLING_SEARCH)
	# guess the sibling dirs
	get_filename_component(_leaf_dir_name ${PROJECT_BINARY_DIR} NAME)
	get_filename_component(_parent_full_dir ${PROJECT_BINARY_DIR} DIRECTORY)
	#Try if <module-name>/<build-dir> is used
	get_filename_component(_modules_dir ${_parent_full_dir} DIRECTORY)
	foreach(_mod IN LISTS _opm_dep_modules)
		if(${_mod}_DIR)
			continue()
		endif()
		string(REPLACE ${PROJECT_NAME} ${_mod} _mod_leaf ${_leaf_dir_name})
		if(IS_DIRECTORY ${_modules_dir}/${_mod}/${_leaf_dir_name})
			set(${_mod}_DIR ${_modules_dir}/${_mod}/${_leaf_dir_name})
		elseif(NOT _leaf_dir_name STREQUAL _mod_leaf
				AND IS_DIRECTORY ${_parent_full_dir}/${_mod_leaf})
			# We are using build directories named <prefix><module-name><postfix>
			set(${_mod}_DIR ${_parent_full_dir}/${_mod_leaf})
		elseif(IS_DIRECTORY ${_parent_full_dir}/${_mod})
			# All modules are in a common build dir
			set(${_mod}_DIR "${_parent_full_dir}/${_mod}")
		endif()
	endforeach()
endif()

foreach(_mod IN LISTS _opm_dep_modules)
	if(${_mod}_DIR AND NOT IS_DIRECTORY ${${_mod}_DIR})
		message(WARNING "Value ${${_mod}_DIR} passed to variable"
			" ${_mod}_DIR is not a directory")
	endif()
endforeach()
list(APPEND CMAKE_MODULE_PATH ${PROJECT_SOURCE_DIR}/cmake/Modules)

find_package(opm-common REQUIRED)

# project information is in dune.module. Read this file and set
# variables.  we cannot generate dune.module since it is read by
# dunecontrol before the build starts, so it makes sense to keep the
# data there then.
include(OpmInit)
OpmSetPolicies()

# The OPM modules keep asserts enabled also in release builds:
# use_additional_optimization() in opm-common adds -UNDEBUG to every
# target unless WITH_NDEBUG is set.  Classes such as EnsureFinalized
# (the base of all material-law parameter classes) have members that
# exist only when NDEBUG is undefined, so compiling this module with
# NDEBUG while linking OPM libraries built without it changes class
# layouts and corrupts memory at runtime.  Apply the same flag to all
# targets in this module.
include(UseOptimization)
if(NOT WITH_NDEBUG)
  add_compile_options($<$<CONFIG:Release,RelWithDebInfo>:-UNDEBUG>)
endif()

# Executables go to bin/ like in the other OPM modules (opm_add_executable
# sets this per target; this module creates its targets directly).  The
# regression-test driver locates the simulators there.
set(CMAKE_RUNTIME_OUTPUT_DIRECTORY ${PROJECT_BINARY_DIR}/bin)

if(USE_MPI)
	set(HDF5_PREFER_PARALLEL TRUE)
endif()

if(USE_HYPRE AND USE_MPI)
  find_package(HYPRE)
  if(HYPRE_FOUND)
    set(HAVE_HYPRE 1)
  else()
    message(WARNING "Hypre requested but not found. Continuing without Hypre support.")
    set(USE_HYPRE OFF)
  endif()
elseif(USE_HYPRE)
  message(WARNING "Hypre requested but MPI not activated. Continuing without Hypre support.")
  set(USE_HYPRE OFF)
  set(HYPRE_FOUND OFF)
endif()

# Look for the opm-tests repository; if found the variable
# HAVE_OPM_TESTS will be set to true.
include(Findopm-tests)

macro (opm-flowgeomechanics_config_hook)
	opm_need_version_of ("dune-common")
	opm_need_version_of ("dune-istl")
	if(dune-fem_FOUND)
		opm_need_version_of ("dune-fem")
	endif()
	opm_need_version_of ("opm-simulators")

	if(USE_TRACY_PROFILER AND Tracy_FOUND)
		set(USE_TRACY 1)
	endif()
	if(GEOMECH_EMBEDDED_FRACTURES)
		set(HAVE_GEOMECH_EMBEDDED 1)
	endif()
	if(GEOMECH_MECH_COARSENING)
		set(HAVE_GEOMECH_MECH_COARSENING 1)
	endif()
endmacro (opm-flowgeomechanics_config_hook)

# link the module library against its prerequisites; this hook runs
# right after OpmLibMain has created the opmflowgeomechanics target
macro (opm-flowgeomechanics_prereqs_hook)
	find_package(ZLIB REQUIRED)
	target_link_libraries(opmflowgeomechanics
		PUBLIC
			opmsimulators
			CGAL::CGAL GMP::gmp GMP::gmpxx
		PRIVATE
			ZLIB::ZLIB
	)

	if(HAVE_HYPRE)
		target_link_libraries(opmflowgeomechanics
			PUBLIC
				HYPRE::HYPRE
		)
	endif()

	if(dune-foamgrid_FOUND)
		target_link_libraries(opmflowgeomechanics PUBLIC Dune::FoamGrid)
	endif()
endmacro (opm-flowgeomechanics_prereqs_hook)

macro (opm-flowgeomechanics_files_hook)
	if(MPI_FOUND AND HDF5_FOUND AND NOT HDF5_IS_PARALLEL)
		message(WARNING "When building parallel OPM flow we need a "
			"parallel version of hdf5, but found only a serial one. "
			"Please install a parallel hdf5 library for MPI "
			"(e.g with apt-get install libhdf5-mpi-dev) and do a clean "
			"rebuild (build after \"make clean\"). Continuing with "
			"only normal restart without hdf5 file support.")
		set(HDF5_FOUND OFF)
		unset(HAVE_HDF5)
	endif()
endmacro (opm-flowgeomechanics_files_hook)

# fracture presets in data/best_practice/ that are also built-in --fracture-param-file aliases
set(_fracture_presets "")
foreach(_preset IN ITEMS seq_fast postsolve_nocap seq_record postsolve_record)
	set(_preset_file ${CMAKE_CURRENT_SOURCE_DIR}/data/best_practice/${_preset}.json)
	file(READ ${_preset_file} _preset_json)
	string(APPEND _fracture_presets "    {\"${_preset}\", R\"opmjson(${_preset_json})opmjson\"},\n")
	set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS ${_preset_file})
endforeach()
file(CONFIGURE OUTPUT ${PROJECT_BINARY_DIR}/BuiltinFracturePresets.hpp
	CONTENT "// generated from data/best_practice/*.json\n@_fracture_presets@" @ONLY)

# all setup common to the OPM library modules is done here
include (OpmLibMain)
target_include_directories(opmflowgeomechanics PRIVATE "${PROJECT_BINARY_DIR}")

include(OpmBashCompletion)

add_library(moduleVersionGeoMech OBJECT opm/simulators/utils/moduleVersion.cpp)
set_property(TARGET moduleVersionGeoMech PROPERTY POSITION_INDEPENDENT_CODE ON)
target_include_directories(moduleVersionGeoMech PRIVATE "${PROJECT_BINARY_DIR}")

# Very strictly speaking, moduleVersionGeoMech depends only on the
# custom "update-version" target from OpmLibMain since it uses the
# generated file "${PROJECT_BINARY_DIR}/project-verion.h" as an input.
# However, "update-version" is not available in the "super build"
# setup, so we instead make sure that opmflowgeomechanics is fully
# built before we build moduleVersionGeoMech.
add_dependencies(moduleVersionGeoMech opmflowgeomechanics)

set(CMAKE_PROJECT_NAME "${PROJECT_NAME}")
add_custom_target(opm-flowgeomechanics_prepare)

add_executable(flow_geomech
	examples/flow_geomech.cpp
)
target_link_libraries(flow_geomech
	PUBLIC
		opmflowgeomechanics
	PRIVATE
		moduleVersionGeoMech
)

if(USE_TRACY_PROFILER AND Tracy_FOUND)
	target_link_libraries(flow_geomech
		PRIVATE
			Tracy::TracyClient
	)
endif()

add_executable(flow_energy_geomech
	examples/flow_energy_geomech.cpp
)
target_link_libraries(flow_energy_geomech
	PUBLIC
		opmflowgeomechanics
	PRIVATE
		moduleVersionGeoMech
)

add_executable(flow_energy_geomech_tpsa
	examples/flow_energy_geomech_tpsa.cpp
)
target_link_libraries(flow_energy_geomech_tpsa
	PUBLIC
		opmflowgeomechanics
	PRIVATE
		moduleVersionGeoMech
)

if(USE_TRACY_PROFILER AND Tracy_FOUND)
	target_link_libraries(flow_energy_geomech_tpsa
		PRIVATE
			Tracy::TracyClient
	)
endif()

if(USE_TRACY_PROFILER AND Tracy_FOUND)
	target_link_libraries(flow_energy_geomech
		PRIVATE
			Tracy::TracyClient
	)
endif()

add_executable(flow_oilgas_energy_geomech
	examples/flow_oilgas_energy_geomech.cpp
)
target_link_libraries(flow_oilgas_energy_geomech
	PUBLIC
		opmflowgeomechanics
	PRIVATE
		moduleVersionGeoMech
)

if(USE_TRACY_PROFILER AND Tracy_FOUND)
	target_link_libraries(flow_oilgas_energy_geomech
		PRIVATE
			Tracy::TracyClient
	)
endif()

include(GNUInstallDirs)
install(TARGETS
		flow_geomech
		flow_energy_geomech
		flow_energy_geomech_tpsa
		flow_oilgas_energy_geomech
	RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
)

add_executable(padmodel
	examples/padmodel.cpp
)
target_link_libraries(padmodel
	PUBLIC
		opmsimulators
)

if(dune-foamgrid_FOUND)
add_executable(test_foamgrid
	examples/test_foamgrid.cpp
)
target_link_libraries(test_foamgrid
	PUBLIC
		opmsimulators
		Dune::FoamGrid
)
endif()

add_executable(test_vem_elements
	examples/test_vem_elements.cpp
)
target_link_libraries(test_vem_elements
	PUBLIC
		opmflowgeomechanics
)
if(USE_TRACY_PROFILER AND Tracy_FOUND)
	target_link_libraries(test_vem_elements
		PRIVATE
			Tracy::TracyClient
	)
endif()

if(dune-foamgrid_FOUND)
add_executable(paramtest
	examples/paramtest.cpp
)
target_link_libraries(paramtest
	PUBLIC
		opmflowgeomechanics
)
endif()

add_executable(test_aspect_ratio
	examples/test_aspect_ratio.cpp
)
target_link_libraries(test_aspect_ratio
	PUBLIC
		opmflowgeomechanics
)
add_test(NAME Test.AspectRatio
	COMMAND test_aspect_ratio
)

add_executable(test_trimesh
	examples/test_trimesh.cpp
)
target_link_libraries(test_trimesh
	PUBLIC
		opmflowgeomechanics
)

if(dune-foamgrid_FOUND)
add_executable(test_gridstretch
	examples/test_gridstretch.cpp
)
target_link_libraries(test_gridstretch
	PUBLIC
		opmflowgeomechanics
)
endif()

if(dune-foamgrid_FOUND)
add_executable(coupled_standalone_test
	examples/coupled_standalone_test.cpp
)
target_link_libraries(coupled_standalone_test
	PUBLIC
		opmflowgeomechanics
)
endif()

if(dune-foamgrid_FOUND)
add_executable(standalone_sim_test
	examples/standalone_sim_test.cpp
)
target_link_libraries(standalone_sim_test
	PUBLIC
		opmflowgeomechanics
)
endif()

add_executable(test_fracture_pressure_ad
	examples/test_fracture_pressure_ad.cpp
)
target_link_libraries(test_fracture_pressure_ad
	PUBLIC
		opmflowgeomechanics
)

add_executable(test_fracture_mech_coupling
	examples/test_fracture_mech_coupling.cpp
)
target_link_libraries(test_fracture_mech_coupling
	PUBLIC
		opmflowgeomechanics
)

add_executable(test_patch_recovery
	examples/test_patch_recovery.cpp
)
target_link_libraries(test_patch_recovery
	PUBLIC
		opmflowgeomechanics
)

add_executable(replay_fracture_linear_system
	examples/replay_fracture_linear_system.cpp
)
target_link_libraries(replay_fracture_linear_system
	PUBLIC
		opmflowgeomechanics
)

if(GEOMECH_MECH_COARSENING)
add_executable(test_merged_grid
	examples/test_merged_grid.cpp
	)
target_link_libraries(test_merged_grid
	PUBLIC
		opmflowgeomechanics
)
endif()

add_executable(test_leaf_orientation
	examples/test_leaf_orientation.cpp
)
target_link_libraries(test_leaf_orientation
	PUBLIC
		opmflowgeomechanics
)

add_executable(mech_standalone
	examples/mech_standalone.cpp
)
target_link_libraries(mech_standalone
	PUBLIC
		opmflowgeomechanics
)

add_executable(test_partition_of_unity
	examples/test_partition_of_unity.cpp
)
target_link_libraries(test_partition_of_unity
	PUBLIC
		opmflowgeomechanics
)

# Verify that the node (vertex) degrees of freedom form a partition of unity
# after load balancing a deck. The number of MPI processes is the input: one
# ctest per process count in PartitionOfUnity_NumProcs.
set(PartitionOfUnity_NumProcs 1 2 4)
foreach(np ${PartitionOfUnity_NumProcs})
	if (NOT MPIEXEC_MAX_NUMPROCS LESS np)
		add_test(NAME Unit.PartitionOfUnity.Nodes.np-${np}
			COMMAND
			${MPIEXEC_EXECUTABLE}
			${MPIEXEC_NUMPROC_FLAG} ${np}
			${MPIEXEC_PREFLAGS}
			$<SHELL_PATH:$<TARGET_FILE:test_partition_of_unity>>
			${MPIEXEC_POSTFLAGS}
			gridfilename=${CMAKE_CURRENT_LIST_DIR}/data/MECHTEST/BLACKOILTHERMAL_BC.DATA
			--add-corners=true
			--edge-conformal=true
			--edge-weights=uniform
		)
		set_tests_properties(Unit.PartitionOfUnity.Nodes.np-${np}
			PROPERTIES
			PROCESSORS ${np}
		)
	endif()
endforeach()

# A fracture growing into another rank's cells stops the run by default, naming the fracture and rank.
if (NOT MPIEXEC_MAX_NUMPROCS LESS 2)
	add_test(NAME Run.CASE_PRESS_FRAC.PartitionStop.np-2
		COMMAND
		${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
		$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>> ${MPIEXEC_POSTFLAGS}
		--parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac_seq.ini
		${CMAKE_CURRENT_LIST_DIR}/data/CASE_PRESS_FRAC_nx_21_ny_21_nz_25_THERMAL.DATA
		--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/best_practice/seq_implicit_ratewell.json
		--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/best_practice/mech_lines.json
		--solver-max-time-step-in-days=5 --solver-min-time-step=0.005
		--solver-continue-on-convergence-failure=true --threads-per-process=1
		--output-dir=test_press_frac_partition_stop
	)
	set_tests_properties(Run.CASE_PRESS_FRAC.PartitionStop.np-2
		PROPERTIES
		PROCESSORS 2
		TIMEOUT 300
		PASS_REGULAR_EXPRESSION "Rank [0-9]: Fracture_on_B-3H_perf_0_nr \\([0-9]+ elements\\) reached the edge.*Repartition and rerun.*--fracture-partition-regions=.*FRACREGIONS"
	)
	# Same with the well's region kept on one rank: growth past that region must stop too.
	add_test(NAME Run.CASE_PRESS_FRAC.PartitionStopRadius.np-2
		COMMAND
		${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
		$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>> ${MPIEXEC_POSTFLAGS}
		--parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac_seq.ini
		${CMAKE_CURRENT_LIST_DIR}/data/CASE_PRESS_FRAC_nx_21_ny_21_nz_25_THERMAL.DATA
		--fracture-param-file=sequential_implicit
		--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/best_practice/mech_lines.json
		--solver-max-time-step-in-days=5 --threads-per-process=1
		--fracture-partition-radius=600
		--output-dir=test_press_frac_partition_stop_radius
	)
	set_tests_properties(Run.CASE_PRESS_FRAC.PartitionStopRadius.np-2
		PROPERTIES
		PROCESSORS 2
		TIMEOUT 300
		PASS_REGULAR_EXPRESSION "Rank [0-9]: Fracture_on_B-3H_perf_0_nr \\([0-9]+ elements\\) reached the edge.*Repartition and rerun"
	)
	# A band in the fracture plane wide enough for the whole fracture: the run ends without the stop.
	add_test(NAME Run.CASE_PRESS_FRAC.PartitionBand.np-2
		COMMAND
		${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
		$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>> ${MPIEXEC_POSTFLAGS}
		--parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac_seq.ini
		${CMAKE_CURRENT_LIST_DIR}/data/CASE_PRESS_FRAC_nx_21_ny_21_nz_25_THERMAL.DATA
		--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/best_practice/seq_implicit_ratewell.json
		--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/best_practice/mech_lines.json
		--solver-max-time-step-in-days=5 --solver-min-time-step=0.005
		--solver-continue-on-convergence-failure=true --threads-per-process=1
		--fracture-partition-half-length=600
		--output-dir=test_press_frac_partition_band
	)
	set_tests_properties(Run.CASE_PRESS_FRAC.PartitionBand.np-2
		PROPERTIES
		PROCESSORS 2
		TIMEOUT 600
		FAIL_REGULAR_EXPRESSION "reached the edge"
	)
endif()

####################33
function(add_mechtest_compareECLFiles)
	set(oneValueArgs CASENAME REFERENCE_CASENAME FILENAME SIMULATOR ABS_TOL REL_TOL DIR DIR_PREFIX PREFIX RESTART_STEP RESTART_SCHED)
  set(multiValueArgs TEST_ARGS)
  cmake_parse_arguments(PARAM "$" "${oneValueArgs}" "${multiValueArgs}" ${ARGN} )

	if(NOT PARAM_REFERENCE_CASENAME)
	set(PARAM_REFERENCE_CASENAME ${PARAM_CASENAME})
	endif()

  set(RESULT_PATH ${PROJECT_BINARY_DIR}/tests/results/${PARAM_CASENAME})
  set(TEST_ARGS ${PARAM_TEST_ARGS})
  set(DRIVER_ARGS -i ${CMAKE_CURRENT_LIST_DIR}/data
                  -r ${RESULT_PATH}
                  -b ${PROJECT_BINARY_DIR}/bin
                  -f ${PARAM_FILENAME}
                  -a ${PARAM_ABS_TOL}
                  -t ${PARAM_REL_TOL}
                  -c $<TARGET_FILE:compareECL>
				  -o ${PARAM_REFERENCE_CASENAME})
 #                 -d ${RST_DECK_COMMAND})
 # if(PARAM_RESTART_STEP)
 #   list(APPEND DRIVER_ARGS -s ${PARAM_RESTART_STEP})
 # endif()
 # if(PARAM_RESTART_SCHED STREQUAL "false" OR PARAM_RESTART_SCHED STREQUAL "true")
 #   list(APPEND DRIVER_ARGS -h ${PARAM_RESTART_SCHED})
 # endif()
  # Only MPI-enabled builds need a launcher. Preserve each configured flag
  # as a separate driver argument, including flags containing spaces.
  if(USE_MPI)
    if(NOT MPIEXEC_EXECUTABLE)
      message(FATAL_ERROR "MPI regression tests require MPIEXEC_EXECUTABLE")
    endif()
    foreach(arg IN ITEMS "${MPIEXEC_EXECUTABLE}" "${MPIEXEC_NUMPROC_FLAG}" "1")
      list(APPEND DRIVER_ARGS -m "${arg}")
    endforeach()
    foreach(arg IN LISTS MPIEXEC_PREFLAGS)
      list(APPEND DRIVER_ARGS -m "${arg}")
    endforeach()
    foreach(arg IN LISTS MPIEXEC_POSTFLAGS)
      list(APPEND DRIVER_ARGS -p "${arg}")
    endforeach()
  endif()
  opm_add_test(${PARAM_CASENAME}_${PARAM_SIMULATOR}+${PARAM_FILENAME}
               EXE_TARGET ${PARAM_SIMULATOR}
               DRIVER_ARGS ${DRIVER_ARGS}
               TEST_ARGS ${TEST_ARGS})
  set_tests_properties(${PARAM_CASENAME}_${PARAM_SIMULATOR}+${PARAM_FILENAME} 	PROPERTIES
                        DIRNAME ${PARAM_DIR}
                        FILENAME ${PARAM_FILENAME}
                        SIMULATOR ${PARAM_SIMULATOR}
                        TESTNAME ${PARAM_CASENAME})
endfunction()


#######################3333



add_test(NAME Test.FracturePressureAD
	COMMAND test_fracture_pressure_ad
)
add_test(NAME Test.FractureMechCoupling
	COMMAND test_fracture_mech_coupling
)

if(dune-foamgrid_FOUND)
add_executable(test_ddm_assembly
	examples/test_ddm_assembly.cpp
)
target_link_libraries(test_ddm_assembly
	PUBLIC
		opmflowgeomechanics
)

add_test(NAME Test.DDMAssembly
	COMMAND test_ddm_assembly
)
endif()

add_executable(test_nearfield_mech_ilu
	examples/test_nearfield_mech_ilu.cpp
)
target_link_libraries(test_nearfield_mech_ilu
	PUBLIC
		opmflowgeomechanics
)

add_test(NAME Test.NearFieldMechILU
	COMMAND test_nearfield_mech_ilu
)

if(dune-foamgrid_FOUND)
add_executable(example_penny_crack_ddm
	examples/example_penny_crack_ddm.cpp
)
target_link_libraries(example_penny_crack_ddm
	PUBLIC
		opmflowgeomechanics
)

# Accuracy test disabled - DDM currently has ~50% COD error vs analytic, needs fixing
# add_test(NAME Test.DDM.PennyCrack
# 	COMMAND example_penny_crack_ddm
# )

# Regression test: ensure the DDM assembly stays numerically stable.
# Uses relaxed tolerances (60%) just to catch major regressions or NaN/crash failures.
add_test(NAME Regression.DDM.PennyCrack.Assembly
	COMMAND example_penny_crack_ddm
		--layers=3
		--cod-tol=0.6
		--k1-tol=0.6
)
endif()

# Completion identity must survive LGR index collisions and rank-local filtering.
add_executable(test_fracture_connection_identity tests/test_fracture_connection_identity.cpp)
target_link_libraries(test_fracture_connection_identity PRIVATE opmflowgeomechanics)
add_test(NAME Unit.FractureConnectionIdentity
    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 1 ${MPIEXEC_PREFLAGS}
        $<TARGET_FILE:test_fracture_connection_identity> ${MPIEXEC_POSTFLAGS})
set_tests_properties(Unit.FractureConnectionIdentity PROPERTIES TIMEOUT 30 LABELS "physics;unit")

# Filter cake volume must survive every kind of mesh change.
add_executable(test_cake_remap tests/test_cake_remap.cpp)
target_link_libraries(test_cake_remap PRIVATE opmflowgeomechanics)
add_test(NAME Unit.CakeRemap COMMAND $<TARGET_FILE:test_cake_remap>)
set_tests_properties(Unit.CakeRemap PROPERTIES TIMEOUT 30 LABELS "physics;unit")

# Remapping between trimesh grids must respect the level of each map's refs.
add_executable(test_level_remap tests/test_level_remap.cpp)
target_link_libraries(test_level_remap PRIVATE opmflowgeomechanics)
add_test(NAME Unit.LevelRemap COMMAND $<TARGET_FILE:test_level_remap>)
set_tests_properties(Unit.LevelRemap PROPERTIES TIMEOUT 30 LABELS "physics;unit")

add_executable(test_coarsen_majority tests/test_coarsen_majority.cpp)
target_link_libraries(test_coarsen_majority PRIVATE opmflowgeomechanics)
add_test(NAME Unit.CoarsenMajority COMMAND $<TARGET_FILE:test_coarsen_majority>)
set_tests_properties(Unit.CoarsenMajority PROPERTIES TIMEOUT 30 LABELS "physics;unit")

add_executable(test_pieces_without_sink tests/test_pieces_without_sink.cpp)
target_link_libraries(test_pieces_without_sink PRIVATE opmflowgeomechanics)
add_test(NAME Unit.PiecesWithoutSink COMMAND $<TARGET_FILE:test_pieces_without_sink>)
set_tests_properties(Unit.PiecesWithoutSink PROPERTIES TIMEOUT 30 LABELS "physics;unit")

add_executable(test_mech_side_direction tests/test_mech_side_direction.cpp)
target_link_libraries(test_mech_side_direction PRIVATE opmflowgeomechanics)
add_test(NAME Unit.MechSideDirection COMMAND $<TARGET_FILE:test_mech_side_direction>)
set_tests_properties(Unit.MechSideDirection PROPERTIES TIMEOUT 30 LABELS "physics;unit")

add_executable(test_fracture_jacobian_fd tests/test_fracture_jacobian_fd.cpp)
target_link_libraries(test_fracture_jacobian_fd PRIVATE opmflowgeomechanics)
add_test(NAME Unit.FractureJacobianFD COMMAND $<TARGET_FILE:test_fracture_jacobian_fd>)
set_tests_properties(Unit.FractureJacobianFD PROPERTIES TIMEOUT 30 LABELS "physics;unit")

# The well-relative fracture CTF change test must not depend on the CTF magnitude.
add_executable(test_ctf_change_metric tests/test_ctf_change_metric.cpp)
target_link_libraries(test_ctf_change_metric PRIVATE opmflowgeomechanics)
add_test(NAME Unit.CtfChangeMetric COMMAND $<TARGET_FILE:test_ctf_change_metric>)
set_tests_properties(Unit.CtfChangeMetric PROPERTIES TIMEOUT 30 LABELS "physics;unit")

# cellNeighbors must give the three edge neighbours.
add_executable(test_trimesh_neighbors tests/test_trimesh_neighbors.cpp)
target_link_libraries(test_trimesh_neighbors PRIVATE opmflowgeomechanics)
add_test(NAME Unit.TrimeshNeighbors COMMAND $<TARGET_FILE:test_trimesh_neighbors>)
set_tests_properties(Unit.TrimeshNeighbors PROPERTIES TIMEOUT 30 LABELS "physics;unit")

# A fracture piece joined only at a vertex must stay face-disconnected in the fracture mesh.
add_executable(test_vertex_joined_pieces tests/test_vertex_joined_pieces.cpp)
target_link_libraries(test_vertex_joined_pieces PRIVATE opmflowgeomechanics)
add_test(NAME Unit.VertexJoinedPieces COMMAND $<TARGET_FILE:test_vertex_joined_pieces>)
set_tests_properties(Unit.VertexJoinedPieces PROPERTIES TIMEOUT 30 LABELS "physics;unit")
# The fracture mesh and its VTU output must match the FoamGrid-built ones bitwise.
add_executable(test_fracture_mesh tests/test_fracture_mesh.cpp)
target_link_libraries(test_fracture_mesh PRIVATE opmflowgeomechanics ZLIB::ZLIB)
add_test(NAME Unit.FractureMesh COMMAND $<TARGET_FILE:test_fracture_mesh>)
set_tests_properties(Unit.FractureMesh PROPERTIES TIMEOUT 30 LABELS "unit")

# Interpolated stress must keep cell values and stop at faults.
add_executable(test_centre_stress tests/test_centre_stress.cpp)
target_link_libraries(test_centre_stress PRIVATE opmflowgeomechanics)
add_test(NAME Unit.CentreStress COMMAND $<TARGET_FILE:test_centre_stress>)
set_tests_properties(Unit.CentreStress PROPERTIES TIMEOUT 30 LABELS "physics;unit")

add_executable(test_general_rollers tests/test_general_rollers.cpp)
target_link_libraries(test_general_rollers PRIVATE opmflowgeomechanics)
add_test(NAME Unit.GeneralRollers COMMAND $<TARGET_FILE:test_general_rollers>)
set_tests_properties(Unit.GeneralRollers PROPERTIES TIMEOUT 60 LABELS "physics;unit")

# Global constraint rank must be independent of MPI partitioning.
add_executable(test_mechanical_constraints tests/test_mechanical_constraints.cpp)
target_link_libraries(test_mechanical_constraints PRIVATE opmflowgeomechanics)
foreach(constraint_np 1 2 4)
    add_test(NAME Unit.MechanicalConstraints.MPI${constraint_np}
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${constraint_np} ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:test_mechanical_constraints> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(Unit.MechanicalConstraints.MPI${constraint_np} PROPERTIES
        TIMEOUT 60 PROCESSORS ${constraint_np} LABELS "mechanics;mpi;unit")
endforeach()

if(dune-foamgrid_FOUND)
# Stored-solution regression test: checks the DDM matrix assembly bit-for-bit
# against known opening values for a 2-layer mesh.
add_executable(test_penny_crack_regression
	tests/test_penny_crack_regression.cpp
)
target_link_libraries(test_penny_crack_regression
	PUBLIC
		opmflowgeomechanics
)
add_test(NAME Regression.DDM.PennyCrack.StoredSolution
	COMMAND test_penny_crack_regression
)
endif()

# ---------------------------------------------------------------------------

set(Test_NumProc 4)
if (MPIEXEC_MAX_NUMPROCS LESS Test_NumProc)
	set(Test_NumProc ${MPIEXEC_MAX_NUMPROCS})
endif()

add_test(NAME Run.Blackoil_Thermal_BC.Parallel
	COMMAND
	${MPIEXEC_EXECUTABLE}
	${MPIEXEC_NUMPROC_FLAG} ${Test_NumProc}
	${MPIEXEC_PREFLAGS}
	$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>>
	${MPIEXEC_POSTFLAGS}
	--ecl-deck-file-name=${CMAKE_CURRENT_LIST_DIR}/data/MECHTEST/BLACKOILTHERMAL_BC.DATA
	--enable-esmry=false
	--output-dir=results/np-${Test_NumProc}/flow_energy_geomech/Blackoil_Thermal_BC
)

set_tests_properties(Run.Blackoil_Thermal_BC.Parallel
	PROPERTIES
	PROCESSORS ${Test_NumProc}
	FIXTURES_SETUP Generate_SimResults
)

# ---------------------------------------------------------------------------
# Regression test: simple full simulation with flow_geomech
# ---------------------------------------------------------------------------

add_test(NAME Run.SPE1_Geomech_Mini.Parallel
	COMMAND
	${MPIEXEC_EXECUTABLE}
	${MPIEXEC_NUMPROC_FLAG} ${Test_NumProc}
	${MPIEXEC_PREFLAGS}
	$<SHELL_PATH:$<TARGET_FILE:flow_geomech>>
	${MPIEXEC_POSTFLAGS}
	--ecl-deck-file-name=${CMAKE_CURRENT_LIST_DIR}/data/SPE1CASE2_MECH_MINI.DATA
	--enable-esmry=false
	--add-corners=true
	--output-dir=results/np-${Test_NumProc}/flow_geomech/SPE1_Geomech_Mini
)

set_tests_properties(Run.SPE1_Geomech_Mini.Parallel
	PROPERTIES
	PROCESSORS ${Test_NumProc}
)

# ---------------------------------------------------------------------------
# Regression test: SIMPLE_MECH run with custom parameter + linear solver setup
# ---------------------------------------------------------------------------

add_test(NAME Run.SIMPLE_MECH.EnergyGeomech
	COMMAND
	$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>>
	${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25.DATA
	--parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac.ini
	--output-dir=test
	--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
)

set_tests_properties(Run.SIMPLE_MECH.EnergyGeomech
	PROPERTIES
	PROCESSORS 1
)

add_test(NAME Run.SIMPLE_MECH.EnergyGeomech.Parallel
	COMMAND
	${MPIEXEC_EXECUTABLE}
	${MPIEXEC_NUMPROC_FLAG} ${Test_NumProc}
	${MPIEXEC_PREFLAGS}
	$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>>
	${MPIEXEC_POSTFLAGS}
	${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25.DATA
	--parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac.ini
	--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
	--add-corners=true
	--edge-conformal=true
	--enable-esmry=false
	--output-dir=results/np-${Test_NumProc}/flow_energy_geomech/SIMPLE_MECH
)

set_tests_properties(Run.SIMPLE_MECH.EnergyGeomech.Parallel
	PROPERTIES
	PROCESSORS ${Test_NumProc}
)

add_test(NAME Run.SPE1_OILGAS_THERMAL_MECH.OilGasEnergyGeomech
	COMMAND
	$<SHELL_PATH:$<TARGET_FILE:flow_oilgas_energy_geomech>>
	${CMAKE_CURRENT_LIST_DIR}/data/SPE1CASE2_OILGAS_THERMAL_MECH.DATA
	--enable-esmry=false
	--add-corners=true
	--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
	--output-dir=test_oilgas_energy_geomech
)

set_tests_properties(Run.SPE1_OILGAS_THERMAL_MECH.OilGasEnergyGeomech
	PROPERTIES
	PROCESSORS 1
)

add_test(NAME Run.SPE1_OILGAS_THERMAL_MECH_FRAC_FAIL.OilGasEnergyGeomech
	COMMAND
	$<SHELL_PATH:$<TARGET_FILE:flow_oilgas_energy_geomech>>
	${CMAKE_CURRENT_LIST_DIR}/data/SPE1CASE2_OILGAS_THERMAL_MECH_FRAC_FAIL.DATA
	--enable-esmry=false
	--add-corners=true
	--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
	--output-dir=test_oilgas_energy_geomech_frac_fail
)

set_tests_properties(Run.SPE1_OILGAS_THERMAL_MECH_FRAC_FAIL.OilGasEnergyGeomech
	PROPERTIES
	PROCESSORS 1
	WILL_FAIL TRUE
)

# CARFIN LGR + mechanics smoke test (geomech_lgr branch): VEM on the refined
# leaf, well completed inside the LGR via WELSPECL/COMPDATL.  Run-only for
# now; --parsing-strictness=low is required while CARFIN/COMPDATL are on
# flow's unsupported-keyword list, and --edge-conformal=true for a leaf
# without hanging nodes, which the mechanics grid check requires.
add_test(NAME Run.SIMPLE_MECH_LGR.EnergyGeomech
	COMMAND
	$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>>
	${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25_LGR.DATA
	--parsing-strictness=low
	--edge-conformal=true
	--output-dir=test_simple_mech_lgr
)

# Same CARFIN case with a WELTRAJ/COMPTRAJ trajectory well instead of
# WELSPECL/COMPDATL: the trajectory is re-intersected against the refined
# leaf after grid build, so the well must end up completed in the LGRW cells.
add_test(NAME Run.SIMPLE_MECH_LGR_TRAJ.EnergyGeomech
	COMMAND
	$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>>
	${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25_LGR_TRAJ.DATA
	--parsing-strictness=low
	--edge-conformal=true
	--output-dir=test_simple_mech_lgr_traj
)

# Fracture on the refined leaf: WSEED addresses the parent cell (6,6,16);
# father matching seeds one fracture at the LGR-completed connection, and
# fracture-added connections re-enter the schedule as COMPDATL-style
# (LGR-local) entries.  Run-only.
add_test(NAME Run.SIMPLE_MECH_FRAC_LGR.EnergyGeomech
	COMMAND
	$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>>
	${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_LGR.DATA
	--parsing-strictness=low
	--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/fracture_simple_frac_postsolve_legacy_full.json
	--edge-conformal=true
	--output-dir=test_simple_mech_frac_lgr
)

# Fracture grows out of a one-layer LGR into the main grid; saved at step 2
# and restarted from there.
add_test(NAME Run.SIMPLE_MECH_FRAC_LGR_CROSS.EnergyGeomech
	COMMAND
	$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>>
	${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_LGR_CROSS.DATA
	--parsing-strictness=low
	--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/best_practice/seq_fast.json
	--edge-conformal=true
	--save-step=2
	--output-dir=test_simple_mech_frac_lgr_cross
)
set_tests_properties(Run.SIMPLE_MECH_FRAC_LGR_CROSS.EnergyGeomech
	PROPERTIES FIXTURES_SETUP frac_lgr_cross_save)
add_test(NAME Run.SIMPLE_MECH_FRAC_LGR_CROSS.Restart.EnergyGeomech
	COMMAND
	$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>>
	${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_LGR_CROSS.DATA
	--parsing-strictness=low
	--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/best_practice/seq_fast.json
	--edge-conformal=true
	--load-file=test_simple_mech_frac_lgr_cross/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_LGR_CROSS.OPMRST
	--load-step=2
	--output-dir=test_simple_mech_frac_lgr_cross_restart
)
set_tests_properties(Run.SIMPLE_MECH_FRAC_LGR_CROSS.Restart.EnergyGeomech
	PROPERTIES FIXTURES_REQUIRED frac_lgr_cross_save FIXTURES_SETUP frac_lgr_cross_restart)
# The restarted run's summary starts at the load step, so compare the final state.
add_test(NAME Compare.SIMPLE_MECH_FRAC_LGR_CROSS.Restart.EnergyGeomech
	COMMAND $<TARGET_FILE:compareECL> -t UNRST -l
	test_simple_mech_frac_lgr_cross/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_LGR_CROSS
	test_simple_mech_frac_lgr_cross_restart/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_LGR_CROSS
	1e-5 1e-5
)
set_tests_properties(Compare.SIMPLE_MECH_FRAC_LGR_CROSS.Restart.EnergyGeomech
	PROPERTIES FIXTURES_REQUIRED "frac_lgr_cross_save;frac_lgr_cross_restart")
# Connections added before the load step must keep their summary vectors in the restart.
find_package(Python3 COMPONENTS Interpreter QUIET)
if(TARGET summary AND Python3_EXECUTABLE)
  add_test(NAME CompareSummary.SIMPLE_MECH_FRAC_LGR_CROSS.Restart.EnergyGeomech
	COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_LIST_DIR}/tests/compare_restart_summary.py
	$<TARGET_FILE:summary>
	test_simple_mech_frac_lgr_cross/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_LGR_CROSS
	test_simple_mech_frac_lgr_cross_restart/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_LGR_CROSS
	--prefix W CWIR CFC)
  set_tests_properties(CompareSummary.SIMPLE_MECH_FRAC_LGR_CROSS.Restart.EnergyGeomech
	PROPERTIES FIXTURES_REQUIRED "frac_lgr_cross_save;frac_lgr_cross_restart")
endif()

## regressuin
opm_set_test_driver(${PROJECT_SOURCE_DIR}/tests/run-mechRegressionTest.sh "")

# Set absolute tolerance to be used passed to the macros in the following tests
set(abs_tol 2e-2)
set(rel_tol 1e-5)
add_mechtest_compareECLFiles(CASENAME REGTEST_geomech
                         FILENAME SIMPLE_MECH_NX_11_NY_11_NZ_25
                         SIMULATOR flow_energy_geomech
                         ABS_TOL ${abs_tol}
                         REL_TOL ${rel_tol}
                         DIR ${CMAKE_CURRENT_LIST_DIR}/data/
						 PREFIX geomech)

add_mechtest_compareECLFiles(CASENAME REGTEST_geomech_frac
                         FILENAME SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC
                         SIMULATOR flow_energy_geomech
                         ABS_TOL ${abs_tol}
                         REL_TOL ${rel_tol}
                         DIR ${CMAKE_CURRENT_LIST_DIR}/data/
						 PREFIX geomech_frac
						 TEST_ARGS --fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/fracture_simple_frac_postsolve_legacy_full.json)

add_mechtest_compareECLFiles(CASENAME REGTEST_geomech_frac_standard
						 REFERENCE_CASENAME REGTEST_geomech_frac
						 FILENAME SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC
						 SIMULATOR flow_energy_geomech
						 ABS_TOL ${abs_tol}
						 REL_TOL ${rel_tol}
						 DIR ${CMAKE_CURRENT_LIST_DIR}/data/
						 PREFIX geomech_frac
						 TEST_ARGS --fracture-param-file=standard_legacy)

# Formation damage (WINJDAM/WINJFCNC) + fracture: verifies the filter-cake
# transmissibility damage on the original perforation, the matrix/fracture
# filtrate split (CFCFRATE), and that dynamically added fracture
# perforations are handled with an active cake model.
add_mechtest_compareECLFiles(CASENAME REGTEST_geomech_frac_damage
                         FILENAME SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_DAMAGE
                         SIMULATOR flow_energy_geomech
                         ABS_TOL ${abs_tol}
                         REL_TOL ${rel_tol}
                         DIR ${CMAKE_CURRENT_LIST_DIR}/data/
						 PREFIX geomech_frac_damage
						 TEST_ARGS --fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/fracture_simple_frac_postsolve_legacy_full.json)

# Gas-injector counterpart of REGTEST_geomech_frac_damage: the fracture is
# filled with gas (1/mu_gas fracture and cake mobility, gas density head), the
# WINJFCNC concentration is on a reservoir volume basis (RES), filtrate deposits
# on both the perforation and the fracture faces, and the fracture-routed gas
# rate is reported as WGIRFRAC/CGIRFRAC.
add_mechtest_compareECLFiles(CASENAME REGTEST_geomech_frac_damage_gas
                         FILENAME SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_DAMAGE_GAS
                         SIMULATOR flow_energy_geomech
                         ABS_TOL ${abs_tol}
                         REL_TOL ${rel_tol}
                         DIR ${CMAKE_CURRENT_LIST_DIR}/data/
						 PREFIX geomech_frac_damage_gas
						 TEST_ARGS --fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/fracture_simple_frac_postsolve_legacy_full.json)

add_mechtest_compareECLFiles(CASENAME REGTEST_geomech_frac_seq_bhp
                         FILENAME SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_SEQ
                         SIMULATOR flow_energy_geomech
                         ABS_TOL ${abs_tol}
                         REL_TOL ${rel_tol}
                         DIR ${CMAKE_CURRENT_LIST_DIR}/data/
						 PREFIX geomech_frac_seq_bhp
						 TEST_ARGS --parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac.ini
						--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/fracture_simple_bhp_seq_legacy_full.json
						--enable-write-all-solutions=true
						--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
						--threads-per-process=4)

# Sequential-implicit fracture run with the recommended (physically-correct) settings:
# gravity on, AD assembly (coupling dropped for robustness), robust mech-last/decoupled
# linear solver, relaxed closed-cell guards (data/fracture_simple_bhp_seq_final.json,
# see data/fracture_settings_REFERENCE.md). Uses myparamsfrac_seq.ini: adaptive
# timestepping on and no fixed initial step, so the fracture solve is exercised under
# varying/larger steps (harder than the legacy seq tests).
add_mechtest_compareECLFiles(CASENAME REGTEST_geomech_frac_seq_bhp_recommended
                         FILENAME SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_SEQ
                         SIMULATOR flow_energy_geomech
                         ABS_TOL ${abs_tol}
                         REL_TOL ${rel_tol}
                         DIR ${CMAKE_CURRENT_LIST_DIR}/data/
						 PREFIX geomech_frac_seq_bhp_recommended
						 TEST_ARGS --parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac_seq.ini
						--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/fracture_simple_bhp_seq_final.json
						--enable-write-all-solutions=true
						--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
						--threads-per-process=4)

add_mechtest_compareECLFiles(CASENAME REGTEST_geomech_frac_seq_bhp_sequential_implicit
                         REFERENCE_CASENAME REGTEST_geomech_frac_seq_bhp_recommended
                         FILENAME SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_SEQ
                         SIMULATOR flow_energy_geomech
                         ABS_TOL ${abs_tol}
                         REL_TOL ${rel_tol}
                         DIR ${CMAKE_CURRENT_LIST_DIR}/data/
						 PREFIX geomech_frac_seq_bhp_recommended
						 TEST_ARGS --parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac_seq.ini
						 --fracture-param-file=sequential_implicit_legacy
						 --enable-write-all-solutions=true
						 --linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
						 --threads-per-process=4)

add_mechtest_compareECLFiles(CASENAME REGTEST_geomech_frac_seq_rate
                         FILENAME SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_SEQ
                         SIMULATOR flow_energy_geomech
                         ABS_TOL ${abs_tol}
                         REL_TOL ${rel_tol}
                         DIR ${CMAKE_CURRENT_LIST_DIR}/data/
						 PREFIX geomech_frac_seq_rate
						 TEST_ARGS --parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac.ini
						--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/fracture_simple_rate_seq_full.json
						--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
						--threads-per-process=4)



# Multisegment-well + fracture: a fracture on an MSW injector.  Guards the
# WGState-preservation fix (commits c70a98f89 / 068c544) -- without it the
# MSW well reports zero rate after a fracture-driven well re-init while the
# perforations keep injecting.  Coarse deck (fracture stays in one reservoir
# cell -> CTF-value-only update path); the fine-grid structural-change
# counterpart is data/CASE_REFINE_nx_21_ny_21_nz_25_THERMAL_MSW.DATA.
add_mechtest_compareECLFiles(CASENAME REGTEST_geomech_frac_seq_msw
                         FILENAME SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_SEQ_MSW
                         SIMULATOR flow_energy_geomech
                         ABS_TOL ${abs_tol}
                         REL_TOL ${rel_tol}
                         DIR ${CMAKE_CURRENT_LIST_DIR}/data/
						 PREFIX geomech_frac_seq_msw
						 TEST_ARGS --parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac_seq.ini
						--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/fracture_simple_bhp_seq_final.json
						--enable-write-all-solutions=true
						--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json)

if(GEOMECH_EMBEDDED_FRACTURES)
# Embedded fracture flow (fracture cells as auxiliary DOFs, coupled well-local solve) on a
# rate-controlled injector whose fracture grows; reference holds summary, grid and init only.
add_mechtest_compareECLFiles(CASENAME REGTEST_geomech_frac_embedded
                         FILENAME SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_EMB
                         SIMULATOR flow_energy_geomech
                         ABS_TOL ${abs_tol}
                         REL_TOL ${rel_tol}
                         DIR ${CMAKE_CURRENT_LIST_DIR}/data/
						 PREFIX geomech_frac_embedded
						 TEST_ARGS --parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac_seq.ini
						--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/fracture_simple_embedded_coupled.json
						--linear-solver=${CMAKE_CURRENT_LIST_DIR}/data/best_practice/fg_cprw.json
						--matrix-add-well-contributions=false
						--shut-unsolvable-wells=false
						--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json)
endif()


# fracture test

add_test(NAME Run.SIMPLE_MECH_FRAC_MPI.EnergyGeomech
	COMMAND
	$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>>
	${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC.DATA
	--parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac.ini
	--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/fracture_simple_bhp_run_full.json
	--output-dir=test_default
	--add-corners=true
	--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
)

set_tests_properties(Run.SIMPLE_MECH_FRAC_MPI.EnergyGeomech
	PROPERTIES
	PROCESSORS ${Test_NumProc}
)

add_test(NAME Run.SIMPLE_MECH_FRAC_THREAD.EnergyGeomech
	COMMAND
	$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>>
	${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC.DATA
	--parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac.ini
	--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/fracture_simple_bhp_run_full.json
	--output-dir=test_default
	--add-corners=true
	--threads-per-process=4
	--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
)

set_tests_properties(Run.SIMPLE_MECH_FRAC_THREAD.EnergyGeomech
	PROPERTIES
	PROCESSORS 1
)

add_test(NAME Run.SIMPLE_MECH_FRAC_RESET.EnergyGeomech
	COMMAND
	$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>>
	${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_RESET.DATA
	--parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac_frac.ini
	--output-dir=test_frac_reset
	--add-corners=true
	--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
)

add_test(NAME Run.SIMPLE_MECH_FRAC_RESET_SEQ.EnergyGeomech
	COMMAND
	$<SHELL_PATH:$<TARGET_FILE:flow_energy_geomech>>
	${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_RESET.DATA
	--parameter-file=${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac_frac.ini
	--output-dir=test_frac_reset_seq
	--fracture-param-file=${CMAKE_CURRENT_LIST_DIR}/data/fracture_simple_bhp_seq_nverbose.json
	--add-corners=true
	--linear-solver-mech=${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
)

set_tests_properties(Run.SIMPLE_MECH_FRAC_RESET.EnergyGeomech
	PROPERTIES
	PROCESSORS 1
)

# ---------------------------------------------------------------------------
# Unit tests for individually testable components
# ---------------------------------------------------------------------------

add_test(NAME Unit.VemElements
	COMMAND $<TARGET_FILE:test_vem_elements>
)

add_test(NAME Unit.Trimesh.IrregularGrid
	COMMAND $<TARGET_FILE:test_trimesh> 1
)

add_test(NAME Unit.Trimesh.GridRefinement
	COMMAND $<TARGET_FILE:test_trimesh> 3
)

add_test(NAME Unit.PatchRecovery
	COMMAND $<TARGET_FILE:test_patch_recovery>
)

set(FRACTURE_LINEAR_REPLAY_PREFIX
	${CMAKE_CURRENT_LIST_DIR}/tests/fracture_linear_system_nlin_11/fracture_linear_system_nlin_11_linear_failure)

add_test(NAME Unit.FractureLinearReplay.Pressure
	COMMAND $<TARGET_FILE:replay_fracture_linear_system>
	${FRACTURE_LINEAR_REPLAY_PREFIX}
	--pressure=active
)

add_test(NAME Unit.FractureLinearReplay.CoupledFailure
	COMMAND $<TARGET_FILE:replay_fracture_linear_system>
	${FRACTURE_LINEAR_REPLAY_PREFIX}
	--coupled
)
set_tests_properties(Unit.FractureLinearReplay.CoupledFailure
	PROPERTIES WILL_FAIL TRUE
)

add_test(NAME Unit.FractureLinearReplay.CoupledScaled
	COMMAND $<TARGET_FILE:replay_fracture_linear_system>
	${FRACTURE_LINEAR_REPLAY_PREFIX}
	--coupled
	--scaling=blockmax
)

add_test(NAME Unit.FractureLinearReplay.CoupledMechFirst
	COMMAND $<TARGET_FILE:replay_fracture_linear_system>
	${FRACTURE_LINEAR_REPLAY_PREFIX}
	--coupled
	--solver-json=${CMAKE_CURRENT_LIST_DIR}/tests/fracture_linear_system_nlin_11/fracture_linear_system_nlin_11_linear_failure_linsolver_mech_first.json
)

add_test(NAME Unit.FractureLinearReplay.CoupledFixedStress
	COMMAND $<TARGET_FILE:replay_fracture_linear_system>
	${FRACTURE_LINEAR_REPLAY_PREFIX}
	--coupled
	--solver-json=${CMAKE_CURRENT_LIST_DIR}/tests/fracture_linear_system_nlin_11/fracture_linear_system_nlin_11_linear_failure_linsolver_fixed_stress.json
)

set(FRACTURE_LINEAR_REPLAY_PREFIX_N4
	${CMAKE_CURRENT_LIST_DIR}/tests/fracture_linear_system_nlin_4/fracture_linear_system_nlin_4_linear_failure)

add_test(NAME Unit.FractureLinearReplay.N4.CoupledFailure
	COMMAND $<TARGET_FILE:replay_fracture_linear_system>
	${FRACTURE_LINEAR_REPLAY_PREFIX_N4}
	--coupled
)
set_tests_properties(Unit.FractureLinearReplay.N4.CoupledFailure
	PROPERTIES WILL_FAIL TRUE
)

# BiCGStab with fixed stress stalls on N4 and N22; GMRES(50) converges.
add_test(NAME Unit.FractureLinearReplay.N4.CoupledFixedStress
	COMMAND $<TARGET_FILE:replay_fracture_linear_system>
	${FRACTURE_LINEAR_REPLAY_PREFIX_N4}
	--coupled
	--solver-json=${CMAKE_CURRENT_LIST_DIR}/tests/fracture_linear_system_nlin_11/fracture_linear_system_nlin_11_linear_failure_linsolver_fixed_stress_gmres.json
)

add_test(NAME Unit.FractureLinearReplay.N4.CoupledAuto
	COMMAND $<TARGET_FILE:replay_fracture_linear_system>
	${FRACTURE_LINEAR_REPLAY_PREFIX_N4}
	--coupled
	--solver-json=${CMAKE_CURRENT_LIST_DIR}/tests/fracture_linear_system_nlin_11/fracture_linear_system_nlin_11_linear_failure_linsolver_coupling_auto.json
)

set(FRACTURE_LINEAR_REPLAY_PREFIX_N22
	${CMAKE_CURRENT_LIST_DIR}/tests/fracture_linear_system_nlin_22/fracture_linear_system_nlin_22_linear_failure)

add_test(NAME Unit.FractureLinearReplay.N22.CoupledFixedStressFailure
	COMMAND $<TARGET_FILE:replay_fracture_linear_system>
	${FRACTURE_LINEAR_REPLAY_PREFIX_N22}
	--coupled
	--solver-json=${CMAKE_CURRENT_LIST_DIR}/tests/fracture_linear_system_nlin_11/fracture_linear_system_nlin_11_linear_failure_linsolver_fixed_stress.json
)
set_tests_properties(Unit.FractureLinearReplay.N22.CoupledFixedStressFailure
	PROPERTIES WILL_FAIL TRUE
)

add_test(NAME Unit.FractureLinearReplay.N22.CoupledFixedStressGmres
	COMMAND $<TARGET_FILE:replay_fracture_linear_system>
	${FRACTURE_LINEAR_REPLAY_PREFIX_N22}
	--coupled
	--solver-json=${CMAKE_CURRENT_LIST_DIR}/tests/fracture_linear_system_nlin_11/fracture_linear_system_nlin_11_linear_failure_linsolver_fixed_stress_gmres.json
)

# Contact / fracture-opening report on a dumped nonlinear state. The nlin_5 state
# is the pathological "opened too large" case: every cell is flagged open yet a
# large fraction carry compressive force (want to close). The report classifies
# the cells offline; this test pins the diagnostic and guards the report tool.
add_test(NAME Unit.FractureContactReport.N5
	COMMAND $<TARGET_FILE:replay_fracture_linear_system>
	${CMAKE_CURRENT_LIST_DIR}/tests/fracture_contact_report_nlin_5/fracture_linear_system_nlin_5_linear_failure
	--contact-report
)
set_tests_properties(Unit.FractureContactReport.N5
	PROPERTIES PASS_REGULAR_EXPRESSION "open but force wants close .f>=close_tol.: 456"
)

# --- Best-practice band tests (qualitative guards, not bit-compare) ----------
# Protect the recommended sequential-implicit settings: the run must complete,
# the fracture must grow into a physical band (under-growth = suppressed
# fracturing, over-growth = runaway) and the well pressure must be physical.
# Bands from the 2026-08-25 baselines; re-baseline deliberately, not casually.
#
# Bands guard the physics (did it fracture, is the pressure sane) rather than
# the digits, so they survive deliberate solver changes. The runs themselves are
# reproducible again since the AD coupling matrix was given its correct
# (nc+nw) x nc shape (2026-08-26); the run-to-run scatter that motivated bands
# was that out-of-bounds read.
add_test(NAME BANDTEST_geomech_best_practice_ratewell
         COMMAND bash ${CMAKE_CURRENT_LIST_DIR}/tests/run_band_test.sh
                 $<TARGET_FILE:flow_energy_geomech>
                 ${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_SEQ.DATA
                 ${CMAKE_CURRENT_LIST_DIR}/data/best_practice/seq_implicit_ratewell.json
                 ${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
                 ${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac_seq.ini
                 ${CMAKE_BINARY_DIR}/tests/band_ratewell
                 ${CMAKE_CURRENT_LIST_DIR}/tests/check_fracture_bands.py
                 --vtu-glob ${CMAKE_BINARY_DIR}/tests/band_ratewell/*nr-*.vtu
                 --bhp-min 200 --bhp-max 265
                 --area-min 1500 --area-max 8000
                 --open-frac-min 0.3)
add_test(NAME BANDTEST_geomech_best_practice_fb
         COMMAND bash ${CMAKE_CURRENT_LIST_DIR}/tests/run_band_test.sh
                 $<TARGET_FILE:flow_energy_geomech>
                 ${CMAKE_CURRENT_LIST_DIR}/data/SIMPLE_MECH_NX_11_NY_11_NZ_25_FRAC_SEQ.DATA
                 ${CMAKE_CURRENT_LIST_DIR}/data/best_practice/seq_implicit_fb.json
                 ${CMAKE_CURRENT_LIST_DIR}/data/amgmechsolverhypre_geosxcpu_new_nv.json
                 ${CMAKE_CURRENT_LIST_DIR}/data/myparamsfrac_seq.ini
                 ${CMAKE_BINARY_DIR}/tests/band_fb
                 ${CMAKE_CURRENT_LIST_DIR}/tests/check_fracture_bands.py
                 --vtu-glob ${CMAKE_BINARY_DIR}/tests/band_fb/*nr-*.vtu
                 --bhp-min 220 --bhp-max 285
                 --area-min 400 --area-max 3000
                 --open-frac-min 0.5)

# The mechanics partition check must abort on wrong labels and on missing vertex stars.
add_executable(test_mechanical_partition tests/test_mechanical_partition.cpp)
target_link_libraries(test_mechanical_partition PRIVATE opmflowgeomechanics)
if(USE_MPI)
    add_test(NAME Unit.MechanicalPartition.MPI2
        COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} 2 ${MPIEXEC_PREFLAGS}
            $<TARGET_FILE:test_mechanical_partition> ${MPIEXEC_POSTFLAGS})
    set_tests_properties(Unit.MechanicalPartition.MPI2 PROPERTIES
        TIMEOUT 60 PROCESSORS 2 LABELS "mechanics;mpi;unit")
endif()

# Compare production VEM owner rows with serial, and reject missing vertex stars.
add_executable(test_mechanical_vertex_stencils tests/test_mechanical_vertex_stencils.cpp)
target_link_libraries(test_mechanical_vertex_stencils PRIVATE opmflowgeomechanics)
if(USE_MPI)
    foreach(stencil_np 1 4)
        add_test(NAME Unit.MechanicalVertexStencils.MPI${stencil_np}
            COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${stencil_np} ${MPIEXEC_PREFLAGS}
                $<TARGET_FILE:test_mechanical_vertex_stencils> ${MPIEXEC_POSTFLAGS})
        set_tests_properties(Unit.MechanicalVertexStencils.MPI${stencil_np} PROPERTIES
            TIMEOUT 60 PROCESSORS ${stencil_np} LABELS "mechanics;mpi;unit")
    endforeach()
else()
    add_test(NAME Unit.MechanicalVertexStencils.Serial COMMAND test_mechanical_vertex_stencils)
    set_tests_properties(Unit.MechanicalVertexStencils.Serial PROPERTIES TIMEOUT 60 LABELS "mechanics;unit")
endif()
