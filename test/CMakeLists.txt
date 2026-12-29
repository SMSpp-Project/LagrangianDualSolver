# --------------------------------------------------------------------------- #
#    CMake file for LagrangianDualSolver/test                                 #
#                                                                             #
#    In this file we define the unit tests for this library.                  #
#    Tests that should be supported by ctest executable must be added         #
#    with the add_test() command.                                             #
#                                                                             #
#                                Donato Meoli                                 #
#                         Dipartimento di Informatica                         #
#                             Universita' di Pisa                             #
# --------------------------------------------------------------------------- #

# The classes of the modules register themselves in the factories from
# static objects, which nothing here names: a shared library is kept by
# what its module asks of the linker, while an archive has to be taken
# whole [see SMSppModule.cmake of SMS++].
smspp_keep_modules()

# ----- LagrangianDualSolver_unit_test -------------------------------------- #
add_executable(${modName}_unit_test test.cpp)
target_link_libraries(${modName}_unit_test PRIVATE SMS++::LagrangianDualSolver)

smspp_copy_runtime(${modName}_unit_test)

# The tester builds its Block in memory and reads its Configuration files,
# which are next to it, from the working directory.
add_test(NAME ${modName}_unit_test
         COMMAND ${modName}_unit_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- partial_solution_test ----------------------------------------------- #
# The parts of the solution that the "meta" Configuration of
# get_var_solution() and get_dual_solution() asks for, on a Block of three
# levels whose Lagrangian Dual is solved for real by a BundleSolver and a
# GRBMILPSolver; it reads BSPar-sol.txt and the files it names from the
# working directory, and it is skipped without Gurobi
if (TARGET SMS++::BundleSolver)
    add_executable(partial_solution_test test_partial_solution.cpp)
    target_link_libraries(partial_solution_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME partial_solution_test
             COMMAND partial_solution_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(partial_solution_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- delta_cutoff_test --------------------------------------------------- #
# intDeltaCutOff of LagrangianDualRelaxationSolver: the nodes fenced with no
# solve after a change of the costs, and solved after one that the bound
# does not survive, with the Lagrangian Dual solved for real as in
# partial_solution_test; it reads BSPar-delta.txt and the files it names
# from the working directory, and it is skipped without Gurobi
if (TARGET SMS++::BundleSolver)
    add_executable(delta_cutoff_test test_delta_cutoff.cpp)
    target_link_libraries(delta_cutoff_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME delta_cutoff_test
             COMMAND delta_cutoff_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(delta_cutoff_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- proximal_inplace_test ----------------------------------------------- #
# A PrimalProximalHeur on the sub-Block themselves leaves the Block as it
# found it: a GRBMILPSolver attached with it gives the same optimum before
# and after it, and after a change of the costs of a component it keeps the
# new ones, with which a LagrangianDualSolver registered after it and the
# GRBMILPSolver give the new optimum; it reads BSPar-prox.txt and the files
# it names from the working directory, and it is skipped without Gurobi
if (TARGET SMS++::BundleSolver)
    add_executable(proximal_inplace_test test_proximal_inplace.cpp)
    target_link_libraries(proximal_inplace_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME proximal_inplace_test
             COMMAND proximal_inplace_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(proximal_inplace_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- exception_safety_test ---------------------------------------------- #
# An exception crossing compute() leaves the Block, the sub-Block and the
# LagrangianDualSolver as they were: the costs are the original ones, a
# GRBMILPSolver attached with it solves the Block again, the
# LagrangianDualSolver solves again and is detached with no exception;
# then a PrimalProximalHeur whose processing of the Modification issues
# Modification, or throws, takes them again and computes again; it reads
# BSPar-trip.txt, BSPar-lock.txt and the files they name from the working
# directory, and it is skipped without Gurobi
if (TARGET SMS++::BundleSolver)
    add_executable(exception_safety_test test_exception_safety.cpp)
    target_link_libraries(exception_safety_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME exception_safety_test
             COMMAND exception_safety_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(exception_safety_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- shared_components_test --------------------------------------------- #
# Two LagrangianDualSolver on the same sub-Block (int_LDSlv_iBCopy 0)
# compute in turn: each gives its bound, and the inner Solver of the idle one
# are suspended while the other computes; it reads BSPar-share.txt and the
# files it names from the working directory, and it is skipped without
# Gurobi
if (TARGET SMS++::BundleSolver)
    add_executable(shared_components_test test_shared_components.cpp)
    target_link_libraries(shared_components_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME shared_components_test
             COMMAND shared_components_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(shared_components_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- stop_cut_test ------------------------------------------------------- #
# The bound and the dual solution of a LagrangianDualSolver stopped at its
# iteration limit: with and without bit 0 of intFrcLstSS of its BundleSolver
# the cut made of them is below the value at other capacities; it reads
# BSPar-stop.txt, BSPar-stop0.txt and the files they name from the working
# directory, and it is skipped without Gurobi
if (TARGET SMS++::BundleSolver)
    add_executable(stop_cut_test test_stop_cut.cpp)
    target_link_libraries(stop_cut_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME stop_cut_test
             COMMAND stop_cut_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(stop_cut_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- lagrangian_solution_test ------------------------------------------- #
# vstr_LDSl_LagrSol: get_var_solution() writes in the chosen sub-Block an
# optimal solution of the Lagrangian relaxation at the multipliers of the
# bound, be the components hard or easy in the BundleSolver, one
# LagrangianDualSolver of BSPar-lagr.txt per case; it reads BSPar-lagr.txt,
# LDCfg-go.txt and the files they name from the working directory, and it is
# skipped without Gurobi
if (TARGET SMS++::BundleSolver)
    add_executable(lagrangian_solution_test test_lagrangian_solution.cpp)
    target_link_libraries(lagrangian_solution_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME lagrangian_solution_test
             COMMAND lagrangian_solution_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(lagrangian_solution_test PROPERTIES
                         SKIP_RETURN_CODE 77)
endif ()

# ----- dual_direction_test ------------------------------------------------ #
# get_dual_direction() writes a proof that a small linear program is empty,
# also when the inner Solver has stopped before the bound says so, one
# LagrangianDualSolver of BSPar-dir.txt per case; it reads BSPar-dir.txt,
# LDCfg-go.txt and the files they name from the working directory, and it is
# skipped without Gurobi
if (TARGET SMS++::BundleSolver)
    add_executable(dual_direction_test test_dual_direction.cpp)
    target_link_libraries(dual_direction_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME dual_direction_test
             COMMAND dual_direction_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(dual_direction_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- primal_stages_test ------------------------------------------------- #
# strImproveBSC and RINS of PrimalProximalHeur on small random instances of
# the Generalized Assignment Problem: off, they change nothing, on, they
# give feasible assignments no worse than without them, the optimum when
# the improvement is a GRBMILPSolver on the whole Block; it reads
# BSPar-stage.txt and the files it names from the working directory
if (TARGET SMS++::BundleSolver)
    add_executable(primal_stages_test test_primal_stages.cpp)
    target_link_libraries(primal_stages_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME primal_stages_test
             COMMAND primal_stages_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
endif ()

# ----- easy_duals_test ----------------------------------------------------- #
# get_dual_solution() with every component easy in the BundleSolver: without
# int_InnerS_WVarSCfg it throws, with it the duals of the components give a
# valid cut; it reads BSPar-easy.txt, BSPar-easy-duals.txt and the files they
# name from the working directory, and it is skipped without Gurobi
if (TARGET SMS++::BundleSolver)
    add_executable(easy_duals_test test_easy_duals.cpp)
    target_link_libraries(easy_duals_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME easy_duals_test
             COMMAND easy_duals_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(easy_duals_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- reweight_test ------------------------------------------------------- #
# the Lagrangian Dual solved again after the weights of a Block of a
# component change, which the constants of the linearizations kept by the
# component have to follow; it reads BSPar-sol.txt and the files it names
# from the working directory, and it is skipped without Gurobi
if (TARGET SMS++::BundleSolver)
    add_executable(reweight_test test_reweight.cpp)
    target_link_libraries(reweight_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME reweight_test
             COMMAND reweight_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(reweight_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- component_lock_test ------------------------------------------------- #
# get_var_solution() and get_dual_solution() wait while another thread owns
# the Block, since the father of the components is changed only with the
# Block owned, and compute() throws when a component that it has unlocked
# for the inner Solver cannot be locked again; it reads BSPar-sol.txt and the
# files it names from the working directory, and it is skipped without Gurobi
if (TARGET SMS++::BundleSolver)
    add_executable(component_lock_test test_component_lock.cpp)
    target_link_libraries(component_lock_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME component_lock_test
             COMMAND component_lock_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(component_lock_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- copy_weights_test --------------------------------------------------- #
# the copies of the components (int_LDSlv_iBCopy) and of the Block of the
# primal recovery (strRecoveryBCfg) have the weights of the sub-Block at any
# depth, and the latter is made with the Block read_lock()-ed unless the
# identity of the Solver owns it; an exception in the middle of the
# heuristic leaves nothing behind; it reads BSPar-weights.txt and the files
# it names from the working directory, and it is skipped without Gurobi
if (TARGET SMS++::BundleSolver)
    add_executable(copy_weights_test test_copy_weights.cpp)
    target_link_libraries(copy_weights_test PRIVATE
                          SMS++::LagrangianDualSolver
                          SMS++::BundleSolver)
    add_test(NAME copy_weights_test
             COMMAND copy_weights_test
             WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})
    set_tests_properties(copy_weights_test PROPERTIES SKIP_RETURN_CODE 77)
endif ()

# ----- concurrent_compute_test -------------------------------------------- #
# two LagrangianDualSolver on the same Block, computing in two threads, do
# not hold the components at the same time, also when the components of the
# second are the sub-Block of those of the first: the second, its caller and
# a thread that reads the Block wait for the first; their inner Solver is
# defined by the tester, and it reads BSPar-race.txt, BSPar-overlap.txt and
# the file they name from the working directory
add_executable(concurrent_compute_test test_concurrent_compute.cpp)
target_link_libraries(concurrent_compute_test PRIVATE
                      SMS++::LagrangianDualSolver)
add_test(NAME concurrent_compute_test
         COMMAND concurrent_compute_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- holders_test ------------------------------------------------------- #
# a LagrangianDualSolver inside another one, with a weight changed while the
# inner one computes, one whose components have a Solver that moves one of
# their sub-Block under a Block of its own, with their weights changed, and
# two LagrangianDualSolver whose components have a Solver that moves them
# under a Block of its own; their inner Solver is defined by the tester, and
# it reads BSPar-nest.txt, BSPar-subgraft.txt, BSPar-graft.txt and the files
# they name from the working directory
add_executable(holders_test test_holders.cpp)
target_link_libraries(holders_test PRIVATE
                      SMS++::LagrangianDualSolver)
add_test(NAME holders_test
         COMMAND holders_test
         WORKING_DIRECTORY ${CMAKE_CURRENT_SOURCE_DIR})

# ----- the label of this module's tests ------------------------------------ #

# The label lets the module CI select exactly the tests exercising this module
# with `ctest -L <module>` (see tests/cmake/TestLabels.cmake in the umbrella
# for the system-tests counterpart): without it these tests are built and
# never run.
get_property(_tests DIRECTORY PROPERTY TESTS)
if (_tests)
    set_tests_properties(${_tests} PROPERTIES LABELS "${modName}")
endif ()

# --------------------------------------------------------------------------- #
