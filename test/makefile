##############################################################################
################################ makefile ####################################
##############################################################################
#                                                                            #
#   makefile of test (for LagrangianDualSolver)                              #
#                                                                            #
#                              Antonio Frangioni                             #
#                          Dipartimento di Informatica                       #
#                              Universita' di Pisa                           #
#                                                                            #
##############################################################################

# module name
NAME = LagrangianDualSolver_unit_test partial_solution_test \
	delta_cutoff_test proximal_inplace_test exception_safety_test \
	shared_components_test stop_cut_test primal_stages_test easy_duals_test \
	reweight_test component_lock_test copy_weights_test \
	concurrent_compute_test holders_test lagrangian_solution_test \
	dual_direction_test

# basic directory
DIR = .

# common flags
COMMON_SW = -std=c++20 $(SMSppSWERR)

# debug switches
SW_DEBUG = -g $(SMSppSWDBG) -fno-inline $(COMMON_SW)
# debug switches with address sanitizer and extra pedantic warning
SW_DEBUG_ASAN = -g3 $(SMSppSWDBG) -fno-inline $(COMMON_SW) \
	-fsanitize=undefined -fsanitize=address -fno-omit-frame-pointer \
	-Wpedantic -Wextra -Wno-unused-parameter
# production switches
SW_RELEASE = -O3 $(COMMON_SW) -DNDEBUG

# compiler
CC = clang++

# default target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

default: release

# debug target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

debug: SW = $(SW_DEBUG)
debug: $(NAME)

# debug_asan target - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

debug_asan: SW = $(SW_DEBUG_ASAN)
debug_asan: $(NAME)

# release target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

release: SW = $(SW_RELEASE)
release: $(NAME)

# clean target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

clean::
	rm -f $(DIR)/*.o $(DIR)/*~ $(NAME)

# define & include the necessary modules- - - - - - - - - - - - - - - - - - -
# if a module is not used in the current configuration, just comment out the
# corresponding include line
# each module outputs some macros to be used here:
# *OBJ is the final object(s) / library
# *LIB is the external libraries + -L< libdirs >
# *H   is the list of all include files
# *INC is the -I< include directories >

# core SMS++
SMS++SDR = ../../SMS++
include $(SMS++SDR)/lib/makefile-c

# BundleSolver, which already includes MILPSolver
BNDSLVSDR = ../../BundleSolver
include $(BNDSLVSDR)/makefile-s

# LagrangianDualSolver; the plain makefile, since SMS++ and MILPSolver are
# already there, brought in by BundleSolver
LgDSLVSDR = ..
include $(LgDSLVSDR)/makefile

# main module (linking phase) - - - - - - - - - - - - - - - - - - - - - - - -

# object files
MOBJ =  $(LgDSLVOBJ) $(BNDSLVOBJ) $(SMS++OBJ)

# libraries
MLIB =  $(LgDSLVLIB) $(BNDSLVLIB) $(SMS++LIB)

$(DIR)/LagrangianDualSolver_unit_test: $(MOBJ) $(DIR)/test.o
	$(CC) -o $@ $(DIR)/test.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/partial_solution_test: $(MOBJ) $(DIR)/test_partial_solution.o
	$(CC) -o $@ $(DIR)/test_partial_solution.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/delta_cutoff_test: $(MOBJ) $(DIR)/test_delta_cutoff.o
	$(CC) -o $@ $(DIR)/test_delta_cutoff.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/proximal_inplace_test: $(MOBJ) $(DIR)/test_proximal_inplace.o
	$(CC) -o $@ $(DIR)/test_proximal_inplace.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/exception_safety_test: $(MOBJ) $(DIR)/test_exception_safety.o
	$(CC) -o $@ $(DIR)/test_exception_safety.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/shared_components_test: $(MOBJ) $(DIR)/test_shared_components.o
	$(CC) -o $@ $(DIR)/test_shared_components.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/stop_cut_test: $(MOBJ) $(DIR)/test_stop_cut.o
	$(CC) -o $@ $(DIR)/test_stop_cut.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/primal_stages_test: $(MOBJ) $(DIR)/test_primal_stages.o
	$(CC) -o $@ $(DIR)/test_primal_stages.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/easy_duals_test: $(MOBJ) $(DIR)/test_easy_duals.o
	$(CC) -o $@ $(DIR)/test_easy_duals.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/reweight_test: $(MOBJ) $(DIR)/test_reweight.o
	$(CC) -o $@ $(DIR)/test_reweight.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/component_lock_test: $(MOBJ) $(DIR)/test_component_lock.o
	$(CC) -o $@ $(DIR)/test_component_lock.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/copy_weights_test: $(MOBJ) $(DIR)/test_copy_weights.o
	$(CC) -o $@ $(DIR)/test_copy_weights.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/concurrent_compute_test: $(MOBJ) $(DIR)/test_concurrent_compute.o
	$(CC) -o $@ $(DIR)/test_concurrent_compute.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/holders_test: $(MOBJ) $(DIR)/test_holders.o
	$(CC) -o $@ $(DIR)/test_holders.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/lagrangian_solution_test: $(MOBJ) $(DIR)/test_lagrangian_solution.o
	$(CC) -o $@ $(DIR)/test_lagrangian_solution.o $(MOBJ) $(MLIB) $(SW)

$(DIR)/dual_direction_test: $(MOBJ) $(DIR)/test_dual_direction.o
	$(CC) -o $@ $(DIR)/test_dual_direction.o $(MOBJ) $(MLIB) $(SW)

# dependencies: every .o from its .cpp + every recursively included .h- - - -

# include directives
MINC =  $(SMS++INC) $(BNDSLVINC) $(LgDSLVINC)

# includes
MH =    $(SMS++H) $(BNDSLVH) $(LgDSLVH)

# compile command

$(DIR)/test.o: $(DIR)/test.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_partial_solution.o: $(DIR)/test_partial_solution.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_delta_cutoff.o: $(DIR)/test_delta_cutoff.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_proximal_inplace.o: $(DIR)/test_proximal_inplace.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_exception_safety.o: $(DIR)/test_exception_safety.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_shared_components.o: $(DIR)/test_shared_components.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_stop_cut.o: $(DIR)/test_stop_cut.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_primal_stages.o: $(DIR)/test_primal_stages.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_easy_duals.o: $(DIR)/test_easy_duals.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_reweight.o: $(DIR)/test_reweight.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_component_lock.o: $(DIR)/test_component_lock.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_copy_weights.o: $(DIR)/test_copy_weights.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_concurrent_compute.o: $(DIR)/test_concurrent_compute.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_holders.o: $(DIR)/test_holders.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_lagrangian_solution.o: $(DIR)/test_lagrangian_solution.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

$(DIR)/test_dual_direction.o: $(DIR)/test_dual_direction.cpp $(MH)
	$(CC) -c $*.cpp -o $@ $(MINC) $(SW)

# distclean target- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

distclean: clean

# phony targets - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

.PHONY: debug debug_asan release clean distclean

############################ End of makefile #################################
