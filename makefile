##############################################################################
################################ makefile ####################################
##############################################################################
#                                                                            #
#   makefile of LagrangianDualSolver                                         #
#                                                                            #
#   The makefile takes in input the -I directives for all the external       #
#   libraries needed by LagrangianDualSolver, i.e., core SMS++ and the       #
#   MILPSolver module (the latter is used only by PrimalProximalHeur to      #
#   warm-start the heuristic by solving the LP relaxation of f_Block).       #
#                                                                            #
#   Note that, conversely, $(SMS++INC) is also assumed to include any        #
#   -I directive corresponding to external libraries needed by SMS++, at     #
#   least to the extent in which they are needed by the parts of SMS++       #
#   used by LagrangianDualSolver.                                            #
#                                                                            #
#   Input:  $(CC)          = compiler command                                #
#           $(SW)          = compiler options                                #
#           $(SMS++INC)    = the -I$( core SMS++ directory )                 #
#           $(SMS++OBJ)    = the core SMS++ library                          #
#           $(MILPSINC)    = the -I$( MILPSolver include directory )         #
#           $(LgDSLVSDR)   = the directory where the source is               #
#                                                                            #
#   Output: $(LgDSLVOBJ)   = the final object(s) / library                   #
#           $(LgDSLVH)     = the .h files to include                         #
#           $(LgDSLVINC)   = the -I$( source directory )                     #
#           $(LgDSLVPLGLIB) = the libraries of the ML Solver (Torch)         #
#                                                                            #
#                             Antonio Frangioni                              #
#                         Dipartimento di Informatica                        #
#                             Universita' di Pisa                            #
#                                                                            #
##############################################################################

# macros to be exported - - - - - - - - - - - - - - - - - - - - - - - - - - -

LgDSLVOBJ = $(LgDSLVSDR)/obj/LagrangianDualSolver.o \
	$(LgDSLVSDR)/obj/PrimalProximalHeur.o \
	$(LgDSLVSDR)/obj/LagrangianDualRelaxationSolver.o

LgDSLVINC = -I$(LgDSLVSDR)/include

LgDSLVH   = $(LgDSLVSDR)/include/LagrangianDualSolver.h \
	$(LgDSLVSDR)/include/PrimalProximalHeur.h \
	$(LgDSLVSDR)/include/LagrangianDualRelaxationSolver.h

# LagrangianDualRelaxationSolverML requires Torch: it is only compiled if
# $(LgDSLVML) is set (see makefile-c / makefile-s), in which case
# $(libTorchINC) is the -I< include directories > for Torch and
# $(libTorchLIB) its libraries; it is in $(LgDSLVOBJ), with Torch in
# $(LgDSLVPLGLIB), and where the library of the module is made it goes in
# the plugin LagrangianDualSolverML instead, as with CMake, so that Torch
# is loaded only when it is asked for [see SMSppSOplugin in makefile-shared
# of SMS++]
LgDSLVPLGLIB =
ifdef LgDSLVML
    $(eval $(call SMSppSOplugin,LgDSLV,$(LgDSLVSDR),LagrangianDualSolverML, \
	$(LgDSLVSDR)/obj/LagrangianDualRelaxationSolverML.o,$(libTorchLIB)))
    LgDSLVH += $(LgDSLVSDR)/include/LagrangianDualRelaxationSolverML.h
endif

# the C++20 module smspp.lagrangiandualsolver - - - - - - - - - - - - - - - -
# [see makefile-mod of SMS++]

$(eval $(call SMSppMODrule,LgDSLV,$(LgDSLVSDR),LagrangianDualSolver,\
	smspp.lagrangiandualsolver,MILPS))

# clean - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

clean::
	rm -f $(LgDSLVOBJ) $(LgDSLVSDR)/*~

# dependencies: every .o from its .cpp + every recursively included .h- - - -

$(LgDSLVSDR)/obj/LagrangianDualSolver.o: \
	$(LgDSLVSDR)/src/LagrangianDualSolver.cpp \
	$(LgDSLVSDR)/include/LagrangianDualSolver.h $(SMS++OBJ)
	$(CC) -c $(LgDSLVSDR)/src/LagrangianDualSolver.cpp -o $@ \
	$(LgDSLVINC) $(SMS++INC) $(SW)

# PrimalProximalHeur.cpp is given by its absolute path, since the __FILE__
# it is compiled with is where it looks for RecoveryCfg.txt last, from
# whatever directory the program runs in
$(LgDSLVSDR)/obj/PrimalProximalHeur.o: \
	$(LgDSLVSDR)/src/PrimalProximalHeur.cpp $(LgDSLVH) $(SMS++OBJ)
	$(CC) -c $(abspath $(LgDSLVSDR)/src/PrimalProximalHeur.cpp) -o $@ \
	$(LgDSLVINC) $(SMS++INC) $(MILPSINC) $(SW)

$(LgDSLVSDR)/obj/LagrangianDualRelaxationSolver.o: \
	$(LgDSLVSDR)/src/LagrangianDualRelaxationSolver.cpp $(LgDSLVH) \
	$(SMS++OBJ)
	$(CC) -c $(LgDSLVSDR)/src/LagrangianDualRelaxationSolver.cpp -o $@ \
	$(LgDSLVINC) $(SMS++INC) $(MILPSINC) $(SW)

ifdef LgDSLVML
$(LgDSLVSDR)/obj/LagrangianDualRelaxationSolverML.o: \
	$(LgDSLVSDR)/src/LagrangianDualRelaxationSolverML.cpp $(LgDSLVH) \
	$(SMS++OBJ)
	$(CC) -c $(LgDSLVSDR)/src/LagrangianDualRelaxationSolverML.cpp -o $@ \
	$(LgDSLVINC) $(SMS++INC) $(MILPSINC) $(libTorchINC) $(SW)
endif

########################## End of makefile ###################################
