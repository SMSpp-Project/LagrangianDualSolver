/*--------------------------------------------------------------------------*/
/*---------------------- File PrimalProximalHeur.h -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Definition of the PrimalProximalHeur class, which implements the
 * CDASolver interface within the SMS++ framework as a primal-proximal
 * heuristic for binary optimization problems built on top of a
 * LagrangianDualSolver.
 *
 * The heuristic is described in
 *
 *   A. Daniilidis, C. Lemarechal "On a primal-proximal heuristic in
 *   discrete optimization" Mathematical Programming 104, 105-128, 2005
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Luca Mencarelli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Luca Mencarelli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __PrimalProximalHeur
 #define __PrimalProximalHeur
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "LagrangianDualSolver.h"

#include "ColVariable.h"

#include "Solution.h"

#include <chrono>

#include <queue>

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

 class FRowConstraint;  // forward definition of FRowConstraint

/*--------------------------------------------------------------------------*/
/*-------------------- CLASS PrimalProximalHeur ----------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// CDASolver implementing a Lagrangian-based primal-proximal heuristic
/** The PrimalProximalHeur class implements the CDASolver interface within
 * the SMS++ framework as a Lagrangian-based primal-proximal heuristic for
 * problems with binary variables, as described in
 *
 *   A. Daniilidis, C. Lemarechal "On a primal-proximal heuristic in
 *   discrete optimization" Mathematical Programming 104, 105-128, 2005
 *
 * The class is derived from LagrangianDualSolver since the heuristic is
 * built around it: at every iteration the (linear) Lagrangian objective
 * is augmented with a quadratic proximal term that pushes the convexified
 * solution produced by the Lagrangian dual towards an integer (hence
 * feasible) point; the quadratic term is then linearized exploiting the
 * 0-1 nature of the variables, so the end result is a two-level update of
 * the objective coefficients that can be passed verbatim to the inner
 * LagrangianDualSolver. Feasible integer solutions produced along the
 * way are accumulated and made available through new_var_solution().
 *
 * In formulae, with \f$ \hat{x} \f$ the proximal center, i.e., the
 * values that the binary Variable \f$ x \f$ of the sub-Block hold at the
 * start of the iteration (the convexified solution of the previous one),
 * and \f$ M \f$ = dbl_penaltyFactor, the term is
 * \f$ M \| x - \hat{x} \|^2 \f$, and since \f$ x_i^2 = x_i \f$ for
 * \f$ x_i \in \{ 0 , 1 \} \f$,
 * \f[
 *   M \| x - \hat{x} \|^2 = \sum_i M ( 1 - 2 \hat{x}_i ) x_i
 *                          + M \| \hat{x} \|^2
 * \f]
 * on the binary points: the cost \f$ c_i \f$ of each penalized Variable
 * becomes \f$ c_i + M ( 1 - 2 \hat{x}_i ) \f$, and the constant is left
 * out. With \f$ M = 0 \f$ (the default) no cost is changed, and the
 * heuristic is a (warm-started) LagrangianDualSolver followed by the primal
 * recovery of strRecoveryBSC.
 *
 * The primal recovery solves the restricted problem of the Block, the
 * relaxed rows included, with the penalized binary Variable fixed at their
 * rounded values; if that is infeasible it is solved again with only the
 * binary Variable at 1 fixed, and then with none fixed. Each of the three
 * is a restriction of the Block, so any solution of it is feasible there.
 *
 * PrimalProximalHeur exposes very few specific parameters of its own;
 * everything else (in particular all the parameters of the inner Solver
 * solving the Lagrangian Dual) is inherited from LagrangianDualSolver. */

class PrimalProximalHeur : public LagrangianDualSolver
{

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Public Types
 *  @{ */

 using p_DQF = DQuadFunction *;
 using p_LF  = LinearFunction *;

/*--------------------------------------------------------------------------*/
 /// public enum for the int algorithmic parameters
 /** Public enum describing the different algorithmic parameters of int type
  * that PrimalProximalHeur has in addition to these of
  * LagrangianDualSolver. The value intLastPPHPar is provided so that the
  * list can be easily further extended by derived classes. */

 enum int_par_type_PPH {

  intUseWarmStartPSol = intLastLDSlvPar ,
  ///< use the primal solution of the warm start as first proximal center
  /**< If nonzero, the primal solution the warm start leaves in the
   * Variables is the proximal center of the first iteration, which is
   * therefore penalized like all the others. If zero (the default), the
   * first iteration solves the Lagrangian Dual of the original objective:
   * its solution is the first proximal center, and its bound is valid for
   * the original problem, and stronger than the one of the continuous
   * relaxation. */

  intRecoveryMIPStart ,
  ///< give the primal recovery the best solution found as a MIP start
  /**< If nonzero, each restricted problem the primal recovery solves with a
   * MILPSolver gets the best solution in the pool of PrimalProximalHeur as a
   * MIP start (it helps the last attempt, which fixes no binary Variable; the
   * others ignore a start that is not compatible with their fixings). Off by
   * default. */

  intPenConstrBins ,
  ///< apply the penalty also to the binaries that are only in Constraint
  /**< If nonzero, the proximal penalty is also applied to the binary
   * Variable of a sub-Block that are in its Constraint but not in its
   * Objective, which are added to its Objective Function to this end; the
   * sub-Block must accept it (a Block with a fixed physical layout of its
   * Objective, say ThermalUnitBlock, does not, and throws). If zero (the
   * default), only the binary Variable in the Objective are penalized. */

  intNoRecoveryIfFeasible ,
  ///< skip the primal recovery when the point already is a feasible one
  /**< If nonzero, before each primal recovery (at an iteration, and the final
   * one) the point the Variable hold is measured the way the recovered ones
   * are [see is_recovered_feasible()]: if it passes (every row of the Block,
   * including those the Lagrangian Dual dualizes, is satisfied, and its cost
   * is not below the bound of the dual), its true cost is recorded and the
   * recovery is not run; only when it does not pass is the recovery run, as
   * usual. The recovery would in general leave the point feasible with a cost
   * no larger, since it fixes the binaries and optimizes the rest, so this
   * trades some quality of the bound for time. Off by default. */

  intWarmStartOnce ,
  ///< run the warm start only once, in set_Block()
  /**< If nonzero, the warm start of strWarmStartBSC is run once, in
   * set_Block() (or at the first call to compute(), if the parameter is set
   * after the Block), before the Lagrangian Dual is formed, which then starts
   * from its duals; the calls to compute() start from the multipliers the
   * previous one left, which is what a branch-and-bound wants, whose nodes
   * after the root are solved from the multipliers of their father. If
   * zero (the default), it is run at each call to compute(). */

  intRecoveryStart ,
  ///< start the primal recovery from the best solution found
  /**< If nonzero, in the stages of the primal recovery of strRecoveryBSC
   * [see recover_primal()] the best solution in the pool, if any, is
   * written into the Variable of the Block that the stage does not fix
   * before the recovery Solver is compute()-d, and the values they had are
   * written back after it, before its solution is read: in the stage
   * "free", which fixes nothing, whatever the Solver is, and in the stages
   * "full" and "ones" when the Solver is not a :MILPSolver (which does not
   * read the Variable, see intRecoveryMIPStart for it), so that a heuristic
   * that improves the point the Variable hold (say, a local search) starts
   * from it. Not done when the recovery is solved on a copy of the Block
   * [see strRecoveryBCfg], in the restricted problem of
   * strPenaltyRecoveryBSC and in the consensus recovery. Off by default. */

  intRecoveryPrices ,
  ///< give the primal recovery the multipliers as duals
  /**< If nonzero, before each primal recovery of strRecoveryBSC (at an
   * iteration, and the final one) the current Lagrangian multipliers, i.e.,
   * the last point the inner Solver has written in the Variable of the
   * Lagrangian Dual, are written as the dual values of the relaxed
   * Constraint, as get_dual_solution() does but solving nothing, so that a
   * recovery Solver that reads them (say, to price its moves) finds them
   * there; otherwise those dual values are whatever was there before.
   * Off by default. */

  intPenaltyRecoveryOnce ,
  ///< solve the restricted problem of the penalties at the root only
  /**< If nonzero, the restricted problem of strPenaltyRecoveryBSC is solved
   * at most once since set_Block(), by the first call to compute() that
   * gets to it, i.e., at the root of a branch-and-bound whose nodes are
   * solved by the same Solver (say, a LagrangianDualRelaxationSolver with
   * intHeurFreq > 0), whose heuristic at the other nodes then only runs
   * the primal recovery of strRecoveryBSC. If zero (the default), it is
   * solved at each call to compute(). */

  intPenaltyRecoveryOrder ,
  ///< how the binaries kept free by the penalty recovery are chosen
  /**< The restricted problem of strPenaltyRecoveryBSC keeps free the share
   * dblPenaltyRecoveryFrac of the binaries that come first in an order: if
   * 0 (the default), by ascending penalty p_1 of fixing them at 1, ties
   * kept in the order the components give them; if 1, by descending value
   * \f$ \bar{x} \f$ in the convexified solution, ties by ascending p_1,
   * so that among the many binaries with p_1 = 0 those the convexified
   * solution most often sets at 1 come first. Without a convexified
   * solution, 1 acts as 0. */

  intRINSFreq ,
  ///< how often the restricted problem of the agreeing binaries is solved
  /**< If positive, the restricted problem of strRINSBSC is solved at the
   * compute() of position 1, 1 + intRINSFreq, 1 + 2 * intRINSFreq, ...
   * since set_Block(), and at any other one where the incumbent [see
   * strImproveBSC] has improved since it was last solved: the binary
   * Variable whose value in the convexified solution of the Lagrangian Dual
   * of the original objective (in the Lagrangian solution if there is no
   * convexified one) is within dblRINSAgreeTol of the value in the incumbent
   * are fixed to the latter, the others are free, and the incumbent is the
   * MIP start, as in
   *
   *   E. Danna, E. Rothberg, C. Le Pape "Exploring relaxation induced
   *   neighborhoods to improve MIP solutions" Mathematical Programming
   *   102(1), 71-90, 2005
   *
   * It is not solved when there is no incumbent, when every binary agrees,
   * when the gap is closed and when the Lagrangian Dual is beyond the
   * cutoff. With 0, the default, it is never solved. */

  intImproveAfter ,
  ///< the calls to compute() before the improvement can first run
  /**< The improvement of strImproveBSC runs for the first time at the end
   * of a compute() of position larger than this since set_Block(), and no
   * earlier than dblImproveAfter seconds after it, so that a
   * branch-and-bound whose nodes are solved by the same Solver (say, a
   * LagrangianDualRelaxationSolver) does not spend its time at the root on
   * an instance that it closes fast. With 0, the default, it can run at
   * the first one. */

  intLastPPHPar   ///< first allowed new int parameter for derived classes
                  /**< Convenience value for easily allow derived classes
                   * to extend the set of int algorithmic parameters. */

  };  // end( int_par_type_PPH )

/*--------------------------------------------------------------------------*/
 /// public enum for the double algorithmic parameters
 /** Public enum describing the different algorithmic parameters of double
  * type that PrimalProximalHeur has in addition to these of
  * LagrangianDualSolver. The value dblLastPPHPar is provided so that the
  * list can be easily further extended by derived classes. */

 enum dbl_par_type_PPH {

  dbl_penaltyFactor = dblLastLDSlvPar ,  ///< PPH quadratic penalty factor
 /**< The \f$ M \f$ of the proximal term \f$ M \| x - \hat{x} \|^2 \f$,
  * which changes the cost of each penalized binary Variable by
  * \f$ M ( 1 - 2 \hat{x}_i ) \f$ [see the class]; 0 (the default)
  * changes nothing, the heuristic being then a LagrangianDualSolver
  * followed by the primal recovery. */

  dblRINSAgreeTol ,
  ///< the most a binary may differ from the incumbent and be fixed by RINS
  /**< A binary Variable that is not fixed is fixed in the restricted problem
   * of strRINSBSC when its value in the convexified solution differs from
   * its value in the incumbent by at most this; 1e-2 by default. */

  dblImproveAfter ,
  ///< the seconds since set_Block() before the improvement can first run
  /**< As intImproveAfter, the seconds since set_Block(); 0 by default. */

  dblPenaltyRecoveryFrac ,
  ///< share of the binaries the restricted problem of the penalties keeps
  /**< The share of the binary Variable of the components that the
   * restricted problem of strPenaltyRecoveryBSC keeps free: those of
   * smallest penalty at 1 [see Block::get_fixing_penalties()], the others
   * being fixed to 0. With 0, the default, there is no such problem. */

  dblLastPPHPar   ///< first allowed new double parameter for derived classes
                  /**< Convenience value for easily allow derived classes
                   * to extend the set of double algorithmic parameters. */

  };  // end( dbl_par_type_PPH )

/*--------------------------------------------------------------------------*/
 /// public enum for the string algorithmic parameters
 /** Public enum describing the different algorithmic parameters of string
  * type that PrimalProximalHeur has in addition to these of
  * LagrangianDualSolver. The value strLastPPHPar is provided so that the
  * list can be easily further extended by derived classes. */

 enum str_par_type_PPH {

  strWarmStartBSC = strLastLDSlvPar ,
  ///< filename of the BlockSolverConfig of the warm start
  /**< The BlockSolverConfig of the Solver that computes the warm start,
   * i.e., the point the Lagrangian multipliers are initialized from. With
   * the empty string, which is the default, no warm start is done and the
   * multipliers start from wherever set_Block() left them. The Solver must
   * be a CDASolver, since its dual solution is what the multipliers start
   * from. */

  strRecoveryBSC ,
  ///< filename of the BlockSolverConfig of the primal recovery
  /**< The BlockSolverConfig of the Solver that solves the restricted
   * problem the primal recovery is, i.e., the one that turns a fractional
   * point into a feasible solution of the original problem; any Solver
   * will do, since only its primal solution is read, and one that
   * returns kLowPrecision with a solution, as a heuristic does, has
   * recovered one. It is also run on an integral convexified solution [see
   * get_Lagrangian_convexified_solution()] that, its binary Variable
   * rounded, fails the feasibility check, so that it may complete the
   * continuous Variable of a point whose binary ones are right (a Solver
   * that only repairs the point it is given, with no optimization, may be
   * all that is needed there). With the empty string (or '-' in a text
   * configuration) there is no primal recovery, and the only solutions
   * recorded are those the iterations happen to hit. A
   * relative name is looked for after the filename prefix of the
   * Configuration, then among the data the module installs
   * (share/LagrangianDualSolver, where the default RecoveryCfg.txt is),
   * then in the source tree of the module. */

  strPenaltyRecoveryBSC ,
  ///< filename of the BlockSolverConfig of the restricted problem of the
  ///< penalties
  /**< The BlockSolverConfig of the Solver that, after the Lagrangian Dual
   * of the original objective, solves the restricted problem where only the
   * share dblPenaltyRecoveryFrac of the binaries of smallest penalty at 1
   * [see intPenaltyRecoveryOrder] is free, the penalties at the current
   * multipliers being those of Block::get_fixing_penalties() of the
   * components; if a component gives none, nothing is solved. With the
   * empty string, the default, there is no such problem. It is looked for
   * as strRecoveryBSC. */

  strRecoveryBCfg ,
  ///< filename of the BlockConfig of the copy the restricted problems of
  ///< the primal recovery are solved on
  /**< With the empty string, the default, the restricted problems of
   * strRecoveryBSC are solved on the Block itself, in the abstract
   * representation its components have at that moment. Otherwise they are
   * solved on a copy of the Block [see Block::get_R3_Block()] that this
   * BlockConfig configures, e.g., with the rows that the formulation the
   * Lagrangian Dual uses leaves out of the abstract representation, the
   * fixings of the Block being carried over to the copy, as are the
   * weights of the Block and of its sub-Block at any depth [see
   * LagrangianDualSolver::copy_weights()], and its solution mapped back [see
   * Block::map_back_solution()]; a Block that gives no copy, or a copy of
   * different shape, leaves the problem unsolved. The copy is made with the
   * Block read_lock()-ed, unless the identity of the Solver [see
   * Solver::id()] owns it already, and std::runtime_error is thrown if it
   * cannot be. */

  strPenaltyRecoveryBCfg ,
  ///< filename of the BlockConfig of the copy the restricted problem of the
  ///< penalties is solved on
  /**< With the empty string, the default, the restricted problem of
   * strPenaltyRecoveryBSC is solved on the Block itself, in the abstract
   * representation its components have at that moment. Otherwise it is
   * solved on a copy of the Block [see Block::get_R3_Block()] that this
   * BlockConfig configures, e.g., to give the components a formulation
   * other than the one the Lagrangian Dual uses, the fixings of the Block
   * (those of the branching and those of the penalties) being carried over
   * to the copy and its solution mapped back [see
   * Block::map_back_solution()]; a Block that gives no copy, or a copy of
   * different shape, leaves the problem unsolved. */

  strImproveBSC ,
  ///< filename of the BlockSolverConfig of the improvement of the incumbent
  /**< The BlockSolverConfig of a Solver (say, a local search) that starts
   * from the incumbent, i.e., the best solution PrimalProximalHeur has found
   * since set_Block(), written into the Variable that are not fixed, and
   * looks for a better one, within the time of its own dblMaxTime (capped
   * by the time left to the heuristic). It runs at the end of the first
   * compute() since set_Block() that intImproveAfter and dblImproveAfter
   * allow, after the primal recovery, and then only at the end of a
   * compute() where the incumbent has improved since its last run, whether
   * the heuristic runs at that compute() or not [see f_NoHeur], but not
   * when the gap is closed or the Lagrangian Dual is beyond the cutoff;
   * with intRecoveryPrices the multipliers are first written as the duals
   * of the relaxed Constraint. The Solver is made once
   * and kept until the next set_Block(), so that whatever it keeps from a
   * compute() to the next (say, a pool of solutions) is kept; it is not
   * registered to the Block and receives no Modification, hence it has to
   * read the Block at each compute(), as a local search does and a
   * :MILPSolver, which loads it at the first one, does not. The incumbent
   * is a start only, never recorded as it is: what the Solver finds is
   * checked as the recovered points are [see is_recovered_feasible()].
   * With the empty string, the default, there is no improvement. It is
   * looked for as strRecoveryBSC. */

  strRINSBSC ,
  ///< filename of the BlockSolverConfig of the restricted problem of RINS
  /**< The BlockSolverConfig of the Solver of the restricted problem of
   * intRINSFreq, typically a :MILPSolver with a limit on the nodes, which
   * unlike one on the time gives the same result at each run; it is solved
   * on the copy of strRecoveryBCfg, if any, as the primal recovery is.
   * With the empty string, the default, there is no
   * such problem. It is looked for as strRecoveryBSC. */

  strLastPPHPar   ///< first allowed new str parameter for derived classes
                  /**< Convenience value for easily allow derived classes
                   * to extend the set of string algorithmic parameters. */

  };  // end( str_par_type_PPH )

/** @} ---------------------------------------------------------------------*/
/*------------- CONSTRUCTING AND DESTRUCTING PrimalProximalHeur ------------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing PrimalProximalHeur
 *  @{ */

 /// constructor: ensure every field is initialized

 PrimalProximalHeur( void ) : LagrangianDualSolver() {
  logVerb   = get_dflt_int_par( intLogVerb );
  maxIter   = Solver::get_dflt_int_par( intMaxIter );
  f_MaxSol  = get_dflt_int_par( intMaxSol );
  UseWSPSol = get_dflt_int_par( intUseWarmStartPSol );
  RecMIPStart  = get_dflt_int_par( intRecoveryMIPStart );
  PenConstrBins = get_dflt_int_par( intPenConstrBins );
  NoRecIfFeas = get_dflt_int_par( intNoRecoveryIfFeasible );
  WarmOnce  = get_dflt_int_par( intWarmStartOnce );
  RecStart  = get_dflt_int_par( intRecoveryStart );
  RecPrices = get_dflt_int_par( intRecoveryPrices );
  PenRecOnce = get_dflt_int_par( intPenaltyRecoveryOnce );
  PenRecOrder = get_dflt_int_par( intPenaltyRecoveryOrder );
  RINSFreq  = get_dflt_int_par( intRINSFreq );
  RINSTol   = get_dflt_dbl_par( dblRINSAgreeTol );
  ImpAfter  = get_dflt_int_par( intImproveAfter );
  ImpAfterTime = get_dflt_dbl_par( dblImproveAfter );
  MaxThread = Solver::get_dflt_int_par( intMaxThread );
  R         = get_dflt_dbl_par( dbl_penaltyFactor );
  RelAcc    = Solver::get_dflt_dbl_par( dblRelAcc );
  FeasTol   = get_dflt_dbl_par( dblFAccSol );
  MaxTime   = Solver::get_dflt_dbl_par( dblMaxTime );
  }

/*--------------------------------------------------------------------------*/
 /// destructor: clean up via guts_of_destructor()

 virtual ~PrimalProximalHeur() {
  // ~LagrangianDualSolver() will take care of the base-class state;
  // here we only need to release the PrimalProximalHeur-specific resources
  guts_of_destructor();
  release_incumbent();
  }

/** @} ---------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *  @{ */

 /// set the (pointer to the) Block that the PrimalProximalHeur has to solve
 /** Set (or change) the Block that the PrimalProximalHeur has to solve. The
  * method delegates to LagrangianDualSolver::set_Block() and then scans
  * the inner sub-Blocks to build the per-sub-Block dictionaries needed by
  * the proximal step (see initialize() for the details). */

 void set_Block( Block * block ) override;

/*--------------------------------------------------------------------------*/
 /// build the per-sub-Block dictionaries used by the proximal step
 /** Scan the sub-Blocks of f_Block and build, for each, the dictionaries
  * mapping the index of each binary "active" Variable in the inner
  * objective to (a) its linear coefficient and (b) its quadratic
  * coefficient, plus a count of those variables. These dictionaries are
  * used by add_penalty_terms() / remove_penalty_terms() to apply and
  * later strip the quadratic proximal term. Throws if no binary Variable
  * is found. */

 void initialize( void );

/*--------------------------------------------------------------------------*/
 using LagrangianDualSolver::set_par;  // restore the hidden overloaded methods
 using LagrangianDualSolver::get_int_par;
 using LagrangianDualSolver::get_dbl_par;
 using LagrangianDualSolver::get_str_par;

 /// set the int parameters of PrimalProximalHeur
 /** Set the int parameters specific of PrimalProximalHeur, and call the
  * version of LagrangianDualSolver for setting its own (which allows to
  * also set those of the inner Solver used to solve the Lagrangian Dual,
  * see the comments to set_ComputeConfig() for details). The PPH-specific
  * int parameters are:
  *
  * - intMaxIter [Inf< int >()]: maximum number of PPH iterations; as
  *                 dblRelAcc and dblMaxTime, the parameter refers to
  *                 PrimalProximalHeur and it is not passed to the inner
  *                 Solver, whose own intMaxIter (the iterations of each
  *                 call to it) and dblRelAcc (the accuracy each Lagrangian
  *                 Dual is solved with) are given by the ComputeConfig in
  *                 the file str_LDSlv_ISCfg [see LagrangianDualSolver].
  *
  * - intUseWarmStartPSol [0]: whether the primal solution of the warm
  *                 start is the proximal center of the first iteration.
  *
  * - intWarmStartOnce [0]: whether the warm start of strWarmStartBSC is run
  *                 once, in set_Block(), as the root of a branch-and-bound
  *                 wants, rather than at each call to compute().
  *
  * - intRecoveryMIPStart [0]: whether the restricted problems of the primal
  *                 recovery are given the best solution found so far as a MIP
  *                 start (to the MILPSolver that take one).
  *
  * - intRecoveryStart [0]: whether the stages of the primal recovery start
  *                 from the best solution found so far, written into the
  *                 Variable they do not fix: in the stage "free" always,
  *                 in "full" and "ones" when the recovery Solver is not a
  *                 :MILPSolver [see intRecoveryStart].
  *
  * - intRecoveryPrices [0]: whether the current Lagrangian multipliers are
  *                 written as the duals of the relaxed Constraint before
  *                 each primal recovery.
  *
  * - intPenaltyRecoveryOnce [0]: whether the restricted problem of
  *                 strPenaltyRecoveryBSC is solved only by the first call
  *                 to compute() since set_Block() that gets to it, the root
  *                 of a branch-and-bound.
  *
  * - intPenaltyRecoveryOrder [0]: the order of the binaries kept free by
  *                 the penalty recovery, 0 by ascending p_1, 1 by
  *                 descending convexified value and then p_1.
  *
  * - intPenConstrBins [0]: whether the proximal penalty is also applied to
  *                 the binary Variable of a sub-Block that are in its
  *                 Constraint but not in its Objective (say, the routing
  *                 Variable of a Block whose cost only depends on continuous
  *                 Variable), which are then added to its Objective
  *                 Function; a sub-Block that does not accept them (say,
  *                 ThermalUnitBlock, whose Objective has a fixed physical
  *                 layout) throws.
  *
  * - intRINSFreq [0]: how often the restricted problem of the binaries on
  *                 which the convexified solution and the incumbent agree
  *                 is solved by the Solver of strRINSBSC, 0 meaning never
  *                 [see intRINSFreq].
  *
  * - intImproveAfter [0]: the number of calls to compute() since
  *                 set_Block() before the improvement of strImproveBSC can
  *                 run for the first time [see intImproveAfter].
  *
  * - intMaxThread [1]: maximum number of threads, the one calling compute()
  *                 included, that solve the components in the consensus
  *                 recovery [see consensus_recovery()]; with the default 1
  *                 they are solved one at a time by the calling thread, and
  *                 0 is one thread per core [see
  *                 ThinComputeInterface::max_thread()]. As intMaxIter, the
  *                 parameter refers to PrimalProximalHeur and it is not
  *                 passed to the inner Solver.
  *
  * - intMaxSol [1]: maximum number of feasible solutions generated by the
  *                  heuristic that are kept; the best ones (in terms of
  *                  objective value) are kept.
  *
  * - intLogVerb: one single value encoding the verbosity of both levels of
  *               the heuristic, i.e., \p value == v + 4 * w with
  *
  *               - v == \p value & 3, the first two bits, the verbosity of
  *                 PrimalProximalHeur itself:
  *                 = 0 : no log;
  *                 = 1 : only the anomalies (no binary Variable to penalise,
  *                       time limit hit in the middle of the loop);
  *                 = 2 : detailed iteration-by-iteration log;
  *                 = 3 : as 2, plus the "PPHSTAT" statistics lines: the
  *                       distance of each solution from the proximal
  *                       center, and per iteration the time of the
  *                       Lagrangian Dual and the cumulative time of the
  *                       primal recovery;
  *
  *               - w == \p value >> 2, i.e., \p value with the first two
  *                 bits killed, which is passed to LagrangianDualSolver and
  *                 therefore ends up in the inner Solver, with the meaning
  *                 that :Solver gives it (for BundleSolver, 0 = no log up to
  *                 6 = everything).
  *
  *               Hence, say, 14 == 2 + 4 * 3 is a fully verbose heuristic
  *               around a BundleSolver at verbosity 3, while 12 == 0 + 4 * 3
  *               is the same BundleSolver log with a silent heuristic.
  *
  *               Note that nothing is printed unless set_log() has been
  *               called with a non-nullptr stream, whatever intLogVerb is. */

 void set_par( idx_type par , int value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set the double parameters of PrimalProximalHeur
 /** Set the double parameters specific of PrimalProximalHeur, and call the
  * version of LagrangianDualSolver for setting its own (which allows to
  * also set those of the inner Solver used to solve the Lagrangian Dual,
  * see the comments to set_ComputeConfig() for details). The PPH-specific
  * double parameters are:
  *
  * - dbl_penaltyFactor [0]: the factor \f$ M \f$ of the proximal term
  *   \f$ M \| x - \hat{x} \|^2 \f$ added to the inner objective [see
  *   the class]; 0 adds none.
  *
  * - dblFAccSol [1e-6]: maximum relative constraint violation of a saved
  *   primal. Both physical feasibility and relaxed coupling rows are
  *   checked; this is independent of the inner dual solver's accuracy.
  *
  * - dblRINSAgreeTol [1e-2]: the most the value of a binary in the
  *                     convexified solution may differ from that in the
  *                     incumbent for RINS to fix it [see intRINSFreq].
  *
  * - dblImproveAfter [0]: the seconds since set_Block() before the
  *                     improvement of strImproveBSC can run for the first
  *                     time [see intImproveAfter].
  *
  * - dblRINSAgreeTol [1e-2]: the most the value of a binary in the
  *                     convexified solution may differ from that in the
  *                     incumbent for RINS to fix it [see intRINSFreq].
  *
  * - dblImproveAfter [0]: the seconds since set_Block() before the
  *                     improvement of strImproveBSC can run for the first
  *                     time [see intImproveAfter].
  *
  * - dblMaxTime [Inf]: the time the heuristic is given as a whole. Every
  *                     Solver it runs is given the minimum between its own
  *                     dblMaxTime and the time left, and is not run when
  *                     none is left. The iterations (and the recovery
  *                     inside them) leave the final recovery a reserve,
  *                     the dblMaxTime of the Solver of strRecoveryBSC,
  *                     but no more than half of dblMaxTime (half of it if
  *                     that one has no time limit), so that the final
  *                     recovery runs within the budget; there is no
  *                     reserve when there is no final recovery. */

 void set_par( idx_type par , double value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set the string parameters of PrimalProximalHeur
 /** Set the string parameters specific of PrimalProximalHeur, i.e.,
  * strWarmStartBSC and strRecoveryBSC (for which "-" stands for the empty
  * string), strPenaltyRecoveryBSC, strRecoveryBCfg, strPenaltyRecoveryBCfg,
  * strImproveBSC and strRINSBSC, and call the version of
  * LagrangianDualSolver for the others. */

 void set_par( idx_type par , std::string && value ) override;

/*--------------------------------------------------------------------------*/
 /// set the ostream for the PrimalProximalHeur log
 /** As LagrangianDualSolver::set_log(). */

 void set_log( std::ostream * log_stream = nullptr ) override {
  LagrangianDualSolver::set_log( log_stream );
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Running the primal-proximal heuristic
 *  @{ */

 /// run the primal-proximal heuristic on the registered Block

 int compute( bool changedvars = true ) override;

/** @} ---------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Accessing the found solutions (if any)
 *  @{ */

 /// lower bound: the best feasible value (max) or the dual bound (min)
 /** For a minimization problem this is the bound of the Lagrangian Dual of
  * the original objective: that of the inner Solver when no proximal
  * penalty is ever applied, i.e., when R == 0 or the Block has no static
  * binary Variable to penalise (in both cases PrimalProximalHeur
  * degenerates into a warm-started LagrangianDualSolver), and the bound of
  * the unpenalized first iteration otherwise, since the inner Solver then
  * bounds the penalized function. After compute() has returned kInfeasible
  * or kUnbounded, it is the infinity Solver.h asks for [see
  * LagrangianDualSolver::proven_bound()]. */

 OFValue get_lb( void ) override {
  if( const auto pb = proven_bound( f_status ) ; ! std::isnan( pb ) )
   return( pb );
  if( f_max )
   return( best_bound );
  return( ( R == 0 ) || ( NumStatVar == 0 ) ?
	  LagrangianDualSolver::get_lb() : valid_bound );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 OFValue get_ub( void ) override {
  if( const auto pb = proven_bound( f_status ) ; ! std::isnan( pb ) )
   return( pb );
  if( ! f_max )
   return( best_bound );
  return( ( R == 0 ) || ( NumStatVar == 0 ) ?
	  LagrangianDualSolver::get_ub() : valid_bound );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 bool has_var_solution( void ) override {
  return( ! v_best_sol.empty() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 bool new_var_solution( void ) override {
  if( v_best_sol.empty() )  // no current solution
   return( false );         // no next solution either

  // v_best_sol is a heap with the best Solution at the top [see worse_sol()]
  std::pop_heap( v_best_sol.begin() , v_best_sol.end() ,
                 [ this ]( const sol_value & a , const sol_value & b ) {
                  return( worse_sol( a , b ) );
                  } );
  delete v_best_sol.back().first;  // delete current best solution
  v_best_sol.pop_back();           // remove current best solution
  if( v_best_sol.empty() ) {
   best_bound  =   f_max ? - Inf< double >() : Inf< double >();
   worst_bound = - best_bound;
   return( false );
   }

  best_bound = v_best_sol.front().second;
  return( true );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 OFValue get_var_value( void ) override {
  if( v_best_sol.empty() )
   return( f_max ? - Inf< double >() : Inf< double >() );
  return( v_best_sol.front().second );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 /// records the current value of the Variable of the Block as a solution
 /** Seeds the pool of solutions of PrimalProximalHeur with the point the
  * Variable of the Block currently hold, which the caller knows to be
  * feasible (say, the allocation in force before the Block is re-optimized).
  * The point is checked before being recorded: it must not be better than
  * the bound of the Lagrangian Dual (up to its accuracy) and it must satisfy
  * the rows of the Block, the ones the Lagrangian relaxation dualizes
  * included. It returns true if it was recorded. Whatever the later
  * iterations find replaces it as soon as it is better, so that
  * get_var_solution() hands back at least this one. */

 bool add_solution( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void get_var_solution( Configuration * solc = nullptr ) override {
  if( v_best_sol.empty() )
   throw( std::logic_error(
                "PrimalProximalHeur::get_var_solution: no Solution stored"
                          ) );

  v_best_sol.front().first->write( f_Block );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// true if the best solution found is within dblRelAcc of the valid bound
 /** The optimum lies between the bound of the unpenalized iteration and the
  * value of the best feasible solution found, so this is the criterion by
  * which the heuristic has delivered the accuracy it was required to. */

 bool gap_closed( void ) const;

/*--------------------------------------------------------------------------*/
 /// evaluate the original (unpenalized) objective at the current point
 /** Compute and return the value of the original objective function of
  * f_Block at the current values of its sub-Block variables, ignoring
  * any active proximal term. Returns +/- Inf< double >() (depending on
  * f_max) if the inner Solver does not currently have a variable
  * Solution. */

 OFValue get_funct_value( void ) {
  InnerSolver->get_var_solution();
  if( ! InnerSolver->has_var_solution() )
   return( f_max ? - Inf< double >() : Inf< double >() );

  return( solution_value() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the original objective of f_Block at the current values of the Variable
 /** The sum of subtree_value() over the components plus the constant terms
  * of the Objective of the Block whose constraints are relaxed, f_Block and,
  * with intRecursive, those below it [see relaxed_constant()]: they have no
  * Variable but may have a constant (say, a fixed cost) that is part of the
  * value of every solution. */

 double solution_value( void ) {
  double value = relaxed_constant();
  for( Index idx = 0 ; idx < is_linear.size() ; ++idx )
   value += subtree_value( idx );
  return( value );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the constant term of the Objective of f_Block, 0 if it has none

 double block_constant( void ) const {
  const auto obj = dynamic_cast< const RealObjective * >(
					     f_Block->get_objective() );
  return( obj ? double( obj->get_constant_term() ) : 0.0 );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the original objective of the idx-th component and of its whole subtree
 /** Returns the value, at the current values of the Variable, of the copy
  * of the objective of the idx-th component [see v_component] plus that of the
  * copies of the objectives of all the Block nested into it, at any depth:
  * the objective of a sub-Block is in general not all of its cost, part of
  * which may be in its own nested Block. An objective of a nested Block
  * that is neither a LinearFunction nor a DQuadFunction has no copy, and it
  * is evaluated as it is. Each objective is multiplied by its weight [see
  * W_sbi and W_nested]. */

 double subtree_value( Index idx ) {
  double value = 0;
  if( is_linear[ idx ] ) {
   Funct_sbi[ idx ].compute( true );
   value += W_sbi[ idx ] * Funct_sbi[ idx ].get_value();
   }
  else {
   Funct_sbi_quad[ idx ].compute( true );
   value += W_sbi[ idx ] * Funct_sbi_quad[ idx ].get_value();
   }
  for( Index i = 0 ; i < Funct_nested[ idx ].size() ; ++i ) {
   Funct_nested[ idx ][ i ].compute( true );
   value += W_nested[ idx ][ i ] * Funct_nested[ idx ][ i ].get_value();
   }
  for( Index i = 0 ; i < Funct_nested_quad[ idx ].size() ; ++i ) {
   Funct_nested_quad[ idx ][ i ].compute( true );
   value += W_nested_quad[ idx ][ i ] *
            Funct_nested_quad[ idx ][ i ].get_value();
   }
  for( Index i = 0 ; i < Obj_nested[ idx ].size() ; ++i ) {
   Obj_nested[ idx ][ i ]->compute( true );
   value += W_Obj_nested[ idx ][ i ] * Obj_nested[ idx ][ i ]->value();
   }
  return( value );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the initial Lagrangian solution found by the first Lagrangian solve
 /** Read-only access to the vector of values of the binary static
  * Variables as produced by the first *unpenalized* Lagrangian Dual solve
  * of the last compute() call, i.e., the same iteration that determines
  * valid_bound (see the comments to v_LagrInitSol). The vector is filled
  * once per compute() and never modified afterward, so it can be used as
  * a fixed, protected initial solution, e.g. to warm-start another Solver
  * or to diagnose the behaviour of compute(). Returns an empty vector if
  * compute() has not been called yet. */

 [[nodiscard]] const std::vector< double > &
 get_Lagrangian_initial_solution( void ) const {
  return( v_LagrInitSol );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the convexified solution of the first Lagrangian solve
 /** Read-only access to the vector of values of the binary static
  * Variables in the convexified (primal) solution of the same unpenalized
  * Lagrangian Dual solve that gives get_Lagrangian_initial_solution(),
  * i.e., the convex combination of the solutions of the sub-Block that the
  * inner Solver associates with the optimal multipliers. Unlike the former,
  * which is a solution of the sub-Block, hence integral when they are, this
  * is a solution of the convexified relaxation of f_Block, and it satisfies
  * the relaxed Constraint up to the termination tolerance of the inner
  * Solver. It is only filled if f_save_conv_sol is set by the derived
  * class, since it costs a get_var_solution() of the Lagrangian Dual, and
  * it is empty if the inner Solver has no primal solution to give. */

 [[nodiscard]] const std::vector< double > &
 get_Lagrangian_convexified_solution( void ) const {
  return( v_LagrConvSol );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the return value of the first Lagrangian solve
 /** Returns what the inner Solver returned in the unpenalized Lagrangian
  * Dual solve that gives get_Lagrangian_initial_solution(), i.e., whether
  * the Lagrangian Dual has been solved (kOK), or the inner Solver has been
  * stopped by a budget (kStopTime, kStopIter), so that the bound and the
  * convexified solution are those of a point that is not optimal; the
  * return value of compute() is about the heuristic as a whole, and does not
  * tell this apart. It is kUnEval if compute() has not been called yet. */

 [[nodiscard]] int get_Lagrangian_initial_status( void ) const {
  return( f_LagrInitStatus );
  }

/** @} ---------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the parameters of PrimalProximalHeur
 *
 * Handle the few parameters of PrimalProximalHeur and redirect everything
 * else to LagrangianDualSolver. Recall that the latter allows to change
 * via its standard parameter interface all the parameters of the "inner
 * Solver" used to actually solve the Lagrangian Dual, but the somewhat
 * convoluted mechanism is completely transparent to PrimalProximalHeur.
 *
 *  @{ */

 [[nodiscard]] idx_type int_par_first_is( void ) const override {
  return( intLastPPHPar );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type dbl_par_first_is( void ) const override {
  return( dblLastPPHPar );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type str_par_first_is( void ) const override {
  return( strLastPPHPar );
  }

/*--------------------------------------------------------------------------*/

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  switch( par ) {
   case( intUseWarmStartPSol ): return( 0 );
   case( intRecoveryMIPStart ):  return( 0 );
   case( intPenConstrBins ):     return( 0 );
   case( intNoRecoveryIfFeasible ): return( 0 );
   case( intWarmStartOnce ):     return( 0 );
   case( intRecoveryStart ):     return( 0 );
   case( intRecoveryPrices ):    return( 0 );
   case( intPenaltyRecoveryOnce ): return( 0 );
   case( intPenaltyRecoveryOrder ): return( 0 );
   case( intRINSFreq ):          return( 0 );
   case( intImproveAfter ):      return( 0 );
   case( intLogVerb ):          return( 0 );
   }
  return( LagrangianDualSolver::get_dflt_int_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  switch( par ) {
   case( dbl_penaltyFactor ): return( 0 );
   case( dblPenaltyRecoveryFrac ): return( 0 );
   case( dblFAccSol ): return( 1e-6 );
   case( dblRINSAgreeTol ):   return( 1e-2 );
   case( dblImproveAfter ):   return( 0 );
   }
  return( LagrangianDualSolver::get_dflt_dbl_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override {
  static const std::string _empty;
  static const std::string _rec = "RecoveryCfg.txt";
  if( par == strWarmStartBSC )
   return( _empty );
  if( par == strRecoveryBSC )
   return( _rec );
  if( par == strPenaltyRecoveryBSC )
   return( _empty );
  if( par == strPenaltyRecoveryBCfg )
   return( _empty );
  if( par == strRecoveryBCfg )
   return( _empty );
  if( ( par == strImproveBSC ) || ( par == strRINSBSC ) )
   return( _empty );
  return( LagrangianDualSolver::get_dflt_str_par( par ) );
  }

/*--------------------------------------------------------------------------*/

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  switch( par ) {
   case( intMaxSol ):   return( f_MaxSol );
   case( intLogVerb ):  return( logVerb +
                                ( LagrangianDualSolver::get_int_par( par )
                                  << 2 ) );
   case( intMaxIter ):  return( maxIter );
   case( intUseWarmStartPSol ): return( UseWSPSol );
   case( intRecoveryMIPStart ):  return( RecMIPStart ? 1 : 0 );
   case( intPenConstrBins ):     return( PenConstrBins ? 1 : 0 );
   case( intNoRecoveryIfFeasible ): return( NoRecIfFeas ? 1 : 0 );
   case( intWarmStartOnce ):     return( WarmOnce ? 1 : 0 );
   case( intRecoveryStart ):     return( RecStart ? 1 : 0 );
   case( intRecoveryPrices ):    return( RecPrices ? 1 : 0 );
   case( intPenaltyRecoveryOnce ): return( PenRecOnce ? 1 : 0 );
   case( intPenaltyRecoveryOrder ): return( PenRecOrder );
   case( intRINSFreq ):          return( RINSFreq );
   case( intImproveAfter ):      return( ImpAfter );
   case( intMaxThread ):        return( MaxThread );
   }
  return( LagrangianDualSolver::get_int_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  switch( par ) {
   case( dbl_penaltyFactor ): return( R );
   case( dblPenaltyRecoveryFrac ): return( PenRecFrac );
   case( dblRINSAgreeTol ):   return( RINSTol );
   case( dblImproveAfter ):   return( ImpAfterTime );
   case( dblRelAcc ):         return( RelAcc );
   case( dblFAccSol ):        return( FeasTol );
   case( dblMaxTime ):        return( MaxTime );
   }
  return( LagrangianDualSolver::get_dbl_par( par ) );
  }

/*--------------------------------------------------------------------------*/

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  if( name == "intUseWarmStartPSol" )
   return( intUseWarmStartPSol );
  if( name == "intRecoveryMIPStart" )
   return( intRecoveryMIPStart );
  if( name == "intPenConstrBins" )
   return( intPenConstrBins );
  if( name == "intNoRecoveryIfFeasible" )
   return( intNoRecoveryIfFeasible );
  if( name == "intWarmStartOnce" )
   return( intWarmStartOnce );
  if( name == "intRecoveryStart" )
   return( intRecoveryStart );
  if( name == "intRecoveryPrices" )
   return( intRecoveryPrices );
  if( name == "intPenaltyRecoveryOnce" )
   return( intPenaltyRecoveryOnce );
  if( name == "intPenaltyRecoveryOrder" )
   return( intPenaltyRecoveryOrder );
  if( name == "intRINSFreq" )
   return( intRINSFreq );
  if( name == "intImproveAfter" )
   return( intImproveAfter );
  return( LagrangianDualSolver::int_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override {
  if( name == "dbl_penaltyFactor" )
   return( dbl_penaltyFactor );
  if( name == "dblPenaltyRecoveryFrac" )
   return( dblPenaltyRecoveryFrac );
  if( name == "dblRINSAgreeTol" )
   return( dblRINSAgreeTol );
  if( name == "dblImproveAfter" )
   return( dblImproveAfter );
  return( LagrangianDualSolver::dbl_par_str2idx( name ) );
  }

/*--------------------------------------------------------------------------*/

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::string _ws = "intUseWarmStartPSol";
  static const std::string _rms = "intRecoveryMIPStart";
  static const std::string _pcb = "intPenConstrBins";
  static const std::string _nrf = "intNoRecoveryIfFeasible";
  static const std::string _wso = "intWarmStartOnce";
  static const std::string _rst = "intRecoveryStart";
  static const std::string _rpr = "intRecoveryPrices";
  static const std::string _pro = "intPenaltyRecoveryOnce";
  static const std::string _por = "intPenaltyRecoveryOrder";
  static const std::string _rif = "intRINSFreq";
  static const std::string _iaf = "intImproveAfter";
  if( idx == intUseWarmStartPSol )
   return( _ws );
  if( idx == intRecoveryMIPStart )
   return( _rms );
  if( idx == intPenConstrBins )
   return( _pcb );
  if( idx == intNoRecoveryIfFeasible )
   return( _nrf );
  if( idx == intWarmStartOnce )
   return( _wso );
  if( idx == intRecoveryStart )
   return( _rst );
  if( idx == intRecoveryPrices )
   return( _rpr );
  if( idx == intPenaltyRecoveryOnce )
   return( _pro );
  if( idx == intPenaltyRecoveryOrder )
   return( _por );
  if( idx == intRINSFreq )
   return( _rif );
  if( idx == intImproveAfter )
   return( _iaf );
  return( LagrangianDualSolver::int_par_idx2str( idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override {
  static const std::string _pf = "dbl_penaltyFactor";
  static const std::string _prf = "dblPenaltyRecoveryFrac";
  static const std::string _rat = "dblRINSAgreeTol";
  static const std::string _iat = "dblImproveAfter";
  if( idx == dbl_penaltyFactor )
   return( _pf );
  if( idx == dblPenaltyRecoveryFrac )
   return( _prf );
  if( idx == dblRINSAgreeTol )
   return( _rat );
  if( idx == dblImproveAfter )
   return( _iat );
  return( LagrangianDualSolver::dbl_par_idx2str( idx ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override {
  if( par == strWarmStartBSC )
   return( WarmStartBSC );
  if( par == strRecoveryBSC )
   return( RecoveryBSC );
  if( par == strPenaltyRecoveryBSC )
   return( PenRecBSC );
  if( par == strPenaltyRecoveryBCfg )
   return( PenRecBCfg );
  if( par == strRecoveryBCfg )
   return( RecBCfg );
  if( par == strImproveBSC )
   return( ImproveBSC );
  if( par == strRINSBSC )
   return( RINSBSC );
  return( LagrangianDualSolver::get_str_par( par ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override {
  if( name == "strWarmStartBSC" )
   return( strWarmStartBSC );
  if( name == "strRecoveryBSC" )
   return( strRecoveryBSC );
  if( name == "strPenaltyRecoveryBSC" )
   return( strPenaltyRecoveryBSC );
  if( name == "strPenaltyRecoveryBCfg" )
   return( strPenaltyRecoveryBCfg );
  if( name == "strRecoveryBCfg" )
   return( strRecoveryBCfg );
  if( name == "strImproveBSC" )
   return( strImproveBSC );
  if( name == "strRINSBSC" )
   return( strRINSBSC );
  return( LagrangianDualSolver::str_par_str2idx( name ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override {
  static const std::string _ws = "strWarmStartBSC";
  static const std::string _rc = "strRecoveryBSC";
  static const std::string _prc = "strPenaltyRecoveryBSC";
  static const std::string _prb = "strPenaltyRecoveryBCfg";
  static const std::string _rb = "strRecoveryBCfg";
  static const std::string _ib = "strImproveBSC";
  static const std::string _ri = "strRINSBSC";
  if( idx == strRecoveryBCfg )
   return( _rb );
  if( idx == strImproveBSC )
   return( _ib );
  if( idx == strRINSBSC )
   return( _ri );
  if( idx == strPenaltyRecoveryBSC )
   return( _prc );
  if( idx == strPenaltyRecoveryBCfg )
   return( _prb );
  if( idx == strWarmStartBSC )
   return( _ws );
  if( idx == strRecoveryBSC )
   return( _rc );
  return( LagrangianDualSolver::str_par_idx2str( idx ) );
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED TYPES ------------------------------*/
/*--------------------------------------------------------------------------*/

 using sol_value = std::pair< Solution * , double >;

 using double_var = std::pair< double , ColVariable * >;

 using var_col_int = std::tuple< ColVariable * , Index , Index >;

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED METHODS ----------------------------*/
/*--------------------------------------------------------------------------*/
 /// solve one dual iteration; derived classes may prepare the inner Solver
 /// and scope temporary parameters to this call, including on exceptions
 virtual int compute_inner_solver( bool changedvars ) {
  return( InnerSolver->compute( changedvars ) );
  }

/*--------------------------------------------------------------------------*/
 /// true if the Solution a is worse than b in the optimization sense
 /** The comparator of the heap v_best_sol, whose top is therefore the best
  * Solution: the one with the largest value if f_max, the smallest
  * otherwise. */

 bool worse_sol( const sol_value & a , const sol_value & b ) const {
  return( f_max ? ( a.second < b.second ) : ( a.second > b.second ) );
  }

/*--------------------------------------------------------------------------*/
 /// the bound of the Lagrangian Dual opposite to that of get_lb() / get_ub()
 /** An upper bound on the value of the Lagrangian Dual of the original
  * objective for a minimization problem (a lower one for a maximization
  * problem): that of the inner Solver when no proximal penalty is ever
  * applied, as in get_lb(), and other_bound otherwise. It bounds the
  * relaxation, not the original problem, and it may be infinite; after
  * compute() has returned kInfeasible or kUnbounded, it is the infinity
  * that status proves [see LagrangianDualSolver::proven_bound()]. */

 OFValue relaxation_other_bound( void ) {
  if( const auto pb = proven_bound( f_status ) ; ! std::isnan( pb ) )
   return( pb );
  if( ( R == 0 ) || ( NumStatVar == 0 ) )
   return( f_max ? LagrangianDualSolver::get_lb()
	         : LagrangianDualSolver::get_ub() );
  return( other_bound );
  }

 /// the time left to the current compute() of dblMaxTime
 /** What is left of MaxTime since f_start, Inf< double >() if there is no
  * time limit; it may be negative. The reserve f_reserve left to the
  * final recovery is not counted as left. */

 double time_left( void ) const;

 /// gives a Solver the time left to the heuristic, if any is
 /** Sets the dblMaxTime of \p slvr to the minimum between its own and
  * time_left(); returns false, having changed nothing, if no time is left,
  * in which case the Solver is not to be compute()-d. */

 bool give_time_left( Solver * slvr ) const;

/*--------------------------------------------------------------------------*/
/*---------------------------- PROTECTED FIELDS  ---------------------------*/
/*--------------------------------------------------------------------------*/

 // algorithmic parameters- - - - - - - - - - - - - - - - - - - - - - - - - -

 int logVerb;
 ///< verbosity of PrimalProximalHeur (verbosity of InnerSolver is + 2)

 Index maxIter;   ///< maximum number of PPH iterations

 Index f_MaxSol;  ///< maximum number of Solution to keep

 int UseWSPSol;   ///< whether the warm-start primal is the first center
 bool RecMIPStart = false;  ///< give the primal recovery a MIP start
 bool PenConstrBins = false;  ///< penalize the binaries only in Constraint
 bool NoRecIfFeas = false;    ///< skip the recovery if the point is feasible
 bool WarmOnce = false;       ///< warm start only once [see intWarmStartOnce]
 bool f_Warmed = false;       ///< the warm start ran since set_Block()
 bool f_WarmAtSet = false;    ///< set_Block() did it, compute() not yet run
 bool RecStart = false;       ///< the recovery starts from the best one
 bool RecPrices = false;      ///< the recovery gets the multipliers as duals
 bool PenRecOnce = false;     ///< the penalty recovery once since set_Block()
 bool f_PenRecDone = false;   ///< the penalty recovery reached since then
 int PenRecOrder = 0;         ///< order of the binaries it keeps free
 bool f_NoHeur = false;  ///< only the Lagrangian Dual of the original one
 bool f_PenConstr = false;    ///< some binary only in Constraint is penalized
 bool f_Seeded = false;  ///< add_solution() seeded the pool since compute()

 int MaxThread;   ///< threads spawned by the consensus recovery

 double R;        ///< proximal penalty factor (dbl_penaltyFactor)

 double RelAcc;   ///< accuracy required of the solution found (dblRelAcc)

 double FeasTol;  ///< physical and coupling feasibility tolerance (dblFAccSol)

 double MaxTime;  ///< time limit of the whole heuristic (dblMaxTime)

 std::chrono::steady_clock::time_point f_start;
 ///< when the current compute() started, which MaxTime is counted from

 double f_reserve = 0;
 ///< the time of MaxTime kept for the final recovery [see dblMaxTime]

 std::string WarmStartBSC;  ///< BlockSolverConfig of the warm start

 std::string RecoveryBSC = "RecoveryCfg.txt";
 std::string PenRecBSC;  ///< BlockSolverConfig of the penalty recovery
 std::string PenRecBCfg; ///< BlockConfig of the copy it is solved on
 std::string RecBCfg;    ///< the same for the primal recovery
 double PenRecFrac = 0;  ///< share of the binaries it keeps free
 ///< BlockSolverConfig of the primal recovery

 std::string ImproveBSC;  ///< BlockSolverConfig of the improvement
 std::string RINSBSC;     ///< BlockSolverConfig of the RINS problem
 int RINSFreq = 0;        ///< how often the RINS problem is solved
 double RINSTol = 1e-2;   ///< the agreement tolerance of RINS
 int ImpAfter = 0;        ///< the calls before the first improvement
 double ImpAfterTime = 0; ///< the seconds before the first improvement

 Solver * f_improver = nullptr;     ///< the Solver of ImproveBSC, kept
 Solution * f_incumbent = nullptr;  ///< the best solution since set_Block()
 double f_inc_value = 0;            ///< its value
 double f_imp_value = 0;   ///< that of the incumbent at the last improvement
 double f_rins_value = 0;  ///< that of the incumbent at the last RINS
 bool f_imp_ran = false;   ///< the improvement ran since set_Block()
 Index f_pph_calls = 0;    ///< the calls to compute() since set_Block()
 std::chrono::steady_clock::time_point f_set_time;  ///< that of set_Block()

 // working state - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 double penalty  = 0;  ///< current value of the quadratic penalty term

 double addterm;       ///< current linearized penalty additive contribution

 double value_FUNCTION;
 ///< original objective value at the current candidate solution

 double best_bound;   ///< best objective value over the feasible solutions

 double valid_bound;
 ///< bound on the original problem, from the unpenalized first iteration
 /**< The value of the Lagrangian Dual of the *original* objective, which
  * the first iteration computes before any proximal penalty is applied:
  * a valid lower bound for a minimization problem (upper for a
  * maximization one), whereas the bound of every later iteration is on
  * the penalized objective and says nothing about the original one. */

 double other_bound;
 ///< the other bound of the Lagrangian Dual of the first iteration
 /**< The bound of the Lagrangian Dual of the original objective on the side
  * opposite to valid_bound (an upper one for a minimization problem), from
  * the same unpenalized first iteration; it bounds the relaxation, not the
  * original problem, and it may be infinite (say, for a Bundle method with
  * no valid bound on its model). */

 double worst_bound;  ///< worst objective value over the feasible solutions

 bool changed_penalties = false;
 ///< true if the penalty terms have been changed since the last clear

 Index NumStatVar;    ///< (current) number of binary static Variables

 double f_rec_time = 0;  ///< time in the recovery MIPs of this compute()
 int f_rec_calls = 0;    ///< and number of MIPs solved

 Index pos_id;        ///< running counter of binary static Variables per
                      ///< sub-Block (working variable during initialize())

 // per-sub-Block dictionaries- - - - - - - - - - - - - - - - - - - - - - - -
 // here a sub-Block is a component of the decomposition [see v_component],
 // i.e., a child of f_Block, or with intRecursive a leaf further down


 std::vector< int > pos_id_sbi;
 ///< number of binary static Variables in each sub-Block

 std::vector< double > previous_sol;
 ///< value of each binary static Variable at the previous PPH iteration

 std::vector< double > v_LagrInitSol;
 ///< value of each binary static Variable produced by the first
 ///< *unpenalized* Lagrangian Dual solve of compute(), i.e., the same
 ///< iteration that sets valid_bound (penalized == false: either the very
 ///< first iteration, or, with intUseWarmStartPSol, whichever later
 ///< iteration is the first not penalized). Unlike previous_sol, which is
 ///< overwritten at every PPH iteration, this vector is written once per
 ///< compute() and never touched again: it is the "protected" (read-only,
 ///< via get_Lagrangian_initial_solution()) initial Lagrangian solution
 ///< used as the reference starting point of the heuristic.

 std::vector< double > v_LagrConvSol;
 ///< value of each binary static Variable in the convexified solution of
 ///< the same unpenalized Lagrangian Dual solve that gives v_LagrInitSol,
 ///< see get_Lagrangian_convexified_solution(); only filled if
 ///< f_save_conv_sol is true

 int f_LagrInitStatus = kUnEval;
 ///< the return value of the inner Solver in the same unpenalized
 ///< Lagrangian Dual solve that gives v_LagrInitSol

 bool f_save_conv_sol = false;
 ///< true if compute() has to fill v_LagrConvSol, which derived classes
 ///< needing the convexified solution (say, to branch on it) set, and so
 ///< does intPenaltyRecoveryOrder 1

 std::vector< LinearFunction > Funct_sbi;
 ///< copy of the (linear) inner objective Function of each sub-Block,
 ///< used to evaluate the unpenalized objective [see subtree_value()]

 std::vector< DQuadFunction > Funct_sbi_quad;
 ///< copy of the (quadratic) inner objective Function of each sub-Block

 std::vector< std::vector< LinearFunction > > Funct_nested;
 ///< copies of the (linear) objective Function of the Block nested, at any
 ///< depth, into each sub-Block [see subtree_value()]

 std::vector< std::vector< DQuadFunction > > Funct_nested_quad;
 ///< copies of the (quadratic) objective Function of the Block nested, at
 ///< any depth, into each sub-Block

 std::vector< std::vector< RealObjective * > > Obj_nested;
 ///< the objectives of the Block nested into each sub-Block that have no
 ///< copy, being neither linear nor quadratic, and are evaluated as they are

 std::vector< double > W_sbi;
 ///< the weight by which the Objective of each component enters that of
 ///< f_Block [see LagrangianDualSolver::component_weight()]

 std::vector< std::vector< double > > W_nested , W_nested_quad , W_Obj_nested;
 ///< the weights of the Objective in Funct_nested, Funct_nested_quad and
 ///< Obj_nested, i.e., the products of the weights along the path from the
 ///< sub-Block down to their Block, the latter comprised

 std::vector< bool > is_linear;
 ///< flags telling whether each sub-Block's inner objective is linear
 ///< (true) or quadratic (false)

 std::vector< std::vector< double_var > > idx_to_var_sbi1;
 ///< linear coefficient and pointer for each binary static Variable in
 ///< each sub-Block

 std::vector< std::vector< double_var > > idx_to_var_sbi2;
 ///< quadratic coefficient and pointer for each binary static Variable
 ///< in each sub-Block

 std::vector< sol_value > v_best_sol;
 ///< best feasible solutions found, managed as a binary heap

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

 void process_outstanding_Modification( void );

/*--------------------------------------------------------------------------*/
 /// instantiate an auxiliary Solver from a BlockSolverConfig .txt file
 /** Load the BlockSolverConfig from the given file, a sibling of this class'
  * source file, instantiate the (first) named Solver via the factory and
  * apply its ComputeConfig (if any). The Solver is NOT registered on
  * f_Block, so it cannot interfere with PrimalProximalHeur itself (which is
  * already attached to f_Block); the caller owns it and must delete it. */

 Solver * new_aux_solver( const std::string & cfgname );

 /// the Solver of strWarmStartBSC, which must be a CDASolver

 CDASolver * new_warm_start_solver( void );

 /// the time kept for the final recovery out of MaxTime [see dblMaxTime]

 double recovery_reserve( void );

 /// recovers a feasible solution by the consensus of the copies of a decision
 /** The relaxed Constraint of the form x_a - x_b = 0 tie copies of one
  * decision that live in different components, as the non-anticipativity
  * Constraint of a two-stage problem do. Their Variable are grouped by those
  * Constraint, each group is fixed to its mean, rounded if the Variable are
  * integer, and the components, independent then, are solved one by one
  * with the Solver of RecoveryBSC, by at most max_thread( MaxThread )
  * threads, the calling one included; the sum of their values is the value
  * of a feasible solution, returned in \p cost, and the solution is left in
  * the Variable. Returns false, having changed nothing, if there are no
  * such Constraint or no RecoveryBSC, and false if a component is not
  * solved. */

 bool consensus_recovery( double & cost );

/*--------------------------------------------------------------------------*/
 /// recover a feasible completion of the current (integer) point
 /** A Lagrangian point in general violates the coupling constraints of
  * f_Block (the ones the Lagrangian Dual dualizes), so its objective value
  * is not a valid bound. This method fixes the binary Variables driven by
  * the proximal term at their current (rounded) values and solves the
  * restricted problem on f_Block with the auxiliary Solver picked from
  * RecoveryCfg.txt, which enforces the coupling constraints: its optimum is
  * a genuinely feasible completion of the integer point. On success returns
  * true, writes the completion cost in \p cost and leaves the completion in
  * the Variables of f_Block (so that a Solution snapshot picks it up). If
  * the restricted problem is infeasible (the integer point admits no
  * feasible completion), it is solved again with only the binary Variables
  * at 1 fixed, and then with none fixed; each of these problems is still a
  * restriction of the original one, and false is returned only if the last
  * one has no solution either. The fixing is done with eNoMod and undone
  * before returning, so it is invisible to any other Solver. The stages are
  * "full" (every binary fixed), "ones" (those at 1 fixed) and "free" (none
  * fixed); with intRecoveryPrices the multipliers are first written as the
  * duals of the relaxed Constraint, and with intRecoveryStart the stages
  * start from the best solution found so far [see intRecoveryStart]. */

 bool recover_primal( double & cost );

/*--------------------------------------------------------------------------*/
 /// solves the restricted problem of the fixings in place, by a Solver of bsc
 /** Gives the components their true costs on the binary Variable, solves
  * f_Block (whose binaries fixed are bounds) with the first Solver of the
  * BlockSolverConfig of the file \p bsc, and on success writes the cost of
  * the solution in \p cost and leaves it in the Variable; \p stage only
  * names the attempt in the log. With a nonempty \p bcfg the problem is
  * solved on a copy of f_Block configured by the BlockConfig of that file,
  * which receives the fixings of f_Block and whose solution is mapped back
  * into it [see strRecoveryBCfg]. With \p start == 1 the best
  * solution found so far is written into the Variable of f_Block that are
  * not fixed before the Solver is compute()-d, if it is not a :MILPSolver,
  * with \p start == 2 whatever it is, and the values they had are written
  * back after it [see intRecoveryStart]; not with a copy. The best
  * solution is that of best_start(). With \p mip_start it is given as a
  * MIP start to a :MILPSolver whatever intRecoveryMIPStart says. With a
  * nonnull \p kept that Solver is used instead of one of \p bsc, and it is
  * neither deleted nor given another dblMaxTime than its own. */

 bool solve_restricted( const std::string & bsc , const char * stage ,
			double & cost , const std::string & bcfg = {} ,
			int start = 0 , bool mip_start = false ,
			Solver * kept = nullptr );

/*--------------------------------------------------------------------------*/
 /// the restricted problem over the binaries of smallest penalty
 /** If strPenaltyRecoveryBSC and dblPenaltyRecoveryFrac are set and every
  * component gives its penalties [see Block::get_fixing_penalties()],
  * keeps free the share dblPenaltyRecoveryFrac of the binaries of smallest
  * penalty at 1, fixes the others to 0 (to 1 those that cannot be 0) with
  * eNoMod, solves the restricted problem [see solve_restricted()] and
  * undoes the fixing; returns what solve_restricted() does. */

 bool penalty_recovery( double & cost );

/*--------------------------------------------------------------------------*/
 /// the restricted problem of the binaries on which RINS agrees
 /** Fixes with eNoMod each binary Variable that is not fixed and whose
  * value in the convexified solution (the Lagrangian one if there is none)
  * is within dblRINSAgreeTol of its value in the incumbent to the latter,
  * solves the restricted problem with the Solver of strRINSBSC and the
  * incumbent as MIP start [see solve_restricted()] and undoes the fixing;
  * returns false, having solved nothing, if there is no incumbent or no
  * binary is left free. */

 bool rins_recovery( double & cost );

/*--------------------------------------------------------------------------*/
 /// the improvement of the incumbent by the Solver of strImproveBSC
 /** Runs the Solver of strImproveBSC, made at the first call and kept, from
  * the incumbent [see solve_restricted()]; returns what solve_restricted()
  * does. */

 bool improve_incumbent( double & cost );

/*--------------------------------------------------------------------------*/
 /// the best solution to start a recovery from
 /** The better of the best solution in the pool of this compute() and the
  * incumbent, nullptr if there is neither; the incumbent is only kept when
  * strImproveBSC or intRINSFreq ask for it. */

 Solution * best_start( void ) const;

/*--------------------------------------------------------------------------*/
 /// makes the best solution in the pool the incumbent, if it is better
 /** Only when strImproveBSC or intRINSFreq ask for an incumbent. */

 void keep_incumbent( void );

/*--------------------------------------------------------------------------*/
 /// whether the incumbent is better than \p value by more than a tolerance

 bool incumbent_better( double value ) const;

/*--------------------------------------------------------------------------*/
 /// deletes the incumbent and the Solver of strImproveBSC

 void release_incumbent( void );

/*--------------------------------------------------------------------------*/
 /// the current point as a feasible solution, without recovery
 /** If intNoRecoveryIfFeasible is set and the point the Variable of f_Block
  * hold is feasible (every row of f_Block, the dualized ones included, and
  * a value that is not below the bound of the dual: see
  * is_recovered_feasible()), writes its true cost in \p cost and returns
  * true; the point is left as it is. Otherwise returns false and the caller
  * runs recover_primal(). */

 bool direct_feasible( double & cost );

/*--------------------------------------------------------------------------*/
 /// whether what recover_primal() has left in f_Block can be recorded
 /** Checks that the point the recovery has left in f_Block is worth
  * recording as a solution, which means that it is feasible and that its
  * value is not better than the bound the Lagrangian Dual gives, no
  * feasible point being able to beat it. A point that is not is discarded
  * rather than handed over, since whoever asks the solver for a solution
  * takes it as feasible and its value as a bound. With \p check_bound false
  * the value is not compared with the bound, which is what one wants before
  * compute() has run and no bound is known (say, in add_solution()): physical
  * feasibility and the rows of f_Block are still checked at dblFAccSol. */

 bool is_recovered_feasible( double value , bool check_bound = true );

 /// physical feasibility with this heuristic's dblFAccSol
 bool is_physical_feasible( void ) const;

/*--------------------------------------------------------------------------*/

 void add_penalty_terms( void );

/*--------------------------------------------------------------------------*/

 void remove_penalty_terms( void );

/*--------------------------------------------------------------------------*/

 void guts_of_destructor( void );

/*--------------------------------------------------------------------------*/
/*------------------------------ PRIVATE FIELDS  ---------------------------*/
/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class PrimalProximalHeur )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* PrimalProximalHeur.h included */

/*--------------------------------------------------------------------------*/
/*-------------------- End File PrimalProximalHeur.h -----------------------*/
/*--------------------------------------------------------------------------*/
