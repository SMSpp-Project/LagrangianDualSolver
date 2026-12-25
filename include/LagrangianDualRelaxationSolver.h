/*--------------------------------------------------------------------------*/
/*---------------- File LagrangianDualRelaxationSolver.h -------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Header file for the class LagrangianDualRelaxationSolver, the
 * RelaxationSolver [see ChangeSolver.h] that uses the Lagrangian Dual of a
 * Block, and the primal solutions that PrimalProximalHeur recovers from it,
 * as the relaxation of the nodes of a Branch-and-Bound (as in
 * BranchAndXSolver), and for the class LagrangianChange, the Change that it
 * applies at the nodes.
 *
 * \author Filippo Magi \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * Copyright &copy by Filippo Magi, Donato Meoli
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __LagrangianDualRelaxationSolver
 #define __LagrangianDualRelaxationSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <array>

#include <atomic>
#include <cmath>
#include <limits>
#include <map>
#include <memory>
#include <optional>
#include <unordered_map>

#include "AbstractChange.h"

#include "BranchingRule.h"

#include "ChangeSolver.h"

#include "GlobalInformation.h"

#include "PrimalProximalHeur.h"

/*--------------------------------------------------------------------------*/
/*------------------------------ NAMESPACE ---------------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{

/*--------------------------------------------------------------------------*/
/*------------------------------- CLASSES ----------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*------------------------ CLASS LagrangianChange --------------------------*/
/*--------------------------------------------------------------------------*/
/// the AbstractChange applied at the nodes by LagrangianDualRelaxationSolver
/** A LagrangianChange is an AbstractChange whose paths are relative to the
 * LagrangianDualBlock of a LagrangianDualRelaxationSolver, which applies it
 * itself [see LagrangianDualRelaxationSolver::apply()]; applied to a Block,
 * this has to be an AbstractBlock. */

class LagrangianChange : public AbstractChange {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 /// constructor: an empty change

 LagrangianChange( void ) : AbstractChange() {}

 /// constructor: the type, the data and the paths of the change

 LagrangianChange( int type , std::vector< double > data ,
		   std::vector< AbstractPath > paths )
  : AbstractChange( type , std::move( data ) , std::move( paths ) ) {}

 /// destructor: does nothing

 ~LagrangianChange() override = default;

/*--------------------------------------------------------------------------*/
 /// the multipliers of the node that branched, used to start its children
 /** The values of the active Variable of each LagBFunction, in the order of
  * the LagBFunction and in that of their active Variable: by position
  * rather than by the Variable, so that a LagrangianChange can be applied
  * by any LagrangianDualRelaxationSolver of an identical copy of the Block
  * [see LagrangianDualRelaxationSolver::restore_center()]. */

 using Center = std::vector< std::vector< double > >;

 /// set the multipliers of the node that branched [see get_center()]

 void set_center( std::shared_ptr< const Center > center ) {
  f_center = std::move( center );
  }

 /// the multipliers of the node that branched, nullptr if none
 /** Returns the Lagrangian multipliers, each with its value, that the node
  * producing this LagrangianChange had when it branched, i.e., the stability
  * centre its Lagrangian Dual ended at. apply() queues this snapshot; the
  * next inner compute() restores it if the inner Solver supports intRstAlg.
  * Changes that undo another one carry none. */

 [[nodiscard]] const Center * get_center( void ) const {
  return( f_center.get() );
  }

 /// shared ownership lets a queued centre outlive the Change carrying it
 [[nodiscard]] const std::shared_ptr< const Center > & shared_center() const {
  return( f_center );
  }

/*--------------------------------------------------------------------------*/
 /// the branching that produced the LagrangianChange, as the pseudocosts
 /// need it [see LagrangianDualRelaxationSolver::intBranchEstimate]

 struct Branching {
  Block::Index k;     ///< the index of the variable among the binary ones
  int dir;            ///< 0 for the "down" child, 1 for the "up" one
  double moved;       ///< how much the value of the variable moves
  double node;        ///< the bound of the node that branched
  };

 /// set the branching that produced this LagrangianChange

 void set_branching( const Branching & b ) { f_branching = b; }

 /// the branching that produced this LagrangianChange, if it was recorded;
 /// the LagrangianChange that undo another one carry none

 [[nodiscard]] const std::optional< Branching > & get_branching( void )
  const { return( f_branching ); }

/*--------------------------------------------------------------------------*/
 /// the Objective of a Block as a linear function of its ColVariable
 /** The coefficient of each ColVariable in the Objective of the Block below
  * the one being solved, at any depth, times the product of the weights of
  * their Objective [see Block::set_objective_weight()], and the constant
  * term, that of the Objective of the Block being solved included [see
  * LagrangianDualRelaxationSolver::intDeltaCutOff]. */

 struct Costs {
  std::unordered_map< const ColVariable * , double > coef;  ///< by Variable
  double constant = 0;                                      ///< the constant

  bool operator==( const Costs & other ) const {
   return( ( constant == other.constant ) && ( coef == other.coef ) );
   }
  };

 /// what the last solve of the node produced by the LagrangianChange gave
 /// [see LagrangianDualRelaxationSolver::intDeltaCutOff]; as all the
 /// RelaxationSolver of a Branch-and-Bound apply the same Change, only the
 /// Solver that made it reads it

 struct Record {
  const void * solver;                   ///< the Solver that made it
  double bound;                          ///< the bound of the node
  std::shared_ptr< const Costs > costs;  ///< the Objective it had
  std::size_t epoch;                     ///< the changes of the region then
  };

 /// set what the last solve of the node gave [see get_record()]

 void set_record( Record r ) { f_record = std::move( r ); }

 /// what the last solve of the node produced by this LagrangianChange gave,
 /// if it was recorded; the LagrangianChange that undo another one carry
 /// none

 [[nodiscard]] const std::optional< Record > & get_record( void ) const {
  return( f_record );
  }

/*--------------------------------------------------------------------------*/
/*------------- METHODS FOR ADDING / REMOVING / CHANGING DATA --------------*/
/*--------------------------------------------------------------------------*/

 /// apply the LagrangianChange to the given AbstractBlock

 Change * apply( Block * block , bool doUndo = false ,
		 ModParam issueMod = eNoBlck ,
		 ModParam issueAMod = eNoBlck ) override {
  if( ! dynamic_cast< AbstractBlock * >( block ) )
   throw( std::invalid_argument( "LagrangianChange::apply: the Block is "
				 "not an AbstractBlock" ) );
  return( AbstractChange::apply( block , doUndo , issueMod , issueAMod ) );
  }

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

 std::shared_ptr< const Center > f_center;  ///< see get_center()
 std::optional< Branching > f_branching;   ///< see get_branching()
 std::optional< Record > f_record;         ///< see get_record()

 SMSpp_insert_in_factory_h;  // insert LagrangianChange in the factory

 };  // end( class( LagrangianChange ) )

/*--------------------------------------------------------------------------*/
/*---------------- CLASS LagrangianDualRelaxationSolver --------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// the Lagrangian Dual as the relaxation of a Branch-and-Bound
/** LagrangianDualRelaxationSolver is the RelaxationSolver that solves at
 * each node of a Branch-and-Bound the Lagrangian Dual of the Block, with
 * the primal recovery of PrimalProximalHeur, which also gives the true
 * bounds and solution of the node. branch() picks a variable whose value
 * in the Lagrangian solution (the convexified one of the Lagrangian Dual,
 * see PrimalProximalHeur::get_Lagrangian_convexified_solution()) is
 * fractional [see intBranchStrategy], and produces the two LagrangianChange
 * that branch on it, which apply() applies [see intApplyStrategy]. The
 * Lagrangian Dual has to be solved accurately enough (see dblNZEps and
 * intWZNorm of the inner Solver) that an integral Lagrangian solution
 * satisfies the relaxed constraints, and hence solves the node: compute()
 * then says so, and branch() returns no Change [see compute()].
 *
 *
 * The LagrangianChange identify the variable by its AbstractPath relative
 * to the Block being solved, whose sub-Blocks have the variables of the
 * Lagrangian solution: the branching on a variable needs the sub-Blocks not
 * to be copied into the Lagrangian Dual (int_LDSlv_iBCopy), which solves
 * the copies.
 *
 * - eMaster: in the Lagrangian Dual, i.e., the bound of each child (x <=
 *   floor( v ) or x >= ceil( v )) becomes a new dual pair of the
 *   LagBFunction of the sub-Block of the variable, a later bound on the
 *   same variable changing the constant term of its pair;
 *
 * - eSubproblem: in the sub-Block, fixing the variable to floor( v ) or to
 *   ceil( v ); the columns of the global pool of the LagBFunction that the
 *   fixing makes infeasible are kept in the GlobalInformation [see
 *   set_global_information()], and given back to the LagBFunction when the
 *   variable is unfixed.
 *
 * Each child starts from its parent's Lagrangian multipliers when the inner
 * Solver supports intRstAlg. apply() queues the shared snapshot; it is
 * restored just before the next inner solve, with multipliers added since
 * the snapshot set to zero. The restart lasts for that solve only, also on
 * cutoff or exception. Strong branching uses the same parent snapshot for
 * both children and queues it again after the trials.
 *
 * As a BranchEstimator [see BranchingRule.h], it may also give the
 * estimates of the best value under the two children of each branch()
 * [see intBranchEstimate], by the pseudocosts of the variables: these are
 * learned from the bound of each child that is solved after its parent
 * branched, and from the bounds of the children that strong branching
 * computes, while a variable never branched upon takes the prior that a
 * model read from a file gives [see strEstimateModel], or the mean of the
 * others. */

class LagrangianDualRelaxationSolver : public RelaxationSolver ,
				       public PrimalProximalHeur ,
				       public BranchEstimator {

/*--------------------------------------------------------------------------*/
/*----------------------- PUBLIC PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 public:

/*--------------------------------------------------------------------------*/
/*---------------------------- PUBLIC TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

 using Index = Block::Index;

 /// name of the Collection of the GlobalInformation with the purged columns

 static constexpr const char * str_VarToSol = "map_varToSol";

 /// key, in that Collection, of the purged columns

 static constexpr const char * str_PurgedColumns = "purgedColumns";

 /// the purged columns, by the variable whose fixing purged them

 using PurgedColumn = std::map< ColVariable * ,
				std::vector< LagBFunction::gpool_el > >;

 /// the possible values of intBranchStrategy

 enum branch_strategy {
  /// the variable with the most fractional value
  eMostFractional = BranchingRule::eMostFractional ,
  /// the best of intStrongCands by strong branching
  eStrongBranching = BranchingRule::eStrongBranching ,
  /// the best of intStrongCands by strBranchModel
  eLearned = BranchingRule::eLearned ,
  /// strong branching, then a model learned online
  eOnline = BranchingRule::eOnline
  };

 /// the possible values of intApplyStrategy

 enum apply_strategy {
  eMaster = 0 ,     ///< the bounds become dual pairs of the LagBFunction
  eSubproblem = 1   ///< the variable is fixed in the sub-Block
  };

 /// public enum for the int algorithmic parameters
 /** Public enum describing the algorithmic parameters of int type that
  * LagrangianDualRelaxationSolver has in addition to these of
  * PrimalProximalHeur:
  *
  * - intApplyStrategy [eMaster]: where the branching is applied [see
  *   apply_strategy and the general notes of the class];
  *
  * - intBranchStrategy [eMostFractional]: how the branching variable is
  *   chosen [see branch_strategy]: with eStrongBranching the intStrongCands
  *   most fractional variables are candidates, and for each of them the
  *   Lagrangian Dual of both children is solved (without the heuristic),
  *   the chosen one being that with the largest product of the bound
  *   improvements of its children over the node, a child found infeasible
  *   counting as an infinite improvement, i.e., the score
  *   \f[
  *    s_v = \max \{ L^0_v - L , \delta \} \cdot
  *          \max \{ L^1_v - L , \delta \}
  *   \f]
  *   of StrongBranching [see BranchingRule.h], \f$ L \f$ being the bound
  *   of the node, \f$ L^0_v \f$ and \f$ L^1_v \f$ those of the two
  *   children (the improvements taken with the sign of the sense of the
  *   problem) and \f$ \delta = 10^{-6} \max \{ | L | , 1 \} \f$, the
  *   product score of
  *
  *     T. Achterberg "Constraint Integer Programming" PhD thesis,
  *     Technische Universitaet Berlin, 2007
  *
  *
  * - intStrongCands [10]: the number of candidates of eStrongBranching and
  *   of eLearned, which picks the one a model learned from the data of
  *   strong branching ranks first [see strBranchModel]; eOnline learns that
  *   model while the search goes on, and is only handled by
  *   LagrangianDualRelaxationSolverML, which needs Torch;
  *
  * - intBranchEstimate [0]: whether branch_estimates() gives the estimates
  *   of the children of each branch() [see PseudoCosts]: 0 gives none, so
  *   that a best-estimate search orders the nodes by their bounds, and 1
  *   gives those of the pseudocosts, which are then learned: the
  *   estimate of a child is the bound of the node worsened by
  *   \f$ \Psi^d_b \delta^d_b + \sum_{v \neq b} \min \{ \Psi^0_v
  *   \delta^0_v , \Psi^1_v \delta^1_v \} \f$, with \f$ \Psi^d_v \f$ the
  *   mean worsening per unit of distance observed branching on v in the
  *   direction d and \f$ \delta^d_v \f$ the distance of v from its
  *   rounding in that direction [see PseudoCosts in BranchingRule.h],
  *   which is the best-estimate search of
  *
  *     M. Benichou, J.M. Gauthier, P. Girodet, G. Hentges, G. Ribiere,
  *     O. Vincent "Experiments in mixed-integer linear programming"
  *     Mathematical Programming 1(1), 76-94, 1971
  *
  *
  * - intHeurFreq [1]: the heuristic of PrimalProximalHeur (its penalized
  *   iterations and the primal recovery) is run at the first compute()
  *   and then at one every intHeurFreq of them, 0 meaning at the first
  *   only; at the others only the Lagrangian Dual of the original
  *   objective is solved, which gives the bound and the convexified
  *   solution the branching needs, and no solution is recorded;
  *
  * - intDeltaCutOff [0]: with 1, compute() first tries to fence the node
  *   without solving it, as reduced-cost fixing does with a variable. The
  *   bound \f$ z \f$ that the last solve of the node gave is recorded in
  *   the LagrangianChange leading to it [see LagrangianChange::get_record()],
  *   together with the Objective [see LagrangianChange::Costs]. If since then
  *   only the Objective has changed, as in a Branch-and-Bound within a
  *   Lagrangian relaxation, where the costs of the sub-problem change
  *   between two calls, the costs going from \f$ c \f$ to \f$ c + \Delta c
  *   \f$ and the constant term by \f$ \Delta c^0 \f$, then for a
  *   minimization problem \f$ z + \delta \f$ with
  *   \f[
  *    \delta = \Delta c^0 + \sum_j \min \{ \Delta c_j l_j \,,\,
  *              \Delta c_j u_j \}
  *   \f]
  *   is a valid bound of the node, \f$ [ l_j , u_j ] \f$ being the box that
  *   the type of \f$ x_j \f$ gives (its value, if it is fixed) [see
  *   ColVariable::get_lb()]: the minimum of \f$ \Delta c x \f$ on the node
  *   is at least that on the box, and so is the change of the Lagrangian
  *   function at the multipliers that gave \f$ z \f$ (\f$ \max \f$ in
  *   place of \f$ \min \f$ for a maximization problem). When \f$ z +
  *   \delta \geq \f$ dblUpCutOff (\f$ \leq \f$ dblLwCutOff for a
  *   maximization problem), compute() returns kCutOff at once, with \f$ z +
  *   \delta \f$ as the bound and no solution [see get_lb()]. This needs the
  *   Objective of each Block below the one being solved to be a
  *   FRealObjective with a LinearFunction, and no Modification that may
  *   change the feasible region [see Modification::may_shrink_region() and
  *   Modification::may_grow_region()] to have reached the Solver since the
  *   start of the solve (also while intDeltaCutOff is 0), save those that
  *   its own compute(), apply() and branch() issue on the thread that runs
  *   them, not through a channel; otherwise, and with 0, the node is
  *   solved. */

 enum int_par_type_LDRS {
  intApplyStrategy = intLastPPHPar ,  ///< where the branching is applied
  intBranchStrategy ,                 ///< how the branching variable is chosen
  intStrongCands ,                    ///< candidates of strong branching
  intBranchEstimate ,                 ///< the estimates of the children
  intHeurFreq ,                       ///< how often the heuristic runs
  intDeltaCutOff ,                    ///< fencing by the change of the costs
  intLastLDRSPar      ///< first allowed new int parameter for derived classes
  };

 /// public enum for the string algorithmic parameters
 /** Public enum describing the algorithmic parameters of string type that
  * LagrangianDualRelaxationSolver has in addition to these of
  * PrimalProximalHeur:
  *
  * - strStrongLog [""]: the file to which eStrongBranching appends one line
  *   per candidate, in CSV, so that a branching rule can be learned from
  *   strong branching: the progressive number of the call of branch(), the
  *   bound of the node, the fraction of the binary variables that are fixed,
  *   the rank of the candidate, the index of its sub-Block and its position
  *   in it (in [0, 1]), its value in the convexified and in the Lagrangian
  *   solution, its fractionality, its cost in the objective of the sub-Block,
  *   the bounds of the two children, the score, and 1 for the chosen one; a
  *   header line is written when the file is created, and with the empty
  *   string nothing is written;
  *
  * - strBranchModel [""]: the file of the model of eLearned, a perceptron
  *   with one tanh hidden layer that gives a score to each candidate out of
  *   its features (in this order: its fractionality, its value in the
  *   convexified and in the Lagrangian solution, the absolute difference of
  *   the two, its cost over the largest absolute cost of the candidates, its
  *   position in its sub-Block, the fraction of the binary variables that
  *   are fixed, its rank by fractionality over the number of candidates
  *   less one), written as the line "LBRModel <nin> <nhid>", the nhid rows
  *   of nin weights of the hidden layer, its nhid biases, the nhid weights
  *   of the output and its bias;
  *
  * - strEstimateModel [""]: the file of the priors of the pseudocosts with
  *   intBranchEstimate == 1, i.e., the pseudocosts that a variable never
  *   branched upon takes, "down" and "up": two models in the format of
  *   strBranchModel, one after the other, on the same features, giving
  *   them over max{ |L| , 1 } for the bound L of the node [see
  *   LearnedPseudoCosts]; with the empty string such a variable takes the
  *   mean of the pseudocosts of the others;
  *
  * - strNodeISCfg [""]: the file of a ComputeConfig that the inner Solver
  *   of the Lagrangian Dual is given at every compute() after the first one
  *   since set_Block(), i.e., at the nodes of a Branch-and-Bound whose root
  *   is the first call, on top of that of str_LDSlv_ISCfg [see
  *   LagrangianDualSolver]; e.g., fewer iterations and a coarser accuracy,
  *   the bound of a node being valid whenever the inner Solver stops. The
  *   inner Solver gets back the ComputeConfig it had at the next first call
  *   (say, after set_Block()). With the empty string the inner Solver keeps
  *   one ComputeConfig for all the calls. */

 enum str_par_type_LDRS {
  strStrongLog = strLastPPHPar ,  ///< the file of the strong branching data
  strBranchModel ,                ///< the file of the model of eLearned
  strEstimateModel ,              ///< the priors of the pseudocosts
  strNodeISCfg ,                  ///< the inner ComputeConfig at the nodes
  strLastLDRSPar      ///< first allowed new str parameter for derived classes
  };

 /// public enum for the vector-of-string algorithmic parameters
 /** Public enum describing the algorithmic parameters of vector-of-string
  * type that LagrangianDualRelaxationSolver has in addition to these of
  * PrimalProximalHeur:
  *
  * - vstrBranchGroups [empty]: the names of the groups of static Variable of
  *   the sub-Blocks that are branched upon, the binary variables of any
  *   other group being never candidates; empty means all of them. A group
  *   whose variables are determined by these of the others (say, start-up
  *   variables by the commitment ones) need not be branched upon, and
  *   leaving it out also spares the Solver of the sub-Block fixings it may
  *   not support. An entry may also be "name[i]", the i-th variable of
  *   the group, or "name[i:j]", those from the i-th to the j-th, j
  *   excluded, and the order of the entries is a priority: the candidates
  *   are those of the first entry that has a fractional variable, the
  *   most fractional first, those of the next entries coming only when
  *   none of these is fractional. Thus, say, "x[0]" followed by "x"
  *   branches upon the first variable of each sub-Block before the others,
  *   which is what to do when that variable decides all of them. An entry
  *   that has no variable (no group of the sub-Blocks has its name, or its
  *   range is past the end of the group) is an error. */

 enum vstr_par_type_LDRS {
  vstrBranchGroups = vstrLastLDSlvPar ,  ///< the groups branched upon
  vstrLastLDRSPar  ///< first allowed new vector-of-string parameter
  };

/*--------------------------------------------------------------------------*/
/*--------------------- CONSTRUCTOR AND DESTRUCTOR -------------------------*/
/*--------------------------------------------------------------------------*/

 /// constructor: branch() needs the convexified Lagrangian solution

 LagrangianDualRelaxationSolver( void ) : PrimalProximalHeur() {
  f_save_conv_sol = true;
  }

 /// destructor

 ~LagrangianDualRelaxationSolver() override { set_Block( nullptr ); }

/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

 /// release node-specific state when rebuilding the Lagrangian Dual

 void set_Block( Block * block ) override;

 using PrimalProximalHeur::set_par;  // keep the other set_par() visible
 using PrimalProximalHeur::get_int_par;
 using PrimalProximalHeur::get_str_par;
 using PrimalProximalHeur::get_vstr_par;

 void set_par( idx_type par , int value ) override;

 /// besides setting it, keeps dblUpCutOff and dblLwCutOff [see
 /// intDeltaCutOff]

 void set_par( idx_type par , double value ) override;

 void set_par( idx_type par , std::string && value ) override;

 void set_par( idx_type par , std::vector< std::string > && value ) override;

 [[nodiscard]] idx_type int_par_first_is( void ) const override {
  return( intLastLDRSPar );
  }

 [[nodiscard]] idx_type str_par_first_is( void ) const override {
  return( strLastLDRSPar );
  }

 [[nodiscard]] idx_type vstr_par_first_is( void ) const override {
  return( vstrLastLDRSPar );
  }

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override;

 [[nodiscard]] int get_int_par( idx_type par ) const override;

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & int_par_idx2str( idx_type par )
  const override;

 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par )
  const override;

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override;

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & str_par_idx2str( idx_type par )
  const override;

 [[nodiscard]] const std::vector< std::string > & get_dflt_vstr_par(
						 idx_type par ) const override;

 [[nodiscard]] const std::vector< std::string > & get_vstr_par(
						 idx_type par ) const override;

 [[nodiscard]] idx_type vstr_par_str2idx( const std::string & name )
  const override;

 [[nodiscard]] const std::string & vstr_par_idx2str( idx_type par )
  const override;

/*--------------------------------------------------------------------------*/
 /// give the Solver the GlobalInformation of the search
 /** Besides recording it, makes sure that the GlobalInformation has the
  * Collection where the columns purged by the fixings are kept [see
  * str_VarToSol and str_PurgedColumns]. */

 void set_global_information( GlobalInformation * gi ) override;

/*--------------------------------------------------------------------------*/
 /// receive a Modification, noting whether it may change the region
 /** A Modification that may change the feasible region [see
  * Modification::may_shrink_region() and Modification::may_grow_region()],
  * or a GroupModification with one such, makes the bounds recorded so far
  * unusable [see intDeltaCutOff], whatever the value of intDeltaCutOff, so
  * that one received while it is 0 still counts when it is 1 again, unless
  * the compute(), apply() or branch() of this Solver issues it, on the
  * thread that runs them (one that another thread issues meanwhile does
  * count, and so does a GroupModification, which the thread that closes
  * its channel delivers whoever has issued what it holds); then it is
  * handled as PrimalProximalHeur does. */

 void add_Modification( sp_Mod & mod ) override;

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

 /// solve the Lagrangian Dual of the node, with the primal recovery
 /** As PrimalProximalHeur::compute(), but a status between kOK and kError
  * (or kLowPrecision) is kOK when the Lagrangian solution is there, as
  * branch() only needs that; when it is not there, the status is
  * kLowPrecision if that of the Lagrangian Dual is between kOK and kError
  * (stopped by a budget, say), kError if it is kOK, and that of the
  * Lagrangian Dual otherwise. kCutOff, i.e., the
  * Lagrangian Dual beyond the cutoff [see dblUpCutOff], is returned as it
  * is, the node being then fenced. A Lagrangian solution where no variable
  * branched upon [see vstrBranchGroups] is fractional leaves nothing to
  * branch upon: if the Lagrangian Dual is solved (or has stopped short of
  * its accuracy, with kLowPrecision, e.g., on an inexact oracle, its bound
  * being valid all the same) and the best feasible solution found is
  * within dblRelAcc of the bound [see
  * PrimalProximalHeur::gap_closed()], which it is when the Lagrangian
  * solution is integral and feasible, the node is solved, the status is kOK
  * and branch() returns no Change; otherwise the node can be neither
  * branched nor fenced, and the status is kLowPrecision, or that of the
  * Lagrangian Dual if it is kError or beyond. A node that cannot be branched
  * never gets a status between kOK and kError, which a caller may take as a
  * partial result that it can branch. With intDeltaCutOff, a node may be
  * fenced with no solve at all, the status being kCutOff. */

 int compute( bool changedvars = true ) override;

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

 /// the bounds of the relaxation
 /** On the side of the relaxation (the lower one for a minimization
  * problem), that of PrimalProximalHeur, i.e., the bound of the Lagrangian
  * Dual of the original objective; with a proximal penalty
  * (dbl_penaltyFactor > 0) the last call of the inner Solver bounds the
  * penalized function, which is not a bound on the node. On the other side,
  * the best between the bound of the Lagrangian Dual on that side [see
  * PrimalProximalHeur::relaxation_other_bound()], which may be infinite,
  * and the value of the best feasible solution of the heuristic, which
  * bounds the relaxation too. After a node fenced with no solve [see
  * intDeltaCutOff], the bound on the side of the relaxation is the one that
  * fenced it, and the other one is infinite. */

 OFValue get_lb( void ) override {
  if( delta_fenced() )
   return( f_max ? -Inf< OFValue >() : f_delta_bound );
  if( ! f_max )
   return( PrimalProximalHeur::get_lb() );
  return( std::max( PrimalProximalHeur::get_lb() ,
		    relaxation_other_bound() ) );
  }

 OFValue get_ub( void ) override {
  if( delta_fenced() )
   return( f_max ? f_delta_bound : Inf< OFValue >() );
  if( f_max )
   return( PrimalProximalHeur::get_ub() );
  return( std::min( PrimalProximalHeur::get_ub() ,
		    relaxation_other_bound() ) );
  }

 OFValue get_true_lb( void ) override {
  if( delta_fenced() )
   return( f_max ? -Inf< OFValue >() : f_delta_bound );
  return( PrimalProximalHeur::get_lb() );
  }

 OFValue get_true_ub( void ) override {
  if( delta_fenced() )
   return( f_max ? f_delta_bound : Inf< OFValue >() );
  return( PrimalProximalHeur::get_ub() );
  }

 /// whether there is a true solution, never after a node fenced with no
 /// solve [see intDeltaCutOff]

 bool has_true_var_solution( void ) override {
  return( ( ! delta_fenced() ) && PrimalProximalHeur::has_var_solution() );
  }

 bool new_true_var_solution( void ) override {
  return( ( ! delta_fenced() ) && PrimalProximalHeur::new_var_solution() );
  }

 /// the true solution: the primal solution of PrimalProximalHeur

 void get_true_var_solution( Configuration * solc = nullptr ) override {
  PrimalProximalHeur::get_var_solution( solc );
  }

 /// the Solution of the relaxation: that of the Lagrangian Dual

 Solution * get_Solution( Configuration * solc = nullptr ) override;

 /// the true Solution: the best one of PrimalProximalHeur
 /** A copy of the best Solution that PrimalProximalHeur has saved, which the
  * caller owns, or nullptr if there is none; only a \p solc asking for a
  * part of it requires writing it into the Block and reading it back. */

 Solution * get_true_solution( Configuration * solc = nullptr ) override;

/*--------------------------------------------------------------------------*/
/*------------- METHODS FOR ADDING / REMOVING / CHANGING DATA --------------*/
/*--------------------------------------------------------------------------*/

 /// branch on a fractional variable [see intBranchStrategy]
 /** No Change if the last compute() has solved the node with nothing to
  * branch upon [see compute()]. */

 std::vector< Change * > branch( void ) override;

 /// the estimates of the two children of the last branch() [see
 /// intBranchEstimate], none if intBranchEstimate == 0

 std::vector< double > branch_estimates( void ) override {
  return( f_estimates );
  }

 /// apply a LagrangianChange [see intApplyStrategy]

 Change * apply( Change * change , bool doUndo = false ) override;

/*--------------------------------------------------------------------------*/
/*-------------------- PROTECTED PART OF THE CLASS -------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED TYPES -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// a candidate of the branching, a variable fractional in the convexified
 /// solution

 struct Cand {
  ColVariable * var;  ///< the variable
  double value;       ///< its value in the convexified solution
  double frac;        ///< its fractionality
  Index k;            ///< its index among the binary static variables
  Index sb;           ///< its sub-Block
  Index pos;          ///< its position among those of the sub-Block
  double cost;        ///< its cost in the objective of the sub-Block
  Index rank;         ///< the entry of vstrBranchGroups it comes from
  };

 /// the number of the features of a candidate [see strBranchModel]

 static constexpr Index NFeatures = BranchingFeatures::NFeatures;

 /// the features of a candidate [see strBranchModel]

 using Features = BranchingFeatures::Features;

 /// what strong branching finds of a candidate: the bound of the "down"
 /// child, that of the "up" one and the score [see intBranchStrategy]

 using StrongEval = StrongBranching::Eval;

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

 /// the candidates of the node, the most fractional first
 /** The binary variables of the sub-Blocks that may be branched upon [see
  * vstrBranchGroups] and are fractional in the convexified solution; throws
  * if there is none [see branch()]. */

 std::vector< Cand > candidates( void );

/*--------------------------------------------------------------------------*/
 /// the features of the candidates [see strBranchModel]
 /** They are relative to the candidates given (say, the cost is over the
  * largest one among them, the rank over their number), which are in the
  * order of candidates(). */

 std::vector< Features > features( const std::vector< Cand > & cands ) const;

/*--------------------------------------------------------------------------*/
 /// the estimates of the "down" and of the "up" child of the candidate of
 /// index k among the binary variables, by the pseudocosts of the
 /// candidates [see intBranchEstimate]

 std::vector< double > estimates( const std::vector< Cand > & cands ,
				  Index k );

/*--------------------------------------------------------------------------*/
 /// strong branching on the candidates [see intBranchStrategy]
 /** By BranchingRule::strong(), the children starting from the
  * multipliers of the node. */

 std::vector< StrongEval > strong_branching(
					      const std::vector< Cand > & cands );

/*--------------------------------------------------------------------------*/
 /// the bounds of the children of the candidates, for strong branching
 /** The BranchingRule::Evaluator that applies the two LagrangianChange of
  * the candidate of a position in \p cands, starting from the multipliers
  * \p cntr, solves each child within the time left to the node [see
  * dblMaxTime] and undoes it [see child_bound()]; \p cands must outlive
  * it. */

 BranchingRule::Evaluator children(
		 const std::vector< Cand > & cands ,
		 const std::shared_ptr< const LagrangianChange::Center > & cntr );

/*--------------------------------------------------------------------------*/
 /// append the data of strong branching to strStrongLog (if any)

 void write_strong_log( const std::vector< Cand > & cands ,
			const std::vector< StrongEval > & evals ,
			Index chosen );

/*--------------------------------------------------------------------------*/
 /// the candidate to branch upon, by intBranchStrategy
 /** Returns the index in \p cands of the chosen candidate; \p cands may be
  * shortened (say, to the intStrongCands most fractional ones). A derived
  * class that handles more values of intBranchStrategy (as
  * LagrangianDualRelaxationSolverML does with eOnline) overrides this. */

 virtual Index choose( std::vector< Cand > & cands );

 /// load the queued parent centre and restart only this inner solve
 int compute_inner_solver( bool changedvars ) override;


/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED FIELDS ------------------------------*/
/*--------------------------------------------------------------------------*/

 /// the choice of the candidate and the estimates of the children, with
 /// intBranchStrategy, intStrongCands, intBranchEstimate, strStrongLog,
 /// strBranchModel and strEstimateModel
 BranchingRule f_rule;

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/

 /// the LagBFunction of the sub-Block the variable belongs to

 LagBFunction * LagBF_of( Variable * var ) const;

/*--------------------------------------------------------------------------*/
 /// the two LagrangianChange branching on var at the fractional value
 /** The first one is the "down" child (var <= floor( value ), or var fixed
  * to it), the second the "up" one [see intApplyStrategy]. */

 std::vector< Change * > branchings( ColVariable * var , double value ) const;

/*--------------------------------------------------------------------------*/
 /// the bound of the node with the LagrangianChange applied
 /** Applies the Change, solves the Lagrangian Dual alone (not the
  * heuristic), and undoes the Change; returns the bound on the side of the
  * relaxation (the lower one for a minimization problem), +/- infinity if
  * the Lagrangian Dual finds the child infeasible. */

 double child_bound( Change * change );

/*--------------------------------------------------------------------------*/
 /// the candidates as BranchCandidate, in the same order
 /** The second point is the Lagrangian solution, the blocks are the
  * sub-Blocks, and the id of a candidate is its index k among the binary
  * static variables, the same at all the nodes. */

 std::vector< BranchCandidate > describe( const std::vector< Cand > & cands )
  const;

/*--------------------------------------------------------------------------*/
 /// the fraction of the binary static variables that are fixed

 double fixed_fraction( void ) const;

/*--------------------------------------------------------------------------*/
 /// the binary static variables that may be branched upon
 /** One entry per variable, in the order of the Lagrangian solution: the
  * first entry of vstrBranchGroups that has it, Inf< Index >() if none
  * has, 0 for all if vstrBranchGroups is empty; Inf< Index >() for every
  * continuous variable, which is never branched upon. Throws
  * std::invalid_argument if an entry has no variable [see
  * vstrBranchGroups]. */

 std::vector< Index > branchable( void ) const;

/*--------------------------------------------------------------------------*/
 /// the Lagrangian multipliers, i.e., the active Variable of the LagBFunction

 std::shared_ptr< const LagrangianChange::Center > center( void ) const;

/*--------------------------------------------------------------------------*/
 /// restore the parent multipliers and request one restart of the inner Solver
 /** Writes the values position by position [see LagrangianChange::Center],
  * setting coordinates added since the snapshot to zero. Returns false,
  * leaving the multipliers unchanged, if the inner Solver has no intRstAlg. */
 bool restore_center( const LagrangianChange::Center & cntr );

 /// load the last requested snapshot just before an inner solve, then
 /// invalidate the shortcut that says its centre has not moved yet
 void prepare_center( void );

/*--------------------------------------------------------------------------*/
 /// whether the last compute() has fenced the node with no solve [see
 /// intDeltaCutOff]

 [[nodiscard]] bool delta_fenced( void ) const {
  return( ! std::isnan( f_delta_bound ) );
  }

 /// the Objective of f_Block as a linear function, nullptr if it is not
 /// one [see intDeltaCutOff]

 std::shared_ptr< LagrangianChange::Costs > costs( void ) const;

 /// the change \f$ \delta \f$ of the bound of a node when the Objective
 /// goes from \p from to \p to [see intDeltaCutOff], -INF (+INF for a
 /// maximization problem) if it is not bounded on the box

 double delta( const LagrangianChange::Costs & from ,
	       const LagrangianChange::Costs & to ) const;

 /// whether the node can be fenced with no solve, setting f_delta_bound
 /// if so [see intDeltaCutOff]

 bool fence_by_delta( void );

 /// gives the inner Solver the ComputeConfig of strNodeISCfg if \p node,
 /// and that it had before it otherwise [see strNodeISCfg]

 void node_inner_ComputeConfig( bool node );

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE FIELDS -------------------------------*/
/*--------------------------------------------------------------------------*/

 int f_apply_strategy = eMaster;           ///< intApplyStrategy
 std::vector< std::string > f_branch_groups; ///< vstrBranchGroups
 int f_heur_freq = 1;                      ///< intHeurFreq
 int f_delta_cutoff = 0;                   ///< intDeltaCutOff
 Index f_ncompute = 0;                     ///< the calls to compute()

 std::string f_node_iscfg;                 ///< strNodeISCfg

 /// the ComputeConfig of strNodeISCfg, read at its first use
 std::unique_ptr< ComputeConfig > f_node_cc;

 /// the ComputeConfig the inner Solver had before that of strNodeISCfg,
 /// given back at the first call [see strNodeISCfg]
 std::unique_ptr< ComputeConfig > f_root_cc;

 /// the inner Solver that has the ComputeConfig of strNodeISCfg, if any
 const Solver * f_node_cc_on = nullptr;

 /// the branching of the LagrangianChange applied last, if it recorded one
 /// [see LagrangianChange::get_branching()], whose child the next compute()
 /// solves, so that its bound is an observation of the pseudocosts
 std::optional< LagrangianChange::Branching > f_pending;

 /// the estimates of the children of the last branch()
 std::vector< double > f_estimates;

 /// whether the last compute() has solved the node with nothing to branch
 /// upon [see compute()], so that branch() returns no Change
 bool f_solved = false;

 /// the LagrangianChange applied last, if it leads to a node (it has a
 /// centre), whose record the next compute() reads and writes, and then
 /// forgets [see intDeltaCutOff]
 LagrangianChange * f_node = nullptr;

 /// the Objective at the last compute(), shared by the records made under
 /// it [see intDeltaCutOff]
 std::shared_ptr< const LagrangianChange::Costs > f_costs;

 /// the Modification received so far that may change the region, but those
 /// that this Solver issues on the thread of its compute(), apply() or
 /// branch() [see add_Modification()]
 std::atomic< std::size_t > f_region_epoch = 0;

 /// the bound of the node that the last compute() has fenced with no solve,
 /// NaN if it has not [see intDeltaCutOff]
 double f_delta_bound = std::numeric_limits< double >::quiet_NaN();

 /// the cutoffs, dblUpCutOff and dblLwCutOff [see intDeltaCutOff]
 double f_up_cutoff = Inf< double >();
 double f_lw_cutoff = -Inf< double >();

 /// last snapshot requested while navigating; no multiplier is written
 /// until an inner compute() actually starts
 std::shared_ptr< const LagrangianChange::Center > f_requested_center;

 /// a reset is consumed by the next inner compute(), not the whole PPH
 bool f_restart_pending = false;

 /// snapshot still matching the current inner centre (before any solve)
 mutable std::shared_ptr< const LagrangianChange::Center > f_fresh_center;

 /// owns the additional multipliers until the dual has been dismantled;
 /// LagBFunction owns the LinearFunction of a pair, but not its Variable
 std::vector< std::unique_ptr< ColVariable > > f_bound_multipliers;

 /// for each variable, the dual pairs of its upper (first) and lower
 /// (second) bound added by apply() with eMaster, nullptr if none

 std::unordered_map< Variable * ,
		     std::pair< LinearFunction * , LinearFunction * > >
  map_varToLF;

 /// the Collection of the GlobalInformation with the purged columns

 std::shared_ptr< Collection< PurgedColumn > > map_varToSol;

/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;  // insert it in the factory

/*--------------------------------------------------------------------------*/

 };  // end( class( LagrangianDualRelaxationSolver ) )

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/

#endif  /* LagrangianDualRelaxationSolver.h included */

/*--------------------------------------------------------------------------*/
/*---------------- End File LagrangianDualRelaxationSolver.h ---------------*/
/*--------------------------------------------------------------------------*/
