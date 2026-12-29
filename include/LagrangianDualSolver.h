/*--------------------------------------------------------------------------*/
/*---------------------- File LagrangianDualSolver.h -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Definition of the LagrangianDualSolver class, which implements the
 * CDASolver interface within the SMS++ framework for a "generic"
 * Lagrangian-based Solver.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Enrico Gorgone \n
 *         Dipartimento di Matematica ed Informatica \n
 *         Universita' di Cagliari \n
 *
 * \copyright &copy; by Antonio Frangioni, Enrico Gorgone
 */
/*--------------------------------------------------------------------------*/
/*----------------------------- DEFINITIONS --------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef __LagrangianDualSolver
 #define __LagrangianDualSolver
                      /* self-identification: #endif at the end of the file */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "AbstractBlock.h"

#include "BoxSolver.h"

#include "CDASolver.h"

#include "LagBFunction.h"

#include "LinearFunction.h"

#include "UpdateSolver.h"

#include <algorithm>

#include <atomic>

#include <cmath>

#include <exception>

#include <limits>

#include <stdexcept>

#include <unordered_map>

/*--------------------------------------------------------------------------*/
/*-------------------------- NAMESPACE & USING -----------------------------*/
/*--------------------------------------------------------------------------*/

/// namespace for the Structured Modeling System++ (SMS++)
namespace SMSpp_di_unipi_it
{
 class FRowConstraint;  // forward definition of FRowConstraint
  
/*--------------------------------------------------------------------------*/
/*-------------------- CLASS LagrangianDualSolver --------------------------*/
/*--------------------------------------------------------------------------*/
/*--------------------------- GENERAL NOTES --------------------------------*/
/*--------------------------------------------------------------------------*/
/// A CDASolver solving the Lagrangian Dual of a "generic" Block
/** LagrangianDualSolver implements the CDASolver interface within the SMS++
 * framework for a "generic" Lagrangian-based Solver.
 *
 * This can "solve" (see below for the reason of the scare quotes) any Block
 * (B) with the following structure:
 *
 * - No Variable in (B).
 *
 * - (B) has at least one sub-Block (necessarily, for otherwise it would be
 *   "completely empty").
 *
 * - No Objective in (B), or one with no Variable (which makes sense: since
 *   all Variable in (B) actually belong to the sub-Block, recursively, these
 *   define the Objective for their Variable, and there is no need for (B) to
 *   do it). Such an Objective may have a constant term \f$ c^0 \f$, which is
 *   part of the value of (B) and therefore of the Lagrangian Dual.
 *
 * - (B) and all its sub-Block, recursively, do not depend on any "external"
 *   Variable, i.e., a Variable that does not belong to (B) (actually, to any
 *   of its sub-Block, recursively, since (B) cannot have any Variable).
 *
 * - If there is more than one sub-Block, the Constraint in (B) are all and
 *   only the ones that link the sub-Block between them; that is, no sub-Block
 *   must depend on any "external" Variable, i.e., a Variable that does not
 *   belong to the sub-Block (or any of its sub-sub-Block, recursively).
 *
 * - All the Constraint in (B) are "linear constraint", i.e., FRowConstraint
 *   with a LinearFunction inside. Note that OneVarConstraint are "linear
 *   constraint" as well, but since they only concern one variable they cannot
 *   be "linking constraints". Although in principle one may want to deal with
 *   them in a Lagrangian fashion, including them in the subproblem is usually
 *   better, and therefore LagrangianDualSolver does not support them.
 *
 * - Each sub-Block of (B) may never make any assumption on which type (B) is
 *   or make any direct reference to any of its data.
 *
 * The reason for the last requirement is that LagrangianDualSolver may
 * "cheat" on (B): it stealthily constructs a new Block (LB) corresponding to
 * its Lagrangian Dual, with one sub-Block (LB_i) for each component (B_i),
 * i.e., each sub-Block of (B) or, with intRecursive, each of the Block at
 * which the decomposition stops. (LB_i) is empty save for a FRealObjective
 * that contains a LagBFunction, whose inner Block is (B_i) itself,
 * "physically moved" there while the pointers in (B) are not changed. The
 * move lasts only while LagrangianDualSolver holds the components, i.e.,
 * within compute(), get_var_solution() and get_dual_solution(): then the
 * father of (B_i) is the LagBFunction in (LB_i) (which is both a Function
 * and a Block, hence can be a father), or the MasterProblemBlock of the
 * inner Solver where the component is easy, while (B) still "believes" that
 * (B_i) is its descendant. The rest of the time each (B_i) is given back to
 * its original father, so that (B) is whole for any other Solver attached
 * to it, another LagrangianDualSolver included; the Modification that (B_i)
 * issues meanwhile reach (B) and its Solver as usual, and are kept aside to
 * be handed to the LagBFunction when the components are held again. Two
 * LagrangianDualSolver that share some (B_i) never hold them at the same
 * time, also when they compute in different threads: the one that has to
 * hold them while the other does waits until they are given back, or throws
 * if waiting could deadlock [see ComponentClaim]. While
 * they are held, consistency is kept by setting (B) as the father Block of
 * the LagBFunction, exploiting the support that LagBFunction provides for
 * this (somewhat tricky) use case: any Modification coming from (B_i)
 * reaches the LagBFunction, where it is "translated" into FunctionMod that
 * are forwarded to (LB_i) (which Observe-s the LagBFunction via the
 * FRealObjective) and then to (LB) and all the Solver registered to it (not
 * to any Solver registered to the LagBFunction, since there must not be
 * any), and it is also "forwarded" to (B). Going up the father Block chain
 * from (B_i) one therefore still eventually gets to (B), the LagBFunction
 * having been slotted in the middle, which is good enough for any operation
 * that just requires to reach up (B) from (B_i); an important example is
 * MILPSolver::is_mine(), which checks if a given Block is a sub-Block of the
 * one the MILPSolver is registered to. All this is undone when the
 * LagrangianDualSolver is unregistered from (B).
 *
 * In case this is still not enough, i.e., something in (B) or in any other
 * Solver attached to it requires to keep the original father-son relationship
 * between (B) and its (B_i), the parameter int_LDSlv_iBCopy allows one to
 * instruct LagrangianDualSolver to build instead a copy (B'_i) of (B_i) and
 * insert (B'_i) into the LagBFunction, with an UpdateSolver forwarding all
 * Modification from (B_i) to (B'_i); (B'_i) is given the weights of (B_i)
 * and of its sub-Block at any depth [see copy_weights()], which
 * get_R3_Block() does not carry. However
 *
 *     THIS REQUIRES get_R3_Block( nullptr ) AND map_back_solution() TO
 *     WORK FOR ALL (B_i)
 *
 * and a change of (B_i) reaches (B'_i) only if the
 * map_forward_Modification() of (B_i) maps it. Since the copy has its own
 * abstract representation, a :Block maps its physical Modification, by
 * calling on (B'_i) the setter that has issued them (as UnitBlock and
 * UCBlock do since SMS++ 0.9.0), and not its abstract ones; hence a change
 * made to the abstract representation of (B_i) alone, e.g., a Variable
 * fixed or a coefficient of a Constraint changed directly, is not seen by
 * (B'_i), and the Lagrangian Dual is that of the unchanged (B_i).
 *
 * Mathematically speaking, let \f$ K \f$ be the set of the sub-Block of (B),
 * where the k-th of them is
 * \f[
 *   ( B^k ) \qquad \min / \max \; \{ \, c^k( x^k ) \; : \; x^k \in X^k
 *   \, \} \; ;
 * \f]
 * then (B) is
 * \f[
 *   ( B ) \qquad \min / \max \; \Bigl\{ \, c^0 + \sum_{ k \in K }
 *   c^k( x^k ) \; : \; l \le \sum_{ k \in K } g^k( x^k ) \le u \; , \;
 *   x^k \in X^k \;\; k \in K \, \Bigr\} \; ,
 * \f]
 * where \f$ c^0 \f$ is the constant term of the Objective of (B), if any
 * (with intRecursive, the sum of those of all the Block whose constraints
 * are relaxed). Each component of the vector inequality is a
 * FRowConstraint of (B), whose LinearFunction (which must have no constant
 * term) is split into the parts \f$ g^k \f$ that concern the Variable of
 * each sub-Block, and \f$ l \f$ and \f$ u \f$ are its LHS and RHS, each
 * possibly infinite.
 * There is basically no requirement on \f$ X^k \f$, save that the
 * corresponding Solver be able to "efficiently" solve the corresponding
 * problem (albeit possibly only approximately); the same would be true for
 * \f$ c^k \f$, except that an "easy" function whose abstract representation
 * can be manipulated is needed, since this is how LagBFunction
 * works. Note, however, that arbitrarily complex Objective may be present
 * in any sub-Block of \f$ ( B^k ) \f$, again provided that its Solver can
 * handle them.
 *
 * We remark that LagrangianDualSolver does not solve (B) but its Lagrangian
 * Dual, which is obtained by relaxing the linking constraints, and here a
 * caveat immediately arises. Indeed, writing from now on
 * \f$ g( x ) = \sum_{ k \in K } g^k( x^k ) \f$ for the linear part of one
 * linking constraint, the row \f$ l \le g( x ) \le u \f$ in general stands
 * for *two* linear constraints; however, in many cases only *one* Lagrangian
 * multiplier needs to be defined for it, namely:
 *
 * - if \f$ l = u \f$, i.e., for the equality constraint \f$ g( x ) = u \f$,
 *   in which case the multiplier is unconstrained in sign;
 *
 * - if \f$ l = -\infty \f$ and \f$ u < +\infty \f$, i.e., for the
 *   less-than constraint \f$ g( x ) \le u \f$, in which case the multiplier
 *   is constrained in sign;
 *
 * - if \f$ l > -\infty \f$ and \f$ u = +\infty \f$, i.e., for the
 *   greater-than constraint \f$ g( x ) \ge l \f$, in which case the
 *   multiplier is constrained in sign as well.
 *
 * A row with \f$ l = -\infty \f$ and \f$ u = +\infty \f$, as well as a row
 * that is relaxed [see Constraint::relax()], constrains nothing: it is given
 * a multiplier all the same, with an empty Lagrangian term and a zero
 * coefficient in the Objective of the Lagrangian Dual, and therefore the
 * multiplier has no effect. This leaves the ranged case
 * \f$ -\infty < l < u < +\infty \f$, which is discussed after the other three
 * (cf. (10) and (11)).
 *
 * The choice of the sign in the relaxed constraints determines the sign
 * constraints of the multipliers, and it has to agree with the standard
 * set by RowConstraint for its dual values [see RowConstraint.h], since the
 * multipliers are what get_dual_solution() writes there. Writing (B) for
 * short as \f$ \min / \max \{ c( x ) : l \le g( x ) \le u \, , \, x \in X
 * \} \f$, the Lagrangian function in the minimization case is
 * \f{align*}{
 *   L^-( w , z ) &= \min \{ \, c( x ) + w ( l - g( x ) ) + z ( g( x ) - u )
 *                   \; : \; x \in X \, \} \\
 *                &= w l - z u + \min \{ \, c( x ) + ( z - w ) g( x ) \; :
 *                   \; x \in X \, \} \; , \tag{1}
 * \f}
 * where \f$ z \ge 0 \f$ is the multiplier of \f$ g( x ) \le u \f$ and
 * \f$ w \ge 0 \f$ that of \f$ l \le g( x ) \f$. The Lagrangian Dual of (B)
 * is then
 * \f[
 *   ( D^- ) \qquad \max \; \{ \, L^-( w , z ) \; : \; w \ge 0 \, , \,
 *   z \ge 0 \, \} \; . \tag{2}
 * \f]
 * In the maximization case things are analogous but the signs differ:
 * \f{align*}{
 *   L^+( w , z ) &= \max \{ \, c( x ) + w ( g( x ) - l ) + z ( u - g( x ) )
 *                   \; : \; x \in X \, \} \\
 *                &= z u - w l + \max \{ \, c( x ) + ( w - z ) g( x ) \; :
 *                   \; x \in X \, \} \; , \tag{3}
 * \f}
 * \f[
 *   ( D^+ ) \qquad \min \; \{ \, L^+( w , z ) \; : \; w \ge 0 \, , \,
 *   z \ge 0 \, \} \; . \tag{4}
 * \f]
 * Only *one* multiplier is used for each row, since at optimality at most
 * one of \f$ z \f$ and \f$ w \f$ needs to be nonzero; the standard set by
 * RowConstraint is that the dual value of the row is
 * \f[
 *   y = z - w \;\; \text{for a minimization problem,} \qquad
 *   y = w - z \;\; \text{for a maximization problem.} \tag{5}
 * \f]
 * For an equality constraint (\f$ l = u \f$), (2) and (4) become
 * \f[
 *   ( D^- ) \;\; \max_y \; - y u + \min \{ c( x ) + y g( x ) : x \in X \}
 *   \; , \qquad
 *   ( D^+ ) \;\; \min_y \; - y u + \max \{ c( x ) + y g( x ) : x \in X \}
 *   \; , \tag{6}
 * \f]
 * where \f$ y \f$ is unconstrained in sign (and beware of the initial
 * minus sign). The inequality case is different. For the less-than
 * constraint \f$ g( x ) \le u \f$ (\f$ l = -\infty \f$) only \f$ z \f$ is
 * defined, and
 * \f[
 *   L^-( z ) = - z u + \min \{ c( x ) + z g( x ) : x \in X \} \; , \qquad
 *   L^+( z ) = z u + \max \{ c( x ) - z g( x ) : x \in X \} \; .
 * \f]
 * Because of (5), \f$ y = z \f$ in the first case and \f$ y = - z \f$ in
 * the second, whence
 * \f[
 *   ( D^- ) \;\; \max_{ y \ge 0 } \; - y u + \min \{ c( x ) + y g( x ) :
 *   x \in X \} \; , \qquad
 *   ( D^+ ) \;\; \min_{ y \le 0 } \; - y u + \max \{ c( x ) + y g( x ) :
 *   x \in X \} \; . \tag{7}
 * \f]
 * For the greater-than constraint \f$ g( x ) \ge l \f$ (\f$ u = +\infty
 * \f$) only \f$ w \f$ is defined, and
 * \f[
 *   L^-( w ) = w l + \min \{ c( x ) - w g( x ) : x \in X \} \; , \qquad
 *   L^+( w ) = - w l + \max \{ c( x ) + w g( x ) : x \in X \} \; .
 * \f]
 * With \f$ y = - w \f$ in the first case and \f$ y = w \f$ in the second,
 * one obtains
 * \f[
 *   ( D^- ) \;\; \max_{ y \le 0 } \; - y l + \min \{ c( x ) + y g( x ) :
 *   x \in X \} \; , \qquad
 *   ( D^+ ) \;\; \min_{ y \ge 0 } \; - y l + \max \{ c( x ) + y g( x ) :
 *   x \in X \} \; . \tag{8}
 * \f]
 * Summarizing, for each row that is not ranged the Lagrangian Dual has the
 * form
 * \f[
 *   \max_y \; - y r + \min \{ c( x ) + y g( x ) : x \in X \} \qquad
 *   \text{or} \qquad
 *   \min_y \; - y r + \max \{ c( x ) + y g( x ) : x \in X \} \tag{9}
 * \f]
 * for an original minimization or maximization problem, respectively,
 * where \f$ r \f$ is the finite one between \f$ l \f$ and \f$ u \f$ and
 * \f$ y \f$ is
 *
 * - unconstrained in sign for an equality constraint;
 *
 * - \f$ y = z \ge 0 \f$ for \f$ g( x ) \le u \f$ and \f$ y = - w \le 0 \f$
 *   for \f$ g( x ) \ge l \f$, if (B) is a minimization problem;
 *
 * - \f$ y = - z \le 0 \f$ for \f$ g( x ) \le u \f$ and \f$ y = w \ge 0 \f$
 *   for \f$ g( x ) \ge l \f$, if (B) is a maximization problem.
 *
 * The constant \f$ c^0 \f$, which has been left out above for simplicity, is
 * added to the Lagrangian function, and therefore to the dual function, as it
 * is, in both the minimization and the maximization case. In the Lagrangian
 * Dual Block it is the constant term of the (linear) Objective, which
 * compute() updates when that of (B) changes, and therefore the value of the
 * Lagrangian Dual, and the bounds reported, are those of (B).
 *
 * In the Lagrangian Dual Block, \f$ - r \f$ is the coefficient of the
 * multiplier in the (linear) Objective, and \f$ y g^k( x^k ) \f$ is its
 * Lagrangian term in the LagBFunction of the k-th sub-Block. With
 * int_LDSlv_NNMult nonzero (the default) the inner Solver is only presented
 * with nonnegative multipliers of the inequality constraints. This is
 * achieved by letting a row whose multiplier would be nonpositive
 * (\f$ g( x ) \ge l \f$ in a minimization problem, \f$ g( x ) \le u \f$ in a
 * maximization one) enter the Lagrangian Dual multiplied by \f$ -1 \f$, both
 * in its coefficients and in \f$ r \f$. Its multiplier is changed in sign
 * again when it is written as the dual value of the row, which keeps all this
 * hidden from the outside user.
 *
 * In the ranged case \f$ -\infty < l < u < +\infty \f$ both \f$ w \f$ and
 * \f$ z \f$ are defined. Taking, at optimality, \f$ z = \max \{ y , 0 \}
 * \f$ and \f$ w = \max \{ - y , 0 \} \f$ in (1), and \f$ w = \max \{ y , 0
 * \} \f$ and \f$ z = \max \{ - y , 0 \} \f$ in (3), the dual of the row in
 * the single multiplier \f$ y \f$ of (5), which is unconstrained in sign,
 * is
 * \f{align*}{
 *   ( D^- ) \quad & \max_y \; - \max \{ \, y l \, , \, y u \, \} +
 *                   \min \{ c( x ) + y g( x ) : x \in X \} \; , \tag{10} \\
 *   ( D^+ ) \quad & \min_y \; - \min \{ \, y l \, , \, y u \, \} +
 *                   \max \{ c( x ) + y g( x ) : x \in X \} \; . \tag{11}
 * \f}
 * The first term is the value of the "mini Lagrangian subproblem"
 * \f$ \min \{ - y s : l \le s \le u \} \f$ (respectively,
 * \f$ \max \{ - y s : l \le s \le u \} \f$), i.e., (10) and (11) are what one
 * obtains by writing the row as \f$ g( x ) - s = 0 \f$, \f$ l \le s \le u \f$
 * and relaxing the equality with the multiplier \f$ y \f$; for \f$ l = u \f$
 * they reduce to (6). The term is piecewise-linear in \f$ y \f$, concave in
 * (10) and convex in (11), with a kink at \f$ y = 0 \f$, and therefore it
 * cannot be a coefficient of the linear Objective of the Lagrangian Dual. The
 * term could be handled in a few ways. Two multipliers \f$ w , z \ge 0 \f$
 * could be used, which makes the number of multipliers of a row depend on its
 * type, and change when a change of the sides changes the type (say, an
 * equality constraint becoming a ranged one). The term could be a separate,
 * very simple LagBFunction whose inner Block holds the variables \f$ s \f$ of
 * all the ranged rows (to which, e.g., a BoxSolver could be attached).
 * Possibly the best option is a Solver of the Lagrangian Dual capable of
 * recognizing this structure and of reformulating its master problem at
 * basically no cost. None of these is implemented: LagrangianDualSolver uses
 * one multiplier per relaxed row, and a ranged row is refused, whatever the
 * value of int_LDSlv_NNMult, with a std::invalid_argument exception, thrown
 * by set_Block() for a row that is there when the Block is set and by
 * compute() for a dynamic one added later; so is a row with \f$ l > u \f$,
 * which no \f$ x \f$ satisfies. Ranged rows are rare in practice, and they
 * can always be written as the pair of one-sided rows \f$ g( x ) \le u \f$
 * and \f$ g( x ) \ge l \f$. The dynamic rows added before a call to compute()
 * are checked before anything is changed, and therefore, if one of them is
 * refused, the Lagrangian Dual stays as it was and the refusal is repeated at
 * each following call, until the row is removed or changed into a supported
 * one.
 *
 * For the same reason the type of a relaxed row (equality, less-than,
 * greater-than or free) is fixed when its multiplier is created, since the
 * sign constraint of the multiplier and the sign of the Lagrangian term
 * depend on it. A change of the LHS or of the RHS of the row, or of whether
 * it is relaxed, is handled by compute() if the row keeps its type; only the
 * coefficient \f$ - r \f$ (or \f$ r \f$, if the row is multiplied by
 * \f$ -1 \f$) changes then. Otherwise the change is refused with a
 * std::logic_error exception, as it happens, e.g., when a finite LHS is given
 * to a less-than row (which becomes ranged) or when the two sides of an
 * equality row are moved apart. The refused Modification are kept, and
 * therefore each following call to compute() throws as well, until the row
 * gets its type back. Only the type of the row at the time compute() is
 * called matters, whatever the sequence of changes that brought it there.
 *
 * A different issue is that (B) may be a convex program which is
 * "nonlinear enough" for strong duality not to hold; say, the primal
 * problem may not have a finite optimum (and not be unbounded), or the dual
 * problem may be infeasible even if the primal one has an optimal solution.
 * We assume that these cases either do not occur or are dealt with by the
 * user of LagrangianDualSolver.
 *
 * After all is said and done, an appropriate Solver is registered to the
 * Lagrangian Dual Block and used to solve it. Its solution is used as the
 * dual solution of (B), while a primal solution is constructed by
 * convexification. Hence, if (B) is *not* a convex program (say, some
 * sub-Block has integer variables), the Lagrangian Dual Block is *not*
 * equivalent to (B) but to its "convexified relaxation", which is then the
 * problem actually solved: when the objective and \f$ g \f$ are linear and
 * \f$ \mathrm{conv}( X^k ) \f$ is a polytope, the value of the Lagrangian
 * Dual is that of
 * \f[
 *   \min / \max \; \Bigl\{ \, c^0 + \sum_{ k \in K } c^k x^k \; : \;
 *   l \le \sum_{ k \in K } g^k x^k \le u \; , \;
 *   x^k \in \mathrm{conv}( X^k ) \;\; k \in K \, \Bigr\}
 * \f]
 * whenever the latter is feasible, and the convexified solution is optimal
 * for it, by the classical result of
 *
 *   A.M. Geoffrion "Lagrangean relaxation for integer programming"
 *   Mathematical Programming Study 2, 82-114, 1974
 *
 * (the proof in the form that applies here is in chapter 14 of the user
 * manual). */

class LagrangianDualSolver : public CDASolver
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

 // "import" basic types from Block
 using Index = Block::Index;
 using c_Index = Block::c_Index;

 using Range = Block::Range;
 using c_Range = Block::c_Range;

 using Subset = Block::Subset;
 using c_Subset = Block::c_Subset;

/*--------------------------------------------------------------------------*/
 /// public enum for the int algorithmic parameters
 /** Public enum describing the different algorithmic parameters of int type
  * that LagrangianDualSolver has in addition to these of CDASolver. The 
  * value intLastLDSSlvPar is provided so that the list can be easily further
  * extended by derived classes. */

 enum int_par_type_LDSlv {

 int_LDSlv_iBCopy = intLastParCDAS ,
 ///< if the R3Block has be used for the father block
 
 int_LDSlv_NNMult ,  ///< if Lagrangian multipliers are all >= 0
 /**< Nonzero (default 1) makes the multiplier of every relaxed inequality
  * row nonnegative in the Lagrangian Dual, the rows whose multiplier would
  * be nonpositive entering it multiplied by -1 [see the class]. The
  * multiplier of an equality row is free with either value, which then
  * makes no difference for it. */

 int_InnerS_WVarSCfg ,  ///< the Configuration for InnerSolver->get_var_sol

 int_InnerS_WDualSCfg ,  ///< the Configuration for InnerSolver->get_dual_sol

 intPushCostToOwner ,  ///< where the Objective is changed in sub-Block

 intSparseLagPairs ,
 ///< build sparse v_dual_pair for the LagBFunctions
 /**< If nonzero (default 1), in set_Block() each LagBFunction[ h ] is
  * given only the subset of dual pairs whose Lagrangian term
  * LagTerms[ i ][ h ] is non-empty, instead of NumVar dense pairs with
  * empty LinearFunctions for the missing entries. On problems with very
  * sparse coupling (e.g. AC OPF over many time steps) this dramatically
  * reduces setup time, peak memory, and the work the inner Solver has to
  * do per iteration. As a consequence the LagBFunctions may expose
  * different sets of "active" Variables: it is then the responsibility
  * of the inner Solver to handle that, say, by considering each
  * "active" Variable of each LagBFunction as a subset of some "global
  * variable space", which is the union of all of them. The inner Solver
  * may auto-detect the sparse case and switch to a sparse code path, or
  * fall back to the dense one if every LagBFunction happens to expose
  * the full union: in the latter case the sparse setting has no
  * measurable cost.
  *
  * Set to 0 to have every LagBFunction see all the multipliers as dense
  * active Variable (useful for an inner Solver that cannot handle
  * heterogeneous active sets, or for debugging). */

 intRecursive ,
 ///< decompose the descendants too, and not the children alone
 /**< If nonzero, the decomposition does not stop at the children of the
  * Block: a child that has the same shape the Block must have, i.e., no
  * Variable and no Objective of its own and sub-Block of its own, is
  * decomposed in turn, its linking Constraint being relaxed together with
  * those of the Block and its own children taking its place as components.
  * The descent goes on as deep as the shape holds, so that the components
  * are the leaves of the decomposable part of the tree rather than the
  * children of the root, and the multipliers are those of every level.
  *
  * With this off, a child that is itself decomposable is one component,
  * solved by whichever Solver is attached to it. If that Solver is exact
  * (e.g., a :MILPSolver), the bound is that of the dual of the children,
  * which is at least as strong as the one given with this on; if it is a
  * LagrangianDualSolver in turn, the two settings solve the same dual in
  * two ways and give the same bound, i.e., that of the convexified
  * relaxation w.r.t. the leaves: a dual inside a dual with this off, and a
  * single dual with all the multipliers of all the levels, and one master
  * instead of many, with this on. Which of the two is faster is a matter of
  * the instance, hence the parameter. The Solver derived from this one
  * (PrimalProximalHeur, LagrangianDualRelaxationSolver) work on the
  * components as well, i.e., their Variable are those of the leaves.
  * Default 0, i.e., the children are the components. */

 intPoolLog ,  ///< whether the log reports what the global pools did
 /**< If nonzero (default 0) and a log is set [see set_log()], at the end
  * of each compute() one line of the log gives, summed over the
  * LagBFunction, the entries of the global pools that followed a change of
  * the sides [see LagBFunction::intPoolSides] and those that a change of
  * the inner Block made invalid, whence deleted [see
  * LagBFunction::get_pool_purged()], since the previous such line. The
  * Modification that the LagBFunction receive while their Block is not
  * held are processed when it is held again, i.e., at the beginning of the
  * following compute(), or of a get_var_solution(), get_dual_solution()
  * or has_var_solution() called before it; so the entries counted by a
  * line may come from changes processed outside compute(), and the time it
  * takes is within that of the call that holds the Block. */

 intLastLDSlvPar   ///< first allowed new int parameter for derived classes
                   /**< Convenience value for easily allow derived classes
		    * to extend the set of int algorithmic parameters. */

 };  // end( int_par_type_LDSlv )

/*--------------------------------------------------------------------------*/
 /// public enum for the double algorithmic parameters
 /** Public enum describing the different algorithmic parameters of double
  * type that LagrangianDualSolver has in addition to these of CDASolver. The
  * value dblLastLDSSlvPar is provided so that the list can be easily further
  * extended by derived classes. */

 enum dbl_par_type_LDSlv {
  dblLastLDSlvPar = dblLastParCDAS ,
   ///< first allowed new double parameter for derived classes
  /**< Convenience value for easily allow derived classes to extend the set
   * of double algorithmic parameters. */

  };  // end( dbl_par_type_LDSlv )

/*--------------------------------------------------------------------------*/
 /// public enum for the string algorithmic parameters
 /** Public enum describing the different algorithmic parameters of string
  * type that LagrangianDualSolver has in addition to these of CDASolver. The
  * value strLastLDSSlvPar is provided so that the list can be easily further
  * extended by derived classes. */

 enum str_par_type_LDSlv {
  str_LDSlv_ISName = strLastParCDAS ,  ///< classname of the inner Solver

  str_LDSlv_ISCfg ,   ///< filename of the ComputeConfig of the inner Solver

  str_LagBF_BCfg ,
  ///< filename of the "default" BlockConfig of the LagBFunction(s)

  str_LagBF_BSCfg ,
  ///< filename of the  "default" BlockSolverConfig of the LagBFunction(s)

  str_LDBlck_BCfg ,   ///< filename of the BlockConfig of the LD

  str_LDBlck_BSCfg ,  ///< filename of the BlockSolverConfig of the LD

  str_LagBF_CCfg ,  ///< filename of the ComputeConfig of the LagBFunction(s)

  strLastLDSlvPar  ///< first allowed new int parameter for derived classes
                   /**< Convenience value for easily allow derived classes
		    * to extend the set of string parameters. */

  };  // end( str_par_type_LDSlv )

/*--------------------------------------------------------------------------*/
 /// public enum for the vector-of-int parameters
 /** Public enum describing the different algorithmic parameters of
  * vector-of-int type that LagrangianDualSolver has in addition to these of
  * CDASolver. The value vintLastLDSlvPar is provided so that the list can
  * be easily further extended by derived classes. */

 enum vint_par_type_LDSlv {
  vint_LDSl_WBCfg = vintLastParCDAS ,
  ///< parameter for associating sub-Block to BlockConfig
  /**< The vector vint_WBCfg, if nonempty, maps the BlockConfig constructed
   * with the filenames out of the parameter vstrCfg [see] into the sub-Block
   * of the Lagrangian Dual; see set_par( std::vector< int > ) for details. */

  vint_LDSl_W2BCfg ,
  ///< parameter telling which sub-Block need be BlockConfig-ured
  /**< The vector vint_W2BCfg, if nonempty, tells which sub-Block of the
   * Lagrangian Dual need be BlockConfig-ured, basically changing the meaning
   * of vint_WBCfg [see] from "dense" to "sparse"; see
   * set_par( std::vector< int > ) for details. */

  vint_LDSl_WBSCfg ,
  ///< parameter for associating sub-Block to BlockSolverConfig
  /**< The vector vint_WBSCfg, if nonempty, maps the BlockSolverConfig
   * constructed with the filenames out of the parameter vstrSCfg [see] into
   * the sub-Block of the Lagrangian Dual; see set_par( std::vector< int > )
   * for details. */

  vint_LDSl_W2BSCfg ,
  ///< parameter telling which sub-Block need be BlockSolverConfig-ured
  /**< The vector vint_W2BCfg, if nonempty, tells which sub-Block of the
   * Lagrangian Dual need be BlockSolverConfig-ured, basically changing the
   * meaning of vint_WBSCfg [see] from "dense" to "sparse"; see
   * set_par( std::vector< int > ) for details. */

  vintWhichPushCost ,  ///< in which sub-Block the Objective is changed
                       /** The vector vintWhichPushCost works in tandem
			* with intPushCostToOwner to decide for which
   * LagBFunction their intPushCostToOwner is (not) activated. */

  vintLastLDSlvPar  ///< first allowed new vector-of-int parameter
                    /**< Convenience value for easily allow derived classes
		     * to extend the set of vector-of-int parameters. */

  };  // end( vint_par_type_LDSlv )

/*--------------------------------------------------------------------------*/
 /// public enum for the vector-of-string parameters
 /** Public enum describing the different parameters of vector-of-string type
  * that LagrangianDualSolver has in addition to these of CDASolver. The
  * value vstrLastLDSlvPar is provided so that the list can be easily further
  * extended by derived classes. */

 enum vstr_par_type_LDSlv {
  vstr_LDSl_Cfg = vstrLastParCDAS ,
  ///< parameter for "the cache of Configurations"

  vstr_LDSl_LagrSol ,
  ///< the sub-Block given the solution of the Lagrangian relaxation

  vstrLastLDSlvPar  ///< first allowed new vector-of-string parameter
                    /**< Convenience value for easily allow derived classes
		     * to extend the set of vector-of-string parameters. */

  };  // end( vstr_par_type_LDSlv )

/** @} ---------------------------------------------------------------------*/
/*------------- CONSTRUCTING AND DESTRUCTING LagrangianDualSolver ----------*/
/*--------------------------------------------------------------------------*/
/** @name Constructing and destructing LagrangianDualSolver
 *  @{ */

 /// constructor: ensure every field is initialized

 LagrangianDualSolver( void ) : CDASolver() , NumVar( 0 ) , f_nsb( 0 ) ,
  f_status( kUnEval ) ,
  f_max( false ) , LagrDual( nullptr ) , f_BCfg( nullptr ) ,
  f_BSCfg( nullptr ) ,  f_DBCfg( nullptr ) , f_DBSCfg( nullptr ) ,
  f_DBSCfg_map( nullptr ) , static_cons( 0 ) , f_held( 0 ) {
  // ensure all parameters are properly given their default value
  iBCopy          = get_dflt_int_par( int_LDSlv_iBCopy );
  NNMult          = get_dflt_int_par( int_LDSlv_NNMult );
  WVarSCfg        = get_dflt_int_par( int_InnerS_WVarSCfg );
  WDualSCfg       = get_dflt_int_par( int_InnerS_WDualSCfg );
  PushCostToOwner = get_dflt_int_par( intPushCostToOwner );
  SparseLagPairs  = get_dflt_int_par( intSparseLagPairs );
  Recursive       = get_dflt_int_par( intRecursive );
  PoolLog         = get_dflt_int_par( intPoolLog );
  ISName          = get_dflt_str_par( str_LDSlv_ISName );
  // all the other string parameters are empty by default, which corresponds
  // to f_BCfg == f_BSCfg == f_DBCfg == f_DBSCfg == nullptr

  // being lazy and not redefining all the other vint parameters, as their
  // default value is empty

  // being lazy and not redefining all the other vdbl parameters, as their
  // default value is empty

  // ensure that the inner Solver is always well defined
  auto ts = new_Solver( ISName );
  InnerSolver = dynamic_cast< CDASolver * >( ts );
  if( ! InnerSolver ) {
   delete ts;
   throw( std::logic_error( ISName + " not a CDASolver" ) );
   }
  }

/*--------------------------------------------------------------------------*/
 /// destructor: cleanly detaches the LagrangianDualSolver from the Block
 /** Then deletes what it owns: the inner Solver, the BoxSolver of
  * box_bound() and the Configuration it has read or been given. */

 virtual ~LagrangianDualSolver() {
  set_Block( nullptr );
  drop_claims();
  guts_of_destructor();
  }

/** @} ---------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/
/** @name Other initializations
 *  @{ */

 /// set the (pointer to the) Block that the LagrangianDualSolver has to solve
 /** Set (or changes) the Block that the LagrangianDualSolver has to solve. As
  * customary, set_Block() is a very important method where \p block is
  * thoroughly scanned (after being lock()-ed) and all relevant information is
  * extracted that the LagrangianDualSolver uses; this is even more crucial
  * here, since
  *
  *     INSIDE set_Block() THE LAGRANGIAN DUAL Block IS CONSTRUCTED, POSSIBLY
  *     "EVICTICTING" THE SUB-Block FROM WITHIN THE ORIGINAL Block
  *
  * As a consequence, as customary, generate_abstract_*() are immediately
  * called on \p block since LagrangianDualSolver relies on the existence of
  * a proper Objective in the sub-Block (as this is in turn a requirement for
  * LagBFunction to work) and on proper FRowConstraint to relax, as well as
  * on the *non*-existence of Variable and an Objective in \p block. Hence
  *
  *     THE Block PASSED TO set_Block() MUST BE PROPERLY BlockConfig-URED
  *
  * However, there is a caveat to this. If the sub-Block are *not* evicted
  * but rather R3Block-copied, the copied sub-Block will *not* be
  * BlockConfig-ured even if the original ones were (Block are always born
  * "naked"). Thus, if BlockConfig-uration is needed for the sub-Block, this
  * must be performed via the various ways that LagrangianDualSolver allows
  * for it. However, note that this means
  *
  *     THE BlockConfig-URATION OF THE INDIVIDUAL SUB-Block, RATHER THAN THAT
  *     OF THE WHOLE LAGRANGIAN DUAL Block
  *
  * In fact, the sub-Block are BlockConfig-ured *before* the Lagrangian Dual
  * Block is formed, and generate_abstract_*() is called for them,
  * precisely because LagBFunction needs the relevant pieces of abstract
  * representation to work. All this is irrelevant is sub-Block are evicted,
  * since they will need to be BlockConfig-ured from the start and
  * generate_abstract_*() is (supposedly) called for them when it is for the
  * father \p block.
  *
  * A relaxed constraint with two different finite sides (a ranged one, or
  * an empty one) is not supported [see the class comments], and if \p block
  * has one set_Block() throws std::invalid_argument, as it does for the
  * other conditions on \p block that are checked here. Whatever throws,
  * what has been made of the Lagrangian Dual is taken apart, the evicted
  * components go back to their fathers and this Solver is left without a
  * Block, as after set_Block( nullptr ), hence it can be given another one
  * or be deleted; the exception is the one that refused \p block also if
  * taking apart throws in turn, and then this Solver keeps \p block, and
  * what is left, for set_Block( nullptr ) or the destructor. */
 
 void set_Block( Block * block ) override;

/*--------------------------------------------------------------------------*/
 using CDASolver::set_par;  // restore the hidden overloaded methods
 using CDASolver::get_int_par;
 using CDASolver::get_dbl_par;
 using CDASolver::get_str_par;
 using CDASolver::get_vint_par;
 using CDASolver::get_vdbl_par;
 using CDASolver::get_vstr_par;

 /// set the int parameters of LagrangianDualSolver / the inner Solver
 /** Set the int parameters specific of LagrangianDualSolver, and allow to
  * directly set those of the inner Solver used to solve the Lagrangian Dual;
  * see the comments to set_ComputeConfig() for details.
  *
  * The parameters handled here are:
  *
  * - int_LDSlv_iBCopy [0]: true (nonzero) if the inner Block of (B) will be
  *   copied (via R3B) when the Lagrangian Dual is created, false (zero) if
  *   they will be moved
  *
  * - int_LDSlv_NNMult [1]: true (nonzero) if the Lagrangian multipliers of
  *   inequality constraints are all constructed as to be non-negative in the
  *   inner Solver and then changed sign, if necessary, when the dual solution
  *   is written in the Block
  *
  * - int_InnerS_WVarSCfg [-1]: the index in the "cache of Configurations"
  *   created with vstr_LDSl_Cfg of the Configuration that is used in the
  *   call of InnerSolver->get_var_solution() to retrieve the var solution
  *   of the Lagrangian Dual, i.e., the Lagrangian multipliers, which are a
  *   dual solution of the original Block [see get_dual_solution()]. The
  *   duals of the components that the inner Solver handles as "easy" ones
  *   are written there by that call only if the Configuration asks for
  *   them, say a SimpleConfiguration< int > with value 1 for a BundleSolver
  *   with intDoEasy & 6 == 6 [see BundleSolver::get_var_solution()]; if the
  *   index is not valid (< 0, or >= vstr_LDSl_Cfg.size()) nullptr is used,
  *   and get_dual_solution() throws if it is asked for the dual solution of
  *   an easy component.
  *
  * - int_InnerS_WDualSCfg [-1]: the index in the "cache of Configurations"
  *   created with vstr_LDSl_Cfg of the Configuration that is used in the
  *   call of InnerSolver->get_dual_solution() to retrieve the dual solution
  *   of the Lagrangian Dual, i.e., the convex multipliers out of which the
  *   (convexified) var solution of the original Block is formed [see
  *   get_var_solution()].
  *
  * - intPushCostToOwner [1]: whether the LagBFunction are instructed (via
  *   the same-named parameter) to change the Objective of all the sub-Block
  *   of the inner Block (in particular, for each variable change the
  *   Objective in the Block in which the variable is defined) as opposed to
  *   changing only the Objective of the "root" inner Block of the
  *   LagBFunction. The parameter works in tandem with vintWhichPushCost
  *   (see) to allow setting intPushCostToOwner differently for each
  *   LagBFunction. If neither this parameter nor vintWhichPushCost are set,
  *   the default behaviour of the LagBFunction (intPushCostToOwner == 1) is
  *   maintained. */

 void set_par( idx_type par , int value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set the double parameters of LagrangianDualSolver / the inner Solver
 /** Set the double parameters specific of LagrangianDualSolver, and allow to
  * directly set those of the inner Solver used to solve the Lagrangian Dual;
  * see the comments to set_ComputeConfig() for details.
  *
  * The cutoffs dblUpCutOff and dblLwCutOff are passed to the inner Solver
  * as they are: the value of the Lagrangian Dual is a bound on that of (B),
  * from below for a minimization problem and from above for a maximization
  * one, so that a value of the Lagrangian Dual at least dblUpCutOff (at most
  * dblLwCutOff) certifies the same of (B); the inner Solver that stops there
  * returns kCutOff, which compute() returns as it is. A BundleSolver as the
  * inner Solver also takes, by name like any parameter of its own,
  * dblCutOffGap, with which it stops at the cutoff only once its stability
  * centre reaches it and the improvement its master predicts is small
  * enough [see BundleSolver::dblCutOffGap]. */

 void set_par( idx_type par , double value ) override {
  InnerSolver->set_par( dbl_par_lds( par ) , value );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set the string parameters of LagrangianDualSolver / the inner Solver
 /** Set the string parameters specific of LagrangianDualSolver, and allow to
  * directly set those of the inner Solver used to solve the Lagrangian Dual;
  * see the comments to set_ComputeConfig() for details.
  *
  * The parameters handled here are:
  *
  * - str_LDSlv_ISName [FakeCDASolver]: the classname used in the Solver
  *   factory to create the inner Solver that actually solves the Lagrangian
  *   Dual. the default FakeCDASolver corresponds to a placeholder that is not
  *   really a suitable choice, and it has to be replaced with a functional one
  *   for LagrangianDualSolver to work, but at least it ensures that
  *   LagrangianDualSolver is not dependent on any other SMS++ module except
  *   the "core" SMS++.
  *
  * - str_LDSlv_ISCfg [""]: the filename of a ComputeConfig that is given
  *   to the inner Solver with set_ComputeConfig(). It is applied as soon as
  *   the parameter changes, if the inner Solver exists, and again each time
  *   the inner Solver is re-created by a change of str_LDSlv_ISName; with
  *   the empty string, which is the default, nothing is applied. The
  *   ComputeConfig is the one of the inner Solver, hence its parameters
  *   have the names and the indices of the inner Solver, and it is the way
  *   to set those parameters of the inner Solver that a derived class keeps
  *   for itself, as PrimalProximalHeur does with intMaxIter and dblRelAcc;
  *   any parameter that LagrangianDualSolver forwards to the inner Solver
  *   and that is set after the ComputeConfig is applied overrides the value
  *   in there [see set_ComputeConfig() for the order within a ComputeConfig
  *   of LagrangianDualSolver]. A file that does not exist or does not hold
  *   a ComputeConfig makes it throw std::invalid_argument.
  *
  * - str_LagBF_BCfg [""]: the filename of the "default" BlockConfig of the
  *   inner Block of the LagBFunction(s). If non-empty(), this parameter is
  *   used to create a BlockConfig that is apply()-ed to the inner Block of
  *   all LagBFunction unless specific BlockConfig are provided for that
  *   specific component [see vintWBCfg and vstrBCfg]. if left empty(), no
  *   BlockConfig is apply()-ed unless for those LagBFunction for which
  *   specific ones are provided
  *
  * - str_LagBF_BSCfg [""]: the filename of the "default" BlockSolverConfig
  *   of the inner Block of the LagBFunction(s). If non-empty(), this
  *   parameter is used to create a BlockSolverConfig that is apply()-ed to
  *   the inner Block of all LagBFunction unless specific BlockSolverConfig
  *   are provided for that specific component [see vintWBSCfg and
  *   vstrBSCfg]. if left empty(), no BlockSolverConfig is apply()-ed unless
  *   for those LagBFunction for which specific ones are provided. note that
  *   each LagBFunction does require a working Solver attached to its inner
  *   Block (unless the inner Solver can avoid it for some specially
  *   structured inner Block), so this will have to be provided in some way
  *   (but there are plenty of: besides this parameter and vstrBSCfg, it can
  *   come from the BlockSolverConfig of the whole Lagrangian Dual, see
  *   str_LDBlck_BSCfg, or even from the "extra" Configuration in the
  *   ComputeConfig of LagrangianDualSolver, see set_ComputeConfig())
  *
  * - str_LDBlck_BCfg [""]: the filename of the BlockConfig that is apply()-ed
  *   to the whole Lagrangian Dual Block. This can be used to set the
  *   BlockConfig of the inner Block in the LagBFunction (since the
  *   Lagrangian Dual Block itself has no significant BlockConfig) but it has
  *   to be structured properly, i.e., knowing that the original sub-Block of
  *   the original Block (either itself or a copy) is set as the inner
  *   Block of a LagBFunction inside the FRealObjective of the corresponding
  *   sub-Block of the Lagrangian Dual Block. doing so allows complete and
  *   fine control on what is done at the cost of being a bit more complex
  *   to handle, which is why the "simpler" str_LagBF_BCfg and vstr_LDSl_Cfg
  *   parameters are provided to spare the user the need to constructing such
  *   a more complex BlockConfig. note that:
  *
  *   = this BlockConfig is ignored if a BlockConfig for the Lagrangian Dual
  *     Block is passed directly as the "extra" Configuration of the
  *     LagrangianDualSolver, see set_ComputeConfig();
  *
  *   = this BlockConfig is only apply()-ed *after* that these created via
  *     str_LagBF_BCfg and vstr_LDSl_Cfg (if any) have been apply()-ed
 *
  * - str_LDBlck_BSCfg [""]: the filename of the BlockSolverConfig that is
  *   apply()-ed to the whole Lagrangian Dual Block. This can be used to set
  *   the BlockSolverConfig of the inner Block in the LagBFunction and
  *   possibly to configure the inner Solver of the LagrangianDualSolver,
  *   although the ComputeConfig of the LagrangianDualSolver itself provides
  *   a more convenient way to do this. in order to BlockSolverConfig-ure
  *   the inner Block such a BlockSolverConfig has to be structured properly,
  *   i.e., knowing that the original sub-Block of the original Block (either
  *   itself or a copy) is now set as the inner Block of a LagBFunction
  *   inside the FRealObjective of the corresponding sub-Block of the
  *   Lagrangian Dual Block. doing so allows complete and fine control on
  *   what is done at the cost of being a bit more complex to handle, which
  *   is why the "simpler" str_LagBF_BSCfg and vstr_LDSl_Cfg parameters
  *   are provided to spare the user the need to constructing such a more
  *   complex BlockSolverConfig. note that:
  *
  *   = this BlockSolverConfig is ignored if a BlockSolverConfig for the
  *     Lagrangian Dual Block is passed directly as the "extra" Configuration
  *     of the LagrangianDualSolver, see set_ComputeConfig();
  *
  *   = this BlockSolverConfig is only apply()-ed *after* that these created
  *     via str_LagBF_BSCfg and vstr_LDSl_Cfg (if any) have been apply()-ed
  *
  *   note that each LagBFunction does require a working Solver attached to
  *   its inner Block (unless the inner Solver can avoid it for some specially
  *   structured inner Block), so this will have to be provided in some way,
  *   this parameter being one of the many; a sub-Block that gets no Solver
  *   by any of them is assumed never to be computed, and its LagBFunction
  *   uses no Solver even if the sub-Block already had some before the
  *   LagrangianDualSolver was registered [see LagBFunction::intInnrSlvr],
  *   so that it throws if it is ever computed. Conversely, as the
  *   BlockSolverConfig of str_LagBF_BSCfg and vstr_LDSl_Cfg are only
  *   apply()-ed at the first compute() of the LagBFunction, a sub-Block that
  *   the inner Solver never computes (say, an "easy" component of a
  *   BundleSolver) gets no Solver, so these can be given to all the
  *   sub-Block alike
  *
  * - str_LagBF_CCfg [""]: the filename of a ComputeConfig that set_Block()
  *   applies to every LagBFunction, right after their BlockSolverConfig;
  *   it may also be a "meta" one, i.e., a
  *   SimpleConfiguration< std::map< std::string , Configuration * > > from
  *   the classname() of the inner Block (or "*" for every other one) to the
  *   ComputeConfig, as str_LagBF_BSCfg. If empty, no ComputeConfig is
  *   applied. Only the parameters that the LagBFunction keeps for itself
  *   may be in it: intNoSol, intChkState, intPoolExtMem, intPoolQuadMem,
  *   intPoolSides, dblCostTol and strChkCfg; the others are decided by
  *   LagrangianDualSolver (intInnrSlvr, intPushCostToOwner), rewritten by
  *   the inner Solver (intLPMaxSz, intGPMaxSz), given at each call by whom
  *   calls (dblAbsAcc, dblUpCutOff, dblLwCutOff) or handed by the
  *   LagBFunction to the Solver of its inner Block, which str_LagBF_BSCfg
  *   configures already (those of ThinComputeInterface, dblRelAcc,
  *   dblRAccLin and dblAAccLin). The file is read and checked here, not in
  *   set_Block(), so that a wrong one never leaves LagrangianDualSolver
  *   configured in part: this throws std::invalid_argument, keeping the
  *   previous file, if the file cannot be read or is not a ComputeConfig
  *   (for a "meta" one, if any of its entries is not), if one is not
  *   differential (f_diff == 1), which would bring every other parameter
  *   back to its default, if one has an "extra" Configuration, if one has
  *   a parameter out of the list above, or if its strChkCfg names a file
  *   that cannot be read [see LagBFunction::set_chk_cfg()]. */

 void set_par( idx_type par , std::string && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set the vector-of-int parameters of LagrangianDualSolver / inner Solver
 /** Set the vector-of-int parameters specific of LagrangianDualSolver, and
  * allow to directly set those of the inner Solver used to solve the
  * Lagrangian Dual; see the comments to set_ComputeConfig() for details.
  *
  * The parameters handled here are:
  *
  * - vint_LDSl_WBCfg [empty]: if non-empty(), this maps the BlockConfig
  *   created according to vstr_LDSl_Cfg [see] into the actual inner Block
  *   of the LagBFunction of the sub-Block in the Lagrangian Dual Block. The
  *   exact meaning of this parameter, however, depends on vint_LDSl_W2BCfg
  *   [see]. If the latter is empty, the correspondence is positional:
  *   vint_LDSl_WBCfg[ h ] = k means that the (inner Block of the 
  *   LagBFunction of the) h-th sub-Block will be BlockConfig-ured with the
  *   BlockConfig created using the k-th position in vstr_LDSl_Cfg. If k is
  *   not a valid position into vstr_LDSl_Cfg (it is negative or >=
  *   vstr_LDSl_Cfg.size()), or the corresponding Configuration is not a
  *   BlockConfig, then the h-th sub-Block is not BlockConfig-ured by this
  *   mechanism (but there are plenty of other mechanisms that allows this to
  *   happen, see e.g. str_LagBF_BCfg and str_LDBlck_BCfg). If
  *   vint_LDSl_WBCfg.size() < get_number_nested_Blocks() the sub-Block whose
  *   index exceeds vint_LDSl_WBCfg.size() are ignored, if rather
  *   vint_LDSl_WBCfg.size() > get_number_nested_Blocks() then the excess
  *   Configuration are ignored. If, rather, vint_LDSl_W2BCfg is not empty,
  *   then the correspondence is "sparse":  vint_LDSl_WBCfg[ h ] = k means
  *   that the (inner Block ...) sub-Block vint_LDSl_W2BCfg[ h ] will be
  *   BlockConfig-ured with the BlockConfig created using the k-th position in
  *   vstr_LDSl_Cfg. If k is not a valid position into vstr_LDSl_Cfg (it is
  *   negative or >= vstr_LDSl_Cfg.size()), or the corresponding Configuration
  *   is not a BlockConfig, then the h-th sub-Block is not BlockConfig-ured.
  *   This is done only when information is available in both vectors, i.e.,
  *   for h < min( vint_LDSl_WBCfg.size() , vint_LDSl_W2BCfg.size() ).
  *
  * - vint_LDSl_W2BCfg [empty]: if non-empty(), this provides the list of
  *   sub-Block whose inner Block of the LagBFunction will be BlockConfig-ured
  *   using the Configuration created using vstr_LDSl_Cfg indicated by
  *   vint_LDSl_WBCfg; see the comments to that parameter for details. The
  *   vector needs be ordered in increasing sense and without replications.
  *
  * - vint_LDSl_WBSCfg [empty]: if non-empty(), this maps the
  *   BlockSolverConfig created according to vstr_LDSl_Cfg [see] into the
  *   actual inner Block of the LagBFunction of the sub-Block in the
  *   Lagrangian Dual Block. The exact meaning of this parameter, however,
  *   depends on vint_LDSl_W2BSCfg [see]. If the latter is empty, the
  *   correspondence is positional: vint_LDSl_WBSCfg[ h ] = k means that the
  *   (inner Block of the LagBFunction of the) h-th sub-Block will be
  *   BlockSolverConfig-ured with the BlockSolverConfig created using the
  *   k-th position in vstr_LDSl_Cfg. If k is not a valid position into
  *   vstr_LDSl_Cfg (it is negative or >= vstr_LDSl_Cfg.size()), or the
  *   corresponding Configuration is not a BlockSolverConfig, then the h-th
  *   sub-Block is not BlockSolverConfig-ured by this mechanism (but there
  *   are plenty of other mechanisms that allows this to happen, see e.g.
  *   str_LagBF_BSCfg and str_LDBlck_BSCfg). If vint_LDSl_WBSCfg.size() <
  *   get_number_nested_Blocks() the sub-Block whose index exceeds
  *   vint_LDSl_WBSCfg.size() are ignored, if rather vint_LDSl_WBSCfg.size()
  *   > get_number_nested_Blocks() then the excess Configuration are ignored.
  *   If, rather, vint_LDSl_W2BSCfg is not empty, then the correspondence is
  *   "sparse":  vint_LDSl_WBSCfg[ h ] = k means that the (inner Block ...)
  *   sub-Block vint_LDSl_W2BSCfg[ h ] will be BlockSolverConfig-ured with
  *   the BlockSolverConfig created using the k-th position in vstr_LDSl_Cfg.
  *   If k is not a valid position into vstr_LDSl_Cfg (it is negative or >=
  *   vstr_LDSl_Cfg.size()), or the corresponding Configuration is not a
  *   BlockSolverConfig, then the h-th sub-Block is not
  *   BlockSolverConfig-ured (by this mechanism ...). This is done only when
  *   information is available in both vectors, i.e., for
  *   h < min( vint_LDSl_WBSCfg.size() , vint_LDSl_W2BSCfg.size() ).
  *
  * - vint_LDSl_W2BSCfg [empty]: if non-empty(), this provides the list of
  *   sub-Block whose inner Block of the LagBFunction will be
  *   BlockSolverConfig-ured using the Configuration created using
  *   vstr_LDSl_Cfg indicated by vint_LDSl_WBSCfg; see the comments to that
  *   parameter for details. The vector needs be ordered in increasing sense
  *   and without replications.
  *
  * - vintWhichPushCost [empty]: this works in tandem with intPushCostToOwner
  *   to decide for which of the LagBFunction their own intPushCostToOwner
  *   parameter is set (to a non-default value, i.e., changing only the
  *   objective of the "root" sub-Block of LagBFunction). If not empty(),
  *   vintWhichPushCost[] must contain valid indices of sub-Block: all the
  *   LagBFunction in the given sub-Block are set to the value specified by
  *   intPushCostToOwner, all the others to the opposite value. If
  *   vintWhichPushCost is empty, then *all* the LagBFunction are set to the
  *   value specified by intPushCostToOwner. If neither this parameter nor
  *   intPushCostToOwner are set, the default behaviour of the LagBFunction
  *   (intPushCostToOwner == 1) is maintained. */

 void set_par( idx_type par , std::vector< int > && value ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set the vector-of-double params of LagrangianDualSolver / inner Solver
 /** Set the vector-of-double parameters specific of LagrangianDualSolver, and
  * allow to directly set those of the inner Solver used to solve the
  * Lagrangian Dual; see the comments to set_ComputeConfig() for details. */

 void set_par( idx_type par , std::vector< double > && value ) override {
  InnerSolver->set_par( vdbl_par_lds( par ) , std::move( value ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// set the vector-of-string params of LagrangianDualSolver / inner Solver
 /** Set the vector-of-string parameters specific of LagrangianDualSolver, and
  * allow to directly set those of the inner Solver used to solve the
  * Lagrangian Dual; see the comments to set_ComputeConfig() for details.
  *
  * The parameters handled here are:
  *
  * - vstr_LDSl_Cfg [empty]: if non-empty(), this has to contain a vector of
  *   filenames out of which a vector of Configuration is created; this is a
  *   "chace" of Configurations, that may be BlockConfig, BlockSolverConfig
  *   or any other Configuration, whose elements can then be used for
  *   various purposes; see all times where vstr_LDSl_Cfg is mentioned, such
  *   as str_LagBF_BCfg, str_LDBlck_BCfg, str_LagBF_BSCfg and
  *   str_LDBlck_BSCfg.
  *
  * - vstr_LDSl_LagrSol [empty]: the classname() of the sub-Block where
  *   get_var_solution() writes, rather than the solution of the
  *   "convexified" problem, an optimal solution of the Lagrangian
  *   relaxation at the multipliers of the bound [see get_var_solution()],
  *   and where get_dual_solution() writes the dual solution at the same
  *   multipliers also if the sub-Block is an "easy" component. The choice
  *   is by class, as for the other parameters of the sub-Block, hence all
  *   the sub-Block of a listed class get it. Unlike the "convexified"
  *   solution, this one need not satisfy the relaxed constraints even when
  *   the Lagrangian Dual is solved exactly, so the primal solution read for
  *   those sub-Block is less feasible.
  *
  * Any other parameter is one of the inner Solver, to which it is given;
  * this is the case, e.g., of the classname() of the components that a
  * BundleSolver must never treat as "easy" (see its vstrNoEasy). */

 void set_par( idx_type par , std::vector< std::string > && value ) override;

/*--------------------------------------------------------------------------*/
 /// index at which the int parameters of the inner Solver start
 /** The parameters of the inner Solver are exposed by LagrangianDualSolver
  * starting at this index, which is intLastLDSlvPar unless a derived class
  * defines int parameters of its own: those live between intLastLDSlvPar
  * and its own intLast*Par, so such a class has to override this to return
  * the latter, or the two sets would overlap. The same holds for the five
  * methods below, one per type of parameter. */

 [[nodiscard]] virtual idx_type int_par_first_is( void ) const {
  return( intLastLDSlvPar );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// index at which the double parameters of the inner Solver start

 [[nodiscard]] virtual idx_type dbl_par_first_is( void ) const {
  return( dblLastLDSlvPar );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// index at which the string parameters of the inner Solver start

 [[nodiscard]] virtual idx_type str_par_first_is( void ) const {
  return( strLastLDSlvPar );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// index at which the vector-of-int parameters of the inner Solver start

 [[nodiscard]] virtual idx_type vint_par_first_is( void ) const {
  return( vintLastLDSlvPar );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// index at which the vector-of-double parameters of the inner Solver start

 [[nodiscard]] virtual idx_type vdbl_par_first_is( void ) const {
  return( vdblLastParCDAS );  // LagrangianDualSolver has none of its own
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// index at which the vector-of-string parameters of the inner Solver start

 [[nodiscard]] virtual idx_type vstr_par_first_is( void ) const {
  return( vstrLastLDSlvPar );
  }

/*--------------------------------------------------------------------------*/
 /// "translate" an int parameter index of the inner Solver
 /** Takes the index \p par of an int parameter of the inner Solver and
  * returns the index that has to be passed to LagrangianDualSolver to have
  * that very same parameter set in the inner Solver; see the comments to
  * set_ComputeConfig() for details. */

 idx_type int_par_is( idx_type par ) const {
  if( par == Inf< idx_type >() )
   return( par );
  if( par >= intLastParCDAS )
   par += int_par_first_is() - intLastParCDAS;
  return( par );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// "translate" a double parameter index of the inner Solver
 /** Takes the index \p par of a double parameter of the inner Solver and
  * returns the index that has to be passed to LagrangianDualSolver to have
  * that very same parameter set in the inner Solver; see the comments to
  * set_ComputeConfig() for details. */

 idx_type dbl_par_is( idx_type par ) const {
  if( par == Inf< idx_type >() )
   return( par );
  if( par >= dblLastParCDAS )
   par += dbl_par_first_is() - dblLastParCDAS;
  return( par );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// "translate" a string parameter index of the inner Solver
 /** Takes the index \p par of a string parameter of the inner Solver and
  * returns the index that has to be passed to LagrangianDualSolver to have
  * that very same parameter set in the inner Solver; see the comments to
  * set_ComputeConfig() for details. */

 idx_type str_par_is( idx_type par ) const {
  if( par == Inf< idx_type >() )
   return( par );
  if( par >= strLastParCDAS )
   par += str_par_first_is() - strLastParCDAS;
  return( par );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// "translate" a vector-of-int parameter index of the inner Solver
 /** Takes the index \p par of a vector-of-int parameter of the inner Solver
  * and returns the index that has to be passed to LagrangianDualSolver to
  * have that very same parameter set in the inner Solver; see the comments
  * to set_ComputeConfig() for details. */

 idx_type vint_par_is( idx_type par ) const {
  if( par == Inf< idx_type >() )
   return( par );
  if( par >= vintLastParCDAS )
   par += vint_par_first_is() - vintLastParCDAS;
  return( par );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// "translate" a vector-of-double parameter index of the inner Solver
 /** Takes the index \p par of a vector-of-double parameter of the inner
  * Solver and returns the index that has to be passed to
  * LagrangianDualSolver to have that very same parameter set in the inner
  * Solver; see the comments to set_ComputeConfig() for details. */

 idx_type vdbl_par_is( idx_type par ) const {
  if( par == Inf< idx_type >() )
   return( par );
  if( par >= vdblLastParCDAS )
   par += vdbl_par_first_is() - vdblLastParCDAS;
  return( par );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// "translate" a vector-of-string parameter index of the inner Solver
 /** Takes the index \p par of a vector-of-string parameter of the inner
  * Solver and returns the index that has to be passed to
  * LagrangianDualSolver to have that very same parameter set in the inner
  * Solver; see the comments to set_ComputeConfig() for details. */

 idx_type vstr_par_is( idx_type par ) const {
  if( par == Inf< idx_type >() )
   return( par );
  if( par >= vstrLastParCDAS )
   par += vstr_par_first_is() - vstrLastParCDAS;
  return( par );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// "translate" a int parameter index of the LagrangianDualSolver
 /** Takes the index \p par of an int parameter of the LagrangianDualSolver
  * that is actually meant for the inner Solver and returns the value that
  * it would have to be used to set directly in there; see the comments to
  * set_ComputeConfig() for details. */

 idx_type int_par_lds( idx_type par ) const {
  if( par == Inf< idx_type >() )
   return( par );
  if( par >= int_par_first_is() )
   par -= int_par_first_is() - intLastParCDAS;
  return( par );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// "translate" a double parameter index of the LagrangianDualSolver
 /** Takes the index \p par of a double parameter of the LagrangianDualSolver
  * that is actually meant for the inner Solver and returns the value that
  * it would have to be used to set directly in there; see the comments to
  * set_ComputeConfig() for details. */

 idx_type dbl_par_lds( idx_type par ) const {
  if( par == Inf< idx_type >() )
   return( par );
  if( par >= dbl_par_first_is() )
   par -= dbl_par_first_is() - dblLastParCDAS;
  return( par );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
/// "translate" a string parameter index of the LagrangianDualSolver
 /** Takes the index \p par of a string parameter of the LagrangianDualSolver
  * that is actually meant for the inner Solver and returns the value that
  * it would have to be used to set directly in there; see the comments to
  * set_ComputeConfig() for details. */

 idx_type str_par_lds( idx_type par ) const {
  if( par == Inf< idx_type >() )
   return( par );
  if( par >= str_par_first_is() )
   par -= str_par_first_is() - strLastParCDAS;
  return( par );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// "translate" a vector-of-int parameter index of the LagrangianDualSolver
 /** Takes the index \p par of a vector-of-int parameter of the
  * LagrangianDualSolver that is actually meant for the inner Solver and
  * returns the value that it would have to be used to set directly in there;
  * see the comments to set_ComputeConfig() for details. */

 idx_type vint_par_lds( idx_type par ) const {
  if( par == Inf< idx_type >() )
   return( par );
  if( par >= vint_par_first_is() )
   par -= vint_par_first_is() - vintLastParCDAS;
  return( par );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// translate a vector-of-double parameter index of the LagrangianDualSolver
 /** Takes the index \p par of a vector-of-double parameter of the
  * LagrangianDualSolver that is actually meant for the inner Solver and
  * returns the value that it would have to be used to set directly in there;
  * see the comments to set_ComputeConfig() for details. */

 idx_type vdbl_par_lds( idx_type par ) const {
  if( par == Inf< idx_type >() )
   return( par );
  if( par >= vdbl_par_first_is() )
   par -= vdbl_par_first_is() - vdblLastParCDAS;
  return( par );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// translate a vector-of-string parameter index of the LagrangianDualSolver
 /** Takes the index \p par of a vector-of-string parameter of the
  * LagrangianDualSolver that is actually meant for the inner Solver and
  * returns the value that it would have to be used to set directly in there;
  * see the comments to set_ComputeConfig() for details. */

 idx_type vstr_par_lds( idx_type par ) const {
  if( par == Inf< idx_type >() )
   return( par );
  if( par >= vstr_par_first_is() )
   par -= vstr_par_first_is() - vstrLastParCDAS;
  return( par );
  }

/*--------------------------------------------------------------------------*/
 /// set the whole set of parameters in one blow
 /** This method sets the whole set of parameters in one blow using a
  * ComputeConfig object.
  *
  * LagrangianDualSolver is, in some sense, no more than a wrapper of the
  * "true" CDASolver used to solve the Lagrangian Dual (except that this
  * wrapping is nontrivial). As such, it has comparatively few algorithmic
  * parameters, while the inner Solver may have many. It is therefore
  * advantageous to allow to set the algorithmic parameters of the inner
  * Solver to be directly set by the set_par() of LagrangianDualSolver.
  * 
  * This is done by "translating" all the indices of the parameters of the
  * inner Solver, apart from the standard ones that any CDASolver has, so
  * that they are > than the indices of LagrangianDualSolver parameters (of 
  * the same type). If necessary *_par_is() and *_par_lds() are provided to
  * translate an index of the inner Solver into one of LagrangianDualSolver
  * and vice-versa, respectively, but it is not necessary to use them
  * directly if the Configuration is made via set_ComputeConfig(), as the
  * translation is automatically done by the parameters setting / getting
  * methods. Basically
  *
  *     ALL PARAMETERS OF THE INNER Solver BEHAVE AS IF THEY WERE NATIVE
  *     PARAMETERS OF LagrangianDualSolver WHEN ACCESSED VIA THEIR STRING
  *     NAME
  *
  * Hence, to set the int parameter "intMyParam" of the iner Solver, it is
  * possible to just use
  *
  *     LDS->set_par( LDS->int_par_str2idx( "intMyParam" ) , value );
  *
  * as if one would be accessing the inner Solver directly; this allows all
  * the standard Configuration stuff to work unchanged. When using indices
  * to access parameters, instead, one has to do either
  *
  *     LDS->set_par( LDS->int_par_is( intMyParam ) , value );
  *
  * (assuming the enum value intMyParam to correspond to the string name
  * "intMyParam" as customary) or
  *
  *     LDS->get_inner_Solver()->set_par( intMyParam , value );
  *
  * In both cases one has to know that it is using a LagrangianDualSolver,
  * but this is not a big deal since using of an explicit index (intMyParam)
  * implies compile-time knowledge of the specific solver one is using (in
  * this case, a specific inner Solver inside a LagrangianDualSolver).
  *
  * However, this mechanism has a consequence:
  *
  *     THE PARAMETER INDICES CHANGE MEANING IF THE TYPE OF THE INNER Solver
  *     CHANGES
  *
  * which happens changing its classname ("str_LDSlv_ISName"). Hence, if one
  * wants to change the inner Solver and configure it, it should first do
  * the change and then set the parameters (which is logically required
  * anyway). This is why in set_ComputeConfig() first it is checked if
  * "str_LDSlv_ISName" changes, and only after this is acted upon the
  * standard ThinComputeInterface::set_ComputeConfig() is called to do the
  * bulk of the work.
  *
  * The same holds for the ComputeConfig of the inner Solver in the file
  * "str_LDSlv_ISCfg". If \p scfg is differential, "str_LDSlv_ISName" and
  * then "str_LDSlv_ISCfg" are acted upon first, wherever they are in \p
  * scfg, so that the ComputeConfig of the inner Solver is applied before
  * all the other parameters in \p scfg, and those among them that are
  * forwarded to the inner Solver override the values it gives. If \p scfg
  * is not differential, instead, the "factory reset" of all the parameters
  * that comes first re-creates the inner Solver of the default classname
  * (and empties "str_LDSlv_ISCfg" without applying anything); the inner
  * Solver of \p scfg and its ComputeConfig are then created and applied
  * when the string parameters are read, i.e., after the int and double
  * ones of \p scfg, which therefore reach the inner Solver of the default
  * classname and not the final one.
  *
  * However, set_ComputeConfig() also manages f_extra_Configuration. If not
  * nullptr, the field can contain any amongst
  *
  * - a BlockSolverConfig *
  *
  * - a BlockConfig *
  *
  * - a SimpleConfiguration< std::pair< Configuration * , Configuration * > >
  *   where .first is a BlockSolverConfig * and .second is a
  *   BlockConfig *
  *
  * If any of these are passed, they are apply()-ed to the automatically
  * constructed Lagrangian Dual Block at the moment it is built (which is
  * when set_Block() is called). Note that the structure of the Lagrangian
  * Dual Block is:
  *
  * - a LagrangianDualBlock having a linear Objective (a FRealObjective with
  *   a LinearFunction inside)
  *
  * - The LagrangianDualBlock has exactly as many sub-Block as the original
  *   Block, each of them being an AbstractBlock with the Lagrangian function
  *   of the corresponding sub-Block (a FRealObjective with a LagBFunction
  *   inside, the LagBFunction containing either the original sub-Block or
  *   ita R3B copy).
  *
  * Setting a BlockSolverConfig is a way to register Solver to each
  * sub-Block inside each LagBFunction, which is necessary for the
  * LagBFunction to be able to compute() itself and therefore likely
  * necessary for the inner Solver to work (unless it deals with
  * LagBFunction in specialised ways).
  *
  * Note that the BlockConfig and BlockSolverConfig become property of the
  * LagrangianDualSolver, that clear()-s them and uses them to properly
  * cleanup the Lagrangian Dual Block. If multiple calls to
  * set_ComputeConfig() occur before the LagrangianDualSolver is registered
  * to a Block, all the BlockSolverConfig / BlockConfig of all calls save
  * the last one are lost and have no effect (but at least are properly
  * deleted).
  *
  * This way of setting the Block*Config of the Lagrangian Dual Block takes
  * precedence over doing the same via the str_LDBlck_BCfg and
  * str_LDBlck_BSCfg parameters. */

 void set_ComputeConfig( const ComputeConfig * scfg = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// LagrangianDualSolver applies the constraints weights to the
 /// coefficients of the relaxed Constraint [see constraints_weight()]

 [[nodiscard]] bool handles_constraints_weight( void ) const override {
  return( true );
  }

/*--------------------------------------------------------------------------*/
 /// LagrangianDualSolver handles a change of the weights of a sub-Block,
 /// unless the sub-Block are copied
 /** The weight of the Objective of a component reaches its LagBFunction,
  * which computes its weights again [see LagBFunction]; that of its
  * Variable has the Lagrangian terms of the component written again [see
  * reweight_components()]. The copies of the sub-Block made with iBCopy do
  * not follow the original, hence a change is then refused. */

 [[nodiscard]] bool handles_weight_change( void ) const override {
  return( ! iBCopy );
  }

/*--------------------------------------------------------------------------*/
 /// set the ostream for the LagrangianDualSolver log
 /** The log goes to the inner Solver and, through their LagBFunction, to
  * the Solver of the sub-Blocks, also those that the BlockSolverConfig of a
  * LagBFunction registers only at its first compute() [see
  * LagBFunction::set_inner_log()]. */

 void set_log( std::ostream * log_stream = nullptr ) override {
  f_log = log_stream;
  InnerSolver->set_log( f_log );
  for( auto lbf : v_LBF )
   if( lbf )
    lbf->set_inner_log( f_log );
  }

/** @} ---------------------------------------------------------------------*/
/*---------------------- METHODS FOR EVENTS HANDLING -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Set event handlers
 *
 * Since LagrangianDualSolver basically only acts as a "front end" for the
 * "inner Solver" that actually solves the Lagrangian Dual, it does not
 * handle the events itself; rather, it passes them through to the "true"
 * Solver.
 *
 *  @{ */

 EventID set_event_handler( int type , EventHandler && event ) override {
  return( InnerSolver->set_event_handler( type , std::move( event ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void reset_event_handler( int type , EventID id ) override {
  InnerSolver->reset_event_handler( type , id );
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Solving the Lagrangian Dual of the given Block
 *  @{ */

 /// (try to) solve the Lagrangian Dual of the given Block
 /** The Modification issued by the Block since the last call are first
  * reflected in the Lagrangian Dual, then the inner Solver is called. A
  * change that is not supported is refused before anything is changed (see
  * the class comments): a relaxed constraint whose type (equality, <=, >=
  * or free) is not the one it had when its multiplier was created throws
  * std::logic_error, and a ranged dynamic constraint added since the last
  * call throws std::invalid_argument; in both cases the Block and this
  * Solver are left unlocked, the Lagrangian Dual is the one of the last
  * call, and the Modification are kept, so that each following call throws
  * again until the change is undone.
  *
  * The Block is locked for the whole call (by this Solver, unless whoever
  * called it owns it already and has given its id to this Solver), and
  * only the components are unlocked while the inner Solver runs, for their
  * LagBFunction to lock them [see ComponentUnlock]: unless the sub-Block are
  * copied, the components are meanwhile the sons of their LagBFunction and
  * have the Lagrangian costs, and another Solver of the Block, in another
  * thread, waits for the call to end rather than see them so.
  *
  * If the inner Solver stops for the iterations or for low precision, the
  * violation of the relaxed constraints at the convexified solution is
  * tried as a proof that the Block is empty [see get_dual_direction()],
  * which costs one more solve of each component with its costs at 0: if it
  * is one, kInfeasible is returned. */

 int compute( bool changedvars = true ) override;

/*--------------------------------------------------------------------------*/
 /// receives a Modification of the Block, or of a component
 /** Unless the sub-Block are copied, a component is the son of its
  * LagBFunction only while this Solver needs the Lagrangian Dual whole, i.e.,
  * within compute(), get_var_solution() and get_dual_solution(), and it is
  * given back to its original father otherwise [see hold_components()]. A
  * Modification that a component issues while it is given back reaches this
  * Solver through the original father, and not the LagBFunction, which would
  * translate it: it is kept aside and handed to the LagBFunction (or to
  * whoever holds the component, see v_held) when the component is taken
  * again. A NBModification of a sub-Block is not queued at all: it only
  * concerns that sub-Block, which its LagBFunction takes care of, and
  * queued it would empty the list, losing the changes to the relaxed
  * constraints issued before it. Any other Modification is queued as by the
  * base class. */

 void add_Modification( sp_Mod & mod ) override;

/*--------------------------------------------------------------------------*/
 /// the kinds of Modification the LagrangianDualSolver reads
 /** The abstract ones [see Solver::concerned_by()], those of the relaxed
  * constraints and of the Objective that the Lagrangian Dual follows, and
  * also the physical ones when the components are the sub-Block themselves
  * (see v_held): a physical Modification of a component given back to its
  * father is kept aside for its LagBFunction [see add_Modification()],
  * which reads them. When the components are copies, a Modification of
  * the original sub-Block is not read at all, and the physical ones of the
  * Block are not read either. */

 [[nodiscard]] Modification::ModConcern concerned_by( void ) const override {
  return( v_held.empty() ? Modification::eModAbst
	                 : Modification::eModAnything );
  }

/*--------------------------------------------------------------------------*/
 /// returns the "inner" CDASolver used to solve the Lagrangian Dual
 /** Returns a pointer to the "inner" CDASolver used to solve the Lagrangian
  * Dual. This should not be necessary since LagrangianDualSolver makes it
  * possible to do most of the useful operations (in particular Configuring
  * it) via the standard interface, but this is still provided for complete
  * generality. */

 CDASolver * get_inner_Solver( void ) { return( InnerSolver ); }

/** @} ---------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/
/** @name Accessing the found solutions (if any)
 *  @{ */

 double get_elapsed_time( void ) const override {
  return( InnerSolver->get_elapsed_time() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 long get_elapsed_iterations( void ) const override {
  return( InnerSolver->get_elapsed_iterations() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 long get_elapsed_calls( void ) const override {
  return( InnerSolver->get_elapsed_calls() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 /// a lower bound on the optimal value of the original problem
 /** That of the inner Solver, but after compute() has returned kInfeasible
  * or kUnbounded, when it is the infinity Solver.h asks for whatever the
  * inner Solver says [see proven_bound()]. */

 OFValue get_lb( void ) override {
  if( const auto pb = proven_bound( f_status ) ; ! std::isnan( pb ) )
   return( pb );
  return( InnerSolver->get_lb() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// an upper bound on the optimal value of the original problem
 /** As get_lb(). */

 OFValue get_ub( void ) override {
  if( const auto pb = proven_bound( f_status ) ; ! std::isnan( pb ) )
   return( pb );
  return( InnerSolver->get_ub() );
  }

/*--------------------------------------------------------------------------*/

 bool has_var_solution( void ) override {
  // after a failed compute() the inner Solver may still have a dual
  // solution, e.g., the multipliers of the master problem of a bundle, but
  // the linearizations the primal one is made of are missing for the
  // component whose evaluation failed
  if( ( f_status == kError ) || ( f_status == kBlockLocked ) )
   return( false );

  // the Modification of the components kept aside since then reach them
  // now [see hold_components()], as they would in get_var_solution(): they
  // may take away from the global pools some of the linearizations the
  // solution is made of, which the inner Solver then says
  ComponentHold hold( *this );
  ComponentUnlock unlocked( *this );
  try {
   return( InnerSolver->has_dual_solution() );
   }
  catch( ... ) {
   unlocked.relock();  // a component it cannot lock nests the exception
   throw;
   }
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 /** The dual solution of the Block is that of the relaxed Constraint, which
  * the inner Solver gives, and that of the Constraint inside each component,
  * which only the Solver of the component can give [see
  * get_dual_solution()]: a component whose Solver has none (say, a dynamic
  * programming, or a MILP) leaves its Constraint with whatever dual value
  * they had, which who reads them has to check.
  *
  * The dual solution is at the multipliers of the bound also after
  * kStopIter and kStopTime [see CDASolver::has_dual_solution()], since
  * get_dual_solution() solves again there a component whose last solve has
  * been at another point, whatever compute() has returned. That of an
  * "easy" component is that of the last master problem instead, unless its
  * classname() is in vstr_LDSl_LagrSol [see get_dual_solution()]. */

 bool has_dual_solution( void ) override {
  return( InnerSolver->has_var_solution() );
  }

/*--------------------------------------------------------------------------*/

 bool is_var_feasible( void ) override {
  return( InnerSolver->is_dual_feasible() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 bool is_dual_feasible( void ) override {
  return( InnerSolver->is_var_feasible() );
  }

/*--------------------------------------------------------------------------*/
 /// write the "current" solution
 /** Write the current solution in the Variable of the Block. This is the
  * solution of the "convexified" problem corresponding to the Lagrangian
  * Dual, and therefore the *dual* solution of the  Lagrangian Dual itself;
  * basically, this is the "important linearization" of the LagBFunction.
  *
  * Since LagrangianDualSolver hinges on the InnerSolver to actually solve
  * the Lagrangian Dual, it must first of all call get_dual_solution() to
  * retrieve the optimal dual solution there. This may require an
  * appropriate Configuration to be passed, which is handled via the
  * int_InnerS_WDualSCfg parameter, giving the index into the "cache of
  * Configuration" constructed via vstr_LDSl_Cfg; if the index provided in
  * this way is invalid (< 0, or larger than the number of Configuration
  * available in the cache), nullptr is used.
  *
  * Note that it is possible for each sub-Block to only generate "a part" of
  * the solution in case this is all the user wants and time/memory can be
  * saved by not dealing with the whole solution. This can be controlled via
  * the BlockConfiguration of each sub-Block, and therefore via the parameters
  * of LagrangianDualSolver that allow to set it. As a consequence, \p solc
  * does not control this aspect.
  *
  * However, \p solc can be used to control which of the sub-Block
  * actually have their solution computed, in case the user is not interested
  * in them all. If *solc is a SimpleConfiguration< std::vector< int > >,
  * it is supposed to be the vector of indices of sub-Block whose variable
  * solution needs be computed (ordered in increasing sense and without
  * replication); the solution of the i-th sub-Block is computed only if i
  * is found anywhere in solc->value.
  *
  * If *solc is a SimpleConfiguration< std::map< std::string ,
  * Configuration * > >, the "meta" format of Solver::get_var_solution(), the
  * sub-Block are chosen by class rather than by index: the solution of a
  * sub-Block is computed, whole, if and only if its classname(), or that of
  * a Block below it, is a key of solc->value [see has_selected()], and that
  * of all of them if the Block of this Solver is chosen, by its classname()
  * or by the key "*". This lets one configuration name the sub-Block whose
  * solution is needed for instances whose sub-Block are numbered
  * differently. The Configuration the classname() of a sub-Block is mapped
  * to (which can be nullptr, meaning all of it) is the one passed to
  * map_back_solution() if the sub-Block are copies, and it is not used
  * otherwise.
  *
  * If solc == nullptr, or any other Configuration, the variable solution is
  * constructed for all the sub-Block.
  *
  * The sub-Block whose classname() is in vstr_LDSl_LagrSol are given an
  * optimal solution of their Lagrangian subproblem at the multipliers of the
  * bound instead, found by the Solver of str_LagBF_BSCfg. Its Lagrangian cost
  * is the value of the component there, also if the Lagrangian Dual is not
  * solved exactly, which gives a subgradient of the bound with respect to
  * data that multiply the component, such as its number of copies. It may
  * well violate the relaxed constraints more than the "convexified" one.
  * To find it, the inner Solver writes the multipliers of the bound in the
  * Variable of the Lagrangian Dual [see CDASolver::get_var_solution()],
  * where they are left after the call, rather than the last trial point.
  *
  * The sub-Block is solved again if the last solve was elsewhere, if the
  * Solver may have moved on to other solutions (intMaxSol > 1), and at each
  * call if it is "easy".
  *
  * std::logic_error is thrown if the Solver has no feasible solution, or if
  * the rows of an "easy" sub-Block have the size Variable of the master
  * problem [see Block::set_size_variable()], since then it cannot be solved
  * alone; bit 3 of intDoEasy of the BundleSolver avoids the latter.
  *
  * Unless the sub-Block are copied, the components are taken by their
  * LagBFunction for the time of the call [see hold_components()], and the
  * Block is owned, if the caller does not own it, while their fathers are
  * changed: the call waits if another thread owns the Block. The same holds
  * for get_dual_solution(). As for any non-const method of a Solver, two
  * threads do not call them on the same LagrangianDualSolver at once [see
  * Solver::lock()]. */

 void get_var_solution( Configuration * solc = nullptr ) override {
  write_var_solution( solc , true );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// write the "current" dual solution
 /** Write the current dual solution in the dual values of the RowConstraint
  * of the Block.
  *
  * Since LagrangianDualSolver hinges on the InnerSolver to actually solve
  * the Lagrangian Dual, it must first of all call get_var_solution() to
  * retrieve the optimal var solution there, i.e., the Lagrangian
  * multipliers, which are a dual solution of the original Block since the
  * Lagrangian Dual is its dual. This may require
  * an appropriate Configuration to be passed, which is handled via the
  * int_InnerS_WVarSCfg parameter, giving the index into the "cache of
  * Configuration" constructed via vstr_LDSl_Cfg; if the index provided in
  * this way is invalid (< 0, or larger than the number of Configuration
  * available in the cache), nullptr is used. The same call writes the dual
  * solution of the sub-Block that the inner Solver handles as "easy"
  * components (say, those of a BundleSolver with intDoEasy != 0), which
  * no Solver of their own has computed, but only if the Configuration asks
  * for it [see int_InnerS_WVarSCfg]: with nullptr it does not, and then
  * the dual solution of an easy sub-Block cannot be written, hence
  *
  *     IF THE DUAL SOLUTION OF AN EASY SUB-Block IS ASKED FOR (BY ANY OF
  *     THE \p solc BELOW, nullptr INCLUDED) AND int_InnerS_WVarSCfg IS NOT
  *     A VALID INDEX, std::logic_error IS THROWN.
  *
  * These duals are those of the last master problem, i.e., at the last point
  * it has given, which is not that of the bound if the inner Solver has
  * stopped before the optimum: they give no subgradient of the bound with
  * respect to the data of the sub-Block, such as the size of a unit. For the
  * easy sub-Block whose classname() is in vstr_LDSl_LagrSol they are replaced
  * by those that the Solver of str_LagBF_BSCfg finds at the multipliers of
  * the bound, solving the sub-Block at each call; if it gives no dual
  * solution, those of the master problem are left, which the log says if
  * there is one [see set_log()].
  *
  * The dual solution is actually made by different "pieces":
  *
  * - the dual solution of the relaxed constraints in the father Block;
  *
  * - the dual solution of the constraints inside each individual sub-Block.
  *
  * The former is immediately available from the ColVariable of the Lagrangian
  * Dual, whereas the latter can be written in the sub-Block directly by the
  * Solver that is used to compute() the LagBFunction, provided this is a
  * CDASolver; then, if the sub-Block are a R3B copy, they must be map_back-ed
  * to the original sub-Block.
  *
  * The \p solc Configuration controls which of these pieces is written:
  *
  * - If \p solc is nullptr, then both the dual solution of the relaxed
  *   constraints in the father Block and that of all the sub-Block is
  *   written; the calls to get_dual_solution() of the Solver of the
  *   sub-Block happen with nullptr Configuration (meaning, all of it),
  *   while that of the easy sub-Block not in vstr_LDSl_LagrSol is the one
  *   written by the inner Solver, which requires int_InnerS_WVarSCfg [see
  *   above].
  *
  * - If \p solc is not nullptr, then it can be:
  *
  *   = a pointer to a SimpleConfiguration< std::map< std::string ,
  *     Configuration * > >, the "meta" format of Solver::get_var_solution().
  *     In this case the sub-Block are chosen by class rather than by index:
  *     the dual solution is written for those sub-Block whose classname() is
  *     a key of solc->f_value, the Configuration that the key is mapped to
  *     being passed as the argument to get_dual_solution() (which can be
  *     nullptr, meaning all of it), and for those with a Block below them
  *     whose classname() is a key, solc itself being passed, which the
  *     Solver of the sub-Block reads from there on; the other sub-Block are
  *     skipped. If the Block of this Solver is chosen, by its classname() or
  *     by the key "*", all of the dual solution is written. Otherwise the
  *     dual solution of the relaxed constraints in the father Block is
  *     written if and only if "relaxed" is a key of solc->f_value, in which
  *     case the
  *     Configuration it is mapped to is ignored; no Block has that
  *     classname(), which is not a class name by the naming convention of
  *     SMS++. That is, if one only wants the dual solution of the relaxed
  *     constraints and of the sub-Block of class C, then setting
  *     solc->f_value = { { "relaxed" , nullptr } , { "C" , nullptr } } does
  *     the job, and in a text file this is
  *
  *         SimpleConfiguration<std::map<std::string,Configuration*>>
  *         2   # the number of elements in the map
  *         relaxed  *
  *         C        *
  *
  *     This lets one configuration name the sub-Block whose dual solution is
  *     needed for instances whose sub-Block are numbered differently.
  *
  *   = a pointer to a SimpleConfiguration< std::vector< std::pair< int ,
  *     Configuration * > > >. In this case, the dual solution is only
  *     written for those sub-Block i for which solc->f_value[ h ].first == i
  *     for some h, in which case solc->f_value[ h ].second is passed as the
  *     argument to get_dual_solution() (which can be nullptr). However, the
  *     vector is also used to decide whether the dual solution of the relaxed
  *     constraints in the father Block is written: this happens if and only
  *     if there exist any h such that solc->f_value[ h ].first is invalid
  *     (i.e., either negative or >= get_number_nested_Blocks()), in which
  *     case the Configuration * is ignored. That is, if one only wants the
  *     dual solution of the relaxed constraints, then setting
  *     solc->f_value = { { -1 , nullptr } } does the job.
  *
  *   = a pointer to a SimpleConfiguration< std::vector< std::pair< int ,
  *     int > > >. In this case, the dual solution is only written for those
  *     sub-Block i for which solc->f_value[ h ].first == i for some h, in
  *     which case the argument to get_dual_solution() is the Configuration
  *     in position solc->f_value[ h ].second in the "global cache of
  *     Configuration" created using vstr_LDSl_Cfg. If
  *     solc->f_value[ h ].second is not a valid index in that vector (i.e.,
  *     it is negative or >= vstr_LDSl_Cfg.size()) then nullptr is used.
  *     However, the vector is also used to decide whether the dual solution
  *     of the relaxed constraints in the father Block is written: this
  *     happens if and only if there exist any h such that
  *     solc->f_value[ h ].first is invalid (i.e., either negative or >=
  *     get_number_nested_Blocks()), in which case solc->f_value[ h ].second
  *     is ignored. That is, if one only wants the dual solution of the
  *     relaxed constraints, then setting solc->f_value = { { -1 , 0 } }
  *     does the job.
  *
  *   = a pointer to a SimpleConfiguration< std::vector< Configuration * > >.
  *     In this case, the dual solution is only written for those sub-Block i
  *     with i < solc->f_value.size(), with solc->f_value[ i ] being passed as
  *     the argument to get_dual_solution() (which can be nullptr). However,
  *     the vector is also used to decide whether the dual solution of the
  *     relaxed constraints in the father Block is written: this happens if
  *     and only solc->f_value.size() > get_number_nested_Blocks().
  *
  *   = a pointer to a SimpleConfiguration< std::vector< int > >. In this
  *     case, the dual solution is only written for those sub-Block i with
  *     i < solc->f_value.size(), the argument to get_dual_solution() is the
  *     Configuration in position solc->f_value[ i ] in the "global cache of
  *     Configuration" created using vstr_LDSl_Cfg. If solc->f_value[ i ] is
  *     not a valid index in that vector (i.e., it is negative or >=
  *     vstr_LDSl_Cfg.size()) then nullptr is used. However, the
  *     vector is also used to decide whether the dual solution of the relaxed
  *     constraints in the father Block is written: this happens if and only
  *      solc->f_value.size() > get_number_nested_Blocks().
  *  
  * Note that in order to get the dual solution of the constraints inside a
  * specific sub-Block a CDASolver need be registered there and having been
  * used to compute() the LagBFunction. If there are no Solver registered to
  * the sub-Block, or the one that is used to compute() it (the first one)
  * is not a CDASolver, then the dual solution of the constraints inside that
  * specific sub-Bloc will not be written, and no warning will be issued. Also
  *
  *     IT IS ASSUMED THAT THE LAST TIME THE CDASolver HAS compute()-d THE
  *     SUB-Block IS WITH THE LAGRANGIAN COSTS CORRESPONDING TO THE OPTIMAL
  *     SOLUTION OF THE LAGRANGIAN DUAL.
  *
  * This is automatic if the InnerSolver reports as optimal value the one
  * computed in the very last iteration before it stops, which however may not
  * always be the case because the dual function is nondifferentiable. This
  * issue must be dealt with by properly instructing the InnerSolver to
  * re-compute the dual function in the point it reports as the optimal dual
  * solution in case this does not happen automatically.
  *
  * Note that if the sub-Block are copies, the dual solution will have to be
  * map_back-ed to the originals. For this
  *
  *     THE SAME Configuration IN solc->value[ i ] WILL BE PASSED TO
  *     map_back_solution(), AS THIS SHOULD REASONABLY IDENTIFY THE SAME
  *     SUBSET OF THE DUAL SOLUTION IT DOES IN get_dual_solution().
  *
  * In fact, the "solution Configuration" is the same for both variable and
  * dual solutions. */

 void get_dual_solution( Configuration * solc = nullptr ) override;

/*--------------------------------------------------------------------------*/
 /// true if compute() has found that the original problem is empty
 /** See get_dual_direction(), which may still find no direction. */

 bool has_dual_direction( void ) override {
  return( ( f_status == kInfeasible ) && InnerSolver->has_var_solution() );
  }

/*--------------------------------------------------------------------------*/
 /// writes multipliers that prove that the original problem is empty
 /** Any multipliers where the Lagrangian function with the costs at 0 is
  * positive (negative for a maximization problem) prove that no solution
  * satisfies the relaxed constraints, along with the duals of each sub-Block
  * for its Lagrangian subproblem there. They are, in this order,
  *
  * - the violation of the relaxed constraints at the convexified solution,
  *   which on an empty problem goes, if the inner Solver is a proximal
  *   bundle, to that of minimal norm, which is always a proof;
  *
  * - the multipliers at which the inner Solver has stopped, whose value is
  *   beyond that of any solution, but which also have to pay for the costs;
  *
  * scaled so that the largest is 1. The value has to be more than the
  * largest dblFAccSol of the Solver of the sub-Block times the sum of the
  * absolute values of its terms. The duals of the relaxed constraints are
  * written only if either is a proof, and has_dual_direction_value() says if
  * it is. Neither is when the inner Solver has found the Lagrangian Dual
  * unbounded in its master problem alone, as a BundleSolver with only "easy"
  * components does, or when a sub-Block refuses to have its costs changed,
  * or has sub-Block with costs and intPushCostToOwner == 0.
  *
  * \p dirc is what the Solver of each sub-Block is given for its duals. The
  * dual values of a sub-Block whose Solver has none are left as they are,
  * but get_dual_direction_value() counts it in all the same. */

 void get_dual_direction( Configuration * dirc = nullptr ) override;

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 bool has_dual_direction_value( void ) override {
  return( ! std::isnan( f_direction_value ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// the value of the Lagrangian function, with the costs at 0, there
 /** Always positive. CDASolver::get_dual_direction_value() need not be the
  * constant of the cut that the multipliers give, but here it is: it is
  * computed out of the solution of the Lagrangian subproblems, whether or not
  * their Solver has duals. */

 OFValue get_dual_direction_value( void ) override {
  return( f_direction_value );
  }

/*--------------------------------------------------------------------------*/

 bool new_var_solution( void ) override {
  return( InnerSolver->new_dual_solution() );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 bool new_dual_solution( void ) override {
  return( InnerSolver->new_var_solution() );
  }

/*--------------------------------------------------------------------------*/
/*
  void set_unbounded_threshold( const VarValue thr ) override { }

  bool has_var_direction( void ) override { return( true ); }

  void get_var_direction( Configuration *dirc = nullptr ) override {}

  virtual bool new_var_direction( void ) override { return( false ); }
  
  virtual bool new_dual_direction( void ) override{ return( false ); }
*/

/** @} ---------------------------------------------------------------------*/
/*-------------- METHODS FOR READING THE DATA OF THE Solver ----------------*/
/*--------------------------------------------------------------------------*/

/*
 virtual bool is_dual_exact( void ) const override { return( true ); }
*/
 
/*--------------------------------------------------------------------------*/
/*------------------- METHODS FOR HANDLING THE PARAMETERS ------------------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the parameters of the LagrangianDualSolver
 *
 * While LagrangianDualSolver itself has comparatively few parameters, it
 * allows to change via its standard parameter interface all the parameters
 * of the "inner Solver" used to actually solve the Lagrangian Dual. The
 * indices of these parameters are automatically translated (see *_par_is()
 * and the comments to set_ComputeConfig() for details) so that they can be
 * automatically set and queried as if they were "natural" parameters of
 * LagrangianDualSolver itself.
 * @{ */

 [[nodiscard]] idx_type get_num_int_par( void ) const override {
  return( int_par_is( InnerSolver->get_num_int_par() ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type get_num_dbl_par( void ) const override {
  return( dbl_par_is( InnerSolver->get_num_dbl_par() ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type get_num_str_par( void ) const override {
  return( str_par_is( InnerSolver->get_num_str_par() ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type get_num_vint_par( void ) const override {
  return( vint_par_is( InnerSolver->get_num_vint_par() ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type get_num_vdbl_par( void ) const override {
  return( vdbl_par_is( InnerSolver->get_num_vdbl_par() ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type get_num_vstr_par( void ) const override {
  return( vstr_par_is( InnerSolver->get_num_vstr_par() ) );
  }

/*--------------------------------------------------------------------------*/

 [[nodiscard]] int get_dflt_int_par( idx_type par ) const override {
  static const std::array dflt_int_par = {
    0 , // int_LDSlv_iBCopy
    1 , // int_LDSlv_NNMult
   -1 , // int_InnerS_WVarSCfg
   -1 , // int_InnerS_WDualSCfg
    1 , // intPushCostToOwner
    1 , // intSparseLagPairs (default on; sparse path is bit-equivalent
        //                   to dense and unlocks DoEasy=1 in LDS)
    0 , // intRecursive (default off: the children are the components)
    0 , // intPoolLog
   };

  if( ( par >= intLastParCDAS ) && ( par < intLastLDSlvPar ) )
   return( dflt_int_par[ par - intLastParCDAS ] );

  return( InnerSolver->get_dflt_int_par( int_par_lds( par ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 
 [[nodiscard]] double get_dflt_dbl_par( idx_type par ) const override {
  return( InnerSolver->get_dflt_dbl_par( dbl_par_lds( par ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 
 [[nodiscard]] const std::string & get_dflt_str_par( idx_type par ) const
  override {
  static const std::array< std::string , 7 > dflt_str_par = {
   "FakeCDASolver" ,  // str_LDSlv_ISName
   "" ,               // str_LDSlv_ISCfg
   "" ,               // str_LagBF_BCfg
   "" ,               // str_LagBF_BSCfg
   "" ,               // str_LDBlck_BCfg
   "" ,               // str_LDBlck_BSCfg
   ""                 // str_LagBF_CCfg
   };

  if( ( par >= strLastParCDAS ) && ( par < strLastLDSlvPar ) )
   return( dflt_str_par[ par - strLastParCDAS ] );

  return( InnerSolver->get_dflt_str_par( str_par_lds( par ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::vector< int > & get_dflt_vint_par( idx_type par )
  const override {
  static const std::vector< int > _empty;
  if( ( par == vint_LDSl_WBCfg ) || ( par == vint_LDSl_W2BCfg ) ||
      ( par == vint_LDSl_WBSCfg ) || ( par == vint_LDSl_W2BSCfg ) ||
      ( par == vintWhichPushCost ) )
   return( _empty );
  else
   return( InnerSolver->get_dflt_vint_par( vint_par_lds( par ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::vector< double > & get_dflt_vdbl_par( idx_type par )
  const override {
  return( InnerSolver->get_dflt_vdbl_par( vdbl_par_lds( par ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::vector< std::string > & get_dflt_vstr_par(
					     idx_type par ) const override {
  static const std::vector< std::string > _empty;
  if( ( par == vstr_LDSl_Cfg ) || ( par == vstr_LDSl_LagrSol ) )
   return( _empty );
  else
  return( InnerSolver->get_dflt_vstr_par( vstr_par_lds( par ) ) );
  }

/*--------------------------------------------------------------------------*/
 
 [[nodiscard]] int get_int_par( idx_type par ) const override {
  switch( par ) {
   case( int_LDSlv_iBCopy ):     return( iBCopy );
   case( int_LDSlv_NNMult ):     return( NNMult );
   case( int_InnerS_WVarSCfg ):  return( WVarSCfg );
   case( int_InnerS_WDualSCfg ): return( WDualSCfg );
   case( intPushCostToOwner ):   return( PushCostToOwner );
   case( intSparseLagPairs ):    return( SparseLagPairs );
   case( intRecursive ):         return( Recursive );
   case( intPoolLog ):           return( PoolLog );
   }

  return( InnerSolver->get_int_par( int_par_lds( par ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 
 [[nodiscard]] double get_dbl_par( idx_type par ) const override {
  return( InnerSolver->get_dbl_par( dbl_par_lds( par ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & get_str_par( idx_type par )
  const override {
  if( par == Solver::strLogFileName )
   return( Solver::get_str_par( par ) );
  switch( par ) {
   case( str_LDSlv_ISName ): return( ISName );
   case( str_LDSlv_ISCfg ):  return( ISCfg );
   case( str_LagBF_BCfg ):   return( LagBF_BCfg );
   case( str_LagBF_BSCfg ):  return( LagBF_BSCfg );
   case( str_LDBlck_BCfg ):  return( LDBlck_BCfg );
   case( str_LDBlck_BSCfg ): return( LDBlck_BSCfg );
   case( str_LagBF_CCfg ):   return( LagBF_CCfg );
   }

  return( InnerSolver->get_str_par( str_par_lds( par ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::vector< int > & get_vint_par( idx_type par )
  const override {
  switch( par ) {
   case( vint_LDSl_WBCfg ):   return( WBCfg );
   case( vint_LDSl_W2BCfg ):  return( W2BCfg );
   case( vint_LDSl_WBSCfg ):  return( WBSCfg );
   case( vint_LDSl_W2BSCfg ): return( W2BSCfg );
   case( vintWhichPushCost ): return( WhichPushCost );
   }

  return( InnerSolver->get_vint_par( vint_par_lds( par ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::vector< double > & get_vdbl_par( idx_type par )
  const override {
  return( InnerSolver->get_vdbl_par( vdbl_par_lds( par ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::vector< std::string > & get_vstr_par( idx_type par )
  const override  {
  if( par == vstr_LDSl_Cfg )
   return( FCfg );
  if( par == vstr_LDSl_LagrSol )
   return( LagrSol );

  return( InnerSolver->get_vstr_par( vstr_par_lds( par ) ) );
  }

/*--------------------------------------------------------------------------*/

 [[nodiscard]] idx_type int_par_str2idx( const std::string & name )
  const override {
  static const std::map< std::string , idx_type > int_pars_map = {
   { "int_LDSlv_iBCopy"     , int_LDSlv_iBCopy } ,
   { "int_LDSlv_NNMult"     , int_LDSlv_NNMult } ,
   { "int_InnerS_WVarSCfg"  , int_InnerS_WVarSCfg } ,
   { "int_InnerS_WDualSCfg" , int_InnerS_WDualSCfg } ,
   { "intPushCostToOwner"   , intPushCostToOwner } ,
   { "intSparseLagPairs"    , intSparseLagPairs } ,
   { "intRecursive"         , intRecursive } ,
   { "intPoolLog"           , intPoolLog }
   };

  const auto it = int_pars_map.find( name );
  if( it != int_pars_map.end() )
   return( it->second );

  return( int_par_is( InnerSolver->int_par_str2idx( name ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type dbl_par_str2idx( const std::string & name )
  const override {
  return( dbl_par_is( InnerSolver->dbl_par_str2idx( name ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type str_par_str2idx( const std::string & name )
  const override {
  static const std::map< std::string , idx_type > str_pars_map = {
   { "str_LDSlv_ISName" , LagrangianDualSolver::str_LDSlv_ISName } ,
   { "str_LDSlv_ISCfg"  , LagrangianDualSolver::str_LDSlv_ISCfg } ,
   { "str_LagBF_BCfg"   , LagrangianDualSolver::str_LagBF_BCfg } ,
   { "str_LagBF_BSCfg"  , LagrangianDualSolver::str_LagBF_BSCfg } ,
   { "str_LDBlck_BCfg"  , LagrangianDualSolver::str_LDBlck_BCfg } ,
   { "str_LDBlck_BSCfg" , LagrangianDualSolver::str_LDBlck_BSCfg } ,
   { "str_LagBF_CCfg"   , LagrangianDualSolver::str_LagBF_CCfg }
   };

  const auto it = str_pars_map.find( name );
  if( it != str_pars_map.end() )
   return( it->second );

  return( str_par_is( InnerSolver->str_par_str2idx( name ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type vint_par_str2idx( const std::string & name )
  const override {
  static const std::map< std::string , idx_type > vint_pars_map = {
   { "vint_LDSl_WBCfg"   , vint_LDSl_WBCfg } ,
   { "vint_LDSl_W2BCfg"  , vint_LDSl_W2BCfg } ,
   { "vint_LDSl_WBSCfg"  , vint_LDSl_WBSCfg } ,
   { "vint_LDSl_W2BSCfg" , vint_LDSl_W2BSCfg } ,
   { "vintWhichPushCost" , vintWhichPushCost }
   };

  const auto it = vint_pars_map.find( name );
  if( it != vint_pars_map.end() )
   return( it->second );

  return( vint_par_is( InnerSolver->vint_par_str2idx( name ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type vdbl_par_str2idx( const std::string & name )
  const override {
  return( vdbl_par_is( InnerSolver->vdbl_par_str2idx( name ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] idx_type vstr_par_str2idx( const std::string & name )
  const override {
  if( name == "vstr_LDSl_Cfg" )
   return( vstr_LDSl_Cfg );
  if( name == "vstr_LDSl_LagrSol" )
   return( vstr_LDSl_LagrSol );

  return( vstr_par_is( InnerSolver->vstr_par_str2idx( name ) ) );
  }

/*--------------------------------------------------------------------------*/

 [[nodiscard]] const std::string & int_par_idx2str( idx_type idx )
  const override {
  static const std::array< std::string , 8 > int_pars_str = {
   "int_LDSlv_iBCopy" , "int_LDSlv_NNMult" , "int_InnerS_WVarSCfg" ,
   "int_InnerS_WDualSCfg" , "intPushCostToOwner" , "intSparseLagPairs" ,
   "intRecursive" , "intPoolLog" };

  if( ( idx >= intLastParCDAS ) && ( idx < intLastLDSlvPar ) )
   return( int_pars_str[ idx - intLastParCDAS ] );

  return( InnerSolver->int_par_idx2str( int_par_lds( idx ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & dbl_par_idx2str( idx_type idx )
  const override {
  return( InnerSolver->dbl_par_idx2str( dbl_par_lds( idx ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & str_par_idx2str( idx_type idx )
  const override {
  static const std::array< std::string , 7 > str_pars_str = {
   "str_LDSlv_ISName" , "str_LDSlv_ISCfg" , "str_LagBF_BCfg" ,
   "str_LagBF_BSCfg" , "str_LDBlck_BCfg" , "str_LDBlck_BSCfg" ,
   "str_LagBF_CCfg" };

  if( ( idx >= strLastParCDAS ) && ( idx < strLastLDSlvPar ) )
   return( str_pars_str[ idx - strLastParCDAS ] );

  return( InnerSolver->str_par_idx2str( str_par_lds( idx ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & vint_par_idx2str( idx_type idx )
  const override {
  static const std::array< std::string , 5 > vint_pars_str = {
   "vint_LDSl_WBCfg"  , "vint_LDSl_W2BCfg" ,
   "vint_LDSl_WBSCfg" , "vint_LDSl_W2BSCfg" , "vintWhichPushCost" };

  if( ( idx >= vintLastParCDAS ) && ( idx < vintLastLDSlvPar ) )
   return( vint_pars_str[ idx - vintLastParCDAS ] );

  return( InnerSolver->vint_par_idx2str( vint_par_lds( idx ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & vdbl_par_idx2str( idx_type idx )
  const override {
  return( InnerSolver->vdbl_par_idx2str( vdbl_par_lds( idx ) ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 [[nodiscard]] const std::string & vstr_par_idx2str( idx_type idx )
  const override {
  static const std::string _vstr_LDSl_Cfg = "vstr_LDSl_Cfg";
  static const std::string _vstr_LDSl_LagrSol = "vstr_LDSl_LagrSol";
  if( idx == vstr_LDSl_Cfg )
   return( _vstr_LDSl_Cfg );
  if( idx == vstr_LDSl_LagrSol )
   return( _vstr_LDSl_LagrSol );

  return( InnerSolver->vstr_par_idx2str( vstr_par_lds( idx ) ) );
  }

/** @} ---------------------------------------------------------------------*/
/*------- METHODS FOR HANDLING THE State OF THE LagrangianDualSolver -------*/
/*--------------------------------------------------------------------------*/
/** @name Handling the State of the LagrangianDualSolver
 *  @{ */

/*--------------------------------------------------------------------------*/
 /// returns the current "internal state" of the inner Solver
 /** If this LagrangianDualSolver has an inner Solver, then it simply
  * returns the State of the inner Solver. Otherwise, it returns nullptr. */

 State * get_State( void ) const override {
  if( InnerSolver )
   return( InnerSolver->get_State() );
  return( nullptr );
  }

/*--------------------------------------------------------------------------*/
 /// sets the current "internal state" of the inner Solver
 /** If this LagrangianDualSolver has an inner Solver, then this
  * method sets the State of the inner Solver by simply calling
  * put_State() of the inner Solver and passing the given State
  * on. Otherwise, it does nothing. */

 void put_State( const State & state ) override {
  if( InnerSolver )
   InnerSolver->put_State( state );
  }

/*--------------------------------------------------------------------------*/
 /// sets the current "internal state" of the iiner Solver
 /** If this LagrangianDualSolver has an inner Solver, then this
  * method sets the State of the inner Solver by simply calling
  * put_State() of the inner Solver and passing the given State
  * on. Otherwise, it does nothing. */

 void put_State( State && state ) override {
  if( InnerSolver )
   InnerSolver->put_State( std::move( state ) );
  }

/** @} ---------------------------------------------------------------------*/
/*--------------------- PROTECTED PART OF THE CLASS ------------------------*/
/*--------------------------------------------------------------------------*/

 protected:

/*--------------------------------------------------------------------------*/
/*--------------------------- PROTECTED TYPES ------------------------------*/
/*--------------------------------------------------------------------------*/
 /// owns the components for the lifetime of the object
 /** Owns for \p id, for the lifetime of the object, \p root, which includes
  * the components \p comp, unless \p id owns it already; Block::lock() waits
  * for an owner in another thread, and refuses only when \p root, or one of
  * its sub-Block, is owned by another entity in this very thread, which
  * therefore cannot be changing it now: then each component is owned in turn,
  * unless \p id or another entity in this thread owns it already, waiting for
  * one of them while holding those before it, as Block::lock() does too. The
  * components are in the order of a pre-visit of the sub-Block of \p root [see
  * decompose()]; this cannot deadlock if they form a tree under \p root and no
  * other father takes them in another order, as then every sweep of
  * Block::lock() takes them in that order. A component with several fathers
  * (one that a MasterProblemBlock or a LagBFunction also lists, in an order of
  * its own) leaves no order common to all the sweeps; claim_components() keeps
  * another LagrangianDualSolver off the same components, not off components
  * that overlap without being equal, and the general case is that of the Block
  * with several fathers. A component that Block::lock() refuses because
  * this thread read-locks it, and possibly readers of other threads with
  * it, is not written: the constructor throws std::logic_error, having
  * released what it took. */

 class ComponentsLock {
  public:
  ComponentsLock( Block * root , const std::vector< Block * > & comp ,
                  void * id ) : f_id( id ) {
   if( root->is_owned_by( id ) )
    return;
   if( root->lock( id ) ) {
    f_locked.push_back( root );
    return;
    }
   for( auto c : comp ) {
    if( c->is_owned_by( id ) )
     continue;
    if( c->lock( id ) ) {
     f_locked.push_back( c );
     continue;
     }
    // refused: either an entity of this thread owns c (or a sub-Block of
    // it), and then it is not running now, or this thread read-locks it,
    // and then readers of other threads may be reading it as well
    if( c->read_lock() ) {
     c->read_unlock();
     release();
     throw( std::logic_error( "LagrangianDualSolver::ComponentsLock: a "
			      "component is read-locked by this thread" ) );
     }
    }
   }
  ~ComponentsLock() { release(); }
  ComponentsLock( const ComponentsLock & ) = delete;
  ComponentsLock & operator=( const ComponentsLock & ) = delete;
  private:
  void release( void ) {
   for( auto b : f_locked )
    b->unlock( f_id );
   f_locked.clear();
   }
  void * f_id;
  std::vector< Block * > f_locked;
  };

/*--------------------------------------------------------------------------*/
/** Small private "copy" of AbstractBlock, for the Block representing the
 * Lagrangian Dual that LagrangianDualSolver constructs.
 *
 * This does almost eactly everything that AbstractBlock does, save for a
 * minor detail: in add_Modifiation(), if the Modification is sent to a
 * channel that is not defined, no exception is raised (as Block does) but
 * the Modification is simply reverted to the default channel.
 *
 * The reason for this is the "eviction mode" in which sub-Block are "stolen"
 * from the original Block that LagrangianDualSolver is registered to. In
 * this case, an issue can occur if a channel is opened in that Block, and
 * a Modification from a sub-Block is sent to the channel: since LagBFunction
 * keeps the channel information, the Modification arrives to the Lagrangian
 * Dual Block on a channel that it does not "know", causing the exception to
 * be raised.
 */
 
 class LagrangianDualBlock : public AbstractBlock {

 public:

  explicit LagrangianDualBlock( Block * father = nullptr ) :
           AbstractBlock( father ) {}

  ~LagrangianDualBlock() override {};

  void add_Modification( sp_Mod mod , ChnlName chnl ) override;
  };


/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

 /// the optimal value of the original problem that status \p st proves
 /** + INF for a minimization problem and - INF for a maximization one if
  * \p st is kInfeasible, the opposite if it is kUnbounded, NaN otherwise:
  * both bounds are then that value [see Solver::get_lb()]. */

 OFValue proven_bound( int st ) const {
  if( ( st != kInfeasible ) && ( st != kUnbounded ) )
   return( std::numeric_limits< OFValue >::quiet_NaN() );
  return( ( ( st == kInfeasible ) != f_max ) ? Inf< OFValue >()
                                             : - Inf< OFValue >() );
  }

/*--------------------------------------------------------------------------*/

 /// the conditional bound of the Lagrangian Dual Block
 /** If \p on, sets the conditional bound of LagrDual to box_bound();
  * otherwise (say, for a dual whose objective is not that of (B), as in the
  * penalized iterations of PrimalProximalHeur) removes it. The Lagrangian
  * Dual of a minimization problem is a maximization one, whose value this
  * bounds from above if (B) is not empty, and conversely; the inner Solver
  * that proves the Lagrangian Dual beyond it then proves (B) empty. */

 void set_conditional_bound( bool on ) {
  if( ! LagrDual )
   return;
  if( f_max )
   LagrDual->set_valid_lower_bound( on ? box_bound() : - Inf< double >() ,
				    true );
  else
   LagrDual->set_valid_upper_bound( on ? box_bound() : Inf< double >() ,
				    true );
  }

/*--------------------------------------------------------------------------*/
 /// the value of (B) without the relaxed Constraint, with the other sense
 /** The sum over the sub-Blocks of the optimal value of their Objective with
  * the sense opposite to that of (B), only on the box of their variables (a
  * BoxSolver ignores the other Constraint, and takes the fixed variables at
  * their value), plus the constant term of the Objective of the relaxed
  * Blocks (relaxed_constant()), which is in the value of (B) and in that of
  * the Lagrangian Dual alike. If (B) is not empty, its optimal value is no
  * larger than this for a minimization problem (no smaller for a
  * maximization one), and so is that of the Lagrangian Dual, so that a
  * Lagrangian Dual proven beyond it proves (B) empty. It is + infinity for
  * a minimization problem (- infinity for a maximization one) if some
  * sub-Block is not bounded on its box, and when the sub-Blocks are copied
  * (int_LDSlv_iBCopy), whose Objective is then not that of (B). */

 double box_bound( void );

/*--------------------------------------------------------------------------*/
 /// gives the inner Solver the ComputeConfig in the file ISCfg, if any
 /** Does nothing if ISCfg is empty; throws std::invalid_argument if the
  * file cannot be read or does not hold a ComputeConfig, since a
  * ComputeConfig that is not applied would leave the inner Solver with
  * its default parameters, and nothing would tell. */

 void apply_inner_ComputeConfig( void );

/*--------------------------------------------------------------------------*/

 /// attaches the inner Solver to the Lagrangian Dual
 /** Nothing is done before the Lagrangian Dual is formed; set_Block() calls
  * this last, when the ComputeConfig of this Solver, and with it all the
  * parameters of the inner Solver, has been set (BlockSolverConfig sets it
  * before registering the Solver): a parameter that the inner Solver reads
  * only when it is attached, as BundleSolver does with vintNoEasy and
  * vstrNoEasy, is therefore there by then. */

 void register_inner_Solver( void ) {
  if( ! LagrDual )
   return;

  InnerSolver->set_id( this );
  // forward the exclusion list verbatim: any sub-Block this Solver was
  // told to skip is, by construction, a sub-Block of LagrDual or of one
  // of its descendants, so the inner Solver needs to skip it as well
  if( ! get_excluded_blocks().empty() )
   InnerSolver->set_excluded_blocks( & get_excluded_blocks() );
  LagrDual->register_Solver( InnerSolver );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void unregister_inner_Solver( void ) {
  if( InnerSolver && LagrDual ) {
   InnerSolver->set_id();
   LagrDual->unregister_Solver( InnerSolver );
   }
  }

/*--------------------------------------------------------------------------*/

 void clear_LD_BlockSolverConfig( bool keepcfg = false );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void clear_LD_BlockConfig( bool keepcfg = false );

/*--------------------------------------------------------------------------*/

 void clear_inner_BlockSolverConfig( void );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/

 void clear_inner_BlockConfig( void );

/*--------------------------------------------------------------------------*/
 /** Returns the index as active variable of the LagBFunction of the given
  * FRowConstraint, be it static or dynamic.
  *
  * @param con a pointer to a FRowConstraint
  * @return the corresponding index as active variable, Int< Index >() if
  *         \p con does not correspond to any FRowConstraint */

 Index index_of_constraint( const FRowConstraint * con ) {
  auto i = index_of_static_constraint( con );
  if( i < Inf< Index >() )
   return( i );

  return( index_of_dynamic_constraint( con ) );
  }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /** Returns the index as active variable of the LagBFunction of the given
  * static FRowConstraint.
  *
  * @param con a pointer to a FRowConstraint
  * @return the corresponding index as active variable, Int< Index >() if
  *         \p con does not correspond to any static FRowConstraint */

 Index index_of_static_constraint( const FRowConstraint * con );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /** Returns the index as active variable of the LagBFunction of the given
  * dynamic FRowConstraint.
  *
  * @param con a pointer to a FRowConstraint
  * @return the corresponding index as active variable, Int< Index >() if
  *         \p con does not correspond to any dynamic FRowConstraint */

 Index index_of_dynamic_constraint( const FRowConstraint * con );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /** Returns the (pointer to) FRowConstraint corresponding to a the active
  * variable of the LagBFunction with the given index, be it static or
  * dynamic.
  *
  * @param i the index of an active variable of the LagBFunction
  * @return a pointer to the corresponding FRowConstraint
  * @throws std::invalid_argument if \p i doesn't correspond to a constraint
  */
 
FRowConstraint * constraint_with_index( Index i ) {
 #ifdef NDEBUG
  if( i >= NumVar )
   throw( std::invalid_argument(
		     "LagrangianDualSolver::invalid index of constraint" ) );
 #endif

 if( i < static_cons )
  return( static_constraint_with_index( i ) );

 return( dynamic_constraint_with_index( i ) );
 }

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /** Returns the (pointer to the) static FRowConstraint corresponding to the
  * active variable of the LagBFunction with the given index.
  *
  * @param i the index of an active variable of the LagBFunction
  * @return a pointer to the corresponding FRowConstraint
  * @throws std::invalid_argument if \p i doesn't correspond to a constraint
  */

 FRowConstraint * static_constraint_with_index( Index i );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /** Returns the (pointer to the) static FRowConstraint corresponding to the
  * active variable of the LagBFunction with the given index.
  *
  * @param i the index of an active variable of the LagBFunction
  * @return a pointer to the corresponding FRowConstraint
  * @throws std::invalid_argument if \p i doesn't correspond to a constraint
  */

 FRowConstraint * dynamic_constraint_with_index( Index i ) {
  return( idx_to_dcon[ i - static_cons ] );
  }

/*--------------------------------------------------------------------------*/
 // return the index of the given sub-Block

 /// maps the Variable of the original components to those of their copies
 /** Fills f_copy_var by walking each original component and its copy in
  * parallel, the static and then the dynamic Variable groups of each Block,
  * recursively in its sub-Block; a copy whose Variable are not laid out as
  * those of its original makes it throw, since then no Variable of the copy
  * can be said to be the one of the original. */

 void map_copy_variables( void );

/*--------------------------------------------------------------------------*/
 /// the Variable that stands for var in the Lagrangian terms
 /** Returns the Variable of the copy that corresponds to var if the sub-Block
  * are copied [see f_copy_var], var itself otherwise. */

 ColVariable * term_variable( ColVariable * var ) const {
  if( f_copy_var.empty() )
   return( var );
  auto it = f_copy_var.find( var );
  if( it == f_copy_var.end() )
   throw( std::invalid_argument(
	  "LagrangianDualSolver: Variable belonging to no copied sub-Block" ) );
  return( it->second );
  }

/*--------------------------------------------------------------------------*/

 Index Block2Index( Block * blck ) {
  // a component knows its index, also when its father is not the Lagrangian
  // Dual, e.g., an easy component in the master of the inner Solver
  if( ! f_comp_index.empty() ) {
   const auto i = component_of( blck );
   if( i < f_nsb )
    return( i );
   }

  for( ;; ) {
   if( auto lbf = dynamic_cast< LagBFunction * >( blck ) ) {
    blck = lbf->get_Observer()->get_Block();
    continue;
    }
   auto fb = blck->get_f_Block();
   if( fb == LagrDual ) {
    auto it = std::lower_bound( blck_to_idx.begin() , blck_to_idx.end() ,
				blck_int( static_cast< AbstractBlock * >(
							      blck ) , 0 ) ,
				[]( const auto & a , const auto & b ) {
				 return( a.first < b.first ); } );
    return( it->second );
    }
   blck = fb;
   if( ! blck )
    throw( std::invalid_argument(
	        "LagrangianDualSolver: Variable belonging to wrong Block" ) );
   }
  }

/*--------------------------------------------------------------------------*/
/* If NNMult == true, the Lagrangian multipliers of inequality constraints
 * are all constructed as to be non-negative. This means that:
 *
 * - for a maximization original problem (f_max == true) a >= constraint
 *   is passed as it is in the Lagrangian term, while a <= need be changed
 *   sign (both all the coefficients and the RHS/LHS)
 *
 * - for a minimization original problem (f_max == false) a <= constraint
 *   is passed as it is in the Lagrangian term, while a >= need be changed
 *   sign (both all the coefficients and the RHS/LHS) */

 bool to_be_reversed( const FRowConstraint & con );

/*--------------------------------------------------------------------------*/
/* The Lagrangian multiplier corresponding to the current dual of the
 * FRowConstraint con, i.e., the dual changed sign if con is reversed [see
 * to_be_reversed()]: the inverse of what get_dual_solution() does, so that
 * the duals it writes are read back as the same multipliers. */

 double dual2mult( const FRowConstraint & con );

/*--------------------------------------------------------------------------*/
 /* Does get_var_solution(). If \p lagr is false vstr_LDSl_LagrSol is ignored
 * and every sub-Block is given the solution of the "convexified" problem,
 * which is what the derived classes that recover a solution start from. */

 void write_var_solution( Configuration * solc , bool lagr );

/*--------------------------------------------------------------------------*/
/* Writes the current Lagrangian multipliers, i.e., the values the Variable
 * of the Lagrangian Dual hold (the last point the inner Solver has written
 * there), as the duals of the relaxed FRowConstraint, changed sign if they
 * are reversed [see to_be_reversed()]: the last part of get_dual_solution(),
 * which solves nothing and asks the inner Solver for nothing. */

 void write_relaxed_duals( void );

/*--------------------------------------------------------------------------*/
/** The sum of the constant terms of the Objective of the Block whose
 * constraints are relaxed [see v_relaxed], which have no Variable: it is the
 * constant term of the Lagrangian function, hence of the Objective of the
 * Lagrangian Dual. */

 double relaxed_constant( void ) const;

/*--------------------------------------------------------------------------*/
/** The weight by which the Objective of the component v_component[ i ]
 * enters that of f_Block: its own weight times v_component_w[ i ], the
 * weight of the Block above it. While the components are held the former
 * already comprises the latter [see weigh_components()], unless they are
 * copied, in which case the copies are weighted and the originals not. */

 double component_weight( Index i ) const {
  const double w = v_component[ i ]->get_objective_weight();
  return( ( ( ! iBCopy ) && f_held ) ? w : w * v_component_w[ i ] );
  }

/*--------------------------------------------------------------------------*/
/** The type of a relaxed FRowConstraint, as its Lagrangian multiplier and
 * Lagrangian term see it: free (both sides infinite, or relaxed, hence no
 * Lagrangian term and a zero coefficient), an equality, a <= or a >= one,
 * or ranged (two different finite sides, or an empty row), which is not
 * supported. The type of each relaxed constraint is recorded when its
 * multiplier is created [see v_row_kind], and a change of its sides is only
 * handled if it leaves the type as it is. */

 enum row_kind_type : unsigned char {
  eFreeRow = 0 , eEqualityRow , eLessRow , eGreaterRow , eRangedRow };

 /// the row_kind_type of the relaxed FRowConstraint con
 static row_kind_type row_kind( const FRowConstraint & con );

/*--------------------------------------------------------------------------*/
/* The coefficient of the Lagrangian multiplier lvar of the relaxed
 * FRowConstraint con in the Objective of the Lagrangian Dual, the sign
 * constraint of lvar being set meanwhile; throws std::invalid_argument if
 * con is ranged. */

 double constr2val( const FRowConstraint & con , ColVariable & lvar );

/*--------------------------------------------------------------------------*/

 void split_constraint( const FRowConstraint & con ,
			std::vector< LinearFunction::v_coeff_pair > & split );

/*--------------------------------------------------------------------------*/
 /// the weight of the coefficients of \p var in a Constraint of \p cblock
 /** Returns the product of the constraints weights [see
  * Block::get_constraints_weight( const Block * )] from the Block of \p
  * var up to the closest Block that also contains \p cblock, the latter
  * excluded, in the tree as it is before the decomposition: a component
  * goes up to its father of then [see v_father], and not to the
  * LagBFunction that holds it. It multiplies the coefficients that the
  * relaxed Constraint give to the Lagrangian terms of the components. */

 double constraints_weight( const Variable * var ,
                            const Block * cblock ) const;

/*--------------------------------------------------------------------------*/
 /// the weights of the sub-Block of \p from given to those of \p copy
 /** Gives each sub-Block of \p copy, at any depth, the weight of the
  * Objective and the constraints weight of the sub-Block of \p from in the
  * same position [see Block::set_objective_weight() and
  * Block::set_constraints_weight()], which get_R3_Block() does not carry and
  * AbstractBlock::mirror() does; the two weights, when equal, are set
  * together [see Block::set_weight()]. It is called once the abstract
  * Variable of \p copy are generated, since some sub-Block may only appear
  * then. No Modification is issued, since no Solver is registered to \p
  * copy yet. If \p copy has not as many sub-Block as \p from somewhere in
  * the tree, std::invalid_argument is thrown when a sub-Block of \p from
  * there, or below, has a weight other than 1, which \p copy could not
  * carry. The weights of \p from itself are not given. */

 static void copy_weights( const Block * from , Block * copy ) {
  const auto n = from->get_number_nested_Blocks();
  if( copy->get_number_nested_Blocks() != n ) {
   if( has_weights( from ) )
    throw( std::invalid_argument( "LagrangianDualSolver::copy_weights: the "
     "copy of the Block [see Block::get_R3_Block()] has not its sub-Block, "
     "some of which have a weight other than 1" ) );
   return;
   }
  for( Index i = 0 ; i < n ; ++i ) {
   const auto f = from->get_nested_Block( i );
   const auto c = copy->get_nested_Block( i );
   const double wo = f->get_objective_weight();
   const double wc = f->get_constraints_weight();
   if( wo == wc )
    c->set_weight( wo , eNoMod );
   else {
    c->set_objective_weight( wo , eNoMod );
    c->set_constraints_weight( wc , eNoMod );
    }
   copy_weights( f , c );
   }
  }

/*--------------------------------------------------------------------------*/
 /// whether a sub-Block of \p b, at any depth, has a weight other than 1

 static bool has_weights( const Block * b ) {
  for( Index i = 0 ; i < b->get_number_nested_Blocks() ; ++i ) {
   const auto f = b->get_nested_Block( i );
   if( ( f->get_objective_weight() != 1 ) ||
       ( f->get_constraints_weight() != 1 ) || has_weights( f ) )
    return( true );
   }
  return( false );
  }

/*--------------------------------------------------------------------------*/

 void set_PushCostToOwner( void );

/*--------------------------------------------------------------------------*/
/*---------------------------- PROTECTED FIELDS  ---------------------------*/
/*--------------------------------------------------------------------------*/

 // algorithmic parameters- - - - - - - - - - - - - - - - - - - - - - - - - -

 bool iBCopy;         ///< true if the R3Block conversion has to be done

 bool NNMult;         ///< true if Lagrangian multipliers are all >= 0

 int WVarSCfg;        ///< the Configuration for IS->get_var_solution()

 int WDualSCfg;       ///< the Configuration for IS->get_dual_solution()

 bool PushCostToOwner;  ///< how to set the same-named LagBFunction parameter

 bool SparseLagPairs;

 /// true if the decomposable descendants are decomposed in turn
 bool Recursive;

 bool PoolLog;  ///< whether the log reports what the global pools did

 /// the entries of the global pools moved and deleted at the last line of
 /// the log [see intPoolLog]
 unsigned long f_pool_moved_log = 0;
 unsigned long f_pool_purged_log = 0;
 ///< true if dual pairs with empty Lagrangian term are skipped in set_Block

 std::string ISName;  ///< classname of the inner Solver

 std::string ISCfg;   ///< filename of the ComputeConfig of the inner Solver

 std::string LagBF_BCfg;
 ///< the filename for the BlockConfig of the individual LagBFunction

 std::string LagBF_BSCfg;
 ///< the filename for the BlockSolverConfig of individual LagBFunction

 std::string LDBlck_BCfg;  ///< the filename for the BlockConfig of the LD

 std::string LagBF_CCfg;
 ///< the filename for the ComputeConfig of the LagBFunction

 /// the Configuration read from LagBF_CCfg, or nullptr
 /** The ComputeConfig, or the "meta" one (a map from the classname() of
  * the inner Block to the ComputeConfig), read and checked by set_par()
  * from the file str_LagBF_CCfg, which set_Block() applies to each
  * LagBFunction [see str_LagBF_CCfg]. */
 Configuration * f_LagBF_CCfg = nullptr;

 std::string LDBlck_BSCfg;
 ///< the filename for the BlockSolverConfig of the LD

 std::vector< int > WBCfg;    ///< map between sub-Block and BlockConfig

 std::vector< int > W2BCfg;   ///< which sub-Block to BlockConfig

 std::vector< int > WBSCfg;   ///< map between sub-Block and BlockSolverConfig

 std::vector< int > W2BSCfg;  ///< which sub-Block to BlockSolverConfig

 std::vector< int > WhichPushCost;
 ///< for which sub-Block change PushCostToOwner

 std::vector< std::string > FCfg;  ///< filenames for Configurations

 std::vector< std::string > LagrSol;
 ///< classname() of the sub-Block given the Lagrangian solution
 
 // generic fields- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 Index NumVar;      ///< (current) number of variables

 Index f_nsb;       ///< number of sub-Block

 int f_status;      ///< the value returned by the last compute()

 /// the value of the last get_dual_direction(), NaN if it has found none
 double f_direction_value = std::numeric_limits< double >::quiet_NaN();

 bool f_max;        ///< true if (B) was a max problem, false otherwise

 BoxSolver * f_box = nullptr;  ///< the BoxSolver of box_bound()

 /// the automatically constructed Lagrangian Dual
 /** It deletes its sub-Block and the containers of the Lagrangian
  * variables, which it is told how to dispose of, but not the Objective of
  * its own and of its sub-Block, with the LagBFunction inside the latter,
  * which this Solver made and deletes [see cleanup_LagrDual()]. */
 LagrangianDualBlock * LagrDual;

 CDASolver * InnerSolver;   ///< the Solver attached to LagrDual

 BlockConfig * f_BCfg;      ///< the BlockConfig for LagrDual

 BlockSolverConfig * f_BSCfg;   ///< the BlockSolverConfig for LagrDual

 /// the default individual BlockConfig
 /** Read from str_LagBF_BCfg at each set_Block(), the one of the previous
  * set_Block() being deleted first. */
 BlockConfig * f_DBCfg;

 /// the default individual BlockSolverConfig
 /** Read from str_LagBF_BSCfg at each set_Block(), the one of the previous
  * set_Block() (or f_DBSCfg_map) being deleted first; the LagBFunction get
  * clones of it, never this object. */
 BlockSolverConfig * f_DBSCfg;

 /// "meta" form of the default individual BlockSolverConfig
 /** If str_LagBF_BSCfg points to a meta BlockSolverConfig (a
  * SimpleConfiguration< std::map< std::string , Configuration * > > mapping a
  * Block classname() to the BlockSolverConfig for it), it is stored here
  * instead of f_DBSCfg and dispatched per inner Block by classname(). This
  * allows a single str_LagBF_BSCfg to configure inner Blocks of different
  * types (e.g. ThermalUnitBlock and HydroSystemUnitBlock) at once. Exactly one
  * of f_DBSCfg / f_DBSCfg_map is non-null (or both null). */
 SimpleConfiguration< std::map< std::string , Configuration * > > *
                                                              f_DBSCfg_map;

 /// the default individual BlockSolverConfig for inner Block \p inner
 /** Returns the BlockSolverConfig to use as the "default" for the inner Block
  * \p inner: the per-classname() entry of f_DBSCfg_map if a meta config was
  * given, else f_DBSCfg; nullptr if none applies. Defined out-of-line since it
  * dynamic_cast<>s to the (here incomplete) BlockSolverConfig. */
 BlockSolverConfig * default_BSCfg_for( Block * inner ) const;

/*--------------------------------------------------------------------------*/
 /// the ComputeConfig of f_LagBF_CCfg for the given inner Block, or nullptr

 ComputeConfig * LagBF_CCfg_for( Block * inner ) const;

/*--------------------------------------------------------------------------*/
 /// reads and checks the file of str_LagBF_CCfg [see], throws if wrong

 static Configuration * read_LagBF_CCfg( const std::string & file );

 /// the cleared BlockSolverConfig that configured the Lagrangian Dual
 /** The clone of f_BSCfg that has actually been apply()-ed to LagrDual,
  * kept clear()-ed: apply()-ing it removes all and only the Solver that it
  * has registered there [see BlockSolverConfig::apply()], which is how the
  * configuration is un-done. nullptr if LagrDual is not configured. */
 BlockSolverConfig * f_aBSCfg = nullptr;

 std::vector< Configuration * > v_Cfg;  ///< the "Configuration cache"

 std::vector< UpdateSolver * > v_US;   /// the UpdateSolvers

 std::vector< LagBFunction * > v_LBF;  /// the LagBFunction

 /// true for the component whose Solver had no dual solution even after
 /// the component was solved again at the multipliers [see
 /// get_dual_solution()], which then is not solved again for it
 std::vector< bool > v_no_dual;

 // dictionaries- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 /// the type of each relaxed constraint when its multiplier was created
 /** v_row_kind[ i ] is the row_kind_type the i-th relaxed constraint (in
  * the order of the multipliers: the static ones first, then the dynamic
  * ones) had when its multiplier, and therefore the sign constraint of the
  * latter and the sign of its Lagrangian term, were defined. */

 std::vector< row_kind_type > v_row_kind;

 Index static_cons;  ///< number of static constraints
                     /** Total number of static constraints in the Block: the
		      * first static_cons active variables in the LagBFunction
		      * will never change. */

 /* The following vectors are used in order to keep track between the
  * [FRow]Constraints of the Block and the Lagrangian variables of all the
  * corresponding Lagrangian functions.
  *
  *  - scon_to_idx: vector of tuples that store 1) the address of the first
  *    element of each group of static constraints, respectively, 2) the
  *    corresponding index in the set of active variables of the Lagrangian
  *    functions, and 3) the number of elements in the group. the vector is
  *    kept sorted in ascending order by address
  *
  *  - dcon_to_idx: vector of pairs that store the address of each dynamic
  *    constraints the corresponding index in the set of active variables of
  *    the Lagrangian function; the vector is kept sorted in ascending order
  *    by address
  *
  *  - idx_to_scon: vector of pairs that store the index of the first active
  *    variable of the Lagrangian functions corresponding to each group of
  *    static constraints and the address of the first constraint of the
  *    group; the vector is kept sorted in ascending order by index
  *
  *  - idx_to_dcon: vector of pairs that store index of each active variable
  *    of the Lagrangian functions corresponding to a dynamic constraints and 
  *    the address of that constraint; the vector is kept sorted in ascending
  *    order by index
  *
  * Using these dictionaries we can efficiently find the index of each
  * constraint as a Lagrangian variable and vice-versa. */

 typedef std::pair< FRowConstraint * , Index > const_int;
 typedef std::pair< Index , FRowConstraint * > int_const;
 typedef std::tuple< FRowConstraint * , Index , Index > con_int_int;

 /// the Block whose linking Constraint are relaxed, the root first
 /** The Block whose Constraint become Lagrangian terms, in the order they are
  * visited: the Block this Solver is attached to, and, when the recursive
  * decomposition is on, those of its descendants that are decomposed in turn.
  * The dictionaries below are the concatenation, in this very order, of the
  * groups of Constraint of each of them, hence any scan of the relaxed
  * Constraint has to run over this vector rather than over the root alone. */

 std::vector< Block * > v_relaxed;

 /// the weight of the Objective of each Block in v_relaxed
 /** The product of the weights of the Objective [see
  * Block::set_objective_weight()] from f_Block down to v_relaxed[ i ], f_Block
  * excluded (hence 1 for it), by which its constant term enters the value
  * [see relaxed_constant()]. */

 std::vector< double > v_relaxed_w;

 /// the components of the decomposition, and the father of each of them
 /** v_component[ i ] is the Block of the LagBFunction v_LBF[ i ] (the
  * original one, if it is copied), and v_father[ i ] its father before the
  * LagBFunction took it, to which it is given back; with Recursive on the
  * father need not be f_Block. */

 std::vector< Block * > v_component;
 std::vector< Block * > v_father;

 /// with the sub-Block copied, the Variable of each copy by its original
 /** When the sub-Block are copied [see int_LDSlv_iBCopy], the relaxed
  * Constraint are written with the Variable of the original components,
  * while the Lagrangian terms have to be written with those of their copies,
  * which are the ones the LagBFunction see: this maps each Variable of an
  * original component to the corresponding one of its copy [see
  * map_copy_variables()]. It is empty when the sub-Block are not copied. */

 std::unordered_map< const Variable * , ColVariable * > f_copy_var;

 /// the weight of the Block above each component
 /** The product of the weights of the Objective [see
  * Block::set_objective_weight()] of the Block in v_relaxed from f_Block,
  * excluded, down to the father of v_component[ i ]. It is 1 with Recursive
  * off, the father being f_Block. While the component is with its
  * LagBFunction it multiplies the weight of the component itself, which
  * multiplies its Objective and not the Lagrangian term [see
  * LagBFunction::obj_w()], so that the Solver of a master problem where the
  * component is easy applies it as any weight in its Block [see
  * weigh_components()]. */

 std::vector< double > v_component_w;

 /// the own weight of each component, that it has with its father
 /** The weight of the Objective of v_component[ i ] when it is with
  * v_father[ i ], which it gets back when it is given back to it [see
  * weigh_components()]. */

 std::vector< double > v_own_w;

 /// the father each component has while this Solver holds it
 /** Unless the sub-Block are copied, v_component[ i ] is the son of
  * v_held[ i ] only while this Solver holds the components, i.e., within
  * compute(), get_var_solution() and get_dual_solution(); v_held[ i ] is its
  * LagBFunction, or the MasterProblemBlock of the inner Solver where the
  * component is easy, and it is recorded each time the component is given
  * back to v_father[ i ]. The rest of the time the Block to which this Solver
  * is attached is whole, so that any other Solver attached to it, another
  * LagrangianDualSolver included, finds it as it is. A Solver of the
  * component may also hold it under a Block of its own, as
  * BendersDecompositionSolver does with its master, which is then v_held[ i ]
  * and goes with the Solver: once the Solver is un-registered, suspended
  * included, v_held[ i ] is the LagBFunction again [see
  * forget_gone_Solvers()]. Empty when the sub-Block are copied, or before the
  * Lagrangian Dual is formed. */

 std::vector< Block * > v_held;

 /// the Modification each component issued while it was given back
 std::vector< Lst_sp_Mod > v_missed;

 /// whether the constraints weight of each component has changed
 /** Set by add_Modification(), under f_mod_lock, and cleared by
  * reweight_components() when it writes the Lagrangian terms of the
  * component again. */

 std::vector< bool > v_reweight;

 /// the index of each component in v_component
 std::unordered_map< const Block * , Index > f_comp_index;

 /// how many nested holds of the components are open
 std::atomic< int > f_held;

 /// how many nested claims of the components are open [see ComponentClaim]
 /** Changed only under the mutex of the claims, which are shared by all the
  * LagrangianDualSolver. */

 int f_claimed = 0;

 /// takes the components from their fathers back to whoever holds them
 /** The first of nested calls claims the components [see
  * claim_components()], sets v_component[ i ] as the son of v_held[ i ] and
  * hands to the latter the Modification the component issued while it was
  * given back [see add_Modification()]. The fathers
  * and f_held change with the components owned, by the caller or else by
  * this Solver for the time of the change (f_Block, or each component when
  * another entity in this thread owns f_Block or one of its sub-Block),
  * since whoever issues a Modification in a component reads its father
  * [see Block::add_Modification()] and f_held [see add_Modification()], and
  * has to own the component, or one of its ancestors, to change it: a
  * Modification issued by another thread sees the components either held or
  * given back, never halfway. */

 void hold_components( void );

 /// gives the components back to their fathers
 /** The last of nested calls records in v_held[ i ] the father of
  * v_component[ i ] and makes it the son of v_father[ i ] again, with the
  * components owned as in hold_components(), and then lets the claim of
  * hold_components() go. */

 void release_components( void );

 /// claims the components against any other LagrangianDualSolver
 /** Unless the sub-Block are copied, records this Solver as the one that
  * holds each component, until as many unclaim_components() as the calls;
  * the first of nested calls waits, if another LagrangianDualSolver has
  * claimed some of the components, until it gives them back. Waiting
  * requires that the other one can go on meanwhile, i.e., that it is in
  * another thread and this thread owns no part of f_Block, which the
  * LagBFunction of the other one lock: otherwise std::runtime_error is
  * thrown, nothing having been claimed [see ComponentClaim]. */

 void claim_components( void );

 /// gives back a claim of claim_components()
 /** The last of nested calls lets the components go, and wakes up whoever
  * waits for them. */

 void unclaim_components( void ) noexcept;

 /// gives back all the claims of claim_components()
 /** What a claim left behind, say, by an exception, would keep the
  * components from any other LagrangianDualSolver after this one is gone:
  * the destructor gives back all of them. */

 void drop_claims( void ) noexcept;

 /// gives the components the weight they have where they are
 /** With \p held each component whose v_component_w[ i ] is not 1 gets as
  * the weight of its Objective its own one, recorded in v_own_w[ i ], times
  * v_component_w[ i ]; without, it gets its own one back. */

 void weigh_components( bool held );

 /// the inner Solver of each component, which its LagBFunction registered
 /** Unless the sub-Block are copied, the LagBFunction of each component
  * registers there the Solver of str_LagBF_BSCfg at its first compute() [see
  * LagBFunction::set_lazy_inner_BlockSolverConfig()], and they stay there
  * until this Solver is detached; v_inner_slvr[ i ] are those of
  * v_component[ i ], found by compute() as the Solver that its call added
  * there, and v_lbf_slvr[ i ] is the one its LagBFunction uses [see
  * LagBFunction::intInnrSlvr], nullptr until it is known. Another
  * LagrangianDualSolver that shares the components suspends them while it
  * computes [see take_components_over()], so that they do not queue the
  * Modification of the Lagrangian costs it writes there, which they would
  * never process if this Solver were not called again. */

 std::vector< std::vector< Solver * > > v_inner_slvr;

 /// the Solver each LagBFunction uses [see v_inner_slvr]
 std::vector< Solver * > v_lbf_slvr;

 /// whether the Solver of v_inner_slvr[ i ] are suspended
 /** That is, un-registered from v_component[ i ] (but not deleted), and
  * its LagBFunction told that it has no inner Solver, until the next
  * compute() of this Solver registers them again [see
  * resume_inner_Solvers()]; only the components shared with the
  * LagrangianDualSolver that computes are suspended. */

 std::vector< bool > v_suspended;

 /// whether any of v_suspended is true
 bool f_suspended = false;

 /// makes the components ready for a compute() of this Solver
 /** Suspends the inner Solver of every other LagrangianDualSolver attached
  * to f_Block that has (some of) the same components, is not copying them
  * and is not computing [see suspend_inner_Solvers()], resumes the own ones
  * if they are suspended, and points each LagBFunction to its inner Solver
  * again, whose position may have changed [see LagBFunction::intInnrSlvr].
  * With only one such Solver attached to f_Block nothing is done. */

 void take_components_over( void );

 /// un-registers (without deleting) the Solver of v_inner_slvr
 /** Only those of the components that \p by has too; returns true if any
  * Solver was un-registered. */

 bool suspend_inner_Solvers( const LagrangianDualSolver & by );

 /// registers again the Solver of v_inner_slvr [see f_suspended]
 /** They are registered after all those of their components, so that the
  * position of no other Solver changes, and each Solver set_Block()-s
  * again, i.e., reloads its component; a Solver whose reload throws is
  * detached again [see Solver::set_Block()], so that the next resumption
  * reloads it from scratch rather than registering it half-loaded. */

 void resume_inner_Solvers( void );

 /// forgets the Solver of v_inner_slvr[ i ] that are no longer registered
 /** Those that someone else has un-registered from v_component[ i ], and
  * possibly deleted, since the component was given back to its father,
  * say by changing its BlockSolverConfig: if any is, the component is held
  * again by its LagBFunction [see v_held], since that Solver may have held
  * it under a Block of its own that has gone with it, and true is
  * returned. */

 bool forget_gone_Solvers( Index i );

 /// sets intInnrSlvr of each LagBFunction to the position of v_lbf_slvr
 void point_LagBFunction_to_inner_Solver( void );

 /// records in v_inner_slvr the Solver a call added to the i-th component
 /** \p before holds the Solver it had before the call; also records in
  * v_lbf_slvr the one its LagBFunction uses. */

 void record_inner_Solvers( Index i , const std::vector< Solver * > & before );

 /// the index in v_component of the component \p b is in, if any
 /** Walks up from \p b to f_Block; returns f_nsb if \p b is not inside any
  * component. */

 Index component_of( const Block * b ) const;

 /// the index in v_component of the component \p mod concerns
 /** Returns the index of the component that every Modification inside
  * \p mod (\p mod itself, if it is not a GroupModification) concerns
  * [see component_of()], f_nsb if none of them concerns a component, and
  * f_nsb + 1 if they concern different components, or some of them none. */

 Index destination_of( const Modification * mod ) const;

 /// writes again the Lagrangian terms of the components in v_reweight
 /** Each coefficient of the Lagrangian term of a component whose Variable
  * changed weight [see v_reweight] is read again from the relaxed row,
  * times the current constraints weight [see constraints_weight()]. */

 void reweight_components( void );

 /// brings the Lagrangian Dual up to the Modification queued in v_mod
 /** Takes the whole queue and hands it to process_Modification_list(); if
  * that throws having changed nothing (say, a change it does not support),
  * the queue goes back in front of what arrived meanwhile, so that the
  * change is refused again at the next call rather than lost. */

 void process_outstanding_Modification( void );

 /// brings the Lagrangian Dual up to the Modification in \p mods
 /** Each Modification of a Block whose constraints are relaxed [see
  * v_relaxed] is translated for the Lagrangian Dual: a relaxed row added
  * or removed adds or removes its multiplier, a change of its sides
  * changes the coefficient of the multiplier in the Objective, one of its
  * LinearFunction the Lagrangian terms, and one of the constant term of the
  * Objective that of the Lagrangian Dual; the Lagrangian terms of the
  * components that changed weight are then written again [see
  * reweight_components()]. Those of the components are skipped, since
  * their LagBFunction see them. \p changed is set to true just before the
  * Lagrangian Dual is first changed: if an exception leaves it false,
  * nothing has been changed, and whoever took \p mods from v_mod gives
  * them back. A derived class that processes the queue on its own, as
  * PrimalProximalHeur does, has to call this on what it takes, or the
  * changes of the relaxed rows never reach the Lagrangian Dual. */

 void process_Modification_list( const Lst_sp_Mod & mods , bool & changed );

 /// the Solver that the LagBFunction of the b-th component uses, if any
 Solver * component_solver( Index b ) const;

 /// the time left to solve a component again after compute()
 /** What is left of the time limit of the inner Solver, INF if it has none
  * or if compute() has used it all. */

 double inner_time_left( void ) const;

 /// solves the b-th component at the current multipliers within \p left
 /** The time limit is only for this solve. The Lagrangian costs are left in
  * the Objective of the component. */

 void solve_component( Index b , double left );

 /// writes an optimal solution of the b-th component at the multipliers
 /** The one get_var_solution() writes for vstr_LDSl_LagrSol or, if \p dual,
  * the dual one, which get_dual_solution() needs for the "easy" components;
  * the multipliers must be those of the bound already. \p cfg is what the
  * Solver is given for the duals, and map_back_solution() if the sub-Block
  * is a copy. An "easy" component is owned for the time of the call, during
  * which it is not a son of the master problem.
  *
  * With \p costs == false the component is solved with its costs at 0.
  * Returns the bound of the Solver on the value of the LagBFunction. */

 double write_Lagrangian_solution( Index b , Configuration * cfg , bool dual ,
				   bool costs = true );

 /// all the Lagrangian multipliers, those of static constraints first
 std::vector< ColVariable * > multipliers( void ) const;

 /// the violation of the relaxed constraints becomes the multipliers
 /** That of the convexified solution, which is written in the components. */

 void violation_to_multipliers( void );

 /// the value of the multipliers as a proof that f_Block is empty
 /** NaN if they are none [see get_dual_direction()]; \p cfg and \p dual are
  * those of write_Lagrangian_solution(). The multipliers are scaled. */

 double certificate_value( Configuration * cfg , bool dual );

 /// writes the duals that \p slv has found for the b-th component
 void write_component_duals( Index b , CDASolver * slv , Configuration * cfg );

 /// whether the classname() of the b-th component is in vstr_LDSl_LagrSol
 bool in_LagrSol( Index b ) const;

 /// whether the b-th component is easy in the inner Solver
 /** True if the inner Block of the LagBFunction of the b-th component has
  * a father other than the LagBFunction while the components are held, as
  * it happens when the master problem of the inner Solver (a BundleSolver)
  * has taken it as an easy component [see v_held]. */

 bool easy_component( Index b ) const;

 /// write_var_solution() past the components held and unlocked
 /** What write_var_solution() does once it has held [see ComponentHold] and
  * unlocked [see ComponentUnlock] the components, so that it can lock them
  * again if this throws; \p lagr as there. */

 void get_var_solution_held( Configuration * solc , bool lagr );

 /// get_dual_solution() past the components held and unlocked
 /** As get_var_solution_held(), for get_dual_solution(). */

 void get_dual_solution_held( Configuration * solc );

 /// unlocks the components that f_Block, locked by this Solver, has locked
 /** A component stays among the sub-Block of its father while it is held,
  * hence locking f_Block locks it too. Since f_Block stays locked by this
  * Solver while the inner Solver runs [see compute()], the LagBFunction of
  * a component, which locks it with its own id, could not:
  * the components locked by this Solver are unlocked for the lifetime of the
  * object, and locked again by relock(), or by the destructor if relock()
  * has not been called, since unlocking f_Block unlocks them.
  *
  * A component that cannot be locked again, because some other entity of
  * the same thread has taken it meanwhile (which f_Block, still locked, does
  * not prevent), would make the unlock() of f_Block throw later on, half
  * way, with the mutex of f_Block still taken. Hence relock() throws
  * std::runtime_error at once; called while an exception is handled, i.e.,
  * in a catch block, it throws it by std::throw_with_nested(), so that the
  * exception being handled is nested into it rather than lost. The
  * destructor cannot throw while an exception is leaving the scope of the
  * object, and the users of the class therefore call relock() in a catch
  * block before letting an exception go [see compute() and
  * get_var_solution()].
  *
  * A component taken meanwhile by an entity of another thread is waited
  * for, as Block::lock() does: this cannot deadlock under the rule of
  * Block::lock(), by which that entity, owning the component, never tries
  * to own f_Block, which includes it. The object is only used under the
  * mutex of this Solver, the lock and the unlock of a Block by the same
  * owner from two threads at once being not allowed [see Block::lock()]. */

 class ComponentUnlock {
  public:
  explicit ComponentUnlock( LagrangianDualSolver & lds ) : f_lds( lds ) {
   if( lds.f_id && lds.f_Block->is_owned_by( lds.f_id ) ) {
    f_unlocked.reserve( lds.v_component.size() );  // no throw past unlock()
    for( auto c : lds.v_component )
     if( c->is_owned_by( lds.f_id ) ) {
      c->unlock( lds.f_id );
      f_unlocked.push_back( c );
      }
    }
   }

  /// locks again the components unlocked, throwing if one cannot be
  void relock( void ) {
   bool failed = false;
   for( auto c : f_unlocked )
    if( ! c->lock( f_lds.f_id ) )
     failed = true;
   f_unlocked.clear();
   if( ! failed )
    return;
   const std::runtime_error e( "LagrangianDualSolver: unable to lock a "
			       "component again" );
   if( std::current_exception() )
    std::throw_with_nested( e );
   throw( e );
   }

  ~ComponentUnlock() noexcept( false ) {
   if( f_unlocked.empty() )
    return;
   if( std::uncaught_exceptions() <= f_exceptions )
    relock();
   else  // locked again all the same, but nothing can be thrown here
    for( auto c : f_unlocked )
     c->lock( f_lds.f_id );
   }
  ComponentUnlock( const ComponentUnlock & ) = delete;
  ComponentUnlock & operator=( const ComponentUnlock & ) = delete;
  private:
  LagrangianDualSolver & f_lds;
  std::vector< Block * > f_unlocked;
  int f_exceptions = std::uncaught_exceptions();  ///< those leaving already
  };

 /// claims the components for the lifetime of the object
 /** Unless the sub-Block are copied, the components are moved under the
  * LagBFunction of the LagrangianDualSolver that holds them, which records
  * their father when it gives them back [see v_held]; another
  * LagrangianDualSolver sharing them must not hold them meanwhile, since it
  * would move them under its own LagBFunction, and the first one would
  * then record the wrong father. Holding them is not enough to keep it out:
  * another one attached to f_Block waits for it, which compute() keeps
  * locked, but compute() unlocks the components while the inner Solver
  * runs, and one attached to another Block that has them as well (say, one
  * with intRecursive on f_Block and one on the father of the components)
  * does not need f_Block. Hence each LagrangianDualSolver claims the
  * components before it holds them, and lets them go after it has given
  * them back [see claim_components()]. compute() claims them before it
  * locks f_Block, so that it can wait for them; the first hold [see
  * hold_components()] does it as well, for the other callers. */

 class ComponentClaim {
  public:
  explicit ComponentClaim( LagrangianDualSolver & lds ) : f_lds( lds ) {
   f_lds.claim_components();
   }
  ~ComponentClaim() { f_lds.unclaim_components(); }
  ComponentClaim( const ComponentClaim & ) = delete;
  ComponentClaim & operator=( const ComponentClaim & ) = delete;
  private:
  LagrangianDualSolver & f_lds;
  };

 /// holds the components for the lifetime of the object
 /** hold_components() in the constructor and release_components() in the
  * destructor, so that an exception does not leave them held. */

 class ComponentHold {
  public:
  explicit ComponentHold( LagrangianDualSolver & lds ) : f_lds( lds ) {
   f_lds.hold_components();
   }
  ~ComponentHold() { f_lds.release_components(); }
  ComponentHold( const ComponentHold & ) = delete;
  ComponentHold & operator=( const ComponentHold & ) = delete;
  private:
  LagrangianDualSolver & f_lds;
  };

 /// the components of the decomposition, and the Block that are decomposed
 /** Fills \p component with the Block that become the components of the
  * decomposition, and v_relaxed with those whose linking Constraint are
  * relaxed, \p b included. Returns false, having touched nothing, if \p b
  * cannot be decomposed, i.e., if it has no sub-Block, or, unless it is the
  * root, if it has Variable or a nonempty Objective of its own; the caller
  * then makes \p b a component. With Recursive off the children of \p b are
  * components whatever their shape. \p w is the weight of the Objective of
  * \p b in f_Block [see v_relaxed_w], which fills v_relaxed_w and
  * v_component_w along with v_relaxed and \p component. The components are
  * in the order of a pre-visit of the sub-Block, on which the locking of
  * the components one by one relies, as long as they form a tree under
  * f_Block and no other father takes them in another order [see
  * ComponentsLock]. */

 bool decompose( Block * b , std::vector< Block * > & component ,
                 double w = 1 );

 std::vector< con_int_int > scon_to_idx; ///< from static constraint to index
 std::vector< int_const > idx_to_scon;   ///< from index to static constraint

 std::vector< const_int > dcon_to_idx;   ///< from dynamic constraint to index
 std::vector< FRowConstraint * > idx_to_dcon;
 ///< From index to dynamic constraint

 typedef std::pair< AbstractBlock * , Index > blck_int;

 /** This is a vector of pairs that contain the pointer of a sub-Block of
  * the LagrangianDual and its index into the vector of sub-Block; this is
  * ordered by Block. */

 std::vector< blck_int > blck_to_idx;  ///< from Block * to index

/*--------------------------------------------------------------------------*/
/*--------------------- PRIVATE PART OF THE CLASS --------------------------*/
/*--------------------------------------------------------------------------*/

 private:

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE TYPES --------------------------------*/
/*--------------------------------------------------------------------------*/

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

 /// takes the Lagrangian Dual apart and deletes it
 /** Gives the components back to their fathers, if they were evicted, and
  * deletes LagrDual and then the Objective of LagrDual and of its sub-Block,
  * made in set_Block(), with the LagBFunction inside the latter: an
  * AbstractBlock deletes neither an Objective given to it by set_objective()
  * nor a container it has not been told how to dispose of. With \p keepcfg
  * the BlockConfig and BlockSolverConfig of LagrDual are kept, for the next
  * Block. */

 void cleanup_LagrDual( bool keepcfg = false );

/*- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -*/
 /// builds the Lagrangian Dual of f_Block
 /** The work of set_Block() with a Block that is not nullptr. Each
  * LagBFunction is in v_LBF, and in the Objective of its sub-Block of
  * LagrDual, from when it is made, so that if this throws, which a refused
  * Block does, cleanup_LagrDual() takes apart what has been made, with the
  * LagBFunction not made yet null in v_LBF and their components never
  * taken from their fathers. */

 void build_LagrDual( void );

/*--------------------------------------------------------------------------*/

 void guts_of_destructor( void );

/*--------------------------------------------------------------------------*/

 void flatten_Modification_list( Lst_sp_Mod & vmt , sp_Mod mod );

/*--------------------------------------------------------------------------*/
/*------------------------------ PRIVATE FIELDS  ---------------------------*/
/*--------------------------------------------------------------------------*/

 SMSpp_insert_in_factory_h;

/*--------------------------------------------------------------------------*/

 };  // end( class LagrangianDualSolver )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

}  // end( namespace SMSpp_di_unipi_it )

/*--------------------------------------------------------------------------*/
/*--------------------------------------------------------------------------*/

#endif  /* LagrangianDualSolver.h included */

/*--------------------------------------------------------------------------*/
/*-------------------- End File LagrangianDualSolver.h ---------------------*/
/*--------------------------------------------------------------------------*/
