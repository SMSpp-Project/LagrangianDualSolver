/*--------------------------------------------------------------------------*/
/*--------------------- File LagrangianDualSolver.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the LagrangianDualSolver class, which implements the
 * CDASolver interface within the SMS++ framework for a "generic"
 * Lagrangian-based Solver.
 *
 * \author Antonio Frangioni \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \author Enrico Gorgone \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 *
 * \copyright &copy; by Antonio Frangioni, Enrico Gorgone
 */
/*--------------------------------------------------------------------------*/
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>

#include "BlockInspection.h"

#include "BlockSolverConfig.h"

#include "LagrangianDualSolver.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

#include "RBlockConfig.h"

#include "RowConstraintSolution.h"

#include <algorithm>

#include <condition_variable>

#include <exception>

#include <memory>

#include <mutex>

#include <optional>

#include <set>

#include <string>

#include <thread>

/*--------------------------------------------------------------------------*/
/*-------------------------------- MACROS ----------------------------------*/
/*--------------------------------------------------------------------------*/

#ifndef NDEBUG
 #define CHECK_DS 0
 /* Bitwise-coded macro that activates costly checks that should never be done
  * in production, but can be useful during debugging. Currently supported
  * checks are:
  *
  * - bit 0 (+ 1): is_correct() is called on the Lagrangian Dual Block to
  *   verify that all Variable and Constraint are properly linked. */
#else
 #define CHECK_DS 0
 // never change this
#endif


/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*---------------------------------- TYPES ---------------------------------*/
/*--------------------------------------------------------------------------*/

using VarValue = Function::FunctionValue;
using c_VarValue = Function::c_FunctionValue;
using Vec_FunctionValue = Function::Vec_FunctionValue;

using Vec_VarValue = Function::Vec_FunctionValue;
using c_Vec_VarValue = Function::c_Vec_FunctionValue;

using coeff_pair = LinearFunction::coeff_pair;
using v_coeff_pair = LinearFunction::v_coeff_pair;
using v_c_coeff_pair = LinearFunction::v_c_coeff_pair;

using LinearCombination = C05Function::LinearCombination;
using c_LinearCombination = C05Function::c_LinearCombination;

using dual_pair = LagBFunction::dual_pair;
using v_dual_pair = std::vector< dual_pair >;
using v_c_dual_pair = const v_dual_pair;

using p_AB = AbstractBlock *;
using p_FRC = FRowConstraint *;
using p_FRO = FRealObjective *;
using p_LF = LinearFunction *;
using p_LBF = LagBFunction *;

using p_BC = BlockConfig *;
using p_BSC = BlockSolverConfig *;

using p_SConf_p_p = SimpleConfiguration< std::pair< Configuration * ,
						    Configuration * > > *;

using p_SConf_m_s_c = SimpleConfiguration< std::map< std::string ,
						     Configuration * > > *;

// the key of the by-class Configuration of get_dual_solution() that stands
// for the relaxed constraints of the father Block
const std::string RelaxedKey = "relaxed";

/*--------------------------------------------------------------------------*/
/* LagrangianDualSolver always need to have an "inner CDASolver" set, but at
 * the beginning it would have none: it will then have a FakeCDASolver one,
 * which does nothing. Clearly, a "real" one will have to be set of
 * LagrangianDualSolver::compute() is to work. */

class FakeCDASolver : public CDASolver {
 public:
 FakeCDASolver( void ) : CDASolver() {}
 virtual ~FakeCDASolver() {}
 int compute( bool changedvars = true ) override final { return( kError ); }
 bool has_var_solution( void ) override final { return( false ); }
 void get_var_solution( Configuration *solc = nullptr ) override final {}
 bool has_dual_solution( void ) override final { return( false ); }
 void get_dual_solution( Configuration *solc = nullptr ) override final {}
 void add_Modification( sp_Mod & mod ) override final {}
 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( FakeCDASolver );

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/

static constexpr VarValue NaNshift
                              = std::numeric_limits< VarValue >::quiet_NaN();
 ///< convenience constexpr for "NaN", *not* to be used with ==

static constexpr VarValue INFshift = Inf< VarValue >();
 ///< convenience constexpr for "Infty"

static constexpr Index InINF = SMSpp_di_unipi_it::Inf< Index >();

/*--------------------------------------------------------------------------*/
/*-------------------------------- FUNCTIONS -------------------------------*/
/*--------------------------------------------------------------------------*/

// the name of a type of relaxed constraint, for the error messages
static const char * row_kind_name( unsigned char kind )
{
 static const char * const names[] = { "a free constraint" ,
				       "an equality constraint" ,
				       "a <= constraint" ,
				       "a >= constraint" ,
				       "a constraint with two different finite "
				       "sides (a ranged or an empty one)" };
 return( kind < 5 ? names[ kind ] : "an unknown constraint" );
 }

/*--------------------------------------------------------------------------*/

namespace {

// unlocks \p block, unless nullptr, for \p id when it goes; a component
// that ComponentUnlock could not lock again, which some other entity of this
// thread owns, makes Block::unlock() throw, which is not let out while
// another exception, the one that says so, leaves the scope of the object
class BlockUnlock {
 public:
 BlockUnlock( Block * block , void * id ) : f_block( block ) , f_id( id ) ,
  f_exceptions( std::uncaught_exceptions() ) {}
 ~BlockUnlock() noexcept( false ) {
  if( ! f_block )
   return;
  if( std::uncaught_exceptions() <= f_exceptions )
   f_block->unlock( f_id );
  else
   try {
    f_block->unlock( f_id );
    }
   catch( ... ) {}
  }
 BlockUnlock( const BlockUnlock & ) = delete;
 BlockUnlock & operator=( const BlockUnlock & ) = delete;
 private:
 Block * f_block;
 void * f_id;
 int f_exceptions;
 };

// the LagrangianDualSolver that has claimed each component, and the thread
// in which it did, shared by all of them; whoever waits for a component to
// be let go sleeps on cv [see LagrangianDualSolver::claim_components()]
struct Claims {
 struct Claim {
  const void * holder;
  std::thread::id thread;
  };
 std::mutex mutex;
 std::condition_variable cv;
 std::unordered_map< const Block * , Claim > held;
 };

Claims & claims( void )
{
 static Claims c;
 return( c );
 }

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register LagrangianDualSolver to the Solver factory

SMSpp_insert_in_factory_cpp_0( LagrangianDualSolver );

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS OF LagrangianDualSolver ---------------------*/
/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::set_Block( Block * block )
{
 if( f_Block ) {  // changing from a previous Block- - - - - - - - - - - - - -
                  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  cleanup_LagrDual( true );
  }

 Solver::set_Block( block );  // attach to the new Block

 if( ! f_Block )  // that was actually clearing the Block
  return;         // all done

 // a Block refused, or anything else that throws, leaves no part of the
 // Lagrangian Dual behind and this Solver detached: the destructor and the
 // next set_Block() find nothing to take apart. What goes out is the
 // exception of build_LagrDual(): should taking apart throw in turn (say,
 // the components claimed by another LagrangianDualSolver), this Solver
 // keeps the Block, and with it what is left of the Lagrangian Dual, which
 // set_Block( nullptr ) and the destructor take apart
 try {
  build_LagrDual();
  }
 catch( ... ) {
  bool clean = true;
  try {
   cleanup_LagrDual( true );
   }
  catch( ... ) {
   clean = false;
   }
  if( clean )
   Solver::set_Block( nullptr );
  throw;
  }
 }  // end( LagrangianDualSolver::set_Block )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::build_LagrDual( void )
{
 // lock the Block - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 
 // the Block is given back however this method is left, also by one of
 // the exceptions that refuse a Block below
 BlockLock lck( f_Block , f_id );
 if( ! lck )
  throw( std::runtime_error(
                       "LagrangianDualSolver: unable to lock the Block" ) );

 // the identity lent to the LagBFunction while the Block is locked [see
 // below], taken back however this method is left
 Solver::LentId lent;

 // create the Lagrangian Dual and its sub-Block- - - - - - - - - - - - - - - 
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // start right away to construct the Lagrangian Dual Block, even before
 // having fully checked that f_Block satisfies all the necessary conditions;
 // this is made so because checking the conditions requires looking at the
 // abstract representation, which may need to be generated for this very
 // purpose, but the generation of the abstract representation may differ
 // according to the BlockConfig, so ensure that all BlockConfig (but *not*
 // the BlockSolverConfig, see later on for why) that must be apply()-ed to
 // the sub-Block are before doing the checks
 // but at the very least children are required to exist - - - - - - - - - -

 // decide the decomposition: which Block have their linking Constraint
 // relaxed, and which ones become the components. With Recursive off this
 // is what it has always been, the root relaxed and its children the
 // components; with it on the descent goes as deep as the shape holds
 v_relaxed.clear();
 v_relaxed_w.clear();
 v_component_w.clear();
 std::vector< Block * > sb;
 if( ! decompose( f_Block , sb ) )
  throw( std::invalid_argument( "LagrangianDualSolver: no sub-Block" ) );

 f_nsb = sb.size();
 if( ! f_nsb )
  throw( std::invalid_argument( "LagrangianDualSolver: no sub-Block" ) );

 // the components and their fathers, the latter before the LagBFunction
 // change them: with Recursive on a component need not be a child of f_Block
 v_component = sb;
 v_father.resize( f_nsb );
 for( Index i = 0 ; i < f_nsb ; ++i )
  v_father[ i ] = sb[ i ]->get_f_Block();

 // create the default BlockConfig, dropping that of the previous Block, if
 // any, which only this object has [see clear_inner_BlockConfig()]
 delete f_DBCfg;
 f_DBCfg = nullptr;
 if( ! LagBF_BCfg.empty() ) {
  auto c = Configuration::deserialize( LagBF_BCfg );
  f_DBCfg = dynamic_cast< BlockConfig * >( c );
  if( ! f_DBCfg ) {
   delete c;
   throw( std::invalid_argument(
		  "LagrangianDualSolver: LagBF_BCfg not a BlockConfig" ) );
   }
  }

 LagrDual = new LagrangianDualBlock;  // create the Lagrangian Dual Block

 // resize the sub-Block dictionary and the pointers to the LagBFunction
 blck_to_idx.resize( f_nsb );
 v_LBF.resize( f_nsb );
 v_no_dual.assign( f_nsb , false );
 v_own_w.assign( f_nsb , 1 );

 // first loop: create the sub-Block and their LagBFunction - - - - - - - - -
 // here comes the crucial decision: copy the sub-Block or "evict" them

 Index iW2BCfg = 0;  // index in W2BCfg
 
 for( Index i = 0 ; i < f_nsb ; ++i ) {
  Block * csbi;
  std::unique_ptr< Block > copy;  // the copy, until the LagBFunction has it
  if( iBCopy ) {  // copying the sub-Block
   csbi = sb[ i ]->get_R3_Block( nullptr );  // the copy R3B
   if( ! csbi )
    throw( std::logic_error( "LagrangianDualSolver::set_Block: sub-Block " +
			     std::to_string( i ) + " has no R3 Block, "
			     "int_LDSlv_iBCopy cannot be used" ) );
   copy.reset( csbi );
   // which is the same problem, the weight of its Objective and its
   // constraints weight comprised, and those of its sub-Block at any depth
   // [see below]
   csbi->set_objective_weight( sb[ i ]->get_objective_weight() , eNoMod );
   csbi->set_constraints_weight( sb[ i ]->get_constraints_weight() ,
                                 eNoMod );
   }
  else         // evicting the sub-Block
   csbi = sb[ i ];  // use the original sub-Block; note that its father
                    // will be changed when used in LagBFunction constructor

  // BlockConfig-ure the inner Block
  auto BCi = f_DBCfg;
  if( ! WBCfg.empty() ) {  // individual BlockConfig are provided
   Index h;                // the index in WBCfg

   if( W2BCfg.empty() )    // in dense format
    h = i;
   else                    // in sparse format
    if( ( iW2BCfg < W2BCfg.size() ) && ( W2BCfg[ iW2BCfg ] == int( i ) ) )
     h = iW2BCfg++;
    else
     h = WBCfg.size();
 
   if( ( h < WBCfg.size() ) &&
       ( WBCfg[ h ] >= 0 ) && ( WBCfg[ h ] < int( v_Cfg.size() ) ) )
    if( auto c = dynamic_cast< BlockConfig * >( v_Cfg[ WBCfg[ h ] ] ) )
     BCi = c;
   }

  if( BCi ) {
   // always through a clone: apply() moves the individual Configuration out
   // of the BlockConfig into the one it hands to the Block, which owns and
   // destroys it, so the same BlockConfig could not be apply()-ed twice
   auto cBCi = BCi->clone();
   cBCi->apply( csbi );
   delete cBCi;
   }

  // the weights of the sub-Block of the copy at any depth, once its
  // abstract Variable are generated, since some sub-Block may only appear
  // then, and hence after its BlockConfig-uration
  if( iBCopy ) {
   csbi->generate_abstract_variables();
   copy_weights( sb[ i ] , csbi );
   }

  // the weight of the Block above the component [see v_component_w] goes on
  // the component itself, whose weight multiplies its Objective and not the
  // Lagrangian term [see LagBFunction::obj_w()], before the LagBFunction
  // reads it; that of a component given back to its father is the own one
  // again [see weigh_components()]
  v_own_w[ i ] = csbi->get_objective_weight();
  if( v_component_w[ i ] != 1 )
   csbi->set_objective_weight( v_own_w[ i ] * v_component_w[ i ] ,
                               eNoMod );

  // now construct the LagBFunction; note that doing so may cause the
  // Objective of the inner Block (and therefore the Variable) to be
  // defined because LagBFunction needs it, hence this is only done
  // after the BlockConfig-uration, in particular for the case where the
  // sub-Block is R3B-copied
  // the LagBFunction goes at once in v_LBF, where cleanup_LagrDual() finds
  // it, with its component, if anything below throws, and deletes it if no
  // Objective has it yet; if it cannot be made, an evicted component is
  // given back to its father with its own weight
  LagBFunction * lbfi;
  try {
   lbfi = new LagBFunction( csbi );
   }
  catch( ... ) {
   if( ! iBCopy ) {
    csbi->set_f_Block( v_father[ i ] );
    if( v_component_w[ i ] != 1 )
     csbi->set_objective_weight( v_own_w[ i ] , eNoMod );
    }
   throw;
   }
  v_LBF[ i ] = lbfi;
  copy.release();  // a copy is the LagBFunction's

  // surely now the Objective is defined
  const bool maxi = ( csbi->get_objective()->get_sense() == Objective::eMax );
  if( ! i )
   f_max = maxi;

  // the sub-Block of the Lagrangian Dual, which is given the LagBFunction
  // inside its Objective once it is in the Lagrangian Dual
  std::unique_ptr< AbstractBlock > nsbi( new AbstractBlock );
  LagrDual->add_nested_Block( nsbi.get() );  // add the sub-Block
  auto sbi = nsbi.release();
  blck_to_idx[ i ].first = sbi;
  blck_to_idx[ i ].second = i;
  auto osbi = new FRealObjective( sbi , lbfi );
  osbi->set_sense( f_max ? Objective::eMin : Objective::eMax , eNoMod );
  sbi->set_objective( osbi );

  // if the sub-Block are "stealthily stolen" from f_Block rather than
  // copied, reconstruct the link between them and f_Block by setting the
  // latter as the father Block of the LagBFunction (which otherwise should
  // not have any)
  if( ! iBCopy )
   lbfi->set_f_Block( f_Block );

  // since the Block is locked by f_id, lend the same identity to the
  // LagBFunction in case they need to lock it
  lent.add( lbfi , f_id );

  // check that all the senses agree
  if( f_max != maxi )
   throw( std::invalid_argument(
	      "LagrangianDualSolver: mixed min/max sub-Block Objective" ) );

  if( f_log )  // the log of the Solver of the sub-Block [see set_log()]
   lbfi->set_inner_log( f_log );

  }  // end( for( all the sub-Block )

 set_PushCostToOwner();  // ensure PushCostToOwner is properly set
 
 // sort the sub-Block dictionary by Block address
 std::sort( blck_to_idx.begin() , blck_to_idx.end() );

 // BlockConfig-ure the Lagrangian Dual Block as a whole - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // if a BlockConfig is not present but a name is, load it from file
 if( ( ! f_BCfg ) && ( ! LDBlck_BCfg.empty() ) ) {
  auto BC = Configuration::deserialize( LDBlck_BCfg );
  f_BCfg = dynamic_cast< BlockConfig * >( BC );
  if( ! f_BCfg ) {
   delete BC;
   throw( std::invalid_argument(
		   "LagrangianDualSolver: invalid BlockConfig from file" ) );

   }
  }

 // if a BlockConfig is present, apply() it; as for the inner Block, always
 // through a clone [see above]
 if( f_BCfg ) {
  auto cBCfg = f_BCfg->clone();
  cBCfg->apply( LagrDual );
  delete cBCfg;
  }

 // check conditions on f_Block- - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // first ensure that the abstract representation is available; now all
 // possible BlockConfig-urations have been done
 f_Block->generate_abstract_variables();
 f_Block->generate_abstract_constraints();
 f_Block->generate_objective();

 // the Block must not contain any variable- - - - - - - - - - - - - - - - -
    
 if( ! f_Block->get_static_variable_groups().empty() )
  throw( std::invalid_argument(
		    "LagrangianDualSolver: static Variable not allowed" ) );
    
 if( ! f_Block->get_dynamic_variable_groups().empty() )
  throw( std::invalid_argument(
		   "LagrangianDualSolver: dynamic Variable not allowed" ) );
    
 // there must be no Objective- - - - - - - - - - - - - - - - - - - - - - - -
 // or it must be "empty"

 if( auto obj = f_Block->get_objective() ) {
  if( obj->get_num_active_var() != 0 )
   throw( std::invalid_argument(
		  "LagrangianDualSolver: nonempty Objective not allowed" ) );

  if( f_max != ( obj->get_sense() == Objective::eMax ) )
   throw( std::invalid_argument(
	  "LagrangianDualSolver: Block sense differs form sub-Block one" ) );
  }

 // count and check the FRowConstraint in the Block - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 NumVar = 0;

 // a relaxed cone would need a multiplier in the dual cone, which the
 // Lagrangian dual does not have: it is refused by name
 auto refuse_cone = []( const BaseGroup & group ) {
  if( inspection::cone_kind_of( group ) < 0 )
   return;
  // an empty group of a cone of the core is named by its type, which is
  // all that cone_kind_of() reads there
  std::string name;
  if( group.get_num_elements() )
   name = static_cast< const ConeConstraint * >(
				    group.get_Constraint( 0 ) )->cone_name();
  else
   switch( inspection::cone_kind_of( group ) ) {
    case( ConeConstraint::eSOCone ):
     name = SOConeConstraint().cone_name();
     break;
    case( ConeConstraint::eRotatedSOCone ):
     name = RotatedSOConeConstraint().cone_name();
     break;
    case( ConeConstraint::eExpCone ):
     name = ExponentialConeConstraint().cone_name();
     break;
    default:
     name = PowerConeConstraint().cone_name();
    }
  throw( std::invalid_argument( "LagrangianDualSolver::set_Block: a " +
				name + " (a ConeConstraint) of the relaxed "
				"Block cannot be dualized" ) );
  };

 // count and check the static FRowConstraint - - - - - - - - - - - - - - - -
 // meanwhile construct the static dictionaries

 // number of runs of contiguous static constraints, an upper bound being
 // the number of cells of the groups: a group of many arrays gives one run
 // per array
 Index scn = 0;
 for( auto rb : v_relaxed )
  for( const auto & group : rb->get_static_constraint_groups() )
   if( group )
    scn += group->get_num_cells();

 // reserve the static constraints<-->Lagrangian-variables dictionaries
 scon_to_idx.clear();
 idx_to_scon.clear();
 scon_to_idx.reserve( scn );
 idx_to_scon.reserve( scn );

 for( auto rb : v_relaxed )
  for( const auto & group : rb->get_static_constraint_groups() ) {
   if( ! group )
    continue;
   refuse_cone( *group );

   // the group gives its elements one run of contiguous ones at a time,
   // which is what the dictionaries record: the addresses of two arrays of
   // the same group say nothing about each other
   if( ! group->for_each_run_as< FRowConstraint >(
        [ & ]( FRowConstraint * first , Index n ) {
         scon_to_idx.emplace_back( first , NumVar , n );
         idx_to_scon.emplace_back( NumVar , first );
         NumVar += n;
         } ) )
    throw( std::invalid_argument(
     "LagrangianDualSolver: static constraint not a FRowConstraint" ) );
   }

 static_cons = NumVar;

 // sort the static constraints-->Lagrangian-variables dictionary
 // this is not necessary for the Lagrangian-variables-->static constraints
 // one since it's surely sorted already
 std::sort( scon_to_idx.begin() , scon_to_idx.end() );

 // count and check the dynamic FRowConstraint- - - - - - - - - - - - - - - -
 for( auto rb : v_relaxed )
  for( const auto & group : rb->get_dynamic_constraint_groups() ) {
   if( ! group )
    continue;
   refuse_cone( *group );
   if( ! group->elements_are< FRowConstraint >() )
    throw( std::invalid_argument(
      "LagrangianDualSolver: dynamic constraint not a FRowConstraint" ) );
   NumVar += group->get_num_elements();
   }

 // create the static and dynamic Lagrangian variables- - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 auto Ls = new std::vector< ColVariable >( static_cons );
 auto Ld = new std::list< ColVariable >( NumVar - static_cons );

 // pass the Lagrangian variables to the Lagrangian Dual, which is told how
 // to dispose of their containers, as an AbstractBlock deletes only those
 // [see BaseGroup::set_storage_deleter()]
 LagrDual->add_static_variable( *Ls , "Lambda_s" );
 LagrDual->get_static_variable_groups().back()->set_storage_deleter(
					      [ Ls ]( void ) { delete Ls; } );
 LagrDual->add_dynamic_variable( *Ld , "Lambda_d" );
 LagrDual->get_dynamic_variable_groups().back()->set_storage_deleter(
					      [ Ld ]( void ) { delete Ld; } );

 // scan all FRowConstraints- - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // meanwhile construct the linear objective function

 v_coeff_pair objcf( NumVar );
 auto objit = objcf.begin();

 // the type of each relaxed constraint, in the order of the multipliers
 v_row_kind.clear();
 v_row_kind.reserve( NumVar );

 // with the sub-Block copied, the relaxed Constraint are written with the
 // Variable of the originals, the Lagrangian terms with those of the copies
 f_copy_var.clear();
 if( iBCopy )
  map_copy_variables();

 // construct the auxiliary data structure to hold the Lagrangian terms;
 // LagTerms[ i ][ h ] contains the v_coeff_pair corresponding to the
 // Lagrangian term of sub-Block h for the i-th variable

 std::vector< std::vector< v_coeff_pair > > LagTerms( NumVar );
 auto LTit = LagTerms.begin();

 // scan all static FRowConstraints - - - - - - - - - - - - - - - - - - - - -
 {
  auto Lit = Ls->begin();

  // define a lambda that does the job
  auto scan = [ & ]( FRowConstraint & con ) -> void {
   // initialize the value of the Lagrangian variable with the current dual
   // solution of the FRowConstraint, for the odd chance that someone has
   // already put there a meaningful value (say, a warm start)
   Lit->set_value( dual2mult( con ) );

   // record the type of the constraint its multiplier is made for
   v_row_kind.push_back( row_kind( con ) );

   // check the LHS/RHS
   auto lhs = con.get_lhs();
   auto rhs = con.get_rhs();

   if( ( ( lhs == -INFshift ) && ( rhs == INFshift ) ) || con.is_relaxed() ) {
    // this constraint is eiter "infinitely loose" or relaxed: its rhs is
    // 0 and the Lagrangian term is empty in every sub-Block, which are
    // read one by one when the LagBFunction are given their dual pairs
    *( objit++ ) = std::make_pair( &*( Lit++ ) , 0 );
    ( LTit++ )->resize( f_nsb );
    return;
    }

   auto coef = constr2val( con , *Lit );

   // write the coefficient in the objective
   *( objit++ ) = std::make_pair( &*( Lit++ ) , coef );

   // split the linear constraint among the sub-Block
   split_constraint( con , *( LTit++ ) );
   };

  // finally apply the lambda to all static constraints
  for( auto rb : v_relaxed )
   for( const auto & group : rb->get_static_constraint_groups() )
    if( group )
     group->for_each_as< FRowConstraint >( scan );
  }

 // scan all dynamic FRowConstraints- - - - - - - - - - - - - - - - - - - - -
 // meanwhile construct the dynamic dictionaries

 // resize the dynamic constraints<-->Lagrangian-variables dictionaries
 dcon_to_idx.resize( NumVar - static_cons );
 idx_to_dcon.resize( NumVar - static_cons );

 {
  Index i = static_cons;
  auto Lit = Ld->begin();
  auto dc2iit = dcon_to_idx.begin();
  auto i2dcit = idx_to_dcon.begin();

  // define a lambda that does the job
  auto scan = [ & ]( FRowConstraint & con ) -> void {
   // initialize the value of the Lagrangian variable with the current dual
   // solution of the FRowConstraint, for the odd chance that someone has
   // already put there a meaningful value (say, a warm start)
   Lit->set_value( dual2mult( con ) );

   // record the type of the constraint its multiplier is made for
   v_row_kind.push_back( row_kind( con ) );

   // first write the dictionaries
   *( dc2iit++ ) = std::make_pair( &con , i++ );
   *( i2dcit++ ) = &con;

   // then check the LHS/RHS
   auto lhs = con.get_lhs();
   auto rhs = con.get_rhs();

   if( ( ( lhs == -INFshift ) && ( rhs == INFshift ) ) || con.is_relaxed() ) {
    // this constraint is eiter "infinitely loose" or relaxed: its rhs is
    // 0 and the Lagrangian term is empty in every sub-Block, which are
    // read one by one when the LagBFunction are given their dual pairs
    *( objit++ ) = std::make_pair( &*( Lit++ ) , 0 );
    ( LTit++ )->resize( f_nsb );
    return;
    }

   auto coef = constr2val( con , *Lit );

   // write the coefficient in the objective
   *( objit++ ) = std::make_pair( &*( Lit++ ) , coef );

   // split the linear constraint among the sub-Block
   split_constraint( con , *( LTit++ ) );
   };

  // finally apply the lambda to all dynamic constraints
  for( auto rb : v_relaxed )
   for( const auto & group : rb->get_dynamic_constraint_groups() )
    if( group )
     group->for_each_as< FRowConstraint >( scan );
  }

 // sort the dynamic constraints-->Lagrangian-variables dictionary
 // this must not be done for the Lagrangian-variables-->dynamic constraints
 // one since the mapping is positional
 std::sort( dcon_to_idx.begin() , dcon_to_idx.end() );

 // create the Objective of the Lagrangian Dual - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // the constant term of the Objective of the relaxed Block (which has no
 // Variable) is that of the Lagrangian function, and so of its Objective
 auto obj = new FRealObjective( LagrDual ,
				new LinearFunction( std::move( objcf ) ,
						    relaxed_constant() ) );
 obj->set_sense( f_max ? Objective::eMin : Objective::eMax , eNoMod );
 LagrDual->set_objective( obj , eNoMod );

 // pass the Lagrangian terms to the corresponding LagBFunction - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 // SparseLagPairs == 1: skip dual pairs whose Lagrangian term is empty.
 // Since the loop walks the global Lambda index i in strictly increasing
 // order (first static_cons static, then dynamic), the resulting dp's are
 // appended in increasing global-i order; inner Solvers that need to map
 // each LagBFunction's local "active" set into a global Lambda space can
 // therefore expect that local-to-global lookup tables are monotonic.

 for( Index h = 0 ; h < f_nsb ; ++h ) {
  v_dual_pair dp;
  if( SparseLagPairs ) {
   // pre-count to reserve; cheap O(NumVar) scan
   Index nnz = 0;
   for( Index i = 0 ; i < NumVar ; ++i )
    if( ! LagTerms[ i ][ h ].empty() )
     ++nnz;
   dp.reserve( nnz );

   Index i = 0;
   for( ; i < static_cons ; ++i ) {
    if( LagTerms[ i ][ h ].empty() )
     continue;
    dp.emplace_back( & (*Ls)[ i ] ,
                     new LinearFunction( std::move( LagTerms[ i ][ h ] ) ) );
    }

   auto Lit = Ld->begin();
   for( ; i < NumVar ; ++i , ++Lit ) {
    if( LagTerms[ i ][ h ].empty() )
     continue;
    dp.emplace_back( &( *Lit ) ,
                     new LinearFunction( std::move( LagTerms[ i ][ h ] ) ) );
    }
   }
  else {
   dp.resize( NumVar );

   Index i = 0;
   for( ; i < static_cons ; ++i ) {
    dp[ i ].first = & (*Ls)[ i ];
    dp[ i ].second = new LinearFunction( std::move( LagTerms[ i ][ h ] ) );
    }

   auto Lit = Ld->begin();
   for( ; i < NumVar ; ++i ) {
    dp[ i ].first = &( *Lit++ );
    dp[ i ].second = new LinearFunction( std::move( LagTerms[ i ][ h ] ) );
    }
   }

  // Since this LagBFunction is already part of an Objective (and, therefore,
  // has an Observer), the method LagBFunction::set_dual_pairs() cannot be
  // invoked. Notice also that the FRealObjective to which this LagBFunction
  // belongs cannot be constructed here, nor that this LagBFunction is set as
  // the Function of its FRealObjective. This is because this FRealObjective
  // needs to have its LagBFunction when the method split_constraint() (and
  // thus the method Block2Index()) is invoked above.

  v_LBF[ h ]->add_dual_pairs( std::move( dp ) );
  }

 // release the Block- - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // this must be done before the BlockSolverConfig-uration, because
 // Solver::set_Block() is called there, and it can reasonably lock() the
 // sub-Block, which therefore need be un-lock()-ed

 // since the Block is going to be unlock()-ed, retire the identity from the
 // LagBFunctions
 lent.give_back();

 lck.unlock();

 // BlockSolverConfig-ure the individual inner Block - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // create the default BlockSolverConfig, dropping that of the previous
 // Block, if any, which only this object has (the LagBFunction got clones of
 // it) and which str_LagBF_BSCfg may have changed since, also from a "meta"
 // one to a plain one or the other way round
 delete f_DBSCfg;
 f_DBSCfg = nullptr;
 delete f_DBSCfg_map;
 f_DBSCfg_map = nullptr;
 if( ! LagBF_BSCfg.empty() ) {
  auto c = Configuration::deserialize( LagBF_BSCfg );
  f_DBSCfg = dynamic_cast< BlockSolverConfig * >( c );
  if( ! f_DBSCfg ) {
   // also accept a "meta" BlockSolverConfig (a map from Block classname() to
   // the BlockSolverConfig to use for it), dispatched per inner Block by
   // classname() in default_BSCfg_for(): this lets a single str_LagBF_BSCfg
   // configure inner Blocks of different types at once
   f_DBSCfg_map = dynamic_cast< SimpleConfiguration<
                   std::map< std::string , Configuration * > > * >( c );
   if( ! f_DBSCfg_map ) {
    delete c;
    throw( std::invalid_argument(
	    "LagrangianDualSolver: LagBF_BSCfg not a [meta]BlockSolverConfig" ) );
    }
   }
  }

 Index iW2BSCfg = 0;  // index in W2BSCfg
 for( Index i = 0 ; i < f_nsb ; ++i ) {
  Block * csbi = v_LBF[ i ]->get_inner_block();
  auto BSCi = default_BSCfg_for( csbi );

  if( ! WBSCfg.empty() ) {  // individual BlockSolverConfig provided
   Index h;                 // the index in WBSCfg

   if( W2BSCfg.empty() )    // in dense format
    h = i;
   else                     // in sparse format
    if( ( iW2BSCfg < W2BSCfg.size() ) && ( W2BSCfg[ iW2BSCfg ] == int( i ) ) )
     h = iW2BSCfg++;
    else
     h = WBSCfg.size();

   if( ( h < WBSCfg.size() ) &&
       ( WBSCfg[ h ] >= 0 ) && ( WBSCfg[ h ] < int( v_Cfg.size() ) ) )
    if( auto c = dynamic_cast< BlockSolverConfig * >( v_Cfg[ WBSCfg[ h ] ] ) )
     BSCi = c;
   }

  // the BlockSolverConfig is handed to the LagBFunction, which apply()-es
  // it (in additive mode, so as not to touch the Solver the sub-Block may
  // already have, say the inner Solver of another LagrangianDualSolver) the
  // first time it is compute()-d: a sub-Block that the inner Solver never
  // asks to compute(), say because it handles it as an "easy" one, never
  // gets a Solver [see LagBFunction::set_lazy_inner_BlockSolverConfig()];
  // a clone is given because the same BlockSolverConfig is typically used
  // for many sub-Block; a sub-Block without a BlockSolverConfig is never
  // supposed to be compute()-d, so its LagBFunction is told that it has no
  // inner Solver, whatever Solver the sub-Block may have, and it throws if
  // it is ever compute()-d [see LagBFunction::intInnrSlvr]
  if( BSCi )
   v_LBF[ i ]->set_lazy_inner_BlockSolverConfig( BSCi->clone() );
  else
   v_LBF[ i ]->set_par( LagBFunction::intInnrSlvr , -1 );
  }

 // ComputeConfig-ure the LagBFunction, with what set_par() has read and
 // checked already [see str_LagBF_CCfg]
 if( f_LagBF_CCfg )
  for( Index i = 0 ; i < f_nsb ; ++i )
   if( auto cc = LagBF_CCfg_for( v_LBF[ i ]->get_inner_block() ) )
    v_LBF[ i ]->set_ComputeConfig( cc );

 // BlockSolverConfig-ure the Lagrangian Dual Block as a whole - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // if a BlockSolverConfig is not present but a name is, load it from file
 if( ( ! f_BSCfg ) && ( ! LDBlck_BSCfg.empty() ) ) {
  auto BSC = Configuration::deserialize( LDBlck_BSCfg );
  f_BSCfg = dynamic_cast< BlockSolverConfig * >( BSC );
  if( ! f_BSCfg ) {
   delete BSC;
   throw( std::invalid_argument(
	    "LagrangianDualSolver: invalid BlockSolverConfig from file" ) );
   }
  }

 // if a BlockSolverConfig is present, apply() it; as for the sub-Block, the
 // apply() is done through a clone that is then kept, clear()-ed, as the
 // object that un-does this very configuration [see f_aBSCfg]
 if( f_BSCfg ) {
  // a sub-Block that has been given no BlockSolverConfig above may get its
  // Solver from this one: if so, its LagBFunction uses the first of them
  std::vector< Index > nslv( f_nsb );
  for( Index i = 0 ; i < f_nsb ; ++i )
   nslv[ i ] = v_LBF[ i ]->get_inner_block()->get_registered_solvers().size();

  f_aBSCfg = f_BSCfg->clone();
  f_aBSCfg->apply( LagrDual );
  f_aBSCfg->clear();

  for( Index i = 0 ; i < f_nsb ; ++i )
   if( ( v_LBF[ i ]->get_int_par( LagBFunction::intInnrSlvr ) < 0 ) &&
       ( v_LBF[ i ]->get_inner_block()->get_registered_solvers().size() >
	 nslv[ i ] ) )
    v_LBF[ i ]->set_par( LagBFunction::intInnrSlvr , int( nslv[ i ] ) );
  }
 
 #if CHECK_DS & 1
  // check that the Lagrangian Dual Block is correct - - - - - - - - - - - - -
  // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

  LagrDual->is_correct();
 #endif

 // register the inner Solver to the Lagrangian Dual Block - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // note that the inner Solver could in principal cause some other
 // Block[Solver]Config-uration to the inner Block of the LagBFunction via
 // their ComputeConfig; since there are plenty of other ways to obtain the
 // same result, this should not happen at least for BlockConfig if the
 // corresponding information was needed before

 register_inner_Solver();

 // register the appropriate UpdateSolver- - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // this is done *after* all other Block[Solver]Config-uration to ensure that
 // the UpdateSolver do not mess up with the first Solver registered to the
 // inner Block of the LagBFunction, that is the "crucial" one
 //
 // this used to be a problem when the original sub-Block was used, as
 // otherwise no UpdateSolver is attached to it but the LagBFunction uses a
 // copy and therefore the UpdateSolver is not registered there
 //
 // HOWEVER, THIS IS CONCEPTUALLY WRONG, AS A Modification COULD ARISE FROM
 // THE UN-lock()-ED Block AND BE MISSED BECAUSE THE UpdateSolver IS NOT
 // PROPERLY REGISTERED YET!!
 //
 // solving this likely requires re-thinking to the whole idea that Solver
 // are "positional", and add the concept of "Solver name" that can be used
 // in BlockSolverConfig to set the Solver and in LagBFunction to have a
 // positional-independent notion of what the inner Solver is. no time to
 // do this properly now
 //
 // fortunately, the issue no longer arise since the introduction of the
 // "father of LagBFunction trick", since no UpdateSolver is needed any
 // longer and the father is set early on in the process
 
 if( iBCopy )  {             // copying the sub-Block 
  v_US.resize( f_nsb );      // construct the UpdateSolvers vector
  // register an UpdateSolver to the original sub-Block so that any
  // Modification to it is immediately forwarded to the copy
  for( Index i = 0 ; i < f_nsb ; ++i ) {
   v_US[ i ] = new UpdateSolver( v_LBF[ i ]->get_inner_block() );
   v_component[ i ]->register_Solver( v_US[ i ] );
   }
  }
 // else nothing need be done, because the forwarding of the Modification
 // between the inner Block and their original father is already done by
 // LagBFunction::add_Modification() as the original father has been set
 // as the father Block of the LagBFunction
  
 /* previous version, not using the "father of the LagBFunction trick"
 else          // evicting the sub-Block
  // register an UpdateSolver to the original sub-Block (which now lives
  // in the LagBFunction) so that any Modification to it is immediately
  // forwarded to the former father as it were still its son; note that
  // the UpdateSolver forwards, as opposed to map_*, the Modification
  for( Index i = 0 ; i < f_nsb ; ++i ) {
   v_US[ i ] = new UpdateSolver( f_Block , nullptr , 2 );
   v_LBF[ i ]->get_inner_block()->register_Solver( v_US[ i ] );
   }
   */

 // give the components back to their fathers- - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // the LagBFunction have taken the components from their fathers; they are
 // given back until compute() needs them, so that the Block is whole for any
 // other Solver attached to it [see v_held]

 if( ! iBCopy ) {
  // add_Modification() reads v_held, f_held and f_comp_index on the thread
  // of whoever issues a Modification in a component, who owns it
  ComponentsLock locked( f_Block , v_component , f_id );
  // v_held last, and nothing of these if any throws: cleanup_LagrDual()
  // reads a nonempty v_held as all of them made
  try {
   f_comp_index.clear();
   for( Index i = 0 ; i < f_nsb ; ++i )
    f_comp_index[ v_component[ i ] ] = i;
   v_missed.assign( f_nsb , Lst_sp_Mod() );
   v_reweight.assign( f_nsb , false );
   v_inner_slvr.assign( f_nsb , {} );
   v_lbf_slvr.assign( f_nsb , nullptr );
   v_suspended.assign( f_nsb , false );
   v_held.assign( f_nsb , nullptr );
   }
  catch( ... ) {
   f_comp_index.clear();
   v_missed.clear();
   v_reweight.clear();
   v_inner_slvr.clear();
   v_lbf_slvr.clear();
   v_suspended.clear();
   v_held.clear();
   throw;
   }
  f_suspended = false;
  f_held = 1;
  release_components();
  }

 // and now, finally, all is done

 }  // end( LagrangianDualSolver::build_LagrDual )

/*--------------------------------------------------------------------------*/

bool LagrangianDualSolver::decompose( Block * b ,
                                      std::vector< Block * > & component ,
                                      double w )
{
 const auto & sb = b->get_nested_Blocks();
 if( sb.empty() )  // a leaf is not decomposable
  return( false );

 if( b != f_Block ) {
  // the abstract representation is what the shape is read from, so it has
  // to be there; note that this happens before the BlockConfig of the
  // component are applied, hence a BlockConfig that changed whether a Block
  // has Variable of its own would not be seen here
  b->generate_abstract_variables();
  b->generate_abstract_constraints();
  b->generate_objective();

  // the shape: everything of its own but the linking Constraint
  if( ( ! b->get_static_variable_groups().empty() ) ||
      ( ! b->get_dynamic_variable_groups().empty() ) )
   return( false );

  if( auto obj = b->get_objective() )
   if( obj->get_num_active_var() != 0 )
    return( false );
  }

 v_relaxed.push_back( b );
 v_relaxed_w.push_back( w );

 for( auto sbi : sb )
  if( ( ! Recursive ) ||
      ( ! decompose( sbi , component , w * sbi->get_objective_weight() ) ) ) {
   component.push_back( sbi );
   v_component_w.push_back( w );
   }

 return( true );

 }  // end( LagrangianDualSolver::decompose )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( int_LDSlv_iBCopy ):
   if( LagrDual )
    throw( std::logic_error( "changing iBCopy with registered Block" ) );
   iBCopy = bool( value );
   break;
  case( int_LDSlv_NNMult ):
   if( LagrDual )
    throw( std::logic_error( "changing NNMult with registered Block" ) );
   NNMult = bool( value );
   break;
  case( int_InnerS_WVarSCfg ):
   WVarSCfg = value;
   break;
  case( int_InnerS_WDualSCfg ):
   WDualSCfg = value;
   break;
  case( intRecursive ):
   if( LagrDual )
    throw( std::logic_error( "changing Recursive with registered Block" ) );
   Recursive = bool( value );
   break;
  case( intPoolLog ):
   PoolLog = bool( value );
   break;
  case( intPushCostToOwner ):
   PushCostToOwner = bool( value );
   set_PushCostToOwner();
   break;
  case( intSparseLagPairs ):
   if( LagrDual )
    throw( std::logic_error( "changing SparseLagPairs with registered "
                              "Block" ) );
   SparseLagPairs = bool( value );
   break;
  default:
   InnerSolver->set_par(  int_par_lds( par ) , value );
  }
 }

/*--------------------------------------------------------------------------*/
/*!!
void LagrangianDualSolver::set_par( idx_type par , double value )
{
 InnerSolver->set_par( dbl_par_lds( par ) , value );
 }
 !!*/
/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::set_par( idx_type par , std::string && value )
{
 switch( par ) {
  case( Solver::strLogFileName ):
   // Own the stream here: set_log() also forwards it to the inner solver,
   // so PPH and Bundle statistics share the same per-instance log.
   Solver::set_par( par , std::move( value ) );
   break;
  case( str_LDSlv_ISName ): {
   std::string tval( SMSpp_classname_normalise( std::move( value ) ) );
   if( ISName != tval ) {
    ISName = tval;
    unregister_inner_Solver();
    delete InnerSolver;  // owned, as in guts_of_destructor()
    InnerSolver = nullptr;
    auto ts = new_Solver( ISName );
    InnerSolver = dynamic_cast< CDASolver * >( ts );
    if( ! InnerSolver ) {
     delete ts;
     throw( std::logic_error( ISName + " not a CDASolver" ) );
     }
    apply_inner_ComputeConfig();
    register_inner_Solver();
    }
   break;
   }
  case( str_LDSlv_ISCfg ):
   if( ISCfg != value ) {
    std::swap( ISCfg , value );
    try {
     apply_inner_ComputeConfig();
     }
    catch( ... ) {  // a ComputeConfig that is not applied is not kept
     ISCfg = std::move( value );
     throw;
     }
    }
   break;
  case( str_LagBF_BCfg ):
   LagBF_BCfg = value;
   break;
  case( str_LagBF_BSCfg ):
   LagBF_BSCfg = value;
   break;
  case( str_LDBlck_BCfg ):
   LDBlck_BCfg = value;
   break;
  case( str_LDBlck_BSCfg ):
   LDBlck_BSCfg = value;
   break;
  case( str_LagBF_CCfg ):
   // read and checked here, so that a wrong file leaves the previous one
   if( LagBF_CCfg != value ) {
    auto c = value.empty() ? nullptr : read_LagBF_CCfg( value );
    delete f_LagBF_CCfg;
    f_LagBF_CCfg = c;
    LagBF_CCfg = std::move( value );
    }
   break;
  default:
   InnerSolver->set_par( str_par_lds( par ) , std::move( value  ) );
  }
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::set_par( idx_type par ,
				    std::vector< int > && value )
{
 switch( par ) {
  case( vint_LDSl_WBCfg ):
   WBCfg = value;
   break;
  case( vint_LDSl_W2BCfg ):
   W2BCfg = value;
   break;
  case( vint_LDSl_WBSCfg ):
   WBSCfg = value;
   break;
  case( vint_LDSl_W2BSCfg ):
   W2BSCfg = value;
   break;
  case( vintWhichPushCost ):
   WhichPushCost = value;
   std::sort( WhichPushCost.begin() , WhichPushCost.end() );
   set_PushCostToOwner();
   break;
  default:
   InnerSolver->set_par( vint_par_lds( par ) , std::move( value ) );
  }
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::set_par( idx_type par ,
				    std::vector< std::string > && value )
{
 switch( par ) {
  case( vstr_LDSl_Cfg ):
   FCfg = value;
   for( auto el : v_Cfg )
    delete el;
   v_Cfg.resize( FCfg.size() );
   for( Index i = 0 ; i < v_Cfg.size() ; ++i )
    v_Cfg[ i ] = Configuration::deserialize( FCfg[ i ] );
   break;
  case( vstr_LDSl_LagrSol ):
   LagrSol = std::move( value );
   break;
  default:
   InnerSolver->set_par( vstr_par_lds( par ) , std::move( value ) );
  }
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::set_ComputeConfig( const ComputeConfig * scfg )
{
 // the factory reset re-creates the inner Solver of the default classname,
 // to which the ComputeConfig of the inner Solver must not be applied
 if( ( ! scfg ) || ( ! scfg->diff() ) )
  ISCfg.clear();

 if( ! scfg ) {  // factory reset
  delete f_BCfg;
  f_BCfg = nullptr;
  delete f_BSCfg;
  f_BSCfg = nullptr;
  ThinComputeInterface::set_ComputeConfig();
  return;
  }

 // first of all check if the inner Solver is changing and act upon it
 for( const auto & pair : scfg->str_pars )
  if( pair.first == "str_LDSlv_ISName" )
   set_par( str_LDSlv_ISName , std::string( pair.second ) );

 // then, if no factory reset follows, give the inner Solver its own
 // ComputeConfig, so that the parameters of scfg forwarded to the inner
 // Solver come after it
 if( scfg->diff() )
  for( const auto & pair : scfg->str_pars )
   if( pair.first == "str_LDSlv_ISCfg" )
    set_par( str_LDSlv_ISCfg , std::string( pair.second ) );

 // now call the base ThinComputeInterface to do the bulk of work; note
 // that str_LDSlv_ISName and str_LDSlv_ISCfg are set twice (if ever), but
 // set_par( string ) does nothing if they do not change
 ThinComputeInterface::set_ComputeConfig( scfg );

 // finally, take care of extra_Configuration (if any)
 if( ! scfg->f_extra_Configuration )
  return;
 
 if( auto scpp = dynamic_cast< p_SConf_p_p >(
			                   scfg->f_extra_Configuration ) ) {
  if( scpp->f_value.first ) {
   clear_LD_BlockSolverConfig();
   f_BSCfg = dynamic_cast< p_BSC >( scpp->f_value.first );
   if( ! f_BSCfg )
    throw( std::invalid_argument(
       "LagrangianDualSolver::set_ComputeConfig: invalid extra_Config.fist"
				 ) );
   f_BSCfg = f_BSCfg->clone();  // keep a copy
   }

  if( scpp->f_value.second ) {
   clear_LD_BlockConfig();
   f_BCfg = dynamic_cast< p_BC >( scpp->f_value.second );
   if( ! f_BCfg )
    throw( std::invalid_argument(
       "LagrangianDualSolver::set_ComputeConfig: invalid extra_Config.second"
				 ) );
   f_BCfg = f_BCfg->clone();  // keep a copy
   }
  return;
  }

 if( auto BSC = dynamic_cast< p_BSC >( scfg->f_extra_Configuration ) ) {
  clear_LD_BlockSolverConfig();
  f_BSCfg = BSC->clone();  // keep a copy
  return;
  }
  
 if( auto BC = dynamic_cast< p_BC >( scfg->f_extra_Configuration ) ) {
  clear_LD_BlockConfig();
  f_BCfg = BC->clone();  // keep a copy
  return;
  }

 throw( std::invalid_argument(
         "LagrangianDualSolver::set_ComputeConfig: invalid extra_Config" ) );
   
 }  // end( LagrangianDualSolver::set_ComputeConfig )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::apply_inner_ComputeConfig( void )
{
 if( ISCfg.empty() )
  return;

 auto c = Configuration::deserialize( ISCfg );
 auto cc = dynamic_cast< ComputeConfig * >( c );
 if( ! cc ) {
  delete c;
  throw( std::invalid_argument(
		 "LagrangianDualSolver::apply_inner_ComputeConfig: " + ISCfg +
		 " is not a readable ComputeConfig" ) );
  }

 InnerSolver->set_ComputeConfig( cc );
 delete cc;

 }  // end( LagrangianDualSolver::apply_inner_ComputeConfig )

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

int LagrangianDualSolver::compute( bool changedvars )
{
 // the mutex is taken before, and given back after, all the objects below,
 // so that what their destructors do (locking the components again and
 // releasing them) is under it as well [see ComponentUnlock]
 std::unique_lock< Solver > guard( *this );

 // the components are claimed before f_Block is locked, so that waiting
 // for another LagrangianDualSolver to give them back leaves f_Block, and
 // the components, to its inner Solver [see ComponentClaim]
 ComponentClaim claim( *this );

 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->lock( f_id ) ) ) {
  throw( std::runtime_error(
                       "LagrangianDualSolver: unable to lock the Block" ) );
  }

 // f_Block stays locked until the call ends, after the components are given
 // back: while they are held, they are the sons of the LagBFunction and
 // have the Lagrangian costs, and no other Solver of f_Block, in another
 // thread, has to see them so; only the components are unlocked while the
 // inner Solver runs [see ComponentUnlock], for the LagBFunction to lock
 // them. Hence, an exception, also of process_outstanding_Modification()
 // refusing a change that is not supported, leaves the Block unlocked, as it
 // was before the call
 BlockUnlock unlock_block( owned ? nullptr : f_Block , f_id );

 // the components are held for as long as the inner Solver runs, and
 // already while the outstanding Modification are processed: those of the
 // Variable of a component find the component through the Lagrangian Dual
 // [see Block2Index()], which is its father only while it is held
 ComponentHold hold( *this );

 process_outstanding_Modification();

 /* This is no longer needed, since these Modification happen when
    f_play_dumb == true in the inner LagBFunction

 // if iBCopy == false, inhibit all Modification from the UpdateSolver; these
 // would reach the (disconnected) original Block, but there is no reason for
 // this because these are all "local" changes that will be undone at the end
 // of the solution process, so the Solver attached to the father (and other
 // ancestors) have no reason to act upon them
 if( ! iBCopy )
  for( auto us : v_US )
   us->inhibit_Modification( true );
   */

 ComponentUnlock unlocked( *this );  // for the LagBFunction to lock them

 // the inner Solver of the components are this Solver's only, and what they
 // have before the call tells which ones the call adds [see v_inner_slvr]
 std::vector< std::vector< Solver * > > before;

 // an exception of the inner Solver (say, a std::bad_alloc), or of the
 // inner Solver of the components when they are registered again [see
 // take_components_over()], leaves this Solver unlocked and, if iBCopy ==
 // false, the components with their original objective, as the next Solver
 // of their father expects them
 int res;
 try {
  if( ! iBCopy ) {
   take_components_over();
   before.resize( f_nsb );
   for( Index i = 0 ; i < f_nsb ; ++i ) {
    const auto & rs =
     v_LBF[ i ]->get_inner_block()->get_registered_solvers();
    before[ i ].assign( rs.begin() , rs.end() );
    }
   }

  f_direction_value = std::numeric_limits< double >::quiet_NaN();
  set_conditional_bound( true );
  res = InnerSolver->compute( changedvars );

  // the nearer (B) is to have a solution, the further the inner Solver has
  // to go for the value of the Lagrangian Dual to say that it has none: if
  // it has stopped before, the violation may already prove it
  if( ( ( res == kStopIter ) || ( res == kLowPrecision ) ) &&
      InnerSolver->has_dual_solution() ) {
   violation_to_multipliers();
   if( ! std::isnan( certificate_value( nullptr , false ) ) )
    res = kUnbounded;
   InnerSolver->get_var_solution();  // the multipliers it has stopped at
   }
  }
 catch( ... ) {
  // the components are locked again before their objective is written: a
  // component it cannot lock nests the exception, which is thrown after
  std::exception_ptr relock;
  try {
   unlocked.relock();
   }
  catch( ... ) {
   relock = std::current_exception();
   }
  if( ! iBCopy )
   try {
    for( auto lbf : v_LBF )
     lbf->cleanup_inner_objective();
    for( Index i = 0 ; i < before.size() ; ++i )
     record_inner_Solvers( i , before[ i ] );
    }
   catch( ... ) {}  // the first exception is the one that tells what failed
  if( relock )
   std::rethrow_exception( relock );
  throw;
  }

 // the components are locked again before their objective is written back
 // [see LagBFunction::cleanup_inner_objective()]; one that cannot be is
 // said after
 std::exception_ptr relock;
 try {
  unlocked.relock();
  }
 catch( ... ) {
  relock = std::current_exception();
  }

 if( ! iBCopy )
  for( Index i = 0 ; i < before.size() ; ++i )
   record_inner_Solvers( i , before[ i ] );

 // if iBCopy == false, bring back the inner Block to its original objective
 // "like if nothing ever happened",
 if( ! iBCopy ) {
  for( auto lbf : v_LBF )
   lbf->cleanup_inner_objective();
   /* and re-enable the Modification from the UpdateSolver - no longer needed
   for( auto us : v_US )
    us->inhibit_Modification( false );
    */
  }

 if( relock )
  std::rethrow_exception( relock );

 // because the inner Solver is solving the dual of the original Block,
 // the unbounded an unfeasible return states have to be exchanged
 if( res == kUnbounded )
  res = kInfeasible;
 else
  if( res == kInfeasible )
   res = kUnbounded;

 f_status = res;

 // what the global pools of the LagBFunction did since the last line
 if( PoolLog && f_log ) {
  unsigned long moved = 0;
  unsigned long purged = 0;
  for( auto lbf : v_LBF ) {
   moved += lbf->get_pool_moved();
   purged += lbf->get_pool_purged();
   }
  *f_log << "LagrangianDualSolver: global pools, " << moved - f_pool_moved_log
         << " entries moved to the new sides, " << purged - f_pool_purged_log
         << " deleted" << std::endl;
  f_pool_moved_log = moved;
  f_pool_purged_log = purged;
  }

 return( res );

 }  // end( LagrangianDualSolver::compute )

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::write_var_solution( Configuration * solc ,
					       bool lagr )
{
 if( ! LagrDual )
  throw( std::logic_error(
    "LagrangianDualSolver::get_var_solution: Lagrangian Dual not formed" ) );

 ComponentHold hold( *this );
 ComponentUnlock unlocked( *this );
 try {
  get_var_solution_held( solc , lagr );
  }
 catch( ... ) {
  unlocked.relock();  // a component it cannot lock nests the exception
  throw;
  }

 }  // end( LagrangianDualSolver::write_var_solution )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::get_var_solution_held( Configuration * solc ,
						  bool lagr )
{
 // pick up the proper Configuration for get_dual_solution(), if any
 Configuration * dcfg = nullptr;
 if( ( WDualSCfg >= 0 ) && ( WDualSCfg < int( v_Cfg.size() ) ) )
  dcfg = v_Cfg[ WDualSCfg ];
 
 // call get_dual_solution() to ensure that the optimal convex multipliers
 // are written as the important_linearization_coefficients() of the
 // LagBFunction
 InnerSolver->get_dual_solution( dcfg );

 lagr = lagr && ( ! LagrSol.empty() );

 // the Lagrangian solutions are at the multipliers of the bound, which need
 // not be those of the last evaluation
 if( lagr )
  InnerSolver->get_var_solution();

 // define a lambda that does the solution (computation and) retrieval
 // for a specific sub-Block; mcfg is what map_back_solution() is given if
 // the sub-Block is a copy
 auto getsoli = [ this , lagr ]( Index i ,
				Configuration * mcfg = nullptr ) -> void {
  if( lagr && in_LagrSol( i ) ) {
   write_Lagrangian_solution( i , mcfg , false );
   return;
   }

  Index szi = v_LBF[ i ]->get_int_par( C05Function::intGPMaxSz );
  if( ! szi ) {
   // intGPMaxSz == 0 is the conventional flag set by the inner Solver
   // when it does not need a global pool of linearizations for this
   // LagBFunction (typically because it represents it inline rather
   // than by cutting planes). In that case the inner Solver has
   // already taken care of writing the primal optimal solution into
   // v_LBF[ i ]'s inner Block via the InnerSolver->get_dual_solution()
   // call above, and only the map_back_solution step remains, if the
   // sub-Block was R3Block-copied.
   if( iBCopy )
    v_component[ i ]->map_back_solution(
			  v_LBF[ i ]->get_nested_Block( 0 ) , nullptr , mcfg );
   return;
   }
  auto & lc = v_LBF[ i ]->get_important_linearization_coefficients();
  if( lc.empty() )
   throw( std::invalid_argument(
       "LagrangianDualSolver::get_var_solution: no coefficients stored" ) );

  Index pos;
  if( lc.size() == 1 )        // the solution is already computed
   pos = lc.front().first;    // this is its position
  else {
   // the solution need be computed: find a free spot where to put it
   for( pos = 0 ; pos < szi ; ++pos )
    if( ! v_LBF[ i ]->is_linearization_there( pos ) )
     break;

   // if no free spot can be found, put it anywhere
   if( pos == szi )
    pos = 0;

   // compute the solution and store it in the global pool
   v_LBF[ i ]->store_combination_of_linearizations( lc , pos );

   // now the important linearization is in the pool, recall this
   LinearCombination nlc( { std::pair( pos ,
				       Function::FunctionValue( 1 ) ) } );
   v_LBF[ i ]->set_important_linearization( std::move( nlc ) );
   }

  // if necessary move the solution back from the global pool to the Block
  v_LBF[ i ]->global_pool_to_block( pos );

  // if sub-Block is a copy, map_back the solution to the original
  if( iBCopy )
    v_component[ i ]->map_back_solution(
			  v_LBF[ i ]->get_nested_Block( 0 ) , nullptr , mcfg );
  };

 auto SCvi =
  dynamic_cast< SimpleConfiguration< std::vector< int > > * >( solc );
 if( SCvi ) {
  assert( std::is_sorted( SCvi->value().begin() , SCvi->value().end() ) );
  if( ( ! SCvi->value().empty() ) && ( ( SCvi->value().front() < 0 ) ||
      ( Index( SCvi->value().back() ) >= f_nsb ) ) )
   throw( std::invalid_argument(
  "LagrangianDualSolver::get_var_solution: wrong indices in solc->value" ) );

  for( auto el : SCvi->value() )
   getsoli( el );
  }
 else
  if( auto SCmc = dynamic_cast< p_SConf_m_s_c >( solc ) ) {
   // the "meta" format [see Solver::get_var_solution()]: a sub-Block is
   // written whole if it or a Block below it is chosen, all of them if the
   // Block of this Solver is; the Configuration for map_back_solution() is
   // the one of its classname(), if any
   const auto & cls = SCmc->value();
   const bool all = cls.count( "*" ) || cls.count( f_Block->classname() );
   for( Index i = 0 ; i < f_nsb ; ++i )
    if( all || has_selected( v_component[ i ] , cls ) ) {
     const auto it = cls.find( v_component[ i ]->classname() );
     getsoli( i , it != cls.end() ? it->second : nullptr );
     }
   }
  else
   for( Index i = 0 ; i < f_nsb ; ++i )
    getsoli( i );

 }  // end( LagrangianDualSolver::get_var_solution_held )

/*--------------------------------------------------------------------------*/

Solver * LagrangianDualSolver::component_solver( Index b ) const
{
 const auto & slvs = v_LBF[ b ]->get_nested_Block( 0 )->
                                               get_registered_solvers();
 const Index i = v_LBF[ b ]->get_int_par( LagBFunction::intInnrSlvr );
 if( i >= slvs.size() )
  return( nullptr );

 return( *std::next( slvs.begin() , i ) );

 }  // end( LagrangianDualSolver::component_solver )

/*--------------------------------------------------------------------------*/

bool LagrangianDualSolver::easy_component( Index b ) const
{
 // the master problem of the inner Solver registers the inner Block of an
 // easy component as a sub-Block of its own, making itself its father
 const auto ib = v_LBF[ b ]->get_inner_block();
 return( ib && ( ib->get_f_Block() != v_LBF[ b ] ) );

 }  // end( LagrangianDualSolver::easy_component )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::get_dual_solution( Configuration * solc )
{
 if( ! LagrDual )
  throw( std::logic_error(
    "LagrangianDualSolver::get_dual_solution: Lagrangian Dual not formed" ) );

 ComponentHold hold( *this );
 ComponentUnlock unlocked( *this );
 try {
  get_dual_solution_held( solc );
  }
 catch( ... ) {
  unlocked.relock();  // a component it cannot lock nests the exception
  throw;
  }

 }  // end( LagrangianDualSolver::get_dual_solution )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::get_dual_direction( Configuration * dirc )
{
 if( ! LagrDual )
  throw( std::logic_error(
    "LagrangianDualSolver::get_dual_direction: Lagrangian Dual not formed" ) );

 f_direction_value = std::numeric_limits< double >::quiet_NaN();

 ComponentHold hold( *this );
 ComponentUnlock unlocked( *this );
 try {
  if( InnerSolver->has_dual_solution() ) {
   violation_to_multipliers();
   f_direction_value = certificate_value( dirc , true );
   }

  if( std::isnan( f_direction_value ) ) {
   InnerSolver->get_var_solution();
   f_direction_value = certificate_value( dirc , true );
   }

  if( ! std::isnan( f_direction_value ) )
   write_relaxed_duals();
  InnerSolver->get_var_solution();  // the multipliers it has stopped at
  }
 catch( ... ) {
  unlocked.relock();  // a component it cannot lock nests the exception
  throw;
  }

 }  // end( LagrangianDualSolver::get_dual_direction )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::get_dual_solution_held( Configuration * solc )
{
 // pick up the proper Configuration for get_var_solution(), if any
 Configuration * cfg = nullptr;
 if( ( WVarSCfg >= 0 ) && ( WVarSCfg < int( v_Cfg.size() ) ) )
  cfg = v_Cfg[ WVarSCfg ];

 InnerSolver->get_var_solution( cfg );  // call get_var_solution()

 // the duals of a component that the inner Solver handles as an "easy" one
 // are written by the inner Solver, and only by get_var_solution() with a
 // Configuration asking for them: without any, they would stay with
 // whatever value they had
 const bool easy_duals = cfg;

 // define a Lambda which does the configuration - - - - - - - - - - - - - -
 // Notice that this lambda cannot be static in its current form, since it
 // captures the "this" pointer. If "lcfg" were static, the "this" pointer
 // within this lambda would always point to the same LagrangianDualSolver
 // object (namely, the one associated with the initialization of "lcfg"),
 // making this code wrong if other instances of LagrangianDualSolver call
 // this function.
 // a component is solved again within the time it has left [see the lambda
 // below], also after a stop on a time or iteration limit, since the duals
 // have to be at the multipliers of the bound whatever compute() has
 // returned [see has_dual_solution()]; after kStopTime no time is left,
 // and the solve has no limit
 const double left = inner_time_left();

 auto lcfg = [ this , left , easy_duals ]( Index b , Configuration * cfg ) {
  if( ( ! easy_duals ) && easy_component( b ) )
   throw( std::logic_error( "LagrangianDualSolver::get_dual_solution: "
     "component " + std::to_string( b ) + " is easy in the inner Solver, "
     "whose duals it writes only if int_InnerS_WVarSCfg is the index in "
     "vstr_LDSl_Cfg of a Configuration that asks for them" ) );

  auto LSBb = v_LBF[ b ]->get_nested_Block( 0 );

  // a copy is made with its Variable only [see map_copy_variables()]: its
  // Constraint, where the duals of the component are written and from
  // where they are mapped back, are made the first time they are asked
  if( iBCopy )
   LSBb->generate_abstract_constraints();

  // the duals the master problem has written for an easy component are not at
  // the multipliers of the bound, unless they are found again there
  if( easy_component( b ) && in_LagrSol( b ) ) {
   write_Lagrangian_solution( b , cfg , true );
   return;
   }

  // a component that the inner Solver handles as an "easy" one, or that has
  // never been compute()-d and therefore has no Solver yet: its dual values
  // are those the inner Solver has written, which are only mapped back if
  // the sub-Block is a copy
  if( easy_component( b ) ||
      v_LBF[ b ]->lazy_inner_BlockSolverConfig_pending() ) {
   if( iBCopy )
    v_component[ b ]->map_back_solution( LSBb , nullptr , cfg );
   return;
   }

  // ask it to the Solver that was used to compute() the inner Block; if it
  // has no dual solution now, typically because the Objective of the
  // component has been put back after compute(), or the one it has is of
  // another point (the inner Solver need not have evaluated the component
  // last at the multipliers it returns, see
  // LagBFunction::computed_at_current_point()), the component is solved
  // again at the multipliers of the solution, which is where its duals
  // belong: those of another point, together with the value at these
  // multipliers, give no valid linearization of the value of the Lagrangian
  // dual as a function of the data of the component; a component whose
  // Solver has had no dual solution even after
  // being solved again (say, it solves the sub-Block as an integer MILP)
  // is not solved again any more, leaving the Constraint of the component
  // with the dual value they had
  auto SBSb = dynamic_cast< CDASolver * >( component_solver( b ) );
  if( ! SBSb )
   return;

  bool again = false;
  if( ( ( ! SBSb->has_dual_solution() ) ||
        ( ! v_LBF[ b ]->computed_at_current_point() ) ) &&
      ( ! v_no_dual[ b ] ) ) {
   solve_component( b , left );
   again = true;
   v_no_dual[ b ] = ! SBSb->has_dual_solution();
   }

  if( SBSb->has_dual_solution() ) {
   write_component_duals( b , SBSb , cfg );
   if( iBCopy )  // the sub-Block is a copy
    v_component[ b ]->map_back_solution( LSBb , nullptr , cfg );
   }

  if( again && ( ! iBCopy ) )
   v_LBF[ b ]->cleanup_inner_objective();
  };
 
 // if solc == nullptr get the dual solutions of all sub-Block with nullptr
 // Configuration- - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 if( ! solc ) {
  for( Index i = 0 ; i < f_nsb ; ++i )
   lcfg( i , nullptr );

  goto get_duals;  // then go to also get those of the relaxed constraints
  }

 // the case of std::map< std::string , Configuration * >- - - - - - - - - -
 if( auto c = dynamic_cast< p_SConf_m_s_c >( solc ) ) {
  // the "meta" format [see Solver::get_var_solution()]: the Block of this
  // Solver chosen means all of it; a sub-Block chosen gets the
  // Configuration of its classname(), one with a chosen Block below it the
  // whole map, which its Solver reads from there on
  const auto & cls = c->value();
  if( cls.count( "*" ) || cls.count( f_Block->classname() ) ) {
   for( Index i = 0 ; i < f_nsb ; ++i )
    lcfg( i , nullptr );
   goto get_duals;
   }

  for( Index i = 0 ; i < f_nsb ; ++i ) {
   const auto it = cls.find( v_component[ i ]->classname() );
   if( it != cls.end() )
    lcfg( i , it->second );
   else
    if( has_selected( v_component[ i ] , cls ) )
     lcfg( i , solc );
   }

  if( cls.count( RelaxedKey ) )
   goto get_duals;

  return;
  }

 // the case of std::vector< std::pair< int , Configuration * > >- - - - - -
 if( auto c = dynamic_cast< SimpleConfiguration< std::vector< std::pair<
                            int  , Configuration * > > > * >( solc ) ) {
  bool get_rel = false;
  for( auto el : c->f_value )
   if( ( el.first < 0 ) || ( el.first >= int( f_nsb ) ) )
    get_rel = true;
   else
    lcfg( el.first , el.second );

  if( get_rel )
   goto get_duals;

  return;
  }

 // the case of std::vector< std::pair< int , int > >- - - - - - - - - - - -
 if( auto c = dynamic_cast< SimpleConfiguration< std::vector< std::pair<
                            int  , int > > > * >( solc ) ) {
  bool get_rel = false;
  for( auto el : c->f_value )
   if( ( el.first < 0 ) || ( el.first >= int( f_nsb ) ) )
    get_rel = true;
   else
    lcfg( el.first ,
	  ( ( el.second >= 0 ) && ( el.second < int( v_Cfg.size() ) ) ) ?
	  v_Cfg[ el.second ] : nullptr );

  if( get_rel )
   goto get_duals;

  return;
  }

 // the case of std::vector< Configuration * > - - - - - - - - - - - - - - -
 if( auto c = dynamic_cast< SimpleConfiguration< std::vector< Configuration *
                                                 > > * >( solc ) ) {
  for( Index i = 0 ; i < c->f_value.size() ; ++i )
   if( i > f_nsb )
    goto get_duals;
   else
    lcfg( i , c->f_value[ i ] );

  return;
  }

 // the case of std::vector< int > - - - - - - - - - - - - - - - - - - - - -
 if( auto c = dynamic_cast< SimpleConfiguration< std::vector< int > > * >(
								  solc ) ) {
  for( Index i = 0 ; i < c->f_value.size() ; ++i )
   if( i > f_nsb )
    goto get_duals;
   else {
    auto h = c->f_value[ i ];
    lcfg( i , ( ( h >= 0 ) && ( h < int( v_Cfg.size() ) ) )
	      ? v_Cfg[ h ] : nullptr );
    }

  return;  // if none of the above, do nothing
  }

 throw( std::invalid_argument(
    "LagrangianDualSolver::get_dual_solution: wrong Configuration type" ) );

 // get the duals of the relaxed constraints - - - - - - - - - - - - - - - -

 get_duals:

 write_relaxed_duals();

 }  // end( LagrangianDualSolver::get_dual_solution_held )

/*--------------------------------------------------------------------------*/
/*-------------------------- PROTECTED METHODS -----------------------------*/
/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::clear_LD_BlockSolverConfig( bool keepcfg )
{
 if( LagrDual && f_aBSCfg )  // un-do the configuration of the Lagrangian
  f_aBSCfg->apply( LagrDual );  // Dual, i.e., remove the Solver it put there

 delete f_aBSCfg;
 f_aBSCfg = nullptr;

 if( ! keepcfg ) {
  delete f_BSCfg;
  f_BSCfg = nullptr;
  }
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::clear_LD_BlockConfig( bool keepcfg )
{
 if( ! f_BCfg )
  return;

 if( LagrDual ) {
  if( keepcfg ) {
   auto BC = f_BCfg->clone();
   BC->clear();
   BC->apply( LagrDual );
   delete BC;
   }
  else {
   f_BCfg->clear();
   f_BCfg->apply( LagrDual );
   }
  }

 if( ! keepcfg ) {
  delete f_BCfg;
  f_BCfg = nullptr;
  }
 }

/*--------------------------------------------------------------------------*/

BlockSolverConfig * LagrangianDualSolver::default_BSCfg_for( Block * inner )
 const
{
 if( f_DBSCfg_map ) {
  // exact classname() match wins; otherwise fall back to the reserved "*"
  // catch-all entry (the BlockSolverConfig for "every other" inner Block), if
  // any. This lets a single (meta) str_LagBF_BSCfg express "this Solver for
  // the ThermalUnitBlock, that Solver for all the others", and compose the
  // same way across nesting levels.
  auto it = f_DBSCfg_map->f_value.find( inner->classname() );
  if( it == f_DBSCfg_map->f_value.end() )
   it = f_DBSCfg_map->f_value.find( "*" );
  if( it != f_DBSCfg_map->f_value.end() )
   return( dynamic_cast< BlockSolverConfig * >( it->second ) );
  return( nullptr );
  }
 return( f_DBSCfg );

 }  // end( LagrangianDualSolver::default_BSCfg_for )

/*--------------------------------------------------------------------------*/

ComputeConfig * LagrangianDualSolver::LagBF_CCfg_for( Block * inner ) const
{
 // the "meta" one is dispatched as in default_BSCfg_for()
 using MetaConfig = SimpleConfiguration<
                             std::map< std::string , Configuration * > >;
 if( auto m = dynamic_cast< MetaConfig * >( f_LagBF_CCfg ) ) {
  auto it = m->f_value.find( inner->classname() );
  if( it == m->f_value.end() )
   it = m->f_value.find( "*" );
  if( it != m->f_value.end() )
   return( dynamic_cast< ComputeConfig * >( it->second ) );
  return( nullptr );
  }
 return( dynamic_cast< ComputeConfig * >( f_LagBF_CCfg ) );

 }  // end( LagrangianDualSolver::LagBF_CCfg_for )

/*--------------------------------------------------------------------------*/

Configuration * LagrangianDualSolver::read_LagBF_CCfg(
					       const std::string & file )
{
 const std::string pre = "LagrangianDualSolver::set_par: str_LagBF_CCfg " +
                         file + " ";

 Configuration * c = nullptr;
 try {
  c = Configuration::deserialize( file );
  }
 catch( ... ) {
  c = nullptr;
  }
 if( ! c )
  throw( std::invalid_argument( pre + "cannot read" ) );

 // the ComputeConfig, one or those of a "meta" one
 std::vector< ComputeConfig * > ccs;
 if( auto cc = dynamic_cast< ComputeConfig * >( c ) )
  ccs.push_back( cc );
 else
  if( auto m = dynamic_cast< SimpleConfiguration<
                     std::map< std::string , Configuration * > > * >( c ) ) {
   for( const auto & e : m->f_value )
    ccs.push_back( dynamic_cast< ComputeConfig * >( e.second ) );
   }
 if( ccs.empty() ||
     ( std::find( ccs.begin() , ccs.end() , nullptr ) != ccs.end() ) ) {
  delete c;
  throw( std::invalid_argument( pre + "is not a ComputeConfig" ) );
  }

 // the parameters that the LagBFunction keeps for itself
 static const std::set< std::string > allowed = {
  "intNoSol" , "intChkState" , "intPoolExtMem" , "intPoolQuadMem" ,
  "intPoolSides" , "dblCostTol" , "strChkCfg" };

 std::string why;
 for( auto cc : ccs ) {
  if( ! cc->diff() ) {
   why = "is not differential";
   break;
   }
  if( cc->f_extra_Configuration ) {
   why = "has an extra Configuration";
   break;
   }
  std::vector< std::string > names;
  for( const auto & pr : cc->int_pars )  names.push_back( pr.first );
  for( const auto & pr : cc->dbl_pars )  names.push_back( pr.first );
  for( const auto & pr : cc->str_pars )  names.push_back( pr.first );
  for( const auto & pr : cc->vint_pars ) names.push_back( pr.first );
  for( const auto & pr : cc->vdbl_pars ) names.push_back( pr.first );
  for( const auto & pr : cc->vstr_pars ) names.push_back( pr.first );
  for( const auto & n : names )
   if( ! allowed.count( n ) ) {
    why = n + " is not a parameter that str_LagBF_CCfg may set";
    break;
    }
  if( ! why.empty() )
   break;

  // the file of strChkCfg is read by LagBFunction::set_chk_cfg(), which
  // throws if it cannot: this is checked here, so that set_Block() cannot
  for( const auto & pr : cc->str_pars )
   if( ( pr.first == "strChkCfg" ) && ( ! pr.second.empty() ) ) {
    Configuration * chk = nullptr;
    try {
     chk = Configuration::deserialize( pr.second );
     }
    catch( ... ) {
     chk = nullptr;
     }
    if( ! chk ) {
     why = "strChkCfg " + pr.second + " cannot be read";
     break;
     }
    delete chk;
    }
  if( ! why.empty() )
   break;
  }

 if( ! why.empty() ) {
  delete c;
  throw( std::invalid_argument( pre + why ) );
  }

 return( c );

 }  // end( LagrangianDualSolver::read_LagBF_CCfg )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::clear_inner_BlockSolverConfig( void )
{
 // each LagBFunction un-does the BlockSolverConfig it has been given, if it
 // has applied it, and deletes it
 if( LagrDual )
  for( auto lbf : v_LBF )
   if( lbf )
    lbf->set_lazy_inner_BlockSolverConfig( nullptr );

 }  // end( LagrangianDualSolver::clear_inner_BlockSolverConfig )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::clear_inner_BlockConfig( void )
{
 if( ! LagrDual )
  return;

 if( ( ! f_DBCfg ) && ( v_Cfg.empty() || WBCfg.empty() ) )
  return;

 Index iW2BCfg = 0;  // index in W2BCfg
 for( Index i = 0 ; i < f_nsb ; ++i ) {
  BlockConfig * BCi = f_DBCfg;  // the default individual BlockConfig

  if( ! WBCfg.empty() ) {  // individual BlockConfig are provided
   Index h;                // the index in WBCfg

   if( W2BCfg.empty() )    // in dense format
    h = i;
   else                     // in sparse format
    if( ( iW2BCfg < W2BCfg.size() ) && ( W2BCfg[ iW2BCfg ] == int( i ) ) )
     h = iW2BCfg++;
    else
     h = WBCfg.size();
 
   if( ( h < WBCfg.size() ) &&
       ( WBCfg[ h ] >= 0 ) && ( WBCfg[ h ] < int( v_Cfg.size() ) ) )
    if( auto c = dynamic_cast< BlockConfig * >( v_Cfg[ WBCfg[ h ] ] ) )
     BCi = c;
   }

  if( BCi && ( i < v_LBF.size() ) && v_LBF[ i ] ) {  // if one is specified
   BCi = BCi->clone();                           // clone it
   BCi->clear();                                 // clear it
   BCi->apply( v_LBF[ i ]->get_inner_block() );  // apply it
   delete BCi;                                   // delete it
   }

  if( ! WBCfg.empty() ) {
   if( W2BCfg.empty() ) {
    if( i >= WBCfg.size() )
     break;
    }
   else
    if( iW2BCfg >= W2BCfg.size() )
     break;
   }
  }
 }  // end( LagrangianDualSolver::clear_inner_BlockConfig )

/*--------------------------------------------------------------------------*/

Index LagrangianDualSolver::index_of_static_constraint(
						 const FRowConstraint * con )
{
 if( scon_to_idx.empty() )
  return( InINF );

 assert( std::is_sorted( scon_to_idx.begin() , scon_to_idx.end() ) );
 auto it = upper_bound( scon_to_idx.begin() , scon_to_idx.end() ,
                        std::make_tuple( con , 0 , 0 ),
                        []( const auto & a , const auto & b ) {
                         return( std::get< 0 >( a ) < std::get< 0 >( b ) );
			 } );

 // it now refers to the first (group of) element(s) greater than i
 if( it == scon_to_idx.begin() )  // all elements are greater
  return( InINF );                // it is not there

 --it;  // the previous group is the one it belongs to

 // compute the distance from the first element of the constraint group
 auto dist = std::distance( static_cast< const FRowConstraint * >(
					       std::get< 0 >( *it ) ) , con );

 if( ( dist >= 0 ) && ( Index( dist ) < std::get< 2 >( *it ) ) )
  return( std::get< 1 >( *it ) + Index( dist ) );  // it belongs to this group

 return( InINF );  // it doesn't exist

 }  // end( LagrangianDualSolver::index_of_static_constraint )

/*--------------------------------------------------------------------------*/

Index LagrangianDualSolver::index_of_dynamic_constraint(
						  const FRowConstraint * con )
{
 assert( std::is_sorted( dcon_to_idx.begin() , dcon_to_idx.end() ) );
 auto it = lower_bound( dcon_to_idx.begin() , dcon_to_idx.end() ,
                        std::make_pair( con , 0 ) ,
                        []( const auto & a , const auto & b ) {
                         return( a.first < b.first );
                         } );

 if( ( it != dcon_to_idx.end() ) && ( it->first == con ) )
  return( it->second );

 return( InINF );
 }

/*--------------------------------------------------------------------------*/

FRowConstraint * LagrangianDualSolver::static_constraint_with_index( Index i )
{
 #ifdef NDEBUG
  if( ( i >= static_cons ) || idx_to_scon.empty() )
   throw( std::invalid_argument(
	       "LagrangianDualSolver::invalid index of static constraint" ) );

  assert( std::is_sorted( idx_to_scon.begin() , idx_to_scon.end() ) );
 #endif

 auto it = upper_bound( idx_to_scon.begin() , idx_to_scon.end() ,
                        std::make_pair( i , nullptr ) ,
                        [ & ]( auto & p1 , auto & p2 ) {
                         return( p1.first < p2.first );
                         } );

 // it now refers to the first (group of) element(s) greater than i
 #ifdef NDEBUG
  if( it == idx_to_scon.begin() )  // all elements are greater
   throw( std::invalid_argument(
			 "LagrangianDualSolver::inconsistent idx_to_scon" ) );
 #endif

 --it;  // the previous group is the one it belongs to

 return( it->second + ( i - it->first ) );
 }

/*--------------------------------------------------------------------------*/

bool LagrangianDualSolver::to_be_reversed( const FRowConstraint & con )
{
 if( f_max ) {  // maximization problem
  if( con.get_lhs() == -Inf< RowConstraint::RHSValue >() )  // <= constraint
   return( true );
  }
 else           // minimization problem
  if( con.get_rhs() == Inf< RowConstraint::RHSValue >() )    // >= constraint
   return( true );

 return( false );
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::write_relaxed_duals( void )
{
 if( ! LagrDual )
  return;

 auto Ls = LagrDual->get_static_variable_v< ColVariable >( "Lambda_s" );
 auto Lsit = Ls->begin();
 auto Ld = LagrDual->get_dynamic_variable< ColVariable >( "Lambda_d" );
 auto Ldit = Ld->begin();

 // the Lagrangian variables come in the order in which the constraints were
 // scanned, which is the storage order of the groups, so the same walk
 // gives back the duals
 auto write_duals = [ & ]( const Vec_Group & groups , auto & it ) {
  for( const auto & group : groups ) {
   if( ! group )
    continue;
   group->for_each_as< FRowConstraint >( [ & ]( FRowConstraint & con ) {
     auto val = ( it++ )->get_value();
     if( NNMult && to_be_reversed( con ) )
      val = - val;
     con.set_dual( val );
     } );
   }
  };

 for( auto rb : v_relaxed )
  write_duals( rb->get_static_constraint_groups() , Lsit );

 for( auto rb : v_relaxed )
  write_duals( rb->get_dynamic_constraint_groups() , Ldit );

 }  // end( LagrangianDualSolver::write_relaxed_duals )

/*--------------------------------------------------------------------------*/

double LagrangianDualSolver::dual2mult( const FRowConstraint & con )
{
 return( ( NNMult && to_be_reversed( con ) ) ? - con.get_dual()
                                             : con.get_dual() );
 }

/*--------------------------------------------------------------------------*/

double LagrangianDualSolver::relaxed_constant( void ) const
{
 double ct = 0;
 for( Index i = 0 ; i < v_relaxed.size() ; ++i )
  if( auto obj = v_relaxed[ i ]->get_objective() )
   if( auto robj = dynamic_cast< const RealObjective * >( obj ) )
    ct += v_relaxed_w[ i ] * robj->get_constant_term();
 return( ct );
 }

/*--------------------------------------------------------------------------*/

LagrangianDualSolver::row_kind_type LagrangianDualSolver::row_kind(
					      const FRowConstraint & con )
{
 if( con.is_relaxed() )  // a relaxed constraint has no Lagrangian term
  return( eFreeRow );

 const auto lhs = con.get_lhs();
 const auto rhs = con.get_rhs();

 if( lhs == -INFshift )
  return( rhs == INFshift ? eFreeRow : eLessRow );

 if( rhs == INFshift )
  return( eGreaterRow );

 return( lhs == rhs ? eEqualityRow : eRangedRow );
 }

/*--------------------------------------------------------------------------*/

double LagrangianDualSolver::constr2val( const FRowConstraint & con ,
					 ColVariable & lvar )
{
 // returns the coefficient to be put in the Linear Objective for the
 // Lagrangian variable lvar corresponding to the relaxed constraint con
 // note that con has one of the three forms
 //
 //           variable part == RHS
 //           variable part <= RHS
 //    LHS <= variable part
 //
 // which naturally correspond to Lagrangian terms of the form
 //
 //    lvar * ( variable part - RHS )
 //    lvar * ( variable part - LHS )
 //
 // The natural sign constraint on lvar is:
 //
 //  - if f_max, i.e., the Lagrangian Dual is a minimum because the
 //    original problem is a maximum
 //    = variable part <= RHS has a <= 0 Lagrangian multiplier
 //    = variable part >= LHS has a >= 0 Lagrangian multiplier
 //
 //  - if ! f_max, i.e., the Lagrangian Dual is a maximum because the
 //    original problem is a minimum
 //    = variable part <= RHS has a >= 0 Lagrangian multiplier
 //    = variable part >= LHS has a <= 0 Lagrangian multiplier
 //
 // (equality constraints never have sign-constrained Lagrangian multipliers)
 // if NNMult == true, <= 0 Lagrangian multipliers are made >= 0 by
 // multiplying everything by -1
 //
 // however, note the following: if the Lagrangian term is, say
 //
 //    lvar * ( variable part - RHS )
 //
 // then THE COEFFICIENT TO BE WRITTEN IN THE Linear Objective IS - RHS,
 // the "-" being crucial of course
 
 auto lhs = con.get_lhs();
 auto rhs = con.get_rhs();

 // a ranged row needs two multipliers, or one and a term that is not linear
 // in it [see the class comments], and with either value of NNMult the one
 // multiplier below would relax one of its two sides alone
 if( row_kind( con ) == eRangedRow )
  throw( std::invalid_argument( "LagrangianDualSolver::constr2val: a "
				"relaxed constraint with two different finite "
				"sides (a ranged or an empty one) is not "
				"supported" ) );

 if( NNMult ) {
  if( lhs < rhs ) {                    // an inequality constraint
   lvar.is_positive( true , eNoMod );  // always a >= multiplier
   if( rhs == INFshift )               // a >= constraint
    return( f_max ? - lhs : lhs );

   // a <= constraint, the ranged ones having been refused above
   return( f_max ? rhs : - rhs );
   }

  return( - rhs );
  }

 // define the sign constraints on the multiplier (if any)
 if( f_max ) {  // for a max original problem
  if( rhs == INFshift ) {                // a >= constraint 
   lvar.is_positive( true , eNoMod );    // ==> a >= multiplier     
   return( - lhs );
   }

  if( lhs == -INFshift )                // a <= constraint 
   lvar.is_negative( true , eNoMod );   // ==> a <= multiplier
  }
 else {         // for a min original problem
  if( rhs == INFshift ) {               // a >= constraint 
   lvar.is_negative( true , eNoMod );   // ==> a <= multiplier
   return( - lhs );
   }

  if( lhs == -INFshift )                // a <= constraint 
   lvar.is_positive( true , eNoMod );   // ==> a >= multiplier
  }

 return( - rhs );
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::map_copy_variables( void )
{
 // the ColVariable of a Block and of its sub-Block, recursively, in the
 // order of the groups: the static ones, then the dynamic ones
 const auto collect = []( Block * b , std::vector< ColVariable * > & v ) {
  auto rec = [ & v ]( auto & self , Block * blck ) -> void {
   for( const auto & group : blck->get_static_variable_groups() )
    if( group )
     group->for_each_as< ColVariable >( [ & v ]( ColVariable & var ) {
      v.push_back( & var ); } );
   for( const auto & group : blck->get_dynamic_variable_groups() )
    if( group )
     group->for_each_as< ColVariable >( [ & v ]( ColVariable & var ) {
      v.push_back( & var ); } );
   for( auto sb : blck->get_nested_Blocks() )
    self( self , sb );
   };
  rec( rec , b );
  };

 std::vector< ColVariable * > orig;
 std::vector< ColVariable * > copy;
 for( Index i = 0 ; i < f_nsb ; ++i ) {
  orig.clear();
  copy.clear();
  // the Variable have to be there in both, which costs nothing if they are
  v_component[ i ]->generate_abstract_variables();
  v_LBF[ i ]->get_inner_block()->generate_abstract_variables();
  collect( v_component[ i ] , orig );
  collect( v_LBF[ i ]->get_inner_block() , copy );
  if( orig.size() != copy.size() )
   throw( std::invalid_argument( "LagrangianDualSolver: the copy of a "
				 "sub-Block has not the same Variable as the "
				 "original, hence it cannot be relaxed" ) );
  for( Index j = 0 ; j < orig.size() ; ++j )
   f_copy_var[ orig[ j ] ] = copy[ j ];
  }
 }  // end( LagrangianDualSolver::map_copy_variables )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::split_constraint( const FRowConstraint & con ,
			 std::vector< LinearFunction::v_coeff_pair > & split )
{
 auto lf = dynamic_cast< const p_LF >( con.get_function() );
 if( ! lf )
  throw( std::invalid_argument(
			"LagrangianDualSolver: FRowConstraint not linear" ) );

 if( lf->get_constant_term() != 0 )
  throw( std::invalid_argument(
	   "LagrangianDualSolver: nonzero constant term not handled yet" ) );
 
 auto & vc = lf->get_v_var();

 split.resize( f_nsb );

 // the coefficients enter with the constraints weights, which are those
 // of the original components, while the Variable are those that the
 // LagBFunction see, i.e., those of the copies if the sub-Block are copied
 const auto weighted = [ this , & con ]( LinearFunction::coeff_pair el ) {
  el.second *= constraints_weight( el.first , con.get_Block() );
  el.first = term_variable( el.first );
  return( el );
  };

 if( f_nsb == 1 ) {    // easy case: only one sub-Block, nothing to split
  split.front().clear();
  for( const auto & el : vc )
   split.front().push_back( weighted( el ) );
  if( NNMult && to_be_reversed( con ) )
   for( auto & el : split.front() )
    el.second = - el.second;

  return;
  }

 for( auto & el : split )
  el.clear();

 if( vc.empty() )   // easy case: empty constraint, nothing to split
  return;

 std::vector< Index > blckidx( vc.size() );  // Block to which the var belongs
 std::vector< Index > cntr( f_nsb , 0 );

 // first pass: count the size of each split[ h ]; meanwhile save the
 // Variable-to-sub-Block-index information in blckidx to avoid computing
 // it twice;
 for( Index i = 0 ; i < vc.size() ; ) {
  auto bi = Block2Index( term_variable( vc[ i ].first )->get_Block() );
  blckidx[ i++ ] = bi;
  ++cntr[ bi ];
  }

 // properly size all split[ h ]; meanwhile, reset the counter
 for( Index h = 0 ; h < f_nsb ; ++h )
  if( cntr[ h ] ) {
   split[ h ].resize( cntr[ h ] );
   cntr[ h ] = 0;
   }
 
 // second pass: construct all split[ h ]
 for( Index i = 0 ; i < vc.size() ; ++i )
  split[ blckidx[ i ] ][ cntr[ blckidx[ i ] ]++ ] = weighted( vc[ i ] );

 // if necessary change the sign
 if( NNMult && to_be_reversed( con ) )
  for( auto & el : split )
   for( auto & lel : el )
    lel.second = - lel.second;

 }  // end( LagrangianDualSolver::split_constraint )

/*--------------------------------------------------------------------------*/

double LagrangianDualSolver::constraints_weight( const Variable * var ,
                                                 const Block * cblock ) const
{
 // the Block whose Constraint are relaxed are not moved, hence their
 // ancestors are those of before
 std::vector< const Block * > up;
 for( auto c = cblock ; c ; c = c->get_f_Block() )
  up.push_back( c );

 double s = 1;
 for( const Block * b = var->get_Block() ; b ; ) {
  if( std::find( up.begin() , up.end() , b ) != up.end() )
   return( s );
  s *= b->get_constraints_weight();
  const auto it = f_comp_index.find( b );
  b = ( it != f_comp_index.end() ) ? v_father[ it->second ]
                                   : b->get_f_Block();
  }

 return( s );

 }  // end( LagrangianDualSolver::constraints_weight )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::set_PushCostToOwner( void )
{
 if( ! LagrDual )  // the LagrangianDualBlock has not been defined yet
  return;          // nothing to do

 auto sbit = ( LagrDual->get_nested_Blocks() ).begin();

 if( WhichPushCost.empty() )
  for( Index h = 0 ; h < f_nsb ; ++h ) {
   auto Oi =
    static_cast< FRealObjective * >( ( *( sbit++ ) )->get_objective() );
   auto LBFi = static_cast< LagBFunction * >( Oi->get_function() );
   LBFi->set_par( LagBFunction::intPushCostToOwner ,
		  PushCostToOwner ? int( 1 ) : int( 0 ) );
   }
 else {
  // note that WhichPushCost has been ordered into set_par()
  if( ( WhichPushCost.front() < 0 ) ||
      ( WhichPushCost.back() >= int( f_nsb ) ) )
   throw( std::invalid_argument( "LagrangianDualSolver::set_PushCostToOwner:"
				 " invalid component index in"
				 " vintWhichPushCost" ) );

  auto WPCit = WhichPushCost.begin();
  for( Index h = 0 ; h < f_nsb ; ++h ) {
   auto Oi =
    static_cast< FRealObjective * >( ( *( sbit++ ) )->get_objective() );
   auto LBFi = static_cast< LagBFunction * >( Oi->get_function() );
   if( ( WPCit != WhichPushCost.end() ) && ( *WPCit == int( h ) ) ) {
    LBFi->set_par( LagBFunction::intPushCostToOwner ,
		   PushCostToOwner ? int( 1 ) : int( 0 ) );
    while( ( WPCit != WhichPushCost.end() ) && ( *WPCit == int( h ) ) )
     ++WPCit;  // an index given more than once
    }
   else
    LBFi->set_par( LagBFunction::intPushCostToOwner ,
		   PushCostToOwner ? int( 0 ) : int( 1 ) );
   }
  }
 }  // end( LagrangianDualSolver::set_PushCostToOwner )

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::cleanup_LagrDual( bool keepcfg )
{
 if( ! LagrDual )  // nothing to be cleaned up
  return;          // all done

 // the components are taken apart once no other LagrangianDualSolver holds
 // them, and none can until they are with their fathers [see ComponentClaim]
 ComponentClaim claim( *this );

 // the dismantling below starts from the components held, as they were
 // when the Lagrangian Dual was formed; once it is done they are with their
 // fathers for good, hence nothing is held any longer
 if( ! v_held.empty() ) {
  hold_components();
  // the claim that hold_components() adds is given back however this is
  // left, that of the ComponentClaim above staying: an exception from
  // below would otherwise leave this Solver claiming the components, and
  // its next claims would register nothing [see claim_components()]
  struct HoldClaim {
   LagrangianDualSolver & lds;
   ~HoldClaim() { lds.unclaim_components(); }
   } hold_claim{ *this };
  // suspended inner Solver are registered again, so that the
  // BlockSolverConfig that registered them deletes them [see
  // clear_inner_BlockSolverConfig()], with the components held as when
  // they were registered the first time, and not owned, since each Solver
  // locks its component when it loads it [see take_components_over()]
  if( f_suspended )
   resume_inner_Solvers();
  // as in set_Block(), with the components owned
  ComponentsLock locked( f_Block , v_component , f_id );
  v_held.clear();
  v_missed.clear();
  v_reweight.clear();
  v_inner_slvr.clear();
  v_lbf_slvr.clear();
  v_suspended.clear();
  f_comp_index.clear();
  f_held = 0;
  }

 // first detach the inner Solver
 unregister_inner_Solver();

 if( iBCopy ) {
  // unregister and delete the UpdateSolver, which forward the Modification
  // of the original sub-Block to its copy and are therefore registered to
  // the former: left there, they would forward the next one to a deleted
  // copy
  for( Index i = 0 ; i < v_US.size() ; ++i )
   if( v_US[ i ] )
    v_component[ i ]->unregister_Solver( v_US[ i ] , true );

  v_US.clear();
  }

 clear_LD_BlockSolverConfig( keepcfg );
 clear_inner_BlockSolverConfig();
 clear_LD_BlockConfig( keepcfg );
 clear_inner_BlockConfig();

 // if necessary put back the sub_Block, with the components owned [see
 // hold_components()]; this must not fail, since it is also what the
 // destructor does, and it does not: a component owned by another entity in
 // this very thread is put back without owning it, as that entity cannot be
 // changing it now. A set_Block() that has thrown may have left a part of
 // the LagBFunction unmade [see set_Block()], whose components never left
 // their fathers
 if( ! iBCopy ) {
  ComponentsLock locked( f_Block , v_component , f_id );

  // remove the sub-Block from the LagBFunction, but do not delete them;
  // rather, re-attach each of them to its original father
  for( Index i = 0 ; i < v_LBF.size() ; ++i ) {
   if( ! v_LBF[ i ] )
    continue;
   v_LBF[ i ]->set_inner_block( nullptr , false );
   // reset the f_Block of the LagBFunction
   v_LBF[ i ]->set_f_Block( nullptr );
   v_component[ i ]->set_f_Block( v_father[ i ] );
   }
  weigh_components( false );  // the components get their own weight back
  }

 // LagrDual is a LagrangianDualBlock, i.e., an AbstractBlock, and therefore
 // its destructor deletes its sub-Block and the containers of the
 // Lagrangian variables, which it has been told how to dispose of, but not
 // the Objective given to it and to its sub-Block by set_objective(), which
 // belong to whoever made them [see Block::set_objective()]: the
 // FRealObjective made in set_Block(), each deleting its Function and
 // hence the LagBFunction of a sub-Block, are deleted here, after the
 // destructor of the AbstractBlock has clear()-ed them
 std::vector< Objective * > objs;
 objs.reserve( LagrDual->get_nested_Blocks().size() + 1 );
 for( auto sbi : LagrDual->get_nested_Blocks() )
  if( sbi && sbi->get_objective() )
   objs.push_back( sbi->get_objective() );

 // a LagBFunction that a set_Block() which has thrown left in no Objective
 // is deleted alone, with its inner Block if this is a copy
 std::vector< LagBFunction * > alone;
 for( auto lbf : v_LBF )
  if( lbf && std::none_of( objs.begin() , objs.end() ,
			   [ lbf ]( Objective * obj ) {
			    return( static_cast< FRealObjective * >( obj
					     )->get_function() == lbf ); } ) )
   alone.push_back( lbf );

 if( LagrDual->get_objective() )
  objs.push_back( LagrDual->get_objective() );

 delete LagrDual;
 LagrDual = nullptr;

 for( auto obj : objs )
  delete obj;
 for( auto lbf : alone )
  delete lbf;

 v_LBF.clear();
 v_no_dual.clear();
 v_component.clear();
 f_copy_var.clear();
 v_component_w.clear();
 v_own_w.clear();
 v_father.clear();
 v_row_kind.clear();

 }  // end( LagrangianDualSolver::cleanup_LagrDual )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::add_Modification( sp_Mod & mod )
{
 if( f_no_Mod )
  return;

 // a change of the constraints weight of a component changes the
 // coefficients of its Lagrangian terms, which are those of the relaxed
 // rows times that weight [see split_constraint()]: they are written again
 // when the Modification are processed [see reweight_components()]
 if( const auto wmod = std::dynamic_pointer_cast< const BlockWeightMod >(
                                                                     mod ) )
  if( ( wmod->which() & BlockWeightMod::eConstraints ) &&
      ( mod->get_Block() != f_Block ) ) {
   const auto i = component_of( mod->get_Block() );
   if( i < v_reweight.size() ) {
    FlagLock lck( f_mod_lock );
    v_reweight[ i ] = true;
    }
   }

 // a Modification of a component that is with its father has not been seen
 // by the LagBFunction, which is what translates it for the Lagrangian Dual:
 // it is kept for when the component is held again; a GroupModification
 // whose Modification concern different components, or some of them none,
 // as the one of a channel that the father opens on itself, is split, each
 // of its Modification going where it belongs
 if( ( ! v_held.empty() ) && ( ! f_held ) ) {
  const auto i = destination_of( mod.get() );
  if( i < f_nsb ) {
   FlagLock lck( f_mod_lock );  // also if push_back() throws
   v_missed[ i ].push_back( mod );
   return;
   }
  if( i > f_nsb ) {
   for( auto sm : std::static_pointer_cast< const GroupModification >(
						 mod )->sub_Modifications() )
    add_Modification( sm );
   return;
   }
  }

 // a NBModification of a sub-Block concerns that sub-Block only, which its
 // LagBFunction takes care of, and it is discarded when the list is
 // processed [see flatten_Modification_list()]: queued, it would empty the
 // list, losing the changes to the relaxed constraints issued before it
 if( std::dynamic_pointer_cast< const NBModification >( mod ) &&
     ( mod->get_Block() != f_Block ) )
  return;

 CDASolver::add_Modification( mod );

 }  // end( LagrangianDualSolver::add_Modification )

/*--------------------------------------------------------------------------*/

LagrangianDualSolver::Index LagrangianDualSolver::component_of(
						   const Block * b ) const
{
 for( ; b && ( b != f_Block ) ; b = b->get_f_Block() ) {
  const auto it = f_comp_index.find( b );
  if( it != f_comp_index.end() )
   return( it->second );
  }

 return( f_nsb );

 }  // end( LagrangianDualSolver::component_of )

/*--------------------------------------------------------------------------*/

namespace {

// makes \p b the son of \p father, telling it whether anyone listens up there
void set_father( Block * b , Block * father , bool isthere )
{
 if( b->get_f_Block() == father )
  return;

 b->set_f_Block( father );
 b->anyone_there( isthere );
 }

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/

LagrangianDualSolver::Index LagrangianDualSolver::destination_of(
					     const Modification * mod ) const
{
 const auto gmod = dynamic_cast< const GroupModification * >( mod );
 if( ! gmod )
  return( component_of( mod->get_Block() ) );

 auto d = Inf< Index >();  // no Modification seen yet
 for( const auto & sm : gmod->sub_Modifications() ) {
  const auto ds = destination_of( sm.get() );
  if( ds > f_nsb )
   return( ds );
  if( d == Inf< Index >() )
   d = ds;
  else
   if( d != ds )
    return( f_nsb + 1 );
  }

 return( d == Inf< Index >() ? f_nsb : d );

 }  // end( LagrangianDualSolver::destination_of )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::hold_components( void )
{
 if( v_held.empty() )  // nothing to hold
  return;

 if( f_held ) {        // already held
  ++f_held;
  return;
  }

 // no other LagrangianDualSolver holds them meanwhile [see ComponentClaim]:
 // once they are held, the claim is let go by release_components()
 claim_components();
 struct Unclaim {
  LagrangianDualSolver * lds;
  ~Unclaim() { if( lds ) lds->unclaim_components(); }
  } unclaim{ this };

 // the father of a component is read by whoever issues a Modification in it
 // [see Block::add_Modification()], and f_held by add_Modification(); that
 // entity has to own the component, or one of its ancestors, to change it:
 // the components are owned while the fathers and f_held change together,
 // whether or not the caller owns them
 ComponentsLock locked( f_Block , v_component , f_id );

 // a Solver of a component may hold it under a Block of its own, which is
 // then v_held[ i ], and dispose of that Block when it is unregistered: if
 // it is, the component is held by its LagBFunction, under which the
 // Solver find it when they are registered again [see
 // forget_gone_Solvers()]
 for( Index i = 0 ; i < f_nsb ; ++i )
  if( v_suspended[ i ] )
   v_held[ i ] = v_LBF[ i ];
  else
   forget_gone_Solvers( i );

 for( Index i = 0 ; i < f_nsb ; ++i )
  set_father( v_component[ i ] , v_held[ i ] ,
	      v_held[ i ] && v_held[ i ]->anyone_there() );
 weigh_components( true );
 f_held = 1;
 unclaim.lds = nullptr;

 // the Modification kept aside while the components were given back
 std::vector< Lst_sp_Mod > missed( f_nsb );
 bool any = false;
 {
  FlagLock lck( f_mod_lock );
  for( Index i = 0 ; i < f_nsb ; ++i )
   if( ! v_missed[ i ].empty() ) {
    missed[ i ].swap( v_missed[ i ] );
    any = true;
    }
  }

 if( ! any )
  return;

 // hand them to whoever holds the component, as if they had arrived then;
 // the father of the LagBFunction is taken away meanwhile, since f_Block
 // and its Solver have already had them from the component
 for( auto lbf : v_LBF )
  lbf->set_f_Block( nullptr );

 for( Index i = 0 ; i < f_nsb ; ++i )
  for( auto & mod : missed[ i ] )
   v_held[ i ]->add_Modification( mod );

 for( auto lbf : v_LBF )
  lbf->set_f_Block( f_Block );

 }  // end( LagrangianDualSolver::hold_components )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::release_components( void )
{
 if( v_held.empty() )  // nothing held
  return;

 if( f_held > 1 ) {    // still held
  --f_held;
  return;
  }

 // the components are owned while the fathers and f_held change together
 // [see hold_components()]
 ComponentsLock locked( f_Block , v_component , f_id );

 // the LagrangianDualSolver listens to f_Block, and therefore to all the
 // components given back to their father, even when it is not yet in the
 // list of the Solver of f_Block (as it happens in set_Block()), so that the
 // Modification of a component reach it [see add_Modification()]
 weigh_components( false );
 for( Index i = 0 ; i < f_nsb ; ++i ) {
  v_held[ i ] = v_component[ i ]->get_f_Block();
  set_father( v_component[ i ] , v_father[ i ] , true );
  }
 f_held = 0;
 unclaim_components();
 }  // end( LagrangianDualSolver::release_components )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::claim_components( void )
{
 if( iBCopy )  // the copies are this Solver's own
  return;

 auto & c = claims();
 std::unique_lock< std::mutex > lck( c.mutex );

 // the claim of another LagrangianDualSolver on one of the components
 const auto other = [ & ]( void ) -> const Claims::Claim * {
  for( auto b : v_component ) {
   const auto it = c.held.find( b );
   if( ( it != c.held.end() ) && ( it->second.holder != this ) )
    return( & it->second );
   }
  return( nullptr );
  };

 if( f_claimed == 0 )
  while( const auto o = other() ) {
   // waiting requires the other one to go on meanwhile: it must be in
   // another thread, and this thread must own no part of f_Block, which its
   // LagBFunction lock; Block::lock() refuses at once if another entity of
   // this thread owns f_Block or one of its sub-Block, and else it waits
   // for the owners in other threads, which therefore can go on
   bool wait = ( o->thread != std::this_thread::get_id() ) &&
               ( ! f_Block->is_owned_by( f_id ) );
   if( wait ) {
    lck.unlock();
    wait = f_Block->lock( f_id );
    if( wait )
     f_Block->unlock( f_id );
    lck.lock();
    }
   if( ! wait )
    throw( std::runtime_error( "LagrangianDualSolver: the components are "
			       "held by another LagrangianDualSolver" ) );
   c.cv.wait( lck , [ & ]( void ) { return( ! other() ); } );
   }

 if( f_claimed == 0 )
  try {
   for( auto b : v_component )
    c.held[ b ] = { this , std::this_thread::get_id() };
   }
  catch( ... ) {  // a std::bad_alloc claims nothing
   std::erase_if( c.held , [ this ]( const auto & h ) {
    return( h.second.holder == this ); } );
   throw;
   }
 ++f_claimed;

 }  // end( LagrangianDualSolver::claim_components )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::unclaim_components( void ) noexcept
{
 auto & c = claims();
 {
  std::lock_guard< std::mutex > lck( c.mutex );
  if( ( f_claimed == 0 ) || ( --f_claimed > 0 ) )
   return;
  std::erase_if( c.held , [ this ]( const auto & h ) {
   return( h.second.holder == this ); } );
  }
 c.cv.notify_all();

 }  // end( LagrangianDualSolver::unclaim_components )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::drop_claims( void ) noexcept
{
 auto & c = claims();
 {
  std::lock_guard< std::mutex > lck( c.mutex );
  if( f_claimed == 0 )
   return;
  f_claimed = 0;
  std::erase_if( c.held , [ this ]( const auto & h ) {
   return( h.second.holder == this ); } );
  }
 c.cv.notify_all();

 }  // end( LagrangianDualSolver::drop_claims )

/*--------------------------------------------------------------------------*/

double LagrangianDualSolver::write_Lagrangian_solution( Index b ,
							Configuration * cfg ,
							bool dual ,
							bool costs )
{
 // the component may have to be solved, as compute() does
 take_components_over();

 const auto lbf = v_LBF[ b ];
 const auto ib = lbf->get_inner_block();
 const auto father = ib->get_f_Block();

 const bool easy = easy_component( b );
 if( easy && ib->get_given_size_variable() )
  throw( std::logic_error(
    "LagrangianDualSolver::write_Lagrangian_solution: component " +
    std::to_string( b ) +
    " is easy in the inner Solver and its rows have the size Variable of "
    "the master problem, hence it cannot be solved alone (set bit 3 of "
    "intDoEasy)" ) );

 double value = 0;
 std::optional< BlockLock > owned;  // an easy component stays locked
 Solver::LentId lent;               // given back before the lock
 std::vector< std::vector< std::pair< double , double > > > original;
 bool swapped = false;  // true while original has the costs of the component

 // however this ends the component gets back its costs and its father, and
 // the Solver that solving it may have registered is recorded; the father,
 // the identity and the lock are given back also if what comes first throws
 const std::vector< Solver * > before( ib->get_registered_solvers().begin() ,
				       ib->get_registered_solvers().end() );
 const auto give_back = [ & ]() {
  if( easy ) {
   set_father( ib , father , father->anyone_there() );
   lent.give_back();
   owned.reset();
   }
  };
 const auto restore = [ & ]() {
  try {
   if( swapped )
    lbf->swap_original_costs( original );
   if( ! iBCopy )
    record_inner_Solvers( b , before );
   if( easy || ( ! iBCopy ) )
    lbf->cleanup_inner_objective();
   }
  catch( ... ) {
   give_back();
   throw;
   }
  give_back();
  };

 try {
  // an easy component is a son of the master problem, whose Solver must not
  // see the Lagrangian costs: while it is solved its father is its
  // LagBFunction, which ignores them. It stays locked, unlike in compute()
  // [see ComponentUnlock], since the master problem would miss what another
  // thread changes meanwhile; the LagBFunction and its Solver, which has to
  // be registered before, are lent the identity for this
  if( easy ) {
   lbf->apply_lazy_inner_BlockSolverConfig();
   owned.emplace( ib , f_id );
   if( ! *owned )
    throw( std::runtime_error(
      "LagrangianDualSolver::write_Lagrangian_solution: unable to lock "
      "component " +
      std::to_string( b ) ) );
   lent.add( lbf , f_id );
   // the Variable this adds to the Objective are never removed, hence the
   // Solver of the master problem has to know
   lbf->apply_obj_Modification();
   set_father( ib , lbf , true );
   }

  if( ! costs ) {
   lbf->swap_original_costs( original );
   swapped = true;
   }

  // the Solver of an easy component is used here only: the data may have
  // changed since then with the same multipliers
  auto slv = component_solver( b );
  if( easy || swapped || lbf->lazy_inner_BlockSolverConfig_pending() ||
      ( ! slv ) || ( ! lbf->computed_at_current_point() ) ||
      ( slv->get_int_par( intMaxSol ) > 1 ) ||
      ( ! slv->has_var_solution() ) ) {
   solve_component( b , inner_time_left() );
   slv = component_solver( b );
   }

  value = f_max ? lbf->get_upper_estimate() : lbf->get_lower_estimate();

  // this is also needed for its side effect: the LagBFunction forgets that
  // the inner Block holds a linearization of the global pool, or it could
  // later compute the constant of that one out of the solution written here
  if( ! lbf->has_linearization() )
   throw( std::logic_error(
     "LagrangianDualSolver::write_Lagrangian_solution: the Solver of "
     "component " +
     std::to_string( b ) + " has no feasible solution" ) );

  const auto cslv = dynamic_cast< CDASolver * >( slv );
  if( ! dual )
   slv->get_var_solution();
  else if( cslv && cslv->has_dual_solution() )
   write_component_duals( b , cslv , cfg );
  else if( f_log )
   *f_log << "LagrangianDualSolver::get_dual_solution: the Solver of "
	  << "component " << b << " gives no dual solution, the duals of "
	  << "the last master problem are left" << std::endl;
  }
 catch( ... ) {
  try {
   restore();
   }
  catch( ... ) {
   // the first exception is the one that tells what failed
   }
  throw;
  }
 restore();

 if( iBCopy )
  v_component[ b ]->map_back_solution( ib , nullptr , cfg );

 return( value );

 }  // end( LagrangianDualSolver::write_Lagrangian_solution )

/*--------------------------------------------------------------------------*/

std::vector< ColVariable * > LagrangianDualSolver::multipliers( void ) const
{
 std::vector< ColVariable * > lambda;
 for( auto & l :
      *( LagrDual->get_static_variable_v< ColVariable >( "Lambda_s" ) ) )
  lambda.push_back( &l );
 for( auto & l :
      *( LagrDual->get_dynamic_variable< ColVariable >( "Lambda_d" ) ) )
  lambda.push_back( &l );
 return( lambda );
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::violation_to_multipliers( void )
{
 get_var_solution_held( nullptr , false );

 // it is the gradient of the Lagrangian function in the multipliers, whose
 // terms have the weights of the components and the signs of the rows
 const auto lambda = multipliers();
 for( auto l : lambda )
  l->set_value( 0 );
 for( const auto & [ l , b ] :
      static_cast< LinearFunction * >(
	static_cast< FRealObjective * >( LagrDual->get_objective() )
	  ->get_function() )
	->get_v_var() )
  l->set_value( b );
 for( auto lbf : v_LBF )
  for( Index i = 0 ; i < lbf->get_num_active_var() ; ++i ) {
   const auto l = static_cast< ColVariable * >( lbf->get_active_var( i ) );
   const auto g = lbf->get_Lagrangian_term( i );
   g->compute();
   l->set_value( l->get_value() + g->get_value() );
   }

 // the direction along which the Lagrangian Dual improves, within the signs
 // that the multipliers can have
 for( auto l : lambda )
  l->set_value( std::clamp( f_max ? -l->get_value() : l->get_value() ,
			    l->get_lb() , l->get_ub() ) );

 }  // end( LagrangianDualSolver::violation_to_multipliers )

/*--------------------------------------------------------------------------*/

double LagrangianDualSolver::certificate_value( Configuration * cfg ,
						bool dual )
{
 const auto NaN = std::numeric_limits< double >::quiet_NaN();

 // the proof has no scale, but the tolerances of the Solver of the components
 // have one: the largest multiplier is made 1
 const auto lambda = multipliers();
 double largest = 0;
 for( auto l : lambda )
  largest = std::max( largest , std::abs( l->get_value() ) );
 if( largest == 0 )
  return( NaN );
 for( auto l : lambda )
  l->set_value( l->get_value() / largest );

 double value = 0;
 double size = 0;
 auto add = [ & ]( double term ) {
  value += term;
  size += std::abs( term );
  };

 const auto obj = static_cast< LinearFunction * >(
   static_cast< FRealObjective * >( LagrDual->get_objective() )
     ->get_function() );
 for( const auto & [ l , b ] : obj->get_v_var() )
  add( b * l->get_value() );
 double acc = ( obj->get_num_active_var() + f_nsb ) *
	      std::numeric_limits< double >::epsilon();
 try {
  for( Index b = 0 ; b < f_nsb ; ++b ) {
   add( write_Lagrangian_solution( b , cfg , dual , false ) -
	v_LBF[ b ]->get_constant_term() );
   acc = std::max( acc , component_solver( b )->get_dbl_par( dblFAccSol ) );
   }
  }
 catch( const std::logic_error & ) {
  // a component is unbounded, or it cannot be solved alone, or it refuses to
  // have its costs changed, as a ThermalUnitBlock with a reference schedule
  return( NaN );
  }

 // a value within the accuracy of its own terms proves nothing: if (B) has
 // one solution only the right one is 0, and a Solver can make it positive
 if( f_max )
  value = -value;
 return( value > acc * size ? value : NaN );

 }  // end( LagrangianDualSolver::certificate_value )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::write_component_duals( Index b , CDASolver * slv ,
						  Configuration * cfg )
{
 slv->get_dual_solution( cfg );

 // the Solver of the component solves the sub-Block divided by the weight of
 // the LagBFunction and of the sub-Block itself, and so are its duals
 const auto ib = v_LBF[ b ]->get_inner_block();
 const double w =
   v_LBF[ b ]->get_objective_weight() * ib->get_objective_weight();
 if( w != 1 ) {
  RowConstraintSolution sol;
  sol.read( ib );
  std::unique_ptr< RowConstraintSolution > scaled( sol.scale( w ) );
  scaled->write( ib );
  }
 }  // end( LagrangianDualSolver::write_component_duals )

/*--------------------------------------------------------------------------*/

bool LagrangianDualSolver::in_LagrSol( Index b ) const
{
 return( std::find( LagrSol.begin() , LagrSol.end() ,
		     v_component[ b ]->classname() ) != LagrSol.end() );
 }

/*--------------------------------------------------------------------------*/

double LagrangianDualSolver::inner_time_left( void ) const
{
 const double max_time = InnerSolver->get_dbl_par( dblMaxTime );
 return( ( max_time < Inf< double >() ) && ( f_status != kStopTime )
	    ? std::max( max_time - InnerSolver->get_elapsed_time() , 0.0 )
	    : Inf< double >() );

 }  // end( LagrangianDualSolver::inner_time_left )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::solve_component( Index b , double left )
{
 // the time limit the Solver had is given back after the solve: the
 // BundleSolver sets it again at each evaluation only when it has a time
 // limit of its own
 const auto slv = component_solver( b );
 const bool limit = slv && ( left < Inf< double >() );
 const double was = limit ? slv->get_dbl_par( dblMaxTime ) : 0;
 if( limit )
  v_LBF[ b ]->set_par( Function::dblMaxTime , left );
 v_LBF[ b ]->compute( true );
 if( limit )
  v_LBF[ b ]->set_par( Function::dblMaxTime , was );

 }  // end( LagrangianDualSolver::solve_component )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::weigh_components( bool held )
{
 for( Index i = 0 ; i < f_nsb ; ++i ) {
  // a component never taken by a LagBFunction keeps its weight [see
  // cleanup_LagrDual()]
  if( ( v_component_w[ i ] == 1 ) || ( i >= v_LBF.size() ) ||
      ( ! v_LBF[ i ] ) )
   continue;
  auto b = v_component[ i ];
  if( held ) {  // the own weight, which may have changed meanwhile, times w
   v_own_w[ i ] = b->get_objective_weight();
   b->set_objective_weight( v_own_w[ i ] * v_component_w[ i ] , eNoMod );
   }
  else
   b->set_objective_weight( v_own_w[ i ] , eNoMod );
  }
 }  // end( LagrangianDualSolver::weigh_components )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::take_components_over( void )
{
 if( iBCopy || v_LBF.empty() )
  return;

 // another Solver sharing a component with this one, if it is idle, stops
 // listening to it [see v_inner_slvr]
 bool moved = false;
 for( auto s : f_Block->get_registered_solvers() )
  if( auto o = dynamic_cast< LagrangianDualSolver * >( s ) )
   if( ( o != this ) && ( ! o->iBCopy ) && ( o->f_held == 0 ) &&
       o->LagrDual && o->suspend_inner_Solvers( *this ) )
    moved = true;

 if( f_suspended )
  resume_inner_Solvers();
 else
  if( moved )
   point_LagBFunction_to_inner_Solver();

 }  // end( LagrangianDualSolver::take_components_over )

/*--------------------------------------------------------------------------*/

bool LagrangianDualSolver::suspend_inner_Solvers(
					   const LagrangianDualSolver & by )
{
 bool any = false;
 for( Index i = 0 ; i < v_inner_slvr.size() ; ++i ) {
  if( v_suspended[ i ] || ( ! by.f_comp_index.count( v_component[ i ] ) ) )
   continue;
  forget_gone_Solvers( i );  // those are not there to be un-registered
  if( v_inner_slvr[ i ].empty() )
   continue;
  // until they are back, the LagBFunction has no inner Solver, rather than
  // the one that has taken the place of its own
  v_LBF[ i ]->set_par( LagBFunction::intInnrSlvr , -1 );
  auto ib = v_LBF[ i ]->get_inner_block();
  for( auto s : v_inner_slvr[ i ] )
   ib->unregister_Solver( s , false );
  v_suspended[ i ] = true;
  any = true;
  }

 if( any )
  f_suspended = true;

 return( any );

 }  // end( LagrangianDualSolver::suspend_inner_Solvers )

/*--------------------------------------------------------------------------*/

bool LagrangianDualSolver::forget_gone_Solvers( Index i )
{
 auto & own = v_inner_slvr[ i ];
 if( own.empty() )
  return( false );

 const auto & rs = v_component[ i ]->get_registered_solvers();
 const auto out = [ & rs ]( Solver * s ) {
  return( std::find( rs.begin() , rs.end() , s ) == rs.end() );
  };
 const auto n = own.size();
 own.erase( std::remove_if( own.begin() , own.end() , out ) , own.end() );
 if( own.size() == n )
  return( false );

 if( out( v_lbf_slvr[ i ] ) )
  v_lbf_slvr[ i ] = nullptr;
 v_held[ i ] = v_LBF[ i ];
 return( true );

 }  // end( LagrangianDualSolver::forget_gone_Solvers )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::resume_inner_Solvers( void )
{
 for( Index i = 0 ; i < v_inner_slvr.size() ; ++i ) {
  if( ! v_suspended[ i ] )
   continue;
  auto ib = v_LBF[ i ]->get_inner_block();
  for( auto s : v_inner_slvr[ i ] )
   try {
    ib->register_Solver( s );
    }
   catch( ... ) {
    // a Solver that set_Block() with ib before failing to load it would
    // find it already set next time, and stay half-loaded
    try {
     s->set_Block( nullptr );
     }
    catch( ... ) {}
    throw;
    }
  v_suspended[ i ] = false;
  }

 f_suspended = false;
 point_LagBFunction_to_inner_Solver();

 }  // end( LagrangianDualSolver::resume_inner_Solvers )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::point_LagBFunction_to_inner_Solver( void )
{
 for( Index i = 0 ; i < v_lbf_slvr.size() ; ++i ) {
  if( ! v_lbf_slvr[ i ] )
   continue;
  const auto & rs = v_LBF[ i ]->get_inner_block()->get_registered_solvers();
  const auto it = std::find( rs.begin() , rs.end() , v_lbf_slvr[ i ] );
  if( it != rs.end() )
   v_LBF[ i ]->set_par( LagBFunction::intInnrSlvr ,
			int( std::distance( rs.begin() , it ) ) );
  }
 }  // end( LagrangianDualSolver::point_LagBFunction_to_inner_Solver )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::record_inner_Solvers(
  Index i , const std::vector< Solver * > & before )
{
 const auto & rs = v_LBF[ i ]->get_inner_block()->get_registered_solvers();
 auto & own = v_inner_slvr[ i ];
 for( auto s : rs )
  if( ( std::find( before.begin() , before.end() , s ) == before.end() ) &&
      ( std::find( own.begin() , own.end() , s ) == own.end() ) )
   own.push_back( s );

 const int k = v_LBF[ i ]->get_int_par( LagBFunction::intInnrSlvr );
 if( ( k >= 0 ) && ( Index( k ) < rs.size() ) )
  v_lbf_slvr[ i ] = *std::next( rs.begin() , k );

 }  // end( LagrangianDualSolver::record_inner_Solvers )

/*--------------------------------------------------------------------------*/

double LagrangianDualSolver::box_bound( void )
{
 const double none = f_max ? - Inf< double >() : Inf< double >();
 if( iBCopy || v_LBF.empty() )
  return( none );

 if( ! f_box )
  f_box = new BoxSolver;

 double value = 0;
 for( auto lbf : v_LBF ) {
  auto ib = lbf ? lbf->get_inner_block() : nullptr;
  if( ! ib )
   return( none );
  // only attached to ib for this compute(), not registered: registering it
  // would make the Solver of the LagBFunction look like a new one to it
  // [see Block::get_Solver_version()], and it needs no Modification; it
  // has the identity of this Solver, which may own ib, since its compute()
  // lock()s the Block unless its identity owns it already
  f_box->set_Block( ib );
  double v;
  try {
   Solver::LentId lent( f_box , f_id );
   f_box->compute();
   v = f_box->get_opposite_value();
   }
  catch( ... ) {
   f_box->set_Block( nullptr );
   throw;
   }
  f_box->set_Block( nullptr );
  if( std::abs( v ) == Inf< double >() )
   return( none );
  value += v;
  }
 // plus the constant term of the Objective of the relaxed Blocks, which is
 // in the value of (B) and in that of the Lagrangian Dual alike
 return( value + relaxed_constant() );

 }  // end( LagrangianDualSolver::box_bound )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::guts_of_destructor( void )
{
 unregister_inner_Solver();
 delete InnerSolver;
 InnerSolver = nullptr;
 cleanup_LagrDual();

 delete f_box;
 f_box = nullptr;

 delete f_BCfg;
 f_BCfg = nullptr;
 delete f_BSCfg;
 f_BSCfg = nullptr;
 delete f_DBSCfg;
 f_DBSCfg = nullptr;
 delete f_DBSCfg_map;  // mutually exclusive with f_DBSCfg (one is nullptr)
 f_DBSCfg_map = nullptr;
 delete f_LagBF_CCfg;
 f_LagBF_CCfg = nullptr;
 delete f_DBCfg;
 f_DBCfg = nullptr;
 for( auto Ci : v_Cfg )
  delete Ci;
 v_Cfg.clear();

 }  // end( LagrangianDualSolver:guts_of_destructor )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::flatten_Modification_list( Lst_sp_Mod & vmt ,
						      sp_Mod mod )
{
 if( const auto tmod = std::dynamic_pointer_cast< GroupModification >( mod ) )
  for( auto submod : tmod->sub_Modifications() )
   flatten_Modification_list( vmt , submod );
 else
  // keep only Modification coming directly from a Block whose constraints
  // are relaxed, i.e., f_Block and, with Recursive, those of its descendants
  // that are decomposed in turn [see v_relaxed], discarding those coming
  // from the components, which their LagBFunction takes care of
  if( std::find( v_relaxed.begin() , v_relaxed.end() , mod->get_Block() )
      != v_relaxed.end() )
   vmt.push_back( mod );
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::process_outstanding_Modification( void )
{
 Lst_sp_Mod mods;
 {
  FlagLock lck( f_mod_lock );
  mods.splice( mods.end() , v_mod );
  }

 bool changed = false;
 try {
  process_Modification_list( mods , changed );
  }
 catch( ... ) {
  if( ! changed ) {
   FlagLock lck( f_mod_lock );
   v_mod.splice( v_mod.begin() , mods );
   }
  throw;
  }
 }  // end( LagrangianDualSolver::process_outstanding_Modification )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::process_Modification_list( const Lst_sp_Mod & mods ,
						      bool & changed )
{
 changed = false;

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // 0-th loop: flatten mods into a temporary list to better handle it;
 // meanwhile discard all Modification not coming directly from f_Block
 // (i.e., coming from its sub-Block)

 Lst_sp_Mod v_mod_tmp;

 for( const auto & mod : mods )
  flatten_Modification_list( v_mod_tmp , mod );

 if( v_mod_tmp.empty() ) {  // no Modification coming directly from f_Block
  changed = true;
  reweight_components();
  return;                  // all done
  }

 // the Lagrangian variable of the pos-th relaxed constraint, the static ones
 // first and then the dynamic ones. These sit in a std::list, hence their
 // addresses are taken once, at the first use, so that each call is O( 1 )
 // rather than a walk along the list; this is correct because all the calls
 // come before the list is changed, which happens only when the multipliers
 // of the removed constraints are removed, further below
 std::vector< ColVariable * > dyn_mult;
 const auto multiplier = [ this , & dyn_mult ]( Index pos ) -> ColVariable * {
  if( pos < static_cons )
   return( & ( *LagrDual->get_static_variable_v< ColVariable >(
					      "Lambda_s" ) )[ pos ] );
  if( dyn_mult.empty() ) {
   auto Ld = LagrDual->get_dynamic_variable< ColVariable >( "Lambda_d" );
   dyn_mult.reserve( Ld->size() );
   for( auto & lambda : *Ld )
    dyn_mult.push_back( & lambda );
   }
  assert( pos - static_cons < dyn_mult.size() );
  return( dyn_mult[ pos - static_cons ] );
  };

 // the Lagrangian term of the pos-th relaxed constraint in the h-th
 // LagBFunction, nullptr if it has none; the dual pairs of a LagBFunction
 // are numbered among themselves, and with SparseLagPairs it only has
 // those whose term was nonempty, so the pair is found through its
 // Lagrangian variable
 const auto lagrangian_term = [ & ]( Index h , Index pos ) -> p_LF {
  const auto i = SparseLagPairs ? v_LBF[ h ]->is_active( multiplier( pos ) )
                                : pos;
  if( i == Inf< Index >() )
   return( nullptr );
  return( static_cast< p_LF >( v_LBF[ h ]->get_Lagrangian_term( i ) ) );
  };

 // the same, when the term is known to be there because some ColVariable of
 // the sub-Block is already in the constraint
 const auto existing_term = [ & ]( Index h , Index pos ) -> p_LF {
  const auto lfh = lagrangian_term( h , pos );
  assert( lfh );
  return( lfh );
  };

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // check that what has changed is supported: no relaxed constraint may have
 // changed its type by a change of its sides (or by being relaxed or
 // enforced), since the sign constraint of its multiplier and the sign of
 // its Lagrangian term were fixed for the type it had, and no constraint
 // added since the last call may be ranged [see constr2val()]. Only the
 // type at the end counts, whatever sequence of Modification brought the
 // constraint there, and the constraints removed meanwhile do not count.
 // This is done before anything is changed: if something is refused the
 // Lagrangian Dual is left as it was, and changed stays false, so that the
 // caller gives the Modification back [see process_outstanding_-
 // Modification()] and the Lagrangian Dual is not solved later as if they
 // had never been issued; the change is refused again at each call, until
 // it is undone

 {
  std::set< const FRowConstraint * > gone;
  for( const auto & mod : v_mod_tmp )
   if( const auto tmod = std::dynamic_pointer_cast<
                               const BlockModRmv< FRowConstraint > >( mod ) )
    for( const auto & el : tmod->removed() )
     gone.insert( & el );

  for( const auto & mod : v_mod_tmp ) {
   if( const auto tmod = std::dynamic_pointer_cast<
                               const BlockModAdd< FRowConstraint > >( mod ) ) {
    for( const auto el : tmod->added() )
     if( ( gone.find( el ) == gone.end() ) &&
	 ( row_kind( *el ) == eRangedRow ) ) {
      throw( std::invalid_argument( "LagrangianDualSolver::process_"
				    "outstanding_Modification: a relaxed "
				    "constraint with two different finite "
				    "sides (a ranged or an empty one) is not "
				    "supported" ) );
      }
    continue;
    }

   const auto tmod = std::dynamic_pointer_cast< const ConstraintMod >( mod );
   if( ! tmod )
    continue;

   const auto cnst = dynamic_cast< const FRowConstraint * >(
						       tmod->constraint() );
   if( ( ! cnst ) || ( gone.find( cnst ) != gone.end() ) )
    continue;

   // a constraint added since the last call is not in the dictionaries yet
   // and gets its multiplier for the type it has at the end, checked above
   const auto pos = index_of_constraint( cnst );
   if( pos >= v_row_kind.size() )  // not a relaxed constraint
    continue;

   if( row_kind( *cnst ) != v_row_kind[ pos ] ) {
    const std::string msg = "LagrangianDualSolver::process_outstanding_"
     "Modification: a change of a relaxed constraint turns it from " +
     std::string( row_kind_name( v_row_kind[ pos ] ) ) + " into " +
     std::string( row_kind_name( row_kind( *cnst ) ) ) +
     ", which is not supported";
    throw( std::logic_error( msg ) );
    }
   }
  }

 changed = true;  // from here on, the Lagrangian Dual is changed

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // 1st loop: only consider addition and deletion of (dynamic) FRowConstraint
 // Only consider addition and removal of constraints; changes to existing
 // constraints will be considered in the second loop, so that changes to
 // constraints that are going to be deleted or changes to added constraints
 // can be ignored. indeed, constraints will only be added at the end, hence
 // directly in their current state
 //
 // IMPORTANT NOTE: since deleted constraints are kept in the Modification
 // up until it is processed and destroyed, a deleted Constraint cannot be
 // found in the added list, and an added Constraint can only be deleted at
 // most once

 std::set< p_FRC > Dltds;  // set of pointers to deleted constraints
 std::vector< p_FRC > Addd;
 // pointers to added constraints in the order they have been added
 std::set< p_FRC > Addds;  // set of pointers to added constraints
 std::set< p_FRC > AddDltd;
 // set of pointers to constraints that have been added and then deleted
 
 bool to_delete;  // should have been defined inside, but there is not
                  // visible by the lambda

 for( auto imod = v_mod_tmp.begin() ; imod != v_mod_tmp.end() ;
      // note the iterator_expression of the for() obtained by defining
      // a lambda and then immediately applying it to imod
      [ & to_delete , & v_mod_tmp ]( decltype( imod ) & it ) {
       if( to_delete )
	it =  v_mod_tmp.erase( it );
       else
	++it;
       }( imod ) ) {
  // patiently sift through the possible Modification types to find what mod
  // exactly is and react accordingly

  // adding new (dynamic) FRowConstraint == (dynamic) Lagrangian variables
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  if( const auto tmod = std::dynamic_pointer_cast<
                                 BlockModAdd< FRowConstraint > >( *imod ) ) {

   Addd.insert( Addd.end() , tmod->added().begin() , tmod->added().end() );
   Addds.insert( tmod->added().begin() , tmod->added().end() );
   to_delete = true;
   continue;
   }

  // removing new (dynamic) FRowConstraint == (dynamic) Lagrangian variables
  //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
  if( const auto tmod = std::dynamic_pointer_cast<
                                 BlockModRmv< FRowConstraint > >( *imod ) ) {

   /* The Modification hands the Constraint that have been removed as a
    * std::list of them, and what is wanted here is the address of each:
    * taking them by value copies a Constraint, which is what the copy
    * constructor of the base class refuses, by design, with a throw. */
   if( Addd.empty() )  // nothing added yet, they can only be original constr
    for( const auto & el : tmod->removed() )
     Dltds.insert( const_cast< p_FRC >( & el ) );
   else {  // have to check if some was a just added constraints
    for( const auto & el : tmod->removed() ) {
     const auto cns = const_cast< p_FRC >( & el );
     auto sit = Addds.find( cns );
     if( sit == Addds.end() )  // one of the original constraints
      Dltds.insert( cns );     // just mark it as removed
     else {                    // a previously added constraint
      AddDltd.insert( cns );   // mark it so
      Addds.erase( sit );      // remove it from the set of added
      // note: the element is *not* removed from the *vector* of added
      // ones since this would be a costly operation, this is done only
      // once at the end
      }
     }
    }
   
   to_delete = true;
   continue;
   }

  // any other Modification: no nothing, it'll be dealt with later
  to_delete = false;

  }  // end( first loop )

 // if necessary, adjust the std::vector of added constraints - - - - - - - -
 // the constraints that have been added and then deleted are taken out of
 // it, the others keeping their order
 if( ( ! Addd.empty() ) && ( ! AddDltd.empty() ) )
  Addd.erase( std::remove_if( Addd.begin() , Addd.end() ,
			      [ & AddDltd ]( p_FRC c ) {
			       return( AddDltd.find( c ) != AddDltd.end() );
			       } ) , Addd.end() );


 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // 2nd loop: only consider Modification coming from the LinearFunction
 // inside the FRowConstraint or from changes of the LHS/RHS of the
 // FRowConstraint, ignoring any coming from a FRowConstraint that
 // has been added, deleted or both
 //
 // No particular care is taken into trying to bunch the Modification: each
 // Modification is "immediately reflected" into the LinearFunction inside
 // the LagBFunction, even if multiple Modification may in principle change
 // the same LinearFunction. The idea is that the InnerSolver will do this
 // anyway. The only care that is taken is to bunch all the Modification of
 // this type to the same LagBFunction into a single GroupModification, so
 // that the check if it is necessary to check if the Solutions remained
 // feasible (answer: no, the inner Block is not touched) is only done once
 //
 // note that we don't care to remove acted-upon Modification from the list:
 // everything that remains there at the end of the looop is anyway ignored

 // the chanel opened in each sub-Block (if any)
 std::vector< Block::ChnlName > chnls( f_nsb , 0 );

 std::set< Index > lrhschgd;
 // set of indices of (variables corresponding to) changed LHS/RHS
 Subset nms;  // indices of (variables ...) in the order they have been found
 LinearFunction::Vec_FunctionValue lrhsval;  // values of new LHS/RHS
 
 bool cnstchgd = false;  // the constant term of an Objective has changed

 for( auto imod = v_mod_tmp.begin() ; imod != v_mod_tmp.end() ; ++imod ) {

  // a change of the Function of the Objective of a relaxed Block, which
  // having no Variable can only be a change of its constant term- - - - - -
  if( const auto fmod = std::dynamic_pointer_cast< const FunctionMod >(
								 *imod ) )
   if( dynamic_cast< const Objective * >(
				       fmod->function()->get_Observer() ) ) {
    cnstchgd = true;
    continue;
    }

  // the LHS/RHS of a FRowConstraint is changed - - - - - - - - - - - - - - -
  if( auto tmod =
      std::dynamic_pointer_cast< const RowConstraintMod >( *imod ) ) {
   auto cnst = static_cast< const p_FRC >( tmod->constraint() );
   // if the FRowConstraint is deleted or added (or both), do nothing
   if( ( Dltds.find( cnst ) != Dltds.end() ) ||
       ( Addds.find( cnst ) != Addds.end() ) ||
       ( AddDltd.find( cnst ) != AddDltd.end() ) )
    continue;

   auto pos = index_of_constraint( cnst );
   if( lrhschgd.find( pos ) != lrhschgd.end() )  // changed more than once
    continue;                                    // done already

   switch( tmod->type() ) {
    case( FRowConstraintMod::eChgLHS ):
    case( FRowConstraintMod::eChgRHS ):
    case( FRowConstraintMod::eChgBTS ):
     break;
    default:
     throw( std::logic_error( "LagrangianDualSolver::process_outstanding_"
			      "Modification: unknown change of the sides of "
			      "a relaxed constraint" ) );
    }

   lrhschgd.insert( pos );

   // the type of the constraint is the one its multiplier was made for
   // [see above], hence the finite side that the coefficient of the
   // multiplier is made of is known by the type alone, whichever of the
   // sides the Modification (possibly several of them) changed; a free
   // constraint has no Lagrangian term and its coefficient stays zero
   RowConstraint::RHSValue lrhs;
   switch( v_row_kind[ pos ] ) {
    case( eEqualityRow ):
    case( eLessRow ):
     lrhs = cnst->get_rhs();
     break;
    case( eGreaterRow ):
     lrhs = cnst->get_lhs();
     break;
    default:
     continue;
    }

   nms.push_back( pos );

   if( NNMult && to_be_reversed( *cnst ) )
    lrhs = - lrhs;
   lrhsval.push_back( - lrhs );  // note the necessary "-"

   }  // end( RowConstraintMod )

  // some new coefficients added to the LinearFunction- - - - - - - - - - - -
  if( auto tmod =
      std::dynamic_pointer_cast< const C05FunctionModVarsAddd >( *imod ) ) {
   auto lf = static_cast< const p_LF >( tmod->function() );
   auto cnst = static_cast< const p_FRC >( lf->get_Observer() );
   // if the FRowConstraint is deleted or added (or both), do nothing
   if( ( Dltds.find( cnst ) != Dltds.end() ) ||
       ( Addds.find( cnst ) != Addds.end() ) ||
       ( AddDltd.find( cnst ) != AddDltd.end() ) )
    continue;

   // have to split the added ColVariable among the sub-Block
   std::vector< v_coeff_pair > split( f_nsb );
   std::vector< Index > blckidx( tmod->vars().size() );
   // Block to which the var belongs
   std::vector< Index > cntr( f_nsb , 0 );

   // first pass: count the size of each split[ h ]; meanwhile save the
   // Variable-to-sub-Block-index information in blckidx to avoid computing
   // it twice;
   for( Index i = 0 ; i < tmod->vars().size() ; ) {
    auto bi = Block2Index( tmod->vars()[ i ]->get_Block() );
    blckidx[ i++ ] = bi;
    ++cntr[ bi ];
    }

   // properly size all split[ h ]; meanwhile, reset the counter
   for( Index h = 0 ; h < f_nsb ; ++h )
    if( cntr[ h ] ) {
     split[ h ].resize( cntr[ h ] );
     cntr[ h ] = 0;
     }

   // second pass: construct all split[ h ]
   for( Index i = 0 ; i < tmod->vars().size() ; ++i )
    split[ blckidx[ i ] ][ cntr[ blckidx[ i ] ]++ ] =
     coeff_pair( static_cast< ColVariable * >( tmod->vars()[ i ] ) ,
		 lf->get_coefficient( lf->is_active( tmod->vars()[ i ] ) ) *
		 constraints_weight( tmod->vars()[ i ] , cnst->get_Block() ) );

   // if necessary change the sign
   if( NNMult && to_be_reversed( *cnst ) )
    for( auto & el : split )
     for( auto & lel : el )
      lel.second = - lel.second;

   // now call add_variables() for all the appropriate LinearFunction
   auto pos = index_of_constraint( cnst );
   for( Index h = 0 ; h < f_nsb ; ++h ) {
    if( ! cntr[ h ] )
     continue;

    if( ! chnls[ h ] )
     chnls[ h ] = LagrDual->get_nested_Block( h )->open_channel();

    if( const auto lfh = lagrangian_term( h , pos ) )
     lfh->add_variables( std::move( split[ h ] ) ,
			 Observer::make_par( eModBlck , chnls[ h ] ) );
    else  // the first ColVariable of this sub-Block in the constraint
     v_LBF[ h ]->add_dual_pairs( v_dual_pair( { dual_pair(
				  multiplier( pos ) ,
				  new LinearFunction( std::move( split[ h ] ) )
				  ) } ) ,
				 Observer::make_par( eModBlck , chnls[ h ] ) );
    }
   }  // end( C05FunctionModVarsAddd )

  // some coefficients removed from the LinearFunction- - - - - - - - - - - -
  // we capture any FunctionModVars; since the C05FunctionModVarsAddd have
  // been captured yet, all that remains are the C05FunctionModVarsRngd and
  // C05FunctionModVarsSbst, that we don't need to distinguish
  if( auto tmod =
      std::dynamic_pointer_cast< const FunctionModVars >( *imod ) ) {
   auto lf = static_cast< const p_LF >( tmod->function() );
   auto cnst = static_cast< const p_FRC >( lf->get_Observer() );
   // if the FRowConstraint is deleted or added (or both), do nothing
   if( ( Dltds.find( cnst ) != Dltds.end() ) ||
       ( Addds.find( cnst ) != Addds.end() ) ||
       ( AddDltd.find( cnst ) != AddDltd.end() ) )
    continue;

   // have to split the removed ColVariable among the sub-Block
   std::vector< Subset > split( f_nsb );
   std::vector< Index > blckidx( tmod->vars().size() );
   // Block to which the var belongs
   std::vector< Index > cntr( f_nsb , 0 );

   // first pass: count the size of each split[ h ]; meanwhile save the
   // Variable-to-sub-Block-index information in blckidx to avoid computing
   // it twice;
   for( Index i = 0 ; i < tmod->vars().size() ; ) {
    auto bi = Block2Index( tmod->vars()[ i ]->get_Block() );
    blckidx[ i++ ] = bi;
    ++cntr[ bi ];
    }

   // properly size all split[ h ]; meanwhile, reset the counter
   for( Index h = 0 ; h < f_nsb ; ++h )
    if( cntr[ h ] ) {
     split[ h ].resize( cntr[ h ] );
     cntr[ h ] = 0;
     }

   // second pass: construct all split[ h ]
   auto pos = index_of_constraint( cnst );
   for( Index i = 0 ; i < tmod->vars().size() ; ++i ) {
    auto bidx = blckidx[ i ];
    split[ bidx ][ cntr[ bidx ]++ ] =
     existing_term( bidx , pos )->is_active( tmod->vars()[ i ] );
    }

   // now call remove_variables() for all the appropriate LinearFunction
   for( Index h = 0 ; h < f_nsb ; ++h ) {
    if( ! cntr[ h ] )
     continue;

    if( ! chnls[ h ] )
     chnls[ h ] = LagrDual->get_nested_Block( h )->open_channel();

    existing_term( h , pos )->remove_variables( std::move( split[ h ] ) ,
					      false ,
					      Observer::make_par( eModBlck ,
								  chnls[ h ] )
					      );
    }
   }  // end( FunctionModVars )

  // some coefficients changed in the LinearFunction- - - - - - - - - - - - -
  if( auto tmod =
      std::dynamic_pointer_cast< const C05FunctionModLin >( *imod ) ) {
   auto lf = static_cast< const p_LF >( tmod->function() );
   auto cnst = static_cast< const p_FRC >( lf->get_Observer() );
   // if the FRowConstraint is deleted or added (or both), do nothing
   if( ( Dltds.find( cnst ) != Dltds.end() ) ||
       ( Addds.find( cnst ) != Addds.end() ) ||
       ( AddDltd.find( cnst ) != AddDltd.end() ) )
    continue;

   // have to split the changed ColVariable among the sub-Block
   std::vector< Subset > split( f_nsb );
   std::vector< Function::Vec_FunctionValue > delta( f_nsb );
   std::vector< Index > blckidx( tmod->vars().size() );
   // Block to which the var belongs
   std::vector< Index > cntr( f_nsb , 0 );

   // first pass: count the size of each split[ h ]; meanwhile save the
   // Variable-to-sub-Block-index information in blckidx to avoid computing
   // it twice;
   for( Index i = 0 ; i < tmod->vars().size() ; ) {
    auto bi = Block2Index( tmod->vars()[ i ]->get_Block() );
    blckidx[ i++ ] = bi;
    ++cntr[ bi ];
    }

   // properly size all split[ h ] and delta[ h ] and reset the counter
   for( Index h = 0 ; h < f_nsb ; ++h )
    if( cntr[ h ] ) {
     split[ h ].resize( cntr[ h ] );
     delta[ h ].resize( cntr[ h ] );
     cntr[ h ] = 0;
     }

   // second pass: construct all split[ h ] and delta[ h ]
   auto pos = index_of_constraint( cnst );
   for( Index i = 0 ; i < tmod->vars().size() ; ++i ) {
    auto bidx = blckidx[ i ];
    auto tc = cntr[ bidx ]++;
    split[ bidx ][ tc ] =
     existing_term( bidx , pos )->is_active( tmod->vars()[ i ] );
    delta[ bidx ][ tc ] = tmod->delta()[ i ] *
     constraints_weight( tmod->vars()[ i ] , cnst->get_Block() );
    }

   // if necessary change the sign
   if( NNMult && to_be_reversed( *cnst ) )
    for( auto & el : delta )
     for( auto & lel : el )
      lel = - lel;

   // now call modify_coefficients() for all the appropriate LinearFunction
   for( Index h = 0 ; h < f_nsb ; ++h ) {
    if( ! cntr[ h ] )
     continue;

    if( ! chnls[ h ] )
     chnls[ h ] = LagrDual->get_nested_Block( h )->open_channel();

    auto lfh = existing_term( h , pos );
    auto & vcp = lfh->get_v_var();
    for( Index i = 0 ; i < cntr[ h ] ; ++i )
     delta[ h ][ i ] += vcp[ split[ h ][ i ] ].second;

    if( cntr[ h ] == 1 )
     lfh->modify_coefficient( split[ h ].front() , delta[ h ].front() ,  
			      Observer::make_par( eModBlck , chnls[ h ] ) );
    else
     lfh->modify_coefficients( std::move( delta[ h ] ) ,
			       std::move( split[ h ] ) , false ,
			       Observer::make_par( eModBlck , chnls[ h ] ) );
    }
   }  // end( C05FunctionModLin )

  // if it's anything else, ignore it - - - - - - - - - - - - - - - - - - - -

  }  // end( 2nd loop )

 // close any channel that has actually been opened - - - - - - - - - - - - -
 for( Index h = 0 ; h < f_nsb ; ++h )
  if( chnls[ h ] )
   LagrDual->get_nested_Block( h )->close_channel( chnls[ h ] );

 // if any LHS/RHS has changed, do the change in the Objective of LagrDual
 // note that nms is not ordered
 if( ! lrhschgd.empty() )
  static_cast< p_LF >( static_cast< p_FRO >( LagrDual->get_objective()
					     )->get_function()
		       )->modify_coefficients( std::move( lrhsval ) ,
					       std::move( nms ) , false );

 // if the constant term of the Objective of a relaxed Block has changed, so
 // does that of the Objective of LagrDual
 if( cnstchgd )
  static_cast< p_LF >( static_cast< p_FRO >( LagrDual->get_objective()
					     )->get_function()
		       )->set_constant_term( relaxed_constant() );

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // now actually remove all Lagrangian variables from all the LagBFunction
 // and the LinearFunction: ensure that all the corresponding Modification
 // are bunched into a unique GroupModification of the LagrDual

 if( ! Dltds.empty() ) {
  // the indices of the multipliers of the removed constraints, in
  // increasing order, asked to the dictionaries while they still have them
  Subset gone;
  gone.reserve( Dltds.size() );
  for( auto el : Dltds )
   gone.push_back( index_of_constraint( el ) );
  std::sort( gone.begin() , gone.end() );

  // first the types of the removed constraints go
  {
   auto git = gone.begin();
   Index w = gone.front();
   for( Index r = w ; r < v_row_kind.size() ; ++r )
    if( ( git != gone.end() ) && ( *git == r ) )
     ++git;
    else
     v_row_kind[ w++ ] = v_row_kind[ r ];
   v_row_kind.resize( w );
   }

  // open a channel where to bunch all the removal Modifications
  const auto chnl = LagrDual->open_channel();
  const auto mp = Observer::make_par( eModBlck , chnl );

  // remove the multipliers from each LagBFunction; with SparseLagPairs a
  // LagBFunction only has the dual pairs whose Lagrangian term is nonempty,
  // numbered among themselves, hence those that go are found through their
  // multiplier, before any of them is removed
  for( Index h = 0 ; h < f_nsb ; ++h ) {
   Subset loc;
   if( SparseLagPairs ) {
    for( auto i : gone ) {
     const auto li = v_LBF[ h ]->is_active( multiplier( i ) );
     if( li != Inf< Index >() )
      loc.push_back( li );
     }
    std::sort( loc.begin() , loc.end() );
    }
   else
    loc = gone;

   if( loc.size() == 1 )
    v_LBF[ h ]->remove_variable( loc.front() , mp );
   else
    if( ! loc.empty() )
     v_LBF[ h ]->remove_variables( std::move( loc ) , true , mp );
   }

  // the list from which the variable have to be removed
  auto Ld = LagrDual->get_dynamic_variable< ColVariable >( "Lambda_d" );

  if( Dltds.size() == 1 ) {  // just one constraint
   auto cnst = *(Dltds.begin());
   Index i = gone.front();

   // remove the variable in the Objective
   static_cast< p_LF >( static_cast< p_FRO >( LagrDual->get_objective()
					      )->get_function()
			)->remove_variable( i , mp );

   // now actually remove the dynamic variable
   LagrDual->remove_dynamic_variable( *Ld , std::next( Ld->begin() ,
						       i - static_cons ) );    
   // now adjust the dictionaries
   --NumVar;

   // index to dynamic constraint
   auto i2dit = idx_to_dcon.begin() + i - static_cons;
   std::copy( i2dit + 1 , idx_to_dcon.end() , i2dit );
   idx_to_dcon.resize( idx_to_dcon.size() - 1 );

   // dynamic constraint to index
   auto d2iit = std::lower_bound( dcon_to_idx.begin() , dcon_to_idx.end() ,
				  std::make_pair( cnst , 0 ) ,
				  []( auto & p1 , auto & p2 ) {
				   return( p1.first < p2.first );
				   } );
   std::copy( d2iit + 1 , dcon_to_idx.end() , d2iit );
   dcon_to_idx.resize( dcon_to_idx.size() - 1 );
   for( auto & el : dcon_to_idx )
    if( el.second > i )
     --el.second;
   }
  else {  // multiple constraints
   Subset Dltdn( Dltds.size() );  // set of indices of deleted constraint
   auto Dnit = Dltdn.begin();
   for( auto el : Dltds )
    *( Dnit++ ) = index_of_constraint( el );

   std::sort( Dltdn.begin() , Dltdn.end() );

   // check if it actually was a range
   bool isrange = true;
   for( auto Dnit = Dltdn.begin() ;  ; ) {
    auto tit = Dnit++;
    if( Dnit == Dltdn.end() )
     break;
    if( *Dnit != (*tit) + 1 ) {
     isrange = false;
     break;
     }
    }

   if( isrange ) {  // it actually was a range
    // the usual left-closed, right-open interval
    auto rng = Range( Dltdn.front() , Dltdn.back() + 1 );

    // remove the variables in the Objective
    static_cast< p_LF >( static_cast< p_FRO >( LagrDual->get_objective()
					       )->get_function()
			 )->remove_variables( rng , mp );

    // shift range so that it is in [ 0 , n. dynamic constraints )
    rng.first -= static_cons;
    rng.second -= static_cons;

    // adjust the index to dynamic constraint dictionary
    std::copy( idx_to_dcon.begin() + rng.second , idx_to_dcon.end() ,
	       idx_to_dcon.begin() + rng.first );

    // now actually remove the dynamic variable
    LagrDual->remove_dynamic_variables( *Ld , rng );
    }
   else {  // it was a generic subset
    // remove the variables in the Objective (copy the names: they are
    // still needed below, to adjust the dictionary and to remove the
    // dynamic variables themselves)
    static_cast< p_LF >( static_cast< p_FRO >( LagrDual->get_objective()
					       )->get_function()
			 )->remove_variables( Subset( Dltdn ) , true , mp );

    // adjust the index to dynamic constraint dictionary
    // shift names so that they are in [ 0 , n. dynamic constraints )
    for( auto & el : Dltdn )
     el -= static_cons;

    // nullptr-mark the element to delete
    for( auto & el : Dltdn )
     idx_to_dcon[ el ] = nullptr;

    // now remove() them; note that we don't use the erase( remove() )
    // idiom because the container is resized later on, and therefore we
    // wouldn't need the returned past-to-end iterator, but we collect
    // it anyway because std::remove() is declared [nodiscard]
    auto pend = std::remove( idx_to_dcon.begin() , idx_to_dcon.end() ,
			     nullptr );

    // now actually remove the dynamic variable
    LagrDual->remove_dynamic_variables( *Ld , std::move( Dltdn ) );
    }

   Index i = static_cons;
   NumVar -= Dltds.size();
   Index nl = NumVar - i;
   idx_to_dcon.resize( nl );

   // now adjust the dynamic constraint to index dictionary, that is,
   // rebuid it anew based on the index to constraint one and re-sort it
   dcon_to_idx.resize( nl );
   for( Index j = 0 ; j < nl ; ++j )
    dcon_to_idx[ j ] = std::pair( idx_to_dcon[ j ] , i++ );

   std::sort( dcon_to_idx.begin() , dcon_to_idx.end() );

   }  // end( multiple constraints )
  
  LagrDual->close_channel( chnl );  // close the channel
  }

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // now actually add all Lagrangian variables to all the LagBFunction and
 // the LinearFunction: ensure that all the corresponding Modification are
 // bunched into a unique GroupModification of the LagrDual

 if( ! Addd.empty() ) {
  // the list to which the variable have to be added
  auto Ld = LagrDual->get_dynamic_variable< ColVariable >( "Lambda_d" );
  auto NAddd = Addd.size();

  // the list of variables to be added
  std::list< ColVariable > NLd( NAddd );

  // the iterator to the variables to be added (remains valid)
  auto NLDLit = NLd.begin();
  auto Lit = NLDLit;  // working copy

  // actually add the dynamic variable
  LagrDual->add_dynamic_variables( *Ld , NLd );

  // construct and set the new Lagrangian terms and new objective piece
  v_coeff_pair objcf( NAddd );
  auto objit = objcf.begin();

  std::vector< std::vector< v_coeff_pair > > LagTerms( Addd.size() );
  auto LTit = LagTerms.begin();

  Index i = NumVar;
  NumVar += NAddd;
  dcon_to_idx.resize( NumVar - static_cons );
  idx_to_dcon.resize( NumVar - static_cons );
  /* The two dictionaries are indexed from the first dynamic constraint on,
   * while i counts from the first constraint of all: the offset is where
   * the new entries go. */
  auto dc2iit = dcon_to_idx.begin() + ( i - static_cons );
  auto i2dcit = idx_to_dcon.begin() + ( i - static_cons );

  for( auto el : Addd ) {
   /* The dictionaries learn the constraint and the index of its multiplier
    * before anything else: the Variable is added whatever the row turns out
    * to be, and whoever removes the row later asks them for that index. */
   *( i2dcit++ ) = el;
   *( dc2iit++ ) = std::make_pair( el , i++ );
   v_row_kind.push_back( row_kind( *el ) );

   // check the LHS/RHS
   auto lhs = el->get_lhs();
   auto rhs = el->get_rhs();

   if( ( ( lhs == -INFshift ) && ( rhs == INFshift ) ) || el->is_relaxed() ) {
    // this constraint is eiter "infinitely loose" or relaxed: its rhs is
    // 0 and the Lagrangian term is empty in every sub-Block, which are read
    // one by one when the LagBFunction are given their dual pairs; the ones
    // that follow it are not
    // affected, hence this row is done with and the next is taken
    *( objit++ ) = std::make_pair( &*( Lit++ ) , 0 );
    ( LTit++ )->resize( f_nsb );
    continue;
    }

   auto coef = constr2val( *el , *Lit );

   // write the coefficient in the objective
   *( objit++ ) = std::make_pair( &*( Lit++ ) , coef );

   // split the linear constraint among the sub-Block
   split_constraint( *el , *( LTit++ ) );
   }

  // re-sort the dynamic constraints-->Lagrangian-variables dictionary
  std::sort( dcon_to_idx.begin() , dcon_to_idx.end() );
  
  // open a channel where to bunch all the addition Modifications
  const auto chnl = LagrDual->open_channel();
  const auto mp = Observer::make_par( eModBlck , chnl );

  // add the variables to the objective of the Lagrangian Dual
  static_cast< p_LF >( static_cast< p_FRO >( LagrDual->get_objective()
					     )->get_function()
		       )->add_variables( std::move( objcf ) , mp );

  // add the variables in the LagBFunctions. With SparseLagPairs == 1 we
  // skip dual pairs whose Lagrangian term is empty, mirroring the static
  // sparse path in set_Block(). The new dual pairs cover a freshly-added
  // range of dynamic Lambda multipliers (indices [ i .. NumVar )) and are
  // appended in increasing global-index order, so the monotonicity of
  // any local-to-global mapping the inner Solver may keep around for
  // each LagBFunction is preserved across this incremental add.

  for( Index h = 0 ; h < f_nsb ; ++h ) {
   Lit = NLDLit;
   v_dual_pair dp;
   if( SparseLagPairs ) {
    dp.reserve( NAddd );
    for( Index i = 0 ; i < NAddd ; ++i , ++Lit ) {
     if( LagTerms[ i ][ h ].empty() )
      continue;
     dp.emplace_back( &( *Lit ) ,
                      new LinearFunction( std::move( LagTerms[ i ][ h ] ) ) );
     }
    }
   else {
    dp.resize( NAddd );
    for( Index i = 0 ; i < NAddd ; ++i ) {
     dp[ i ].first = &( *Lit++ );
     dp[ i ].second = new LinearFunction( std::move( LagTerms[ i ][ h ] ) );
     }
    }

   // the Modification this issues goes in the channel with the one of the
   // objective above: they are one change of the Lagrangian Dual, and whoever
   // observes it has to see them together [cf. the removal branch, and the
   // branch that adds a Variable to a constraint that is already there]
   v_LBF[ h ]->add_dual_pairs( std::move( dp ) , mp );
   }

  LagrDual->close_channel( chnl );  // close the channel
  }

 // the Lagrangian terms of the components whose Variable changed weight,
 // once the relaxed rows are as the Modification left them
 reweight_components();

 // and now, finally, all is done- - - - - - - - - - - - - - - - - - - - - - -
  
 }  // end( LagrangianDualSolver::process_Modification_list )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::reweight_components( void )
{
 std::vector< bool > which;
 {
  FlagLock lck( f_mod_lock );  // also if the copy of v_reweight throws
  if( std::find( v_reweight.begin() , v_reweight.end() , true ) !=
      v_reweight.end() ) {
   which = v_reweight;
   std::fill( v_reweight.begin() , v_reweight.end() , false );
   }
  }

 if( which.empty() || ( ! LagrDual ) )
  return;

 // the Lagrangian variable of each relaxed constraint, the static ones first
 // and then the dynamic ones [see process_Modification_list()]
 std::vector< ColVariable * > mult;
 mult.reserve( NumVar );
 if( static_cons ) {
  auto & Ls = *LagrDual->get_static_variable_v< ColVariable >( "Lambda_s" );
  for( Index i = 0 ; i < static_cons ; ++i )
   mult.push_back( & Ls[ i ] );
  }
 if( auto Ld = LagrDual->get_dynamic_variable< ColVariable >( "Lambda_d" ) )
  for( auto & lambda : *Ld )
   mult.push_back( & lambda );

 /* Each coefficient of the Lagrangian term of a component is the one of its
  * Variable in the relaxed row times its constraints weight, with the
  * sign of the row [see split_constraint()]: it is read again from the row,
  * with the current weight, for each Variable of the term, all the terms of
  * a component in one channel. */

 for( Index h = 0 ; h < f_nsb ; ++h ) {
  if( ( h >= which.size() ) || ( ! which[ h ] ) || ( ! v_LBF[ h ] ) )
   continue;

  const auto chnl = LagrDual->get_nested_Block( h )->open_channel();
  const auto mp = Observer::make_par( eModBlck , chnl );

  for( Index pos = 0 ; pos < mult.size() ; ++pos ) {
   const auto i = SparseLagPairs ? v_LBF[ h ]->is_active( mult[ pos ] )
                                 : pos;
   if( i == Inf< Index >() )
    continue;
   auto lfh = static_cast< p_LF >( v_LBF[ h ]->get_Lagrangian_term( i ) );
   if( ( ! lfh ) || ( ! lfh->get_num_active_var() ) )
    continue;

   const auto cnst = constraint_with_index( pos );
   const auto lf = static_cast< const p_LF >( cnst->get_function() );
   const double sign = ( NNMult && to_be_reversed( *cnst ) ) ? -1 : 1;

   LinearFunction::Vec_FunctionValue coeff( lfh->get_num_active_var() );
   bool changed = false;
   for( Index k = 0 ; k < coeff.size() ; ++k ) {
    const auto var = lfh->get_active_var( k );
    const auto j = lf->is_active( var );
    coeff[ k ] = ( j < lf->get_num_active_var() ) ?
                 sign * lf->get_coefficient( j ) *
                 constraints_weight( var , cnst->get_Block() ) :
                 lfh->get_coefficient( k );
    changed |= ( coeff[ k ] != lfh->get_coefficient( k ) );
    }

   if( changed )
    lfh->modify_coefficients( std::move( coeff ) ,
                              Range( 0 , lfh->get_num_active_var() ) , mp );
   }

  LagrDual->get_nested_Block( h )->close_channel( chnl );
  }
 }  // end( LagrangianDualSolver::reweight_components )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::LagrangianDualBlock::add_Modification(
						 sp_Mod mod , ChnlName chnl )
{
 // specific LagrangianDualBlock behaviour: if Mod is sent to a non-default
 // channel that is not in the list of the "local channels", revert the
 // channel to default (0) rather than throw exception. this may be wrong if
 // the channel had been defined somewhere in the ancestors of the
 // LagrangianDualBlock, but LagrangianDualBlock is not supposed to have a
 // father, so this is not an issue
 //
 // in fact the check may probably be simplified as it is not expected that
 // anyone opens a channel in a LagrangianDualBlock, but let's keep it more
 // general

 if( ! chnl )                           // the default channel
  chnl = f_channel;                     // possibly silently hijack it

 // if not on the default channel, the list of "local channels" is nonempty
 // but the channel is not there, just revert to the default channel
 if( chnl && ( ! v_GroupMod.empty() )  &&
     ( std::find_if( v_GroupMod.begin() , v_GroupMod.end() ,
		     [ chnl ] ( auto & a ) -> bool {
		                return( a.first == chnl );
		                } ) == v_GroupMod.end() ) )
  chnl = 0;

 // finishup by calling the base class method
 // this somewhat convoluted approach is due to the fact that
 // add_Modification needs to call GroupModification::add() which is a
 // protected method: Block can do it since it's friend of GroupModification,
 // but friend-ness is not extended by inheritance so LagrangianDualBlock is
 // not
 Block::add_Modification( mod , chnl );

 }  // end( LagrangianDualBlock::add_Modification )

/*--------------------------------------------------------------------------*/
/*------------------- End File LagrangianDualSolver.cpp --------------------*/
/*--------------------------------------------------------------------------*/
