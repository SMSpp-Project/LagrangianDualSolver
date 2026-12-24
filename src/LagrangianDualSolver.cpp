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

#include "OneVarConstraint.h"

#include "RBlockConfig.h"

#include "RowConstraintSolution.h"

#include <algorithm>

#include <chrono>

#include <fstream>

#include <memory>

#include <unordered_map>

#include <utility>

#include <string>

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

 // lock the Block - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 
 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->lock( f_id ) ) )
  throw( std::runtime_error(
                       "LagrangianDualSolver: unable to lock the Block" ) );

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

 // create the default BlockConfig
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
  auto sbi = new AbstractBlock;
  blck_to_idx[ i ].first = sbi;
  blck_to_idx[ i ].second = i;

  Block * csbi;
  if( iBCopy ) {  // copying the sub-Block
   csbi = sb[ i ]->get_R3_Block( nullptr );  // the copy R3B
   if( ! csbi )
    throw( std::logic_error( "LagrangianDualSolver::set_Block: sub-Block " +
			     std::to_string( i ) + " has no R3 Block, "
			     "int_LDSlv_iBCopy cannot be used" ) );
   // which is the same problem, the weight of its Objective and its
   // constraints weight comprised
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
  auto lbfi = new LagBFunction( csbi );

  // if the sub-Block are "stealthily stolen" from f_Block rather than
  // copied, reconstruct the link between them and f_Block by setting the
  // latter as the father Block of the LagBFunction (which otherwise should
  // not have any)
  if( ! iBCopy )
   lbfi->set_f_Block( f_Block );

  // since the Block is locked by f_if, lend the same identity to the
  // LagBFunction in case they need to lock it
  lbfi->set_id( f_id );

  // surely now the Objective is defined: check that all the senses agree
  if( ! i )
   f_max = ( csbi->get_objective()->get_sense() == Objective::eMax );
  else
   if( f_max != ( csbi->get_objective()->get_sense() == Objective::eMax ) )
    throw( std::invalid_argument(
	      "LagrangianDualSolver: mixed min/max sub-Block Objective" ) );

  v_LBF[ i ] = lbfi;
  auto osbi = new FRealObjective( sbi , lbfi );
  osbi->set_sense( f_max ? Objective::eMin : Objective::eMax , eNoMod );
  sbi->set_objective( osbi );

  LagrDual->add_nested_Block( sbi );  // add the sub-Block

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

 // the scale of each relaxed constraint, in the order of the multipliers
 compute_row_scales();

 // create the static and dynamic Lagrangian variables- - - - - - - - - - - -
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 auto Ls = new std::vector< ColVariable >( static_cons );
 auto Ld = new std::list< ColVariable >( NumVar - static_cons );

 // pass the Lagrangian variables to the Lagrangian Dual
 LagrDual->add_static_variable( *Ls , "Lambda_s" );
 LagrDual->add_dynamic_variable( *Ld , "Lambda_d" );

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
   const Index pos = v_row_kind.size();
   Lit->set_value( dual2mult( con , pos ) );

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

   auto coef = constr2val( con , *Lit ) * v_row_scale[ pos ];

   // write the coefficient in the objective
   *( objit++ ) = std::make_pair( &*( Lit++ ) , coef );

   // split the linear constraint among the sub-Block
   split_constraint( con , pos , *( LTit++ ) );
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
   const Index pos = v_row_kind.size();
   Lit->set_value( dual2mult( con , pos ) );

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

   auto coef = constr2val( con , *Lit ) * v_row_scale[ pos ];

   // write the coefficient in the objective
   *( objit++ ) = std::make_pair( &*( Lit++ ) , coef );

   // split the linear constraint among the sub-Block
   split_constraint( con , pos , *( LTit++ ) );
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
 for( auto lbf : v_LBF )
  lbf->set_id();

 if( ! owned )
  f_Block->unlock( f_id );

 // BlockSolverConfig-ure the individual inner Block - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // create the default BlockSolverConfig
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
  f_comp_index.clear();
  for( Index i = 0 ; i < f_nsb ; ++i )
   f_comp_index[ v_component[ i ] ] = i;
  v_held.assign( f_nsb , nullptr );
  v_missed.assign( f_nsb , Lst_sp_Mod() );
  v_reweight.assign( f_nsb , false );
  v_inner_slvr.assign( f_nsb , {} );
  v_lbf_slvr.assign( f_nsb , nullptr );
  v_suspended.assign( f_nsb , false );
  f_suspended = false;
  f_held = 1;
  release_components();
  }

 // and now, finally, all is done

 }  // end( LagrangianDualSolver::set_Block )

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
  case( intRowScaling ):
   if( LagrDual )
    throw( std::logic_error( "changing RowScaling with registered Block" ) );
   if( ( value < 0 ) || ( value > 6 ) )
    throw( std::invalid_argument( "LagrangianDualSolver::set_par: "
				  "intRowScaling must be in 0 ... 6" ) );
   RowScaling = value;
   break;
  case( intRowScalingIter ):
   if( value < 0 )
    throw( std::invalid_argument( "LagrangianDualSolver::set_par: "
				  "intRowScalingIter must be >= 0" ) );
   RowScalingIter = value;
   break;
  case( intRowScalingGrp ):
   if( value < 0 )
    throw( std::invalid_argument( "LagrangianDualSolver::set_par: "
				  "intRowScalingGrp must be >= 0" ) );
   RowScalingGrp = value;
   break;
  case( intRowScalingGrpIter ):
   if( value < 1 )
    throw( std::invalid_argument( "LagrangianDualSolver::set_par: "
				  "intRowScalingGrpIter must be >= 1" ) );
   RowScalingGrpIter = value;
   break;
  default:
   InnerSolver->set_par(  int_par_lds( par ) , value );
  }
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::set_par( idx_type par , double value )
{
 if( par == dblRowScalingGrpThr ) {
  if( ! ( value >= 1 ) )
   throw( std::invalid_argument( "LagrangianDualSolver::set_par: "
				 "dblRowScalingGrpThr must be >= 1" ) );
  RowScalingGrpThr = value;
  return;
  }

 InnerSolver->set_par( dbl_par_lds( par ) , value );
 }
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
  case( strRowScaleFile ):
   RowScaleFile = value;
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
 lock();  // lock the mutex

 f_chunk_iter = 0;  // the count of the iterations and time starts anew
 f_chunk_time = 0;

 bool owned = f_Block->is_owned_by( f_id );
 if( ( ! owned ) && ( ! f_Block->lock( f_id ) ) ) {
  unlock();
  throw( std::runtime_error(
                       "LagrangianDualSolver: unable to lock the Block" ) );
  }

 // the components are held for as long as the inner Solver runs, and
 // already while the outstanding Modification are processed: those of the
 // Variable of a component find the component through the Lagrangian Dual
 // [see Block2Index()], which is its father only while it is held
 ComponentHold hold( *this );

 // a change that is not supported is refused with an exception, which
 // leaves the Block and this Solver unlocked, as they were before the call
 try {
  process_outstanding_Modification();
  }
 catch( ... ) {
  if( ! owned )
   f_Block->unlock( f_id );
  unlock();
  throw;
  }

 if( ! owned )
  f_Block->unlock( f_id );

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
 int res = kUnEval;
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

  set_conditional_bound( true );

  if( ( RowScalingGrp > 0 ) && ( ! f_rescaled ) ) {
   res = compute_group_scaled( changedvars );
   f_rescaled = true;
   }

  // the dual scaling: every intRowScalingIter iterations the candidate
  // factors are computed from the current multipliers, and they replace the
  // current ones, the inner Solver starting anew, when they changed by less
  // than 10% since the previous check and some of them is at least twice
  // or half the current one; the checks go on until 3 scalings, since
  // early multipliers that barely moved say nothing yet
  if( ( ( RowScaling == 4 ) || ( RowScaling == 5 ) ) && ( ! f_rescaled ) &&
      ( RowScalingIter > 0 ) ) {
   const auto spread = []( const std::vector< double > & a ,
 			  const std::vector< double > & b ) {
    double m = 0;
    for( Index i = 0 ; i < a.size() ; ++i )
     m = std::max( m , std::abs( std::log( a[ i ] / b[ i ] ) ) );
    return( m );
    };
   std::vector< double > prev;
   int nscal = 0;
   res = compute_in_chunks( changedvars , RowScalingIter ,
 			   [ & ]( bool & changed ) {
    InnerSolver->get_var_solution();  // the multipliers where it stopped
    auto cand = dual_row_scales();
    const bool stable = ( ! prev.empty() ) &&
                        ( spread( cand , prev ) < std::log( 1.1 ) );
    const bool worth = spread( cand , v_row_scale ) > std::log( 2.0 );
    if( ! ( stable && worth ) ) {
     prev = std::move( cand );
     return( true );
     }
    unregister_inner_Solver();
    apply_row_scales( cand );
    register_inner_Solver();
    changed = true;
    prev.clear();
    return( ++nscal < 3 );
    } );
   f_rescaled = true;
   }

  if( res == kUnEval )
   res = InnerSolver->compute( changedvars );
  }
 catch( ... ) {
  if( ! iBCopy )
   try {
    for( auto lbf : v_LBF )
     lbf->cleanup_inner_objective();
    record_inner_Solvers( before );
    }
   catch( ... ) {}  // the first exception is the one that tells what failed
  unlock();
  throw;
  }

 if( ! iBCopy )
  record_inner_Solvers( before );

 if( ( RowScaling == 6 ) && ( ! f_row_file ) && ( ! RowScaleFile.empty() ) )
  write_row_duals();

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

 // because the inner Solver is solving the dual of the original Block,
 // the unbounded an unfeasible return states have to be exchanged
 if( res == kUnbounded )
  res = kInfeasible;
 else
  if( res == kInfeasible )
   res = kUnbounded;

 f_status = res;

 unlock();  // unlock the mutex

 return( res );

 }  // end( LagrangianDualSolver::compute )

/*--------------------------------------------------------------------------*/

int LagrangianDualSolver::compute_in_chunks( bool changedvars , int iter ,
			       const std::function< bool( bool & ) > & check )
{
 // the limits on the iterations and on the time are those of the whole
 // solution, the checks splitting it in many calls of the inner Solver
 const auto maxit = InnerSolver->get_int_par( intMaxIter );
 const auto maxtime = InnerSolver->get_dbl_par( dblMaxTime );
 const auto start = std::chrono::steady_clock::now();
 const auto time_left = [ & ]() {
  const std::chrono::duration< double > el =
   std::chrono::steady_clock::now() - start;
  return( std::max( maxtime - el.count() , 0.0 ) );
  };

 int res = kUnEval;
 int done = 0;
 while( true ) {
  const int chunk = std::min( iter , maxit - done );
  if( chunk <= 0 )
   break;
  InnerSolver->set_par( intMaxIter , chunk );
  InnerSolver->set_par( dblMaxTime , time_left() );
  res = InnerSolver->compute( changedvars );
  changedvars = false;
  done += chunk;
  if( res != kStopIter )
   break;
  // counted before check(), which may register the inner Solver again
  f_chunk_iter += InnerSolver->get_elapsed_iterations();
  f_chunk_time += InnerSolver->get_elapsed_time();
  if( ! check( changedvars ) )
   break;
  }

 if( ( res == kStopIter ) && ( done < maxit ) ) {
  InnerSolver->set_par( intMaxIter , maxit - done );
  InnerSolver->set_par( dblMaxTime , time_left() );
  res = InnerSolver->compute( changedvars );
  }
 InnerSolver->set_par( intMaxIter , maxit );
 InnerSolver->set_par( dblMaxTime , maxtime );

 return( res );

 }  // end( LagrangianDualSolver::compute_in_chunks )

/*--------------------------------------------------------------------------*/

int LagrangianDualSolver::compute_group_scaled( bool changedvars )
{
 if( ( v_row_family.size() != NumVar ) ||
     ( InnerSolver->max_event_number() <= eEverykIteration ) )
  return( kUnEval );

 const auto mult = multipliers();
 std::unordered_map< const Variable * , Index > pos;
 for( Index i = 0 ; i < NumVar ; ++i )
  pos.emplace( mult[ i ] , i );

 // the duals at the start, and the sums of the squared residuals
 std::vector< double > d0( NumVar );
 for( Index i = 0 ; i < NumVar ; ++i )
  d0[ i ] = v_row_scale[ i ] * mult[ i ]->get_value();
 std::vector< double > S( NumVar , 0 );

 // the constant part of the residuals, the Objective of the Lagrangian
 // Dual, and the multiplier of each Lagrangian term of each component
 auto obj = static_cast< p_LF >( static_cast< p_FRO >(
				   LagrDual->get_objective() )->get_function() );
 std::vector< std::vector< Index > > tpos( f_nsb );
 for( Index h = 0 ; h < f_nsb ; ++h )
  if( v_LBF[ h ] )
   for( Index k = 0 ; k < v_LBF[ h ]->get_num_active_var() ; ++k )
    tpos[ h ].push_back( pos.at( v_LBF[ h ]->get_active_var( k ) ) );

 // at each iteration the residuals of the relaxed constraints, scaled, at
 // the last solutions of the components: those of the hard ones from their
 // LagBFunction, those of the easy ones, which have no Solver, at the
 // solution that the inner Solver writes for them; nothing is known at the
 // first one, and which components have a Solver only after the first
 // trial point, the components being still to be computed
 std::vector< double > g( NumVar );
 std::vector< double > lc;
 std::vector< int > easy;
 int calls = 0;
 const auto sample = [ & ]() -> int {
  if( ! calls++ )
   return( eContinue );
  if( calls == 2 )
   for( Index h = 0 ; h < f_nsb ; ++h )
    if( ( ! tpos[ h ].empty() ) && ( ! component_solver( h ) ) )
     easy.push_back( h );

  std::fill( g.begin() , g.end() , 0 );
  for( const auto & el : obj->get_v_var() )
   if( const auto it = pos.find( el.first ) ; it != pos.end() )
    g[ it->second ] += el.second;

  if( ! easy.empty() ) {
   SimpleConfiguration< std::vector< int > > ecfg( easy );
   InnerSolver->get_dual_solution( & ecfg );
   }

  for( Index h = 0 ; h < f_nsb ; ++h ) {
   const auto & tp = tpos[ h ];
   if( tp.empty() )
    continue;
   if( std::binary_search( easy.begin() , easy.end() , int( h ) ) )
    for( Index k = 0 ; k < tp.size() ; ++k ) {
     auto t = v_LBF[ h ]->get_Lagrangian_term( k );
     t->compute();
     g[ tp[ k ] ] += t->get_value();
     }
   else {
    lc.resize( tp.size() );
    v_LBF[ h ]->get_linearization_coefficients( lc.data() ,
						Range( 0 , tp.size() ) );
    for( Index k = 0 ; k < tp.size() ; ++k )
     g[ tp[ k ] ] += lc[ k ];
    }
   }

  for( Index i = 0 ; i < NumVar ; ++i ) {
   const double r = g[ i ] / v_row_scale[ i ];
   S[ i ] += r * r;
   }
  return( eContinue );
  };

 const auto oldk = InnerSolver->get_int_par( intEverykIt );
 InnerSolver->set_par( intEverykIt , 1 );
 const auto evid = InnerSolver->set_event_handler( eEverykIteration , sample );
 bool sampling = true;
 const auto stop_sampling = [ & ]() {
  if( std::exchange( sampling , false ) ) {
   InnerSolver->reset_event_handler( eEverykIteration , evid );
   InnerSolver->set_par( intEverykIt , oldk );
   }
  };

 // the inner Solver is registered again in the new space, starting from
 // the multipliers; with intRstAlg it keeps its algorithmic parameters
 const auto rst = InnerSolver->int_par_str2idx( "intRstAlg" );
 const bool has_rst = ( rst != Inf< idx_type >() );
 const int oldrst = has_rst ? InnerSolver->get_int_par( rst ) : 0;

 int nscal = 0;
 const auto res = compute_in_chunks( changedvars , RowScalingGrpIter ,
				     [ & ]( bool & changed ) {
  InnerSolver->get_var_solution();  // the stability centre

  // D_g^2 and Q_g of each group of constraints
  Index nf = 0;
  for( const auto f : v_row_family )
   if( f < Inf< Index >() )
    nf = std::max( nf , f + 1 );
  std::vector< double > D2( nf , 0 ) , Q( nf , 0 );
  for( Index i = 0 ; i < NumVar ; ++i )
   if( const auto f = v_row_family[ i ] ; f < Inf< Index >() ) {
    const double d = mult[ i ]->get_value() - d0[ i ] / v_row_scale[ i ];
    D2[ f ] += d * d;
    Q[ f ] += v_row_scale[ i ] * v_row_scale[ i ] * S[ i ];
    }

  // the new factors, normalized to the geometric mean of the old ones of
  // the same rows
  std::vector< double > rho( nf , 0 );
  for( Index f = 0 ; f < nf ; ++f )
   if( ( D2[ f ] > 0 ) && ( Q[ f ] > 0 ) )
    rho[ f ] = std::pow( D2[ f ] / Q[ f ] , 0.25 );
  double lgr = 0;
  Index n = 0;
  for( Index i = 0 ; i < NumVar ; ++i )
   if( const auto f = v_row_family[ i ] ; ( f < Inf< Index >() ) &&
                                          ( rho[ f ] > 0 ) ) {
    lgr += std::log( rho[ f ] );
    ++n;
    }
  if( ! n )
   return( true );
  const double nrm = std::exp( - lgr / n );
  double worst = 0;
  for( Index f = 0 ; f < nf ; ++f )
   if( rho[ f ] > 0 ) {
    rho[ f ] *= nrm;
    worst = std::max( worst , std::abs( std::log( rho[ f ] ) ) );
    }
  if( worst <= std::log( RowScalingGrpThr ) )
   return( true );

  std::vector< double > na( v_row_scale );
  for( Index i = 0 ; i < NumVar ; ++i )
   if( const auto f = v_row_family[ i ] ; ( f < Inf< Index >() ) &&
                                          ( rho[ f ] > 0 ) )
    na[ i ] *= rho[ f ];

  if( has_rst )
   InnerSolver->set_par( rst , oldrst | 3 );
  unregister_inner_Solver();
  apply_row_scales( na );
  register_inner_Solver();
  if( has_rst )
   InnerSolver->set_par( rst , oldrst );
  changed = true;
  ++nscal;
  if( f_log && ( InnerSolver->get_int_par( intLogVerb ) > 0 ) )
   *f_log << "LagrangianDualSolver: group scaling " << nscal
	  << ", largest change " << std::exp( worst ) << std::endl;
  if( nscal < RowScalingGrp )
   return( true );
  stop_sampling();
  return( false );
  } );

 stop_sampling();

 return( res );

 }  // end( LagrangianDualSolver::compute_group_scaled )

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::get_var_solution( Configuration * solc )
{
 if( ! LagrDual )
  throw( std::logic_error(
    "LagrangianDualSolver::get_var_solution: Lagrangian Dual not formed" ) );

 ComponentHold hold( *this );
 ComponentUnlock unlocked( *this );

 // pick up the proper Configuration for get_dual_solution(), if any
 Configuration * dcfg = nullptr;
 if( ( WDualSCfg >= 0 ) && ( WDualSCfg < int( v_Cfg.size() ) ) )
  dcfg = v_Cfg[ WDualSCfg ];
 
 // call get_dual_solution() to ensure that the optimal convex multipliers
 // are written as the important_linearization_coefficients() of the
 // LagBFunction
 InnerSolver->get_dual_solution( dcfg );

 // define a lambda that does the solution (computation and) retrieval
 // for a specific sub-Block; mcfg is what map_back_solution() is given if
 // the sub-Block is a copy
 auto getsoli = [ this ] ( Index i , Configuration * mcfg = nullptr )
  -> void {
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
 
 }  // end( LagrangianDualSolver::get_var_solution )

/*--------------------------------------------------------------------------*/

CDASolver * LagrangianDualSolver::component_solver( Index b ) const
{
 const auto & slvs = v_LBF[ b ]->get_nested_Block( 0 )->
                                               get_registered_solvers();
 const Index i = v_LBF[ b ]->get_int_par( LagBFunction::intInnrSlvr );
 if( i >= slvs.size() )
  return( nullptr );

 return( dynamic_cast< CDASolver * >( *std::next( slvs.begin() , i ) ) );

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
    "LagrangianDualSolver::get_var_solution: Lagrangian Dual not formed" ) );

 ComponentHold hold( *this );
 ComponentUnlock unlocked( *this );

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
 const double max_time = InnerSolver->get_dbl_par( dblMaxTime );
 const double left = ( max_time < Inf< double >() ) &&
                     ( f_status != kStopTime ) ?
  std::max( max_time - InnerSolver->get_elapsed_time() , 0.0 ) :
  Inf< double >();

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

  // a component that has never been compute()-d, say because the inner
  // Solver handles it as an "easy" one, has no Solver yet: its dual values
  // are those the inner Solver has written, which are only mapped back if
  // the sub-Block is a copy
  if( v_LBF[ b ]->lazy_inner_BlockSolverConfig_pending() ) {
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
  auto SBSb = component_solver( b );
  if( ! SBSb )
   return;

  bool again = false;
  if( ( ( ! SBSb->has_dual_solution() ) ||
        ( ! v_LBF[ b ]->computed_at_current_point() ) ) &&
      ( ! v_no_dual[ b ] ) ) {
   // the time limit is only for this solve, and the one the Solver had is
   // given back after it: the BundleSolver sets it again at each evaluation
   // only when it has a time limit of its own
   const double was = SBSb->get_dbl_par( dblMaxTime );
   if( left < Inf< double >() )
    v_LBF[ b ]->set_par( Function::dblMaxTime , left );
   v_LBF[ b ]->compute( true );
   if( left < Inf< double >() )
    v_LBF[ b ]->set_par( Function::dblMaxTime , was );
   again = true;
   v_no_dual[ b ] = ! SBSb->has_dual_solution();
   }

  if( SBSb->has_dual_solution() ) {
   SBSb->get_dual_solution( cfg );
   // the Solver of the component solves the sub-Block divided by the weight
   // of the LagBFunction and of the sub-Block itself, and so are its duals
   if( const double w = v_LBF[ b ]->get_objective_weight() *
                        LSBb->get_objective_weight() ; w != 1 ) {
    RowConstraintSolution sol;
    sol.read( LSBb );
    std::unique_ptr< RowConstraintSolution > scaled( sol.scale( w ) );
    scaled->write( LSBb );
    }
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

 }  // end( LagrangianDualSolver::get_dual_solution )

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

void LagrangianDualSolver::clear_inner_BlockSolverConfig( void )
{
 // each LagBFunction un-does the BlockSolverConfig it has been given, if it
 // has applied it, and deletes it
 if( LagrDual )
  for( auto lbf : v_LBF )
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

  if( BCi ) {  // if an individual BlockSolverConfig is specified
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
 Index pos = 0;
 auto write_duals = [ & ]( const Vec_Group & groups , auto & it ) {
  for( const auto & group : groups ) {
   if( ! group )
    continue;
   group->for_each_as< FRowConstraint >( [ & ]( FRowConstraint & con ) {
     con.set_dual( row_factor( con , pos++ ) * ( it++ )->get_value() );
     } );
   }
  };

 for( auto rb : v_relaxed )
  write_duals( rb->get_static_constraint_groups() , Lsit );

 for( auto rb : v_relaxed )
  write_duals( rb->get_dynamic_constraint_groups() , Ldit );

 }  // end( LagrangianDualSolver::write_relaxed_duals )

/*--------------------------------------------------------------------------*/

double LagrangianDualSolver::dual2mult( const FRowConstraint & con ,
				       Index pos )
{
 return( con.get_dual() / row_factor( con , pos ) );
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::compute_row_scales( void )
{
 v_row_scale.assign( NumVar , 1 );

 // the relaxed constraints, in the order of the multipliers
 // and the group of constraints of each, which intRowScalingGrp also needs
 std::vector< const FRowConstraint * > rows;
 rows.reserve( NumVar );
 v_row_family.clear();
 v_row_family.reserve( NumVar );
 Index family = 0;
 const auto take = [ & rows , & family , this ]( FRowConstraint & con ) {
  rows.push_back( & con );
  v_row_family.push_back( family );
  };
 for( auto rb : v_relaxed )
  for( const auto & group : rb->get_static_constraint_groups() )
   if( group ) {
    group->for_each_as< FRowConstraint >( take );
    ++family;
    }
 for( auto rb : v_relaxed )
  for( const auto & group : rb->get_dynamic_constraint_groups() )
   if( group ) {
    group->for_each_as< FRowConstraint >( take );
    ++family;
    }
 if( rows.size() != NumVar ) {
  v_row_family.clear();
  if( ! RowScaling )
   return;
  throw( std::logic_error( "LagrangianDualSolver::compute_row_scales: the "
			   "relaxed constraints are not as many as the "
			   "multipliers" ) );
  }
 if( ! RowScaling )
  return;

 // the linear part of a row, if it has one and a Lagrangian term
 const auto linear = []( const FRowConstraint & con ) -> const LinearFunction *
 {
  if( con.is_relaxed() )
   return( nullptr );
  if( ( con.get_lhs() == -INFshift ) && ( con.get_rhs() == INFshift ) )
   return( nullptr );
  return( dynamic_cast< const LinearFunction * >( con.get_function() ) );
  };

 // 2 and 3 are done there; 4, 5 and 6 take the ranges, 4 and 6 then the
 // factors of 1, which 6 replaces with those of the duals of
 // strRowScaleFile, if any, while 5 starts from no scaling
 if( RowScaling >= 2 ) {
  curvature_row_scales( rows , linear );
  if( ( RowScaling != 4 ) && ( RowScaling != 6 ) )
   return;
  }

 // the finite side of a row of larger absolute value
 const auto side = []( const FRowConstraint & con ) {
  double b = 0;
  if( const double lhs = con.get_lhs() ; lhs > -INFshift )
   b = std::abs( lhs );
  if( const double rhs = con.get_rhs() ; rhs < INFshift )
   b = std::max( b , std::abs( rhs ) );
  return( b );
  };

 // the groups: the Variable of the relaxed rows, joined by a union-find
 // along each row
 std::unordered_map< const Variable * , Index > vid;
 std::vector< Index > parent;
 const auto root = [ & parent ]( Index v ) {
  while( parent[ v ] != v )
   v = parent[ v ] = parent[ parent[ v ] ];
  return( v );
  };

 for( auto con : rows ) {
  const auto lf = linear( *con );
  if( ! lf )
   continue;
  Index first = Inf< Index >();
  for( const auto & el : lf->get_v_var() ) {
   auto [ it , added ] = vid.try_emplace( el.first , parent.size() );
   if( added )
    parent.push_back( it->second );
   if( first == Inf< Index >() )
    first = root( it->second );
   else
    if( const auto r = root( it->second ) ; r != first )
     parent[ r ] = first;
   }
  }

 // the largest C_j / |b_j| of the rows touching each group, the rows being
 // the relaxed ones and those of the sub-Blocks with a nonzero finite side
 std::vector< double > best( parent.size() , 0 );
 std::vector< Index > roots;
 const auto ratio = [ & ]( const FRowConstraint & con ) -> double {
  const auto lf = dynamic_cast< const LinearFunction * >( con.get_function() );
  if( ! lf )
   return( 0 );
  const double b = side( con );
  if( b == 0 )
   return( 0 );
  roots.clear();
  for( const auto & el : lf->get_v_var() )
   if( const auto it = vid.find( el.first ) ; it != vid.end() )
    roots.push_back( root( it->second ) );
  if( roots.empty() )
   return( 0 );
  std::sort( roots.begin() , roots.end() );
  roots.erase( std::unique( roots.begin() , roots.end() ) , roots.end() );
  const double r = double( roots.size() ) / b;
  for( auto g : roots )
   best[ g ] = std::max( best[ g ] , r );
  return( r );
  };

 std::vector< double > own( rows.size() , 0 );
 for( Index i = 0 ; i < rows.size() ; ++i )
  if( linear( *rows[ i ] ) )
   own[ i ] = ratio( *rows[ i ] );

 const auto visit = [ & ]( auto & self , Block * blck ) -> void {
  const auto each = [ & ]( FRowConstraint & con ) {
   if( ! con.is_relaxed() )
    ratio( con );
   };
  for( const auto & group : blck->get_static_constraint_groups() )
   if( group )
    group->for_each_as< FRowConstraint >( each );
  for( const auto & group : blck->get_dynamic_constraint_groups() )
   if( group )
    group->for_each_as< FRowConstraint >( each );
  for( auto sb : blck->get_nested_Blocks() )
   self( self , sb );
  };
 for( auto cb : v_component )
  visit( visit , cb );

 // the scale of each relaxed row: its own ratio if its side is nonzero,
 // else the largest one of its group, else 1
 for( Index i = 0 ; i < rows.size() ; ++i ) {
  if( own[ i ] > 0 ) {
   v_row_scale[ i ] = own[ i ];
   continue;
   }
  const auto lf = linear( *rows[ i ] );
  if( ( ! lf ) || lf->get_v_var().empty() )
   continue;
  const auto g = root( vid.find( lf->get_v_var().front().first )->second );
  if( best[ g ] > 0 )
   v_row_scale[ i ] = best[ g ];
  }

 if( RowScaling == 6 )
  file_row_scales();

 }  // end( LagrangianDualSolver::compute_row_scales )

/*--------------------------------------------------------------------------*/

template< class L >
void LagrangianDualSolver::curvature_row_scales(
			  const std::vector< const FRowConstraint * > & rows ,
			  const L & linear )
{
 // the abstract representation of the components, where the costs and the
 // bounds of their Variable are read
 const auto generate = []( auto & self , Block * blck ) -> void {
  blck->generate_abstract_variables();
  blck->generate_abstract_constraints();
  blck->generate_objective();
  for( auto sb : blck->get_nested_Blocks() )
   self( self , sb );
  };
 for( auto cb : v_component )
  generate( generate , cb );

 // the cost and the bounds of each Variable met, starting from its type
 struct VarInfo {
  double c = 0;
  double lb = -Inf< double >();
  double ub = Inf< double >();
  };
 std::unordered_map< const Variable * , VarInfo > info;
 const auto get = [ & info ]( const ColVariable * var ) -> VarInfo & {
  auto [ it , added ] = info.try_emplace( var );
  if( added ) {
   it->second.lb = var->get_lb();
   it->second.ub = var->get_ub();
   }
  return( it->second );
  };
 for( auto con : rows )
  if( const auto lf = linear( *con ) )
   for( const auto & el : lf->get_v_var() )
    get( el.first );

 // walks the tree of each component, calling f() on each Block
 const auto walk = [ & ]( auto f ) {
  const auto visit = [ & ]( auto & self , Block * blck ) -> void {
   f( blck );
   for( auto sb : blck->get_nested_Blocks() )
    self( self , sb );
   };
  for( auto cb : v_component )
   visit( visit , cb );
  };
 const auto each_row = [ & ]( Block * blck , auto f ) {
  for( const auto & group : blck->get_static_constraint_groups() )
   if( group )
    group->for_each_as< FRowConstraint >( f );
  for( const auto & group : blck->get_dynamic_constraint_groups() )
   if( group )
    group->for_each_as< FRowConstraint >( f );
  };

 // the bounds of the OneVarConstraint, and the costs of the Objective
 walk( [ & ]( Block * blck ) {
  const auto bound = [ & ]( OneVarConstraint & con ) {
   const auto var = static_cast< const ColVariable * >(
					   con.get_active_var( 0 ) );
   auto & vi = get( var );
   vi.lb = std::max( vi.lb , double( con.get_lhs() ) );
   vi.ub = std::min( vi.ub , double( con.get_rhs() ) );
   };
  for( const auto & group : blck->get_static_constraint_groups() )
   if( group )
    group->for_each_as< OneVarConstraint >( bound );
  for( const auto & group : blck->get_dynamic_constraint_groups() )
   if( group )
    group->for_each_as< OneVarConstraint >( bound );
  if( const auto obj = dynamic_cast< FRealObjective * >(
					     blck->get_objective() ) )
   if( const auto lf = dynamic_cast< const LinearFunction * >(
					     obj->get_function() ) )
    for( const auto & el : lf->get_v_var() )
     if( const auto it = info.find( el.first ) ; it != info.end() )
      it->second.c += el.second;
  } );

 // the upper bounds implied by the rows with a finite right-hand side,
 // nonnegative Variable and positive coefficients: a_j x_j <= b
 const auto implied = [ & ]( const FRowConstraint & con ) {
  const auto lf = dynamic_cast< const LinearFunction * >(
					     con.get_function() );
  const double b = con.get_rhs();
  if( ( ! lf ) || ( b >= INFshift ) )
   return;
  for( const auto & el : lf->get_v_var() )
   if( ( el.second <= 0 ) || ( get( el.first ).lb < 0 ) )
    return;
  for( const auto & el : lf->get_v_var() ) {
   auto & vi = get( el.first );
   vi.ub = std::min( vi.ub , b / el.second );
   }
  };
 for( auto con : rows )
  implied( *con );
 walk( [ & ]( Block * blck ) {
  each_row( blck , [ & ]( FRowConstraint & con ) {
   if( ! con.is_relaxed() )
    implied( con );
   } );
  } );

 // the range R_i of the subgradient of row i and the spread t_i of its
 // breakpoints c_j / a_ij; s_i = sqrt( t_i / R_i ) with 2 and 1 / R_i with
 // 3, a row with no finite range or no spread being left out
 std::vector< double > s( rows.size() , 0 );
 v_row_range.assign( rows.size() , 0 );
 for( Index i = 0 ; i < rows.size() ; ++i ) {
  const auto lf = linear( *rows[ i ] );
  if( ! lf )
   continue;
  double R = 0;
  double bmin = Inf< double >();
  double bmax = -Inf< double >();
  for( const auto & el : lf->get_v_var() ) {
   if( el.second == 0 )
    continue;
   const auto & vi = info.find( el.first )->second;
   if( const double r = vi.ub - vi.lb ; r < Inf< double >() )
    R += std::abs( el.second ) * r;
   const double bp = vi.c / el.second;
   bmin = std::min( bmin , bp );
   bmax = std::max( bmax , bp );
   }
  if( R <= 0 )
   continue;
  v_row_range[ i ] = R;
  if( RowScaling >= 4 )
   continue;
  if( RowScaling == 3 ) {
   s[ i ] = 1 / R;
   continue;
   }
  double t = bmax - bmin;
  if( t <= 0 )
   t = std::max( std::abs( bmin ) , std::abs( bmax ) );
  if( t > 0 )
   s[ i ] = std::sqrt( t / R );
  }

 if( RowScaling >= 4 )
  return;

 // normalized to geometric mean 1, the rows left out having 1
 double lg = 0;
 Index n = 0;
 for( const auto si : s )
  if( si > 0 ) {
   lg += std::log( si );
   ++n;
   }
 if( ! n )
  return;
 const double gm = std::exp( lg / n );
 for( Index i = 0 ; i < rows.size() ; ++i )
  if( s[ i ] > 0 )
   v_row_scale[ i ] = s[ i ] / gm;
 }  // end( LagrangianDualSolver::curvature_row_scales )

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
					     Index pos ,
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
  if( const auto fct = row_factor( con , pos ) ; fct != 1 )
   for( auto & el : split.front() )
    el.second *= fct;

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

 // if necessary change the sign and the scale
 if( const auto fct = row_factor( con , pos ) ; fct != 1 )
  for( auto & el : split )
   for( auto & lel : el )
    lel.second *= fct;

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

 // suspended inner Solver are registered again, so that the BlockSolverConfig
 // that registered them deletes them [see clear_inner_BlockSolverConfig()]
 if( f_suspended )
  resume_inner_Solvers();

 // the dismantling below starts from the components held, as they were
 // when the Lagrangian Dual was formed; once it is done they are with their
 // fathers for good, hence nothing is held any longer
 if( ! v_held.empty() ) {
  hold_components();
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
  for( Index i = 0 ; i < f_nsb ; ++i )
   v_component[ i ]->unregister_Solver( v_US[ i ] , true );

  v_US.clear();
  }

 clear_LD_BlockSolverConfig( keepcfg );
 clear_inner_BlockSolverConfig();
 clear_LD_BlockConfig( keepcfg );
 clear_inner_BlockConfig();

 // if necessary put back the sub_Block; this must not fail, since it is
 // also what the destructor does: Block::lock() waits for an owner in
 // another thread, and refuses only when the Block (or one of its sub-Block)
 // is owned by another entity in this very thread, which therefore cannot be
 // changing it now, so that in that case the sub-Block are put back without
 // owning f_Block
 if( ! iBCopy ) {
  bool owned = f_Block->is_owned_by( f_id ) || ( ! f_Block->lock( f_id ) );

  // remove the sub-Block from the LagBFunction, but do not delete them;
  // rather, re-attach each of them to its original father
  for( Index i = 0 ; i < f_nsb ; ++i ) {
   v_LBF[ i ]->set_inner_block( nullptr , false );
   // reset the f_Block of the LagBFunction
   v_LBF[ i ]->set_f_Block( nullptr );
   v_component[ i ]->set_f_Block( v_father[ i ] );
   }
  weigh_components( false );  // the components get their own weight back

  if( ! owned )
   f_Block->unlock( f_id );
  }

 // LagrDual is a LagrangianDualBlock, i.e., an AbstractBlock, and therefore
 // its destructor deletes everything inside it, comprised the LagBFunction
 // that therefore must not to be deleted here
 delete LagrDual;
 LagrDual = nullptr;

 v_LBF.clear();
 v_no_dual.clear();
 v_component.clear();
 f_copy_var.clear();
 v_component_w.clear();
 v_own_w.clear();
 v_father.clear();
 v_row_kind.clear();
 v_row_scale.clear();
 v_row_range.clear();
 v_row_family.clear();
 f_row_file = false;
 f_rescaled = false;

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
    while( f_mod_lock.test_and_set( std::memory_order_acquire ) )
     ;  // try to acquire lock, spin on failure
    v_reweight[ i ] = true;
    f_mod_lock.clear( std::memory_order_release );  // release lock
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
   while( f_mod_lock.test_and_set( std::memory_order_acquire ) )
    ;  // try to acquire lock, spin on failure
   v_missed[ i ].push_back( mod );
   f_mod_lock.clear( std::memory_order_release );  // release lock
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
 if( v_held.empty() || ( f_held++ ) )  // nothing to hold, or already held
  return;

 for( Index i = 0 ; i < f_nsb ; ++i )
  set_father( v_component[ i ] , v_held[ i ] ,
	      v_held[ i ] && v_held[ i ]->anyone_there() );
 weigh_components( true );

 // the Modification kept aside while the components were given back
 std::vector< Lst_sp_Mod > missed( f_nsb );
 while( f_mod_lock.test_and_set( std::memory_order_acquire ) )
  ;  // try to acquire lock, spin on failure
 bool any = false;
 for( Index i = 0 ; i < f_nsb ; ++i )
  if( ! v_missed[ i ].empty() ) {
   missed[ i ].swap( v_missed[ i ] );
   any = true;
   }
 f_mod_lock.clear( std::memory_order_release );  // release lock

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
 if( v_held.empty() || ( --f_held ) )  // nothing held, or still held
  return;

 // the LagrangianDualSolver listens to f_Block, and therefore to all the
 // components given back to their father, even when it is not yet in the
 // list of the Solver of f_Block (as it happens in set_Block()), so that the
 // Modification of a component reach it [see add_Modification()]
 weigh_components( false );
 for( Index i = 0 ; i < f_nsb ; ++i ) {
  v_held[ i ] = v_component[ i ]->get_f_Block();
  set_father( v_component[ i ] , v_father[ i ] , true );
  }
 }  // end( LagrangianDualSolver::release_components )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::weigh_components( bool held )
{
 for( Index i = 0 ; i < f_nsb ; ++i ) {
  if( v_component_w[ i ] == 1 )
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
  if( v_inner_slvr[ i ].empty() || v_suspended[ i ] ||
      ( ! by.f_comp_index.count( v_component[ i ] ) ) )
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
		   const std::vector< std::vector< Solver * > > & before )
{
 for( Index i = 0 ; ( i < f_nsb ) && ( i < before.size() ) ; ++i ) {
  const auto & rs = v_LBF[ i ]->get_inner_block()->get_registered_solvers();
  auto & own = v_inner_slvr[ i ];
  for( auto s : rs )
   if( ( std::find( before[ i ].begin() , before[ i ].end() , s ) ==
	 before[ i ].end() ) &&
       ( std::find( own.begin() , own.end() , s ) == own.end() ) )
    own.push_back( s );

  const int k = v_LBF[ i ]->get_int_par( LagBFunction::intInnrSlvr );
  if( ( k >= 0 ) && ( Index( k ) < rs.size() ) )
   v_lbf_slvr[ i ] = *std::next( rs.begin() , k );
  }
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
  ib->register_Solver( f_box );
  f_box->compute();
  const double v = f_box->get_opposite_value();
  ib->unregister_Solver( f_box );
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

 delete f_DBSCfg;
 delete f_DBSCfg_map;  // mutually exclusive with f_DBSCfg (one is nullptr)
 delete f_DBCfg;
 for( auto Ci : v_Cfg )
  delete Ci;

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
 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // 0-th loop: "atomically flatten" v_mod into a temporary list to better
 // handle it, then clear it; meanwhile discard all Modification not
 // coming directly from f_Block (i.e., coming from its sub-Block)

 Lst_sp_Mod v_mod_tmp;

 while( f_mod_lock.test_and_set( std::memory_order_acquire ) )
  ;  // try to acquire lock, spin on failure

 for( auto mod : v_mod )
  flatten_Modification_list( v_mod_tmp , mod );

 v_mod.clear();

 f_mod_lock.clear( std::memory_order_release );  // release lock

 if( v_mod_tmp.empty() ) {  // no Modification coming directly from f_Block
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
 // Lagrangian Dual is left as it was, and the Modification go back where
 // they were, so that it is not solved later as if they had never been
 // issued; the change is refused again at each call, until it is undone

 const auto refuse = [ this , & v_mod_tmp ]() {
  while( f_mod_lock.test_and_set( std::memory_order_acquire ) )
   ;  // try to acquire lock, spin on failure
  v_mod.splice( v_mod.begin() , v_mod_tmp );
  f_mod_lock.clear( std::memory_order_release );  // release lock
  };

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
      refuse();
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
    refuse();
    throw( std::logic_error( msg ) );
    }
   }
  }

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

   lrhs *= row_factor( *cnst , pos );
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

   // if necessary change the sign and the scale
   auto pos = index_of_constraint( cnst );
   if( const auto fct = row_factor( *cnst , pos ) ; fct != 1 )
    for( auto & el : split )
     for( auto & lel : el )
      lel.second *= fct;

   // now call add_variables() for all the appropriate LinearFunction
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

   // if necessary change the sign and the scale
   if( const auto fct = row_factor( *cnst , pos ) ; fct != 1 )
    for( auto & el : delta )
     for( auto & lel : el )
      lel *= fct;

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
    else {
     v_row_scale[ w ] = v_row_scale[ r ];
     if( r < v_row_range.size() ) {
      v_row_range[ w ] = v_row_range[ r ];
      v_row_family[ w ] = v_row_family[ r ];
      }
     v_row_kind[ w++ ] = v_row_kind[ r ];
     }
   v_row_kind.resize( w );
   v_row_scale.resize( w );
   if( w < v_row_range.size() ) {
    v_row_range.resize( w );
    v_row_family.resize( w );
    }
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
   const Index pos = v_row_kind.size();
   v_row_kind.push_back( row_kind( *el ) );
   v_row_scale.push_back( 1 );
   if( ! v_row_range.empty() ) {
    v_row_range.push_back( 0 );
    v_row_family.push_back( Inf< Index >() );
    }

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

   auto coef = constr2val( *el , *Lit ) * v_row_scale[ pos ];

   // write the coefficient in the objective
   *( objit++ ) = std::make_pair( &*( Lit++ ) , coef );

   // split the linear constraint among the sub-Block
   split_constraint( *el , pos , *( LTit++ ) );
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
  
 }  // end( LagrangianDualSolver::process_outstanding_Modification )

/*--------------------------------------------------------------------------*/

std::vector< ColVariable * > LagrangianDualSolver::multipliers( void )
{
 // the static ones first and then the dynamic ones [see
 // process_outstanding_Modification()]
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
 return( mult );
 }

/*--------------------------------------------------------------------------*/

std::vector< double > LagrangianDualSolver::dual_row_scales( void )
{
 std::vector< double > na( v_row_scale );
 if( v_row_range.size() != NumVar )
  return( na );

 const auto mult = multipliers();

 // the average of the estimates |d_i| = |alpha_i lambda_i| in each group
 // of constraints, over the rows with a range
 const auto in_family = [ this ]( Index i ) {
  return( ( v_row_range[ i ] > 0 ) &&
	  ( v_row_family[ i ] < Inf< Index >() ) );
  };
 Index nf = 0;
 for( Index i = 0 ; i < NumVar ; ++i )
  if( in_family( i ) )
   nf = std::max( nf , v_row_family[ i ] + 1 );
 std::vector< double > avg( nf , 0 );
 std::vector< Index > cnt( nf , 0 );
 for( Index i = 0 ; i < NumVar ; ++i )
  if( in_family( i ) ) {
   avg[ v_row_family[ i ] ] +=
    std::abs( v_row_scale[ i ] * mult[ i ]->get_value() );
   ++cnt[ v_row_family[ i ] ];
   }
 for( Index f = 0 ; f < nf ; ++f )
  if( cnt[ f ] )
   avg[ f ] /= cnt[ f ];

 // the new factors sqrt( ( |d_i| + avg_F ) / R_i ), normalized to the
 // geometric mean that the factors of the same rows have
 std::vector< bool > chg( NumVar , false );
 double lgo = 0;
 double lgn = 0;
 Index n = 0;
 for( Index i = 0 ; i < NumVar ; ++i ) {
  if( ( ! in_family( i ) ) || ( avg[ v_row_family[ i ] ] <= 0 ) )
   continue;
  const double d = std::abs( v_row_scale[ i ] * mult[ i ]->get_value() );
  na[ i ] = std::sqrt( ( d + avg[ v_row_family[ i ] ] ) / v_row_range[ i ] );
  chg[ i ] = true;
  lgo += std::log( v_row_scale[ i ] );
  lgn += std::log( na[ i ] );
  ++n;
  }
 if( n ) {
  const double nrm = std::exp( ( lgo - lgn ) / n );
  for( Index i = 0 ; i < NumVar ; ++i )
   if( chg[ i ] )
    na[ i ] *= nrm;
  }
 return( na );

 }  // end( LagrangianDualSolver::dual_row_scales )

/*--------------------------------------------------------------------------*/

bool LagrangianDualSolver::file_row_scales( void )
{
 std::ifstream in( RowScaleFile );
 if( ! in )
  return( false );

 Index n = 0;
 if( ( ! ( in >> n ) ) || ( n != v_row_scale.size() ) ||
     ( v_row_range.size() != n ) )
  throw( std::invalid_argument( "LagrangianDualSolver::file_row_scales: "
				"the file has not the duals of all the "
				"relaxed constraints" ) );
 std::vector< double > d( n );
 for( auto & di : d ) {
  if( ! ( in >> di ) )
   throw( std::invalid_argument( "LagrangianDualSolver::file_row_scales: "
				 "the file has too few duals" ) );
  di = std::abs( di );
  }

 // the average of the |d_i| in each group of constraints, which stands
 // for the duals that are zero
 const auto in_family = [ this ]( Index i ) {
  return( ( v_row_range[ i ] > 0 ) &&
	  ( v_row_family[ i ] < Inf< Index >() ) );
  };
 Index nf = 0;
 for( Index i = 0 ; i < n ; ++i )
  if( in_family( i ) )
   nf = std::max( nf , v_row_family[ i ] + 1 );
 std::vector< double > avg( nf , 0 );
 std::vector< Index > cnt( nf , 0 );
 for( Index i = 0 ; i < n ; ++i )
  if( in_family( i ) ) {
   avg[ v_row_family[ i ] ] += d[ i ];
   ++cnt[ v_row_family[ i ] ];
   }
 for( Index f = 0 ; f < nf ; ++f )
  if( cnt[ f ] )
   avg[ f ] /= cnt[ f ];

 // the factors sqrt( d_i / R_i ), normalized to the geometric mean that
 // the factors of 1 have on the same rows, the others keeping theirs:
 // only the shape of the factors changes, not their overall size, to
 // which the parameters of the inner Solver (say, t) are tuned
 std::vector< double > s( n , 0 );
 double lg = 0;
 double lgo = 0;
 Index m = 0;
 for( Index i = 0 ; i < n ; ++i ) {
  if( ! in_family( i ) )
   continue;
  const double di = d[ i ] > 0 ? d[ i ] : avg[ v_row_family[ i ] ];
  if( di <= 0 )
   continue;
  s[ i ] = std::sqrt( di / v_row_range[ i ] );
  lg += std::log( s[ i ] );
  lgo += std::log( v_row_scale[ i ] );
  ++m;
  }
 if( m ) {
  const double nrm = std::exp( ( lgo - lg ) / m );
  for( Index i = 0 ; i < n ; ++i )
   if( s[ i ] > 0 )
    v_row_scale[ i ] = s[ i ] * nrm;
  }

 f_row_file = true;
 return( true );

 }  // end( LagrangianDualSolver::file_row_scales )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::write_row_duals( void )
{
 InnerSolver->get_var_solution();
 const auto mult = multipliers();

 std::ofstream out( RowScaleFile );
 if( ! out )
  throw( std::runtime_error( "LagrangianDualSolver::write_row_duals: "
			     "cannot write " + RowScaleFile ) );
 out.precision( 17 );
 out << NumVar << std::endl;
 for( Index i = 0 ; i < NumVar ; ++i )
  out << v_row_scale[ i ] * mult[ i ]->get_value() << std::endl;

 }  // end( LagrangianDualSolver::write_row_duals )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::apply_row_scales( const std::vector< double > & na )
{
 const auto mult = multipliers();

 // the ratio of the new factor to the old one
 std::vector< double > ratio( NumVar , 1 );
 for( Index i = 0 ; i < NumVar ; ++i )
  ratio[ i ] = na[ i ] / v_row_scale[ i ];

 // the Lagrangian terms, those of a component in one channel
 for( Index h = 0 ; h < f_nsb ; ++h ) {
  if( ! v_LBF[ h ] )
   continue;

  const auto chnl = LagrDual->get_nested_Block( h )->open_channel();
  const auto mp = Observer::make_par( eModBlck , chnl );

  for( Index pos = 0 ; pos < NumVar ; ++pos ) {
   if( ratio[ pos ] == 1 )
    continue;
   const auto i = SparseLagPairs ? v_LBF[ h ]->is_active( mult[ pos ] )
                                 : pos;
   if( i == Inf< Index >() )
    continue;
   auto lfh = static_cast< p_LF >( v_LBF[ h ]->get_Lagrangian_term( i ) );
   if( ( ! lfh ) || ( ! lfh->get_num_active_var() ) )
    continue;

   LinearFunction::Vec_FunctionValue coeff( lfh->get_num_active_var() );
   for( Index k = 0 ; k < coeff.size() ; ++k )
    coeff[ k ] = lfh->get_coefficient( k ) * ratio[ pos ];
   lfh->modify_coefficients( std::move( coeff ) ,
                             Range( 0 , lfh->get_num_active_var() ) , mp );
   }

  LagrDual->get_nested_Block( h )->close_channel( chnl );
  }

 // the Objective of the Lagrangian Dual and the multipliers
 auto obj = static_cast< p_LF >( static_cast< p_FRO >(
				   LagrDual->get_objective() )->get_function() );
 LinearFunction::Vec_FunctionValue ocoef;
 Subset onms;
 for( Index pos = 0 ; pos < NumVar ; ++pos ) {
  if( ratio[ pos ] == 1 )
   continue;
  if( const auto j = obj->is_active( mult[ pos ] ) ;
      j < obj->get_num_active_var() ) {
   ocoef.push_back( obj->get_coefficient( j ) * ratio[ pos ] );
   onms.push_back( j );
   }
  mult[ pos ]->set_value( mult[ pos ]->get_value() / ratio[ pos ] );
  v_row_scale[ pos ] = na[ pos ];
  }
 if( ! onms.empty() )
  obj->modify_coefficients( std::move( ocoef ) , std::move( onms ) , false );

 }  // end( LagrangianDualSolver::apply_row_scales )

/*--------------------------------------------------------------------------*/

void LagrangianDualSolver::reweight_components( void )
{
 std::vector< bool > which;
 while( f_mod_lock.test_and_set( std::memory_order_acquire ) )
  ;  // try to acquire lock, spin on failure
 if( std::find( v_reweight.begin() , v_reweight.end() , true ) !=
     v_reweight.end() ) {
  which = v_reweight;
  std::fill( v_reweight.begin() , v_reweight.end() , false );
  }
 f_mod_lock.clear( std::memory_order_release );  // release lock

 if( which.empty() || ( ! LagrDual ) )
  return;

 // the Lagrangian variable of each relaxed constraint, the static ones first
 // and then the dynamic ones [see process_outstanding_Modification()]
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
  * sign and the scale of the row [see split_constraint()]: it is read again
  * from the row, with the current weight, for each Variable of the term,
  * all the terms of a component in one channel. */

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
   const double sign = row_factor( *cnst , pos );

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
