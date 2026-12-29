/*--------------------------------------------------------------------------*/
/*--------------------- File PrimalProximalHeur.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the PrimalProximalHeur class, which implements the
 * CDASolver interface within the SMS++ framework as a Lagrangian-based
 * primal-proximal heuristic for binary optimization problems.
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
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/

#define BIN_VARS 1
/**< Compile-time switch: when defined, PrimalProximalHeur expects all the
 * static "active" Variables of the inner sub-Blocks to be binary (0/1),
 * and exploits this by linearising the quadratic proximal term into a
 * simple update of the linear coefficient. When undefined the proximal
 * term is left quadratic. */

/*--------------------------------------------------------------------------*/
/*------------------------------- MACROS -----------------------------------*/
/*--------------------------------------------------------------------------*/

#define PrimalProximalHeur_LOG 1
/* If non-zero, the verbose trace messages of PrimalProximalHeur are
 * compiled in, and whether they are printed is then decided at runtime by
 * intLogVerb, which is 0, i.e., silent, by default. Set this to 0 to
 * compile the trace out altogether. */

#if PrimalProximalHeur_LOG
 #define LOG_VERB( lvl ) if( f_log && ( logVerb >= ( lvl ) ) )
#else
 #define LOG_VERB( lvl ) if constexpr ( false )
#endif

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include "PrimalProximalHeur.h"

#include "ColVariable.h"

#include "ColVariableSolution.h"

#include "MILPSolver.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "BlockSolverConfig.h"

#include <chrono>
#include <iostream>

#include <algorithm>

#include <atomic>

#include <cmath>
#include <numeric>
#include <tuple>

#include <exception>

#include <functional>
#include <set>

#include <mutex>

#include <system_error>

#include <thread>

#include <unordered_map>

#include <filesystem>

#ifdef LgDSLV_DATA_DIR
#define BOOST_DLL_USE_STD_FS
#include <boost/dll/runtime_symbol_info.hpp>
#endif

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

/*--------------------------------------------------------------------------*/
/*---------------------------------- TYPES ---------------------------------*/
/*--------------------------------------------------------------------------*/

using p_FRO = FRealObjective *;

/*--------------------------------------------------------------------------*/
/*------------------------------ LOCAL CLASSES -----------------------------*/
/*--------------------------------------------------------------------------*/

namespace {

// runs f when the object is destroyed, unless release()-d: always, or only
// when an exception leaves the scope, in which case whatever f throws is
// swallowed, the first exception being the one that tells what failed

class ScopeExit {
 public:
  explicit ScopeExit( std::function< void( void ) > f ,
		      bool on_throw = false )
   : f_f( std::move( f ) ) , f_on_throw( on_throw ) {}
  ~ScopeExit() noexcept( false ) {
   if( ! f_f )
    return;
   if( std::uncaught_exceptions() > f_exceptions )
    try {
     f_f();
     }
    catch( ... ) {}
   else
    if( ! f_on_throw )
     f_f();
   }
  void release( void ) { f_f = nullptr; }
  ScopeExit( const ScopeExit & ) = delete;
  ScopeExit & operator=( const ScopeExit & ) = delete;
 private:
  std::function< void( void ) > f_f;
  bool f_on_throw;
  int f_exceptions = std::uncaught_exceptions();  ///< those leaving already
 };

// the fixings of the Variable changed by fix() and free(), all with eNoMod,
// given back by back() or by the destructor: those fixed are freed, and
// those freed are fixed again at the value they had

class FixingsBack {
 public:
  FixingsBack( void ) = default;
  ~FixingsBack() {
   try {
    back();
    }
   catch( ... ) {}
   }
  void fix( ColVariable * var , double value ) {
   f_fixed.reserve( f_fixed.size() + 1 );  // no throw past the fixing
   var->set_value( value );
   var->is_fixed( true , eNoMod );
   f_fixed.push_back( var );
   }
  void free( ColVariable * var ) {
   f_freed.reserve( f_freed.size() + 1 );
   f_freed.emplace_back( var , var->get_value() );
   var->is_fixed( false , eNoMod );
   }
  void back( void ) {
   for( auto var : f_fixed )
    var->is_fixed( false , eNoMod );
   f_fixed.clear();
   for( auto & [ var , value ] : f_freed ) {
    var->set_value( value );
    var->is_fixed( true , eNoMod );
    }
   f_freed.clear();
   }
  const std::vector< ColVariable * > & fixed( void ) const {
   return( f_fixed );
   }
  FixingsBack( const FixingsBack & ) = delete;
  FixingsBack & operator=( const FixingsBack & ) = delete;
 private:
  std::vector< ColVariable * > f_fixed;
  std::vector< std::pair< ColVariable * , double > > f_freed;
 };

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register PrimalProximalHeur to the Solver factory

SMSpp_insert_in_factory_cpp_0( PrimalProximalHeur );

/*--------------------------------------------------------------------------*/
/*-------------------- METHODS OF PrimalProximalHeur -----------------------*/
/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void PrimalProximalHeur::set_Block( Block * block )
{
 if( f_Block )           // was already attached to a Block
  guts_of_destructor();  // release the PPH-specific state first

 // the incumbent and the Solver of the improvement are of the old Block
 release_incumbent();
 f_imp_ran = false;
 f_pph_calls = 0;
 f_set_time = std::chrono::steady_clock::now();

 // with intWarmStartOnce the warm start is done here, before the
 // Lagrangian Dual is formed and the inner Solver attached, so that the
 // base set_Block() starts the multipliers from the duals just computed,
 // and the inner Solver from the multipliers; compute() then has none
 f_Warmed = f_WarmAtSet = false;
 if( block && WarmOnce && ( ! WarmStartBSC.empty() ) ) {
  // deleted also if any of these throws
  std::unique_ptr< CDASolver > warmstart( new_warm_start_solver() );
  warmstart->set_Block( block );
  warmstart->compute( false );
  if( warmstart->has_dual_solution() )
   warmstart->get_dual_solution();
  if( warmstart->has_var_solution() )
   warmstart->get_var_solution();
  warmstart.reset();
  f_Warmed = f_WarmAtSet = true;
  }

 LagrangianDualSolver::set_Block( block );  // call the base method

 if( f_Block ) {         // a new Block is now attached
  ComponentHold hold( *this );
  initialize();
  best_bound  =   f_max ? - Inf< double >() : Inf< double >();
  worst_bound = - best_bound;
  addterm     = 0;
  }
 }  // end( PrimalProximalHeur::set_Block )

/*--------------------------------------------------------------------------*/

void PrimalProximalHeur::initialize( void )
{
 // count and check the static "active" binary ColVariable, and meanwhile
 // build the per-sub-Block dictionaries (idx_to_var_sbi1/2) carrying the
 // linear and quadratic coefficients of the inner objective Function of
 // each sub-Block. The dictionaries are later read by add_penalty_terms()
 // and remove_penalty_terms() to apply / strip the proximal term.

 LOG_VERB( 2 )
  *f_log << "PrimalProximalHeur::initialize: maxIter = " << maxIter
         << ", R = " << R << ", logVerb = " << logVerb << std::endl;

 NumStatVar = 0;
 f_PenConstr = false;

 // the components of the decomposition [see intRecursive], which hold all
 // the Variable, the Block whose constraints are relaxed having none
 const auto n_sub = f_nsb;
 pos_id_sbi.resize( n_sub );
 idx_to_var_sbi1.resize( n_sub );
 idx_to_var_sbi2.resize( n_sub );
 Funct_sbi.resize( n_sub );
 Funct_sbi_quad.resize( n_sub );
 Funct_nested.resize( n_sub );
 W_sbi.resize( n_sub );
 W_nested.resize( n_sub );
 W_nested_quad.resize( n_sub );
 W_Obj_nested.resize( n_sub );
 Funct_nested_quad.resize( n_sub );
 Obj_nested.resize( n_sub );
 is_linear.resize( n_sub );

 Index index = 0;
 for( const auto & sbi : v_component ) {
  // identify the kind (linear / quadratic) of the inner objective Function
  // and cache a copy of it for later evaluation via get_funct_value(); see
  // the C05Function hierarchy in C05Function.h for the actual taxonomy
  const auto fobj = static_cast< Function * >(
                        static_cast< p_FRO >( sbi->get_objective()
                                              )->get_function() );
  if( const auto qobj = dynamic_cast< p_DQF >( fobj ) ) {
   is_linear[ index ]      = false;
   Funct_sbi_quad[ index ] = *qobj;
   }
  else {
   is_linear[ index ] = true;
   Funct_sbi[ index ] = *static_cast< p_LF >( fobj );
   }

  // and of the objectives of the Block nested into it, at any depth, which
  // are part of its cost as well; a Function cannot be copy-constructed, so
  // the copies are default-constructed first and then assigned
  // each with the weight of its Objective, the product of the weights
  // [see Block::set_objective_weight()] from the component down to its
  // Block, the component's own comprising that of the Block above it
  W_sbi[ index ] = component_weight( index );
  std::vector< p_LF > nested_lf;
  std::vector< p_DQF > nested_qf;
  Obj_nested[ index ].clear();
  W_nested[ index ].clear();
  W_nested_quad[ index ].clear();
  W_Obj_nested[ index ].clear();
  std::function< void( Block * , double ) > find_nested =
   [ & ]( Block * b , double w ) {
   for( auto nb : b->get_nested_Blocks() ) {
    const double wb = w * nb->get_objective_weight();
    if( auto obj = dynamic_cast< RealObjective * >( nb->get_objective() ) ) {
     auto fro = dynamic_cast< p_FRO >( obj );
     auto fn = fro ? fro->get_function() : nullptr;
     if( auto qf = dynamic_cast< p_DQF >( fn ) ) {
      nested_qf.push_back( qf );
      W_nested_quad[ index ].push_back( wb );
      }
     else if( auto lf = dynamic_cast< p_LF >( fn ) ) {
      nested_lf.push_back( lf );
      W_nested[ index ].push_back( wb );
      }
     else {
      Obj_nested[ index ].push_back( obj );
      W_Obj_nested[ index ].push_back( wb );
      }
     }
    find_nested( nb , wb );
    }
   };
  find_nested( sbi , W_sbi[ index ] );
  Funct_nested[ index ].clear();
  Funct_nested[ index ].resize( nested_lf.size() );
  for( Index i = 0 ; i < nested_lf.size() ; ++i )
   Funct_nested[ index ][ i ] = *nested_lf[ i ];
  Funct_nested_quad[ index ].clear();
  Funct_nested_quad[ index ].resize( nested_qf.size() );
  for( Index i = 0 ; i < nested_qf.size() ; ++i )
   Funct_nested_quad[ index ][ i ] = *nested_qf[ i ];

  pos_id = 0;

  // the Variable that are in some Constraint of the sub-Block, if the
  // penalty is to be applied to the binary ones that are not in the
  // Objective: the Constraint are scanned, and whatever Variable their
  // Function depend on is collected
  std::set< const ColVariable * > constr_vars;
  if( PenConstrBins )
   sbi->for_each_constraint_group( [ & ]( const BaseGroup & group ) {
     group.for_each_as< FRowConstraint >( [ & ]( FRowConstraint & con ) {
       if( auto fn = con.get_function() )
        for( Index i = 0 ; i < fn->get_num_active_var() ; ++i )
         if( auto cv = dynamic_cast< const ColVariable * >(
                                                  fn->get_active_var( i ) ) )
          constr_vars.insert( cv );
       } );
     } );

  // helper: add a Variable, with zero coefficients, to the Objective
  // Function of the sub-Block, telling the Block, which throws if it does
  // not accept it [see intPenConstrBins]
  auto add_to_objective = [ & ]( ColVariable * pv ) {
   if( is_linear[ index ] )
    static_cast< p_LF >( fobj )->add_variable( pv , 0.0 , eModBlck );
   else
    static_cast< p_DQF >( fobj )->add_variable( pv , 0.0 , 0.0 , eModBlck );
   };

  // helper: register a single binary ColVariable into the sub-Block's
  // dictionaries: read the coefficients off the inner objective Function,
  // zero-clamp tiny linear coefficients to keep the proximal term clean.
  // Variables not in the inner objective are left out of the penalty,
  // unless intPenConstrBins asks for the binaries that only appear in the
  // Constraint of the sub-Block (say, the routing Variable of a Block whose
  // cost is a function of continuous Variable only), which are then added
  // to it with zero coefficients [see add_to_objective()].
  auto register_binvar = [ & ]( ColVariable * pv ) {
   const auto i_in_obj = fobj->is_active( pv );
   const bool in_obj = i_in_obj < fobj->get_num_active_var();
   if( ! in_obj ) {
    if( ! constr_vars.count( pv ) )  // empty without intPenConstrBins
     return;
    add_to_objective( pv );
    f_PenConstr = true;   // some Variable only in Constraint is penalized
    }
   double c1 = 0;
   double c2 = 0;
   // which of the two it is was settled above by the type of the Function:
   // Function::is_linear() answers about the function and not about the type,
   // so a DQuadFunction whose quadratic coefficients all happen to be 0 says
   // yes to it while its coefficients still sit in triples
   if( in_obj ) {
    if( ! is_linear[ index ] ) {
     auto qf = static_cast< p_DQF >( fobj );
     c1 = qf->get_linear_coefficient( i_in_obj );
     c2 = qf->get_quadratic_coefficient( i_in_obj );
     }
    else
     c1 = static_cast< p_LF >( fobj )->get_coefficient( i_in_obj );
    }
   if( std::abs( c1 ) < 1e-6 )
    c1 = 0;
   idx_to_var_sbi1[ index ].emplace_back( c1 , pv );
   idx_to_var_sbi2[ index ].emplace_back( c2 , pv );
   ++pos_id;
   ++NumStatVar;
   };

  // helper: check the binary nature of a Variable in BIN_VARS mode
  auto is_binary = []( const ColVariable & v ) {
   #ifdef BIN_VARS
    return( v.is_integer() && ( v.get_lb() == 0.0 ) && ( v.get_ub() == 1.0 ) );
   #else
    return( true );
   #endif
   };

  // scan the static Variables of sbi, whatever the shape of their group
  for( const auto & group : sbi->get_static_variable_groups() )
   if( group )
    group->for_each_as< ColVariable >( [ & ]( ColVariable & var ) {
      if( is_binary( var ) )
       register_binvar( & var );
      } );

  pos_id_sbi[ index ] = pos_id;
  ++index;
  }

 if( NumStatVar == 0 ) LOG_VERB( 1 )
  *f_log << "PrimalProximalHeur::initialize: no static binary Variable, "
            "compute() will delegate to LagrangianDualSolver" << std::endl;

 }  // end( PrimalProximalHeur::initialize )

/*--------------------------------------------------------------------------*/

void PrimalProximalHeur::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intMaxIter ):    maxIter = value; break;
  case( intMaxSol ):     f_MaxSol = value; break;
  case( intUseWarmStartPSol ): UseWSPSol = value; break;
  case( intRecoveryMIPStart ):  RecMIPStart = ( value != 0 ); break;
  case( intPenConstrBins ):     PenConstrBins = ( value != 0 ); break;
  case( intNoRecoveryIfFeasible ): NoRecIfFeas = ( value != 0 ); break;
  case( intWarmStartOnce ):     WarmOnce = ( value != 0 ); break;
  case( intRecoveryStart ):     RecStart = ( value != 0 ); break;
  case( intRecoveryPrices ):    RecPrices = ( value != 0 ); break;
  case( intRINSFreq ):
   if( value < 0 )
    throw( std::invalid_argument( "PrimalProximalHeur::set_par: "
				  "intRINSFreq is negative" ) );
   RINSFreq = value;
   break;
  case( intImproveAfter ):
   if( value < 0 )
    throw( std::invalid_argument( "PrimalProximalHeur::set_par: "
				  "intImproveAfter is negative" ) );
   ImpAfter = value;
   break;
  case( intMaxThread ):  MaxThread = value; break;
  case( intLogVerb ):
   logVerb = value & 3;
   LagrangianDualSolver::set_par( par , std::max( 0 , value >> 2 ) );
   break;
  default:
   LagrangianDualSolver::set_par( par , value );
  }
 }  // end( PrimalProximalHeur::set_par( int ) )

/*--------------------------------------------------------------------------*/

void PrimalProximalHeur::set_par( idx_type par , double value )
{
 switch( par ) {
  case( dbl_penaltyFactor ): R = value; break;
  case( dblPenaltyRecoveryFrac ): PenRecFrac = value; break;
  case( dblRINSAgreeTol ): RINSTol = value; break;
  case( dblImproveAfter ): ImpAfterTime = value; break;

  // the accuracy required of the heuristic, and the time it is given, are
  // those of this algorithm; the accuracy the inner Solver solves the
  // Lagrangian Dual with is in its own ComputeConfig [see str_LDSlv_ISCfg]
  case( dblRelAcc ):      RelAcc = value; break;
  case( dblFAccSol ):
   if( ! std::isfinite( value ) || value < 0 )
    throw( std::invalid_argument( "PrimalProximalHeur: invalid dblFAccSol" ) );
   FeasTol = value;
   break;
  case( dblMaxTime ):     MaxTime = value; break;
  default:
   LagrangianDualSolver::set_par( par , value );
  }
 }  // end( PrimalProximalHeur::set_par( double ) )

/*--------------------------------------------------------------------------*/

void PrimalProximalHeur::set_par( idx_type par , std::string && value )
{
 if( par == strWarmStartBSC )
  WarmStartBSC = std::move( value );
 else if( par == strRecoveryBSC )
  // ComputeConfig's text format reads whitespace-delimited strings: '-'
  // makes the documented empty-string setting expressible in BSC files.
  RecoveryBSC = value == "-" ? std::string() : std::move( value );
 else if( par == strRecoveryBCfg )
  RecBCfg = std::move( value );
 else if( par == strImproveBSC ) {
  if( value != ImproveBSC ) {  // the kept Solver is of the old file
   delete f_improver;
   f_improver = nullptr;
   }
  ImproveBSC = std::move( value );
  }
 else if( par == strRINSBSC )
  RINSBSC = std::move( value );
 else if( par == strPenaltyRecoveryBSC )
  PenRecBSC = std::move( value );
 else if( par == strPenaltyRecoveryBCfg )
  PenRecBCfg = std::move( value );
 else
  LagrangianDualSolver::set_par( par , std::move( value ) );

 }  // end( PrimalProximalHeur::set_par( string ) )

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::gap_closed( void ) const
{
 // the optimum lies between the valid bound of the unpenalized iteration
 // and the value of the best feasible solution found, so the heuristic has
 // delivered the required accuracy as soon as the two are that close
 const double lb = f_max ? best_bound : valid_bound;
 const double ub = f_max ? valid_bound : best_bound;

 if( ( ! std::isfinite( lb ) ) || ( ! std::isfinite( ub ) ) )
  return( false );

 return( ub - lb <= RelAcc * std::max( double( 1 ) , std::abs( lb ) ) );

 }  // end( PrimalProximalHeur::gap_closed )

/*--------------------------------------------------------------------------*/
// the current solution of the Block as a Solution; a Block that has no
// Solution of its own (get_Solution() returns nullptr, as the base class does)
// is given a ColVariableSolution, which stores the value of its Variable,
// those of the nested Block included, so that it can be written back

static Solution * current_solution( Block * block )
{
 if( auto sol = block->get_Solution( nullptr , false ) )
  return( sol );

 auto sol = new ColVariableSolution;
 sol->read( block );
 return( sol );
 }

/*--------------------------------------------------------------------------*/
// the static ColVariable of the Block and of its nested Block, in the order
// of the groups, of their elements and of the nested Block

static std::vector< ColVariable * > static_col_variables( Block * block )
{
 std::vector< ColVariable * > vars;
 std::function< void( Block * ) > scan = [ & ]( Block * b ) {
  for( const auto & group : b->get_static_variable_groups() )
   if( group )
    group->for_each_as< ColVariable >( [ & ]( ColVariable & var ) {
      vars.push_back( & var );
      } );
  for( auto nb : b->get_nested_Blocks() )
   scan( nb );
  };
 scan( block );
 return( vars );
 }

/*--------------------------------------------------------------------------*/
// gives a MILPSolver the Solution best as a MIP start: the values it holds
// are written in the Variable of the Block just long enough to be read out
// of them, and the values the Variable had are then put back, since whoever
// called relies on them (the binaries fixed by the primal recovery, say).
// Only the static Variable are read, the MIP start being a partial one for
// a Block that also has dynamic Variable. It returns the reason why the
// solver took no MIP start (say, one that does not support them), empty if
// it took it.

static std::string give_mip_start( MILPSolver * milp , Block * block ,
                                   Solution * best )
{
 std::unique_ptr< Solution > cur( current_solution( block ) );

 // a Variable fixed (by the primal recovery) cannot take another value, so
 // those are freed for the time of the reading and fixed again after, also
 // if anything throws, when the values the Variable had are back as well
 FixingsBack fixings;
 std::function< void( Block * ) > unfix = [ & ]( Block * b ) {
  for( const auto & group : b->get_static_variable_groups() )
   if( group )
    group->for_each_as< ColVariable >( [ & ]( ColVariable & var ) {
      if( var.is_fixed() )
       fixings.free( & var );
      } );
  for( auto nb : b->get_nested_Blocks() )
   unfix( nb );
  };
 ScopeExit values( [ & ]() { cur->write( block ); } , true );
 unfix( block );

 best->write( block );

 std::vector< int > idx;
 std::vector< double > val;
 std::function< void( Block * ) > scan = [ & ]( Block * b ) {
  for( const auto & group : b->get_static_variable_groups() )
   if( group )
    group->for_each_as< ColVariable >( [ & ]( ColVariable & var ) {
      const int i = milp->index_of_variable( & var );
      if( i < Inf< int >() ) {
       idx.push_back( i );
       val.push_back( var.get_value() );
       }
      } );
  for( auto nb : b->get_nested_Blocks() )
   scan( nb );
  };
 scan( block );

 values.release();
 cur->write( block );   // the values the Variable had are back
 fixings.back();

 if( idx.empty() )
  return( "no Variable of the Block is in its model" );

 try {
  milp->add_mip_starts( { idx } , { val } );
  }
 catch( std::exception & e ) {
  return( e.what() );
  }

 return( std::string() );
 }

/*--------------------------------------------------------------------------*/
// writes the Solution sol in the Variable of the Block: a Variable that is
// fixed cannot take another value [see ColVariable::set_value()], so those
// are freed for the time of the writing and then fixed again at the value
// they had

static void write_where_free( Block * block , Solution * sol )
{
 FixingsBack fixings;  // fixed again also if the writing throws
 for( auto var : static_col_variables( block ) )
  if( var->is_fixed() )
   fixings.free( var );

 sol->write( block );
 fixings.back();
 }

/*--------------------------------------------------------------------------*/

int PrimalProximalHeur::compute( bool changedvars )
{
 // the mutex is taken before all the objects below, and given back after
 // them or, after the proximal iterations, before the final checks
 std::unique_lock< Solver > guard( *this );

 // the components are held for the whole heuristic, which runs the inner
 // Solver of the Lagrangian Dual several times and the recovery after it
 ComponentHold hold( *this );

 // dblMaxTime is the time the heuristic is given as a whole, so each
 // Solver it runs is given what is left of it, but for the time kept for
 // the final recovery [see dblMaxTime]
 f_start = std::chrono::steady_clock::now();
 f_reserve = recovery_reserve();

 // no static binary Variable to apply the proximal penalty to: PPH has
 // nothing to add over the inner Lagrangian Dual, which is solved as it is;
 // its primal solution is then the point the consensus recovery starts
 // from, if the relaxed Constraint tie copies of a decision
 if( NumStatVar == 0 ) {
  const double inner_time = InnerSolver->get_dbl_par( dblMaxTime );
  int res;
  {
   // the inner Solver gets back its time limit, also if anything throws
   ScopeExit back( [ & ]() {
    InnerSolver->set_par( dblMaxTime , inner_time );
    } );
   if( MaxTime < Inf< double >() )
    InnerSolver->set_par( dblMaxTime ,
                          std::min( inner_time , MaxTime - f_reserve ) );
   res = LagrangianDualSolver::compute( changedvars );
   }
  f_reserve = 0;  // what is left is for the consensus recovery
  // the only solve is the unpenalized one, whose status is the one of the
  // Lagrangian Dual of the original objective [see
  // get_Lagrangian_initial_status()]
  f_LagrInitStatus = res;
  if( res >= kError )
   return( res );

  if( LagrangianDualSolver::has_var_solution() )
   write_var_solution( nullptr , false );

    double cost;
  if( consensus_recovery( cost ) && is_recovered_feasible( cost ) ) {
   for( auto & s : v_best_sol )
    delete s.first;
   v_best_sol.clear();
   v_best_sol.emplace_back( current_solution( f_Block ) , cost );
   best_bound = worst_bound = cost;
   }

  return( res );
  }

 f_status = kUnEval;  // the bounds are not yet those of a proof

 ++f_pph_calls;

 auto elapsed = [ this ]() -> double {
  const std::chrono::duration< double > el =
   std::chrono::steady_clock::now() - f_start;
  return( el.count() );
  };

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // helper: try to insert a new candidate solution (with the given objective
 // value) into the v_best_sol heap, maintaining the heap invariant and
 // updating best_bound / worst_bound. Used both by the inner-Solver event
 // handler (which discovers feasible-integer solutions at a Bundle SS) and
 // by the main loop (which checks at the end of each PPH iteration).

 // comparator making the heap top the best Solution [see worse_sol()]
 auto sol_cmp = [ this ]( const sol_value & a , const sol_value & b ) {
  return( worse_sol( a , b ) );
  };

 auto record_feasible = [ this , & sol_cmp ]( double value ) {
  // Every insertion, including event and convexified points, uses the same
  // gate. A recovery solver's incumbent is not a feasibility certificate
  // for the original physical problem.
  if( ! is_recovered_feasible( value ) )
   return;
  // is the new value better than the current best?
  const bool better = f_max ? ( value > best_bound ) : ( value < best_bound );
  if( better )
   best_bound = value;

  // is the new value worse than the current worst?
  const bool worse = f_max ? ( value < worst_bound ) : ( value > worst_bound );

  if( v_best_sol.size() < f_MaxSol ) {
   // there is free space, just throw the new Solution in and re-heap
   v_best_sol.emplace_back( current_solution( f_Block ) ,
                            value );
   std::push_heap( v_best_sol.begin() , v_best_sol.end() , sol_cmp );
   if( worse )
    worst_bound = value;
   return;
   }

  if( worse )           // no space, and worse than worst: discard
   return;

  // no space, but better than the worst: find the worst entry and replace
  // it; meanwhile compute the second-worst to refresh worst_bound after
  double second_worst = f_max ? Inf< double >() : - Inf< double >();
  auto bad = v_best_sol.end();
  for( auto it = v_best_sol.begin() ; it != v_best_sol.end() ; ++it )
   if( it->second == worst_bound )
    bad = it;
   else {
    const bool s_worse = f_max ? ( it->second < second_worst )
                               : ( it->second > second_worst );
    if( s_worse )
     second_worst = it->second;
    }

  if( bad == v_best_sol.end() )  // no entry at worst_bound (numerical drift)
   return;                       // play it safe and discard the new value

  delete bad->first;
  *bad = { current_solution( f_Block ) , value };
  // re-heap from scratch (the replacement may have broken the order)
  std::make_heap( v_best_sol.begin() , v_best_sol.end() , sol_cmp );

  // the worst is now either the second-worst-before or the new value
  worst_bound = f_max ? std::min( second_worst , value )
                      : std::max( second_worst , value );
  };

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 // helper: tell whether the current values of the sub-Block Variables are
 // all 0/1 to within 1e-6 (the binary integrality tolerance). Used to gate
 // the feasibility check in the main loop and in the event handler.

 auto is_integer_solution = [ this ]() -> bool {
  const auto n_sub = f_nsb;
  for( Index index = 0 ; index < n_sub ; ++index )
   for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar ) {
    const auto si = idx_to_var_sbi1[ index ][ ivar ].second->get_value();
    if( si * ( 1 - si ) > 1e-6 )
     return( false );
    }
  return( true );
  };

 // - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 LOG_VERB( 2 )
  *f_log << "PrimalProximalHeur::compute: NumStatVar = " << NumStatVar
         << std::endl;

 valid_bound = f_max ? Inf< double >() : - Inf< double >();
 other_bound = - valid_bound;

 // process pending Modification before solving - - - - - - - - - - - - - - -

 // the Block is given back also if anything throws
 {
  BlockLock lck( f_Block , f_id );
  if( ! lck )
   throw( std::runtime_error(
		     "PrimalProximalHeur::compute: unable to lock the Block" ) );
  process_outstanding_Modification();
  }

 // sized after the Modification, which may change the binary Variable
 std::vector< double > sol( NumStatVar );

 // A new solve starts without a primal incumbent unless add_solution()
 // explicitly seeded it. Clear the old pool together with its bounds:
 // an early cutoff must not leave has_var_solution() true while get_ub()
 // (get_lb() when maximizing) reports an infinite primal value. Pending
 // Modifications have already removed any invalidated seeded solutions.
 if( ! f_Seeded ) {
  for( auto & s : v_best_sol )
   delete s.first;
  v_best_sol.clear();
  }
 best_bound = v_best_sol.empty()
              ? ( f_max ? - Inf< double >() : Inf< double >() )
              : v_best_sol.front().second;
 worst_bound = v_best_sol.empty() ? - best_bound : best_bound;
 for( const auto & s : v_best_sol )
  worst_bound = f_max ? std::min( worst_bound , s.second )
                      : std::max( worst_bound , s.second );
 f_Seeded = false;

 // warm start: solve the relaxation of f_Block with the auxiliary Solver
 // that strWarmStartBSC describes, so that the dual variables, and hence
 // the initial Lambda multipliers of the inner Lagrangian Dual, start from
 // a meaningful point; with no strWarmStartBSC there is no warm start and
 // the multipliers start from wherever set_Block() left them, and with
 // intWarmStartOnce only the first call has it
 const bool warm = ( ! WarmStartBSC.empty() ) &&
                  ( ! ( WarmOnce && f_Warmed ) );
 f_Warmed |= warm;
 // the warm start that set_Block() did counts as one of this call
 const bool warmed = warm || f_WarmAtSet;
 f_WarmAtSet = false;

 if( warm ) {
  LOG_VERB( 2 )
   *f_log << "PrimalProximalHeur::compute: solving the relaxation"
          << std::endl;

  std::unique_ptr< CDASolver > warmstart( new_warm_start_solver() );
  warmstart->set_Block( f_Block );
  const bool ran = give_time_left( warmstart.get() );
  if( ran )
   warmstart->compute( changedvars );

  // the relaxation may have been stopped, by the time limit above or by its
  // own, before producing anything, or not run at all for want of time:
  // what it has is asked for, and what it does not have is not, a warm
  // start that did not happen leaving the multipliers where set_Block() put
  // them, exactly as with no warm start
  const bool haveduals = ran && warmstart->has_dual_solution();
  if( haveduals )
   warmstart->get_dual_solution();
  if( ran && warmstart->has_var_solution() )
   warmstart->get_var_solution();

  warmstart.reset();

  // re-sync the Lagrangian multipliers with the just-computed duals: the
  // Lambda Variables of the Lagrangian Dual Block were initialised from the
  // Constraint duals when set_Block() built it, i.e., before the warm start
  // ran, so without this the warm start would not reach the inner Solver

  if( haveduals ) {
   // the Lambda Variables follow the storage order of the groups, which is
   // the order in which LagrangianDualSolver scanned the Constraint
   auto read_duals = [ & ]( const Vec_Group & groups , auto & it ) {
    for( const auto & group : groups )
     if( group )
      group->for_each_as< FRowConstraint >( [ & ]( FRowConstraint & con ) {
        ( it++ )->set_value( dual2mult( con ) ); } );
    };

   auto Ls = LagrDual->get_static_variable_v< ColVariable >( "Lambda_s" );
   auto Lsit = Ls->begin();
   read_duals( f_Block->get_static_constraint_groups() , Lsit );

   auto Ld = LagrDual->get_dynamic_variable< ColVariable >( "Lambda_d" );
   auto Ldit = Ld->begin();
   read_duals( f_Block->get_dynamic_constraint_groups() , Ldit );

   // the inner Solver reads its starting point from the Lambda Variables
   // when it is attached to the Lagrangian Dual Block [see ReSetAlg() of
   // BundleSolver], and set_value() issues no Modification: it is attached
   // again, so that it starts from the multipliers just written
   unregister_inner_Solver();
   register_inner_Solver();
   }
  }

 // the cutoffs of the inner Solver, which only bound the unpenalized
 // iteration and are given back to it at the end
 const double up_cutoff = InnerSolver->get_dbl_par( dblUpCutOff );
 const double lw_cutoff = InnerSolver->get_dbl_par( dblLwCutOff );

 // and its time limit, which each iteration caps by what is left to the
 // heuristic
 const double inner_time = InnerSolver->get_dbl_par( dblMaxTime );

 // what an exception leaves behind is undone: the proximal term is taken
 // off the inner objectives (which, if the inner Block is not an R3B-copy,
 // get back the original ones) and the inner Solver gets back its cutoffs
 // and time limit; on the way out with no exception, all this is done below
 ScopeExit undo( [ & ]() {
  ComponentsLock locked( f_Block , v_component , f_id );
  remove_penalty_terms();
  if( ! iBCopy )
   for( auto lbf : v_LBF )
    lbf->cleanup_inner_objective();
  InnerSolver->set_par( dblUpCutOff , up_cutoff );
  InnerSolver->set_par( dblLwCutOff , lw_cutoff );
  InnerSolver->set_par( dblMaxTime , inner_time );
  } , true );

 // main loop - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -
 //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 f_rec_time = 0;
 f_rec_calls = 0;
 Index iters = 0;
 bool is_the_same = false;
 bool is_integer  = false;
 int  res         = kOK;

 while( true ) {

  LOG_VERB( 2 )
   *f_log << std::endl << "PrimalProximalHeur::compute: iteration "
          << iters << " ( t = " << elapsed() << "s )" << std::endl;

  // read the current sub-Block Variable values: they are the proximal
  // center of this iteration
  {
   const auto n_sub = f_nsb;
   Index kvar = 0;
   for( Index index = 0 ; index < n_sub ; ++index )
    for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar ) {
     sol[ kvar ] = idx_to_var_sbi1[ index ][ ivar ].second->get_value();
     ++kvar;
     }
   }

  previous_sol.assign( sol.begin() , sol.end() );

  // apply the proximal term to the inner objective(s)- - - - - - - - - - - -
  // with R == 0 the proximal machinery is inert: the penalty terms would
  // rewrite every objective coefficient to its own value (a storm of
  // Modification per inner iteration via the event handler below, heavy at
  // scale) and the handler could only re-record the same un-penalised
  // points, so both are skipped and PrimalProximalHeur degenerates into a
  // warm-started LagrangianDualSolver (plus the final primal recovery)
  //
  // the first iteration is not penalized either, unless the primal
  // solution of the warm start is taken as its proximal center: it solves
  // the Lagrangian Dual of the original objective, which is the only valid
  // bound on the original problem the heuristic can produce, every
  // penalized iteration bounding the penalized objective instead.
  // get_lb() / get_ub() report it and gap_closed() measures the solution
  // found against it. The iteration is not lost, since the proximal center
  // of the next one is the fractional solution the Lagrangian Dual
  // converges to, which is what the penalty is meant to be built on
  const bool penalized = ( R != 0 ) &&
                         ( ( iters > 0 ) || ( UseWSPSol && warmed ) );

  LOG_VERB( 2 )
   *f_log << "PrimalProximalHeur::compute: adding penalty terms"
          << std::endl;

  if( penalized )
   add_penalty_terms();

  // register an event handler on the inner Solver that checks at every
  // iteration whether the current point is feasible-and-integer, and if so
  // tries to record it in v_best_sol via the record_feasible() helper

  Index index_event = 0;

  // the handler refers to this iteration, and it is removed at its end,
  // however the iteration is left
  ThinComputeInterface::EventID event = 0;
  ScopeExit unhook( [ & ]() {
   LagrangianDualSolver::reset_event_handler(
				    ThinComputeInterface::eEverykIteration ,
				    event );
   } );
  if( ! penalized )
   unhook.release();
  else
   event = LagrangianDualSolver::set_event_handler(
    ThinComputeInterface::eEverykIteration ,
    [ this , &sol , &index_event , &record_feasible , &is_integer_solution ]
    () {
     if( index_event != InnerSolver->get_elapsed_iterations() - 1 )
      return( ThinComputeInterface::eContinue );
     ++index_event;

     value_FUNCTION = get_funct_value();
     add_penalty_terms();

     // refresh sol[] with the latest sub-Block Variable values
     const auto n_sub = f_nsb;
     Index kvar = 0;
     for( Index index = 0 ; index < n_sub ; ++index )
      for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar ) {
       sol[ kvar ] = idx_to_var_sbi1[ index ][ ivar ].second->get_value();
       ++kvar;
       }

     // recompute the linearized penalty contribution
     addterm = 0;
     penalty = 0;
     for( Index ivar = 0 ; ivar < NumStatVar ; ++ivar ) {
      const auto si  = sol[ ivar ];
      const auto psi = previous_sol[ ivar ];
      penalty += R * ( psi - si ) * ( psi - si );
      addterm += R * si * ( 1.0 - 2.0 * psi );
      }

     if( ! is_integer_solution() ) {
      LOG_VERB( 2 )
       *f_log << "  (event) IS_NOT_INTEGER_SOL" << std::endl;
      return( ThinComputeInterface::eContinue );
      }
     LOG_VERB( 2 )
      *f_log << "  (event) IS_INTEGER_SOL, LB = "
             << ( InnerSolver->get_lb() - addterm ) << std::endl;

     if( is_physical_feasible() ) {
      LOG_VERB( 2 )
       *f_log << "  (event) IS_FEASIBLE_SOL: " << value_FUNCTION
              << std::endl;
      double rec_cost;
      if( direct_feasible( rec_cost ) ||
          ( recover_primal( rec_cost ) && is_recovered_feasible( rec_cost ) ) )
       record_feasible( rec_cost );
      }
     else LOG_VERB( 2 )
      *f_log << "  (event) IS_INFEASIBLE_SOL: " << value_FUNCTION
             << std::endl;

     return( ThinComputeInterface::eContinue );
     } );

  // delegate to the inner Solver - - - - - - - - - - - - - - - - - - - - - -

  LOG_VERB( 2 )
   *f_log << "PrimalProximalHeur::compute: solving Lagrangian Dual"
          << std::endl;

  if( auto tl = time_left() ; tl < Inf< double >() )
   InnerSolver->set_par( dblMaxTime ,
                         std::min( inner_time , std::max( 0.0 , tl ) ) );

  // the conditional bound and the cutoff bound the Lagrangian Dual of the
  // original objective only, not that of the penalized one
  set_conditional_bound( ! penalized );
  InnerSolver->set_par( dblUpCutOff , penalized ? Inf< double >()
		                                : up_cutoff );
  InnerSolver->set_par( dblLwCutOff , penalized ? - Inf< double >()
		                                : lw_cutoff );
  const auto stat_t0 = std::chrono::steady_clock::now();
  res = compute_inner_solver( changedvars );
  const double stat_dual_time = std::chrono::duration< double >(
				  std::chrono::steady_clock::now() - stat_t0 )
				  .count();

  // the components are grown as for a LagrangianDualSolver after the
  // Lagrangian Dual of the original objective, the only one whose costs are
  // the Lagrangian ones of the original problem
  if( ! penalized )
   grow_components_at_end();

  LOG_VERB( 2 )
   *f_log << "PrimalProximalHeur::compute: Lagrangian Dual solved ( t = "
          << elapsed() << "s )" << std::endl;

  // the first iteration solved the Lagrangian Dual of the original
  // objective: its bound is the valid one on the original problem
  if( ! penalized ) {
   valid_bound = f_max ? InnerSolver->get_ub() : InnerSolver->get_lb();
   other_bound = f_max ? InnerSolver->get_lb() : InnerSolver->get_ub();
   f_LagrInitStatus = res;

   // the Lagrangian Dual of the original objective is unbounded (the
   // problem is infeasible) or infeasible, or beyond the cutoff: there is
   // nothing to recover, and no proximal term to strip yet
   if( ( res == kUnbounded ) || ( res == kInfeasible ) || ( res == kCutOff ) )
    break;
   }

  // read back the current sub-Block Variable values - - - - - - - - - - - -
  {
   const auto n_sub = f_nsb;
   Index kvar = 0;
   for( Index index = 0 ; index < n_sub ; ++index )
    for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar ) {
     sol[ kvar ] = idx_to_var_sbi1[ index ][ ivar ].second->get_value();
     ++kvar;
     }
   }

  // save the first *unpenalized* Lagrangian solution into the protected
  // v_LagrInitSol vector: written once per compute(), at the same
  // iteration that sets valid_bound above, and never touched again,
  // unlike previous_sol/sol which are overwritten at every iteration
  if( ! penalized )
   v_LagrInitSol.assign( sol.begin() , sol.end() );

  // strip the proximal term from the inner objective(s)- - - - - - - - - - -

  LOG_VERB( 2 )
   *f_log << "PrimalProximalHeur::compute: removing penalty terms"
          << std::endl;

  if( penalized )
   remove_penalty_terms();

  // recompute the linearized penalty contribution at this iteration- - - - -

  penalty = 0;
  addterm = 0;
  for( Index ivar = 0 ; ivar < NumStatVar ; ++ivar ) {
   const auto si  = sol[ ivar ];
   const auto psi = previous_sol[ ivar ];
   penalty += R * ( psi - si ) * ( psi - si );
   addterm += R * si * ( 1.0 - 2.0 * psi );
   }

  // bound from the inner Solver, corrected by the proximal contribution
  const auto value_bound = f_max ? ( InnerSolver->get_ub() - addterm )
                                 : ( InnerSolver->get_lb() - addterm );

  value_FUNCTION = get_funct_value();

  LOG_VERB( 3 ) {
   Index nchg = 0;
   double l1 = 0;
   for( Index ivar = 0 ; ivar < NumStatVar ; ++ivar ) {
    const double dd = std::abs( sol[ ivar ] - previous_sol[ ivar ] );
    if( dd > 1e-6 ) ++nchg;
    l1 += dd;
    }
   *f_log << "PPHSTAT dist iter " << iters << " penalized " << penalized
          << " nvars " << NumStatVar << " changed " << nchg << " l1 "
          << l1 << " penalty " << penalty << " addterm " << addterm
          << " value_bound " << value_bound << " funct " << value_FUNCTION
          << std::endl;
   }

  LOG_VERB( 2 ) {
   if( std::abs( value_bound - value_FUNCTION ) /
       std::max( std::abs( value_bound ) , std::abs( value_FUNCTION ) )
       >= 1e-3 )
    *f_log << "  ERROR: bound mismatch = " << ( value_bound - value_FUNCTION )
           << std::endl;
   *f_log << "  iter = "          << iters                   << std::endl
          << "  InnerSolver LB = "<< InnerSolver->get_lb()   << std::endl
          << "  InnerSolver UB = "<< InnerSolver->get_ub()   << std::endl
          << "  penalty = "       << penalty                 << std::endl
          << "  addterm = "       << addterm                 << std::endl
          << "  corrected bound = " << value_bound           << std::endl
          << "  objective value = " << value_FUNCTION        << std::endl
          << "  best value = "    << ( f_max ? get_lb() : get_ub() )
          << std::endl;
   }

  // stopping criterion: previous and current solution coincide (within
  // 1e-3 in penalty terms, i.e., identical to within sqrt( 1e-3 / R ))
  is_the_same = ( penalty < 1e-3 );

  #ifdef BIN_VARS
   is_integer = is_integer_solution();
   LOG_VERB( 2 )
    *f_log << ( is_integer ? "  IS_INTEGER_SOL" : "  IS_NOT_INTEGER_SOL" )
           << std::endl;
  #endif

  // try to record the current solution if it is feasible (and integer in
  // BIN_VARS mode) and we are past the first iteration, or at the first one
  // if it is the only one [see f_NoHeur], which then records the point by
  // its true cost alone, with no recovery: otherwise a feasible Lagrangian
  // solution would be lost, and a node that it solves would be left open.
  // NoRecIfFeas also retains an admissible first-iteration point before
  // convexification overwrites the continuous variables: without an
  // auxiliary recovery that may be the only available primal incumbent.
  #ifdef BIN_VARS
  const bool can_record = is_physical_feasible() && is_integer &&
                          ( ( iters >= 1 ) || f_NoHeur || NoRecIfFeas );
  #else
   const bool can_record = is_physical_feasible() &&
                           ( ( iters >= 1 ) || f_NoHeur || NoRecIfFeas );
  #endif
  if( can_record && f_NoHeur ) {
   if( const double value = solution_value() ;
       is_recovered_feasible( value ) )
    record_feasible( value );
   }
  else if( can_record ) {
   LOG_VERB( 2 )
    *f_log << "  IS_FEASIBLE_SOL" << std::endl;
   double rec_cost;
   if( direct_feasible( rec_cost ) ||
          ( recover_primal( rec_cost ) && is_recovered_feasible( rec_cost ) ) )
    record_feasible( rec_cost );
   }
  else LOG_VERB( 2 )
   *f_log << "  IS_INFEASIBLE_SOL" << std::endl;

  // after the Lagrangian Dual of the original objective, the restricted
  // problem over the binaries of smallest penalty [see strPenaltyRecoveryBSC]
  if( ( ! penalized ) && ( ! f_NoHeur ) ) {
   double rec_cost;
   if( penalty_recovery( rec_cost ) && is_recovered_feasible( rec_cost ) )
    record_feasible( rec_cost );
   }

  // the convexified solution of the unpenalized Lagrangian Dual, if asked
  // for: get_var_solution() writes it into the Variable of the sub-Block,
  // whose binary ones are then given back the values of the Lagrangian
  // solution, which the rest of the heuristic (the primal recovery
  // included) starts from; the continuous ones are written again by the
  // next solve, and the primal recovery does not read them. The status is
  // that of this solve, as the one has_var_solution() looks at is that of
  // the last LagrangianDualSolver::compute(); and even after a solve that
  // ended well a component may have no linearization to combine (say, its
  // master problem failed and the Bundle went on without it), which only
  // get_var_solution() finds out, by throwing; so does a convexified
  // solution that gives a fixed Variable another value than the one it is
  // fixed at [see ColVariable::set_value()], as a solve stopped before its
  // end (say, by the time limit) may still weigh a linearization taken
  // before the fixing: then there is no convexified solution, and the
  // binary variables it may have written are given back their values all
  // the same
  if( f_save_conv_sol && ( ! penalized ) ) {
   v_LagrConvSol.clear();
   if( ( res >= kOK ) && ( ( res < kError ) || ( res == kLowPrecision ) ) &&
       LagrangianDualSolver::has_var_solution() ) {
    bool conv = true;
    try {
     write_var_solution( nullptr , false );
     }
    catch( std::invalid_argument & ) {
     conv = false;
     }
    catch( std::domain_error & ) {
     conv = false;
     }
    if( conv ) {
     v_LagrConvSol.resize( NumStatVar );
     // Keep the actual relaxation point for branching. Rounding a primal
     // candidate below must not erase its original fractional coordinates,
     // including when that rounded candidate fails physical feasibility.
     Index k = 0;
     for( Index index = 0 ; index < f_nsb ; ++index )
      for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar )
       v_LagrConvSol[ k++ ] =
        idx_to_var_sbi1[ index ][ ivar ].second->get_value();
     }
    // an integral convexified solution that satisfies the rows of the Block
    // is a solution worth the bound (up to the accuracy of the Lagrangian
    // Dual), which closes the gap: it is recorded by its true cost. Its
    // binary Variable are integral to within 1e-6 only, and the rows of a
    // Block summing many of them would see a violation that is not there,
    // hence they are rounded before the rows are checked. The continuous
    // Variable keep the dust of the linearizations weighted next to nothing
    // in the combination (say, a positive value where the binary one that
    // allows it is 0), which may fail the check by far less than the
    // accuracy of the Lagrangian Dual: then the point, binary Variable
    // fixed at their rounded values, is passed to the primal recovery [see
    // strRecoveryBSC], which completes the continuous ones
    if( conv && is_integer_solution() ) {
     const auto n_sub = f_nsb;
     for( Index index = 0 ; index < n_sub ; ++index )
      for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar ) {
       const auto var = idx_to_var_sbi1[ index ][ ivar ].second;
       var->set_value( std::round( var->get_value() ) );
       }
     bool recorded = false;
     if( is_physical_feasible() )
      if( const double value = solution_value() ;
	  is_recovered_feasible( value ) ) {
       record_feasible( value );
       recorded = true;
       }
     double rec_cost;
     if( ( ! recorded ) && recover_primal( rec_cost ) &&
	 is_recovered_feasible( rec_cost ) )
      record_feasible( rec_cost );
     }
    const auto n_sub = f_nsb;
    Index kvar = 0;
    for( Index index = 0 ; index < n_sub ; ++index )
     for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar ) {
      const auto var = idx_to_var_sbi1[ index ][ ivar ].second;
      var->set_value( sol[ kvar ] );
      ++kvar;
      }
    }
   }

  ++iters;

  LOG_VERB( 3 )
   *f_log << "PPHSTAT iter " << ( iters - 1 ) << " penalized " << penalized
          << " dual_time " << stat_dual_time << " inner_iters "
          << InnerSolver->get_elapsed_iterations() << " status " << res
          << " inner_lb " << InnerSolver->get_lb() << " inner_ub "
          << InnerSolver->get_ub() << " rec_time_cum " << f_rec_time
          << " rec_calls_cum " << f_rec_calls << " elapsed " << elapsed()
          << " best " << ( f_max ? get_lb() : get_ub() ) << std::endl;

  // the accuracy required of the heuristic has been reached: the best
  // feasible solution found is within RelAcc of the optimum, since the
  // latter lies between valid_bound and it, so there is nothing left to
  // look for
  if( gap_closed() )
   break;

  if( is_the_same || ( iters >= maxIter ) || f_NoHeur )
   break;

  if( time_left() <= 0 ) {
   LOG_VERB( 1 )
    *f_log << "PrimalProximalHeur::compute: out of time" << std::endl;
   break;
   }

  }  // end( main loop )- - - - - - - - - - - - - - - - - - - - - - - - - - -
     //- - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

 InnerSolver->set_par( dblUpCutOff , up_cutoff );
 InnerSolver->set_par( dblLwCutOff , lw_cutoff );
 InnerSolver->set_par( dblMaxTime , inner_time );

 // if the inner Block is not an R3B-copy, restore the original inner
 // objectives "as if nothing had happened"
 if( ! iBCopy ) {
  ComponentsLock locked( f_Block , v_component , f_id );
  for( auto lbf : v_LBF )
   lbf->cleanup_inner_objective();
  }
 undo.release();

 // since the inner Solver solves the dual of the original Block, swap
 // unbounded and infeasible return codes back to the original sense
 if( res == kUnbounded ) {
  f_status = res = kInfeasible;
  LOG_VERB( 2 )
   *f_log << "PrimalProximalHeur::compute: INFEASIBLE, iters = "
          << ( iters - 1 ) << std::endl;
  return( res );
  }
 if( res == kInfeasible ) {
  f_status = res = kUnbounded;
  LOG_VERB( 2 )
   *f_log << "PrimalProximalHeur::compute: UNBOUNDED, iters = "
          << ( iters - 1 ) << std::endl;
  return( res );
  }

 // the Lagrangian Dual of the original objective is beyond the cutoff: so
 // is (B), and there is nothing to recover
 if( res == kCutOff ) {
  LOG_VERB( 2 )
   *f_log << "PrimalProximalHeur::compute: CUTOFF, iters = "
          << ( iters - 1 ) << std::endl;
  return( res );
  }

 LOG_VERB( 3 )
  *f_log << "PPHSTAT loop_end iters " << iters << " rec_time_cum "
         << f_rec_time << " rec_calls_cum " << f_rec_calls
         << " elapsed " << elapsed() << std::endl;

 // final primal recovery: a Lagrangian point in general violates the
 // coupling constraints of f_Block. Now that the inner objectives have been
 // restored to the original ones, fix the (rounded) proximal binaries and
 // solve the restricted problem on f_Block, whose optimum enforces the
 // coupling constraints and is therefore a genuinely feasible completion
 // with its true primal cost, hence a valid bound. This is done
 // unconditionally: value_FUNCTION is the Lagrangian value of the point (a
 // lower bound), never a valid upper bound. If the restricted problem is
 // infeasible the point is discarded. A derived class that asked for the
 // Lagrangian Dual of the original objective only [see f_NoHeur] gets no
 // recovery either.
 f_reserve = 0;  // what is left is for the final recovery
 if( ! f_NoHeur ) {
  double rec_cost;
  if( direct_feasible( rec_cost ) ||
          ( recover_primal( rec_cost ) && is_recovered_feasible( rec_cost ) ) )
   record_feasible( rec_cost );
  }

 // the restricted problem of the binaries on which the convexified solution
 // and the incumbent agree [see intRINSFreq], then the improvement of the
 // incumbent [see strImproveBSC], each at its own pace, also where the
 // heuristic does not run; neither when the gap is closed
 keep_incumbent();
 if( ( RINSFreq > 0 ) && ( ! RINSBSC.empty() ) && f_incumbent &&
     ( ! gap_closed() ) &&
     ( ( ( f_pph_calls - 1 ) % RINSFreq == 0 ) ||
       incumbent_better( f_rins_value ) ) ) {
  f_rins_value = f_inc_value;
  double rec_cost;
  if( rins_recovery( rec_cost ) && is_recovered_feasible( rec_cost ) )
   record_feasible( rec_cost );
  keep_incumbent();
  }

 // the first run waits for intImproveAfter and dblImproveAfter
 auto imp_due = [ this ]() -> bool {
  if( f_imp_ran )
   return( f_incumbent && incumbent_better( f_imp_value ) );
  if( f_pph_calls <= Index( ImpAfter ) )
   return( false );
  if( ImpAfterTime <= 0 )
   return( true );
  const std::chrono::duration< double > el =
   std::chrono::steady_clock::now() - f_set_time;
  return( el.count() >= ImpAfterTime );
  };

 if( ( ! ImproveBSC.empty() ) && ( ! gap_closed() ) && imp_due() ) {
  f_imp_ran = true;
  double rec_cost;
  if( improve_incumbent( rec_cost ) && is_recovered_feasible( rec_cost ) )
   record_feasible( rec_cost );
  keep_incumbent();
  if( f_incumbent )
   f_imp_value = f_inc_value;
  }

 LOG_VERB( 3 )
  *f_log << "PPHSTAT end converged " << is_the_same << " rec_time_cum "
         << f_rec_time << " rec_calls_cum " << f_rec_calls
         << " elapsed " << elapsed() << std::endl;

 LOG_VERB( 2 )
  *f_log << "PrimalProximalHeur::compute: "
         << ( is_the_same ? "converged" : "stopped" ) << " after "
         << ( iters - 1 ) << " iterations, LB = " << get_lb()
         << ", UB = " << get_ub()
         << ", best feasible = " << ( f_max ? get_lb() : get_ub() )
         << std::endl;

 changed_penalties = false;

 guard.unlock();  // unlock the Solver mutex

 // an error of the inner Solver is an error of the heuristic; otherwise
 // what is returned says whether the solution found is as accurate as it
 // was required to be, which is what an heuristic can promise: kOK if the
 // gap between it and the valid bound is within RelAcc, kLowPrecision if a
 // solution was found but no such guarantee comes with it; an inner
 // Solver that has stopped short of its own accuracy (kLowPrecision, say,
 // an inexact oracle) still gives a valid bound, so the gap is measured
 if( ( res >= kError ) && ( res != kLowPrecision ) )
  return( res );

 if( gap_closed() )
  return( kOK );

 return( kLowPrecision );

 }  // end( PrimalProximalHeur::compute )

/*--------------------------------------------------------------------------*/
/*-------------------------- PRIVATE METHODS -------------------------------*/
/*--------------------------------------------------------------------------*/

void PrimalProximalHeur::process_outstanding_Modification( void )
{
 // the queue is taken whole under the lock, which is then given back: what
 // is done below may throw, and initialize() with intPenConstrBins adds
 // Variable to the Objective of the sub-Block, whose Modification come
 // back to add_Modification() of this Solver, where they wait for the next
 // call. Those of the components tell whether the sub-Block dictionaries
 // need to be rebuilt (any change in the inner objectives invalidates the
 // linear / quadratic coefficient cache) and whether the stored best
 // Solutions need to be checked again, which a change of the relaxed rows
 // or of the constant of the Block whose constraints are relaxed needs as
 // well; the queue then goes to LagrangianDualSolver, which brings the
 // Lagrangian Dual up to the changes of the relaxed rows [see
 // process_Modification_list()]. If anything throws before the Lagrangian
 // Dual is changed, those taken go back in front of those arrived meanwhile

 bool reload            = false;
 bool check_feasibility = false;

 Lst_sp_Mod mods;
 {
  FlagLock lck( f_mod_lock );
  mods.splice( mods.end() , v_mod );
  // the costs of a component changed while it was with its father, whose
  // Modification have gone to the LagBFunction only [see add_Modification()]
  reload = f_costs_changed;
  f_costs_changed = false;
  }

 bool changed = false;
 try {
  for( auto & mod : mods ) {
   const auto b = mod->get_Block();
   if( std::find( v_component.begin() , v_component.end() , b ) !=
       v_component.end() ) {
    if( dynamic_cast< C05FunctionModLin * >( mod.get() ) )
     // inner-objective coefficient change: dictionaries are stale
     reload = true;
    else {
     // inner-constraint change: stored Solutions may be infeasible
     check_feasibility = true;
     reload            = true;
     }
    }
   else
    if( std::find( v_relaxed.begin() , v_relaxed.end() , b ) !=
	v_relaxed.end() )
     check_feasibility = true;
   }

  LOG_VERB( 2 )
   *f_log << "PrimalProximalHeur::process_outstanding_Modification: "
	  << "reload = " << reload
	  << ", check_feasibility = " << check_feasibility << std::endl;

  if( reload && ( ! changed_penalties ) ) {
   guts_of_destructor();
   initialize();
   }

  if( check_feasibility ) {
   // rebuild v_best_sol keeping only the Solutions that are still feasible,
   // each with its value under the current Objective; if write(),
   // solution_value() or is_recovered_feasible() throws, the Solutions not
   // yet examined are kept as they are, so that no deleted one is left
   // there
   std::vector< sol_value > v_best_sol_new;
   v_best_sol_new.reserve( v_best_sol.size() );

   const auto set_best_sol = [ & ]( void ) {
    v_best_sol = std::move( v_best_sol_new );
    std::make_heap( v_best_sol.begin() , v_best_sol.end() ,
		    [ this ]( const sol_value & a , const sol_value & b ) {
		     return( worse_sol( a , b ) );
		     } );
    };

   auto it = v_best_sol.begin();
   try {
    for( ; it != v_best_sol.end() ; ++it ) {
     it->first->write( f_Block );
     it->second = solution_value();
     if( is_recovered_feasible( it->second , false ) )
      v_best_sol_new.push_back( *it );
     else
      delete it->first;
     }
    }
   catch( ... ) {
    // within the capacity reserved above, hence it does not allocate
    v_best_sol_new.insert( v_best_sol_new.end() , it , v_best_sol.end() );
    set_best_sol();
    throw;
    }

   set_best_sol();
   }

  LagrangianDualSolver::process_Modification_list( mods , changed );
  }
 catch( ... ) {
  if( ! changed ) {
   FlagLock lck( f_mod_lock );
   v_mod.splice( v_mod.begin() , mods );
   f_costs_changed |= reload;
   }
  throw;
  }

 }  // end( PrimalProximalHeur::process_outstanding_Modification )

/*--------------------------------------------------------------------------*/

void PrimalProximalHeur::add_Modification( sp_Mod & mod )
{
 if( f_no_Mod )
  return;

 std::function< bool( const Modification * ) > costs =
  [ & ]( const Modification * m ) {
   if( const auto g = dynamic_cast< const GroupModification * >( m ) ) {
    for( const auto & sm : g->sub_Modifications() )
     if( costs( sm.get() ) )
      return( true );
    return( false );
    }
   return( ( dynamic_cast< const C05FunctionModLin * >( m ) != nullptr ) &&
	   ( component_of( m->get_Block() ) < f_nsb ) );
   };

 if( costs( mod.get() ) ) {
  FlagLock lck( f_mod_lock );
  f_costs_changed = true;
  }

 LagrangianDualSolver::add_Modification( mod );

 }  // end( PrimalProximalHeur::add_Modification )

/*--------------------------------------------------------------------------*/

#ifdef LgDSLV_DATA_DIR

// the directory of the data the module installs, i.e., LgDSLV_DATA_DIR
// relative to the directory of the shared library (or of the executable,
// when the module is linked statically) that holds this function; empty if
// the dynamic loader cannot tell where that is

static std::filesystem::path installed_data_dir( void )
{
 std::error_code ec;
 const std::filesystem::path lib =
   boost::dll::symbol_location( installed_data_dir , ec );
 if( ec || lib.empty() )
  return( std::filesystem::path() );
 return( std::filesystem::absolute( lib ).parent_path() / LgDSLV_DATA_DIR );
 }

#endif

/*--------------------------------------------------------------------------*/

Solver * PrimalProximalHeur::new_aux_solver( const std::string & cfgname )
{
 // the file is looked for where it is given, i.e., after the filename
 // prefix of all Configuration if it is relative, which is where
 // Configuration::deserialize() opens it; failing that, a relative name is
 // looked for among the data the module installs, and then next to this
 // source file: __FILE__ is baked in at compile time and points to
 // LagrangianDualSolver/src/<this>.cpp, so that in a build tree the sibling
 // LagrangianDualSolver/<cfgname> is reachable regardless of the process
 // working directory
 const bool absolute = std::filesystem::path( cfgname ).is_absolute();
 std::vector< std::string > tried(
   1 , absolute ? cfgname : Configuration::get_filename_prefix() + cfgname );
 if( ! absolute ) {
  #ifdef LgDSLV_DATA_DIR
  if( auto dir = installed_data_dir(); ! dir.empty() )
   tried.push_back( ( dir / cfgname ).lexically_normal().string() );
  #endif
  tried.push_back(
    ( std::filesystem::path( __FILE__ ).parent_path().parent_path() / cfgname )
      .string() );
  }

 // the first one is given to Configuration::deserialize() as it is, since
 // it is that which puts the prefix in front of a relative name
 std::string cfgfile;
 for( std::size_t i = 0 ; i < tried.size() ; ++i )
  if( std::filesystem::exists( tried[ i ] ) ) {
   cfgfile = i ? tried[ i ] : cfgname;
   break;
   }

 if( cfgfile.empty() ) {
  std::string where;
  for( const auto & f : tried )
   where += ( where.empty() ? "" : ", " ) + f;
  throw( std::runtime_error( "PrimalProximalHeur::new_aux_solver: " + cfgname +
			     " not found (looked for " + where + ")" ) );
  }

 auto cfg = Configuration::deserialize( cfgfile );
 auto bsc = dynamic_cast< BlockSolverConfig * >( cfg );
 if( ( ! bsc ) || bsc->get_SolverNames().empty() ) {
  delete cfg;
  throw( std::runtime_error( "PrimalProximalHeur::new_aux_solver: " +
                             cfgfile + " is not a valid BlockSolverConfig"
                           ) );
  }

 Solver * slvr;
 try {
  slvr = Solver::new_Solver( bsc->get_SolverName( 0 ) );
  }
 catch( ... ) {
  delete bsc;
  throw;
  }

 if( bsc->num_ComputeConfig() > 0 )
  if( auto cc = bsc->get_SolverConfig( 0 ) )
   slvr->set_ComputeConfig( cc );

 delete bsc;
 return( slvr );

 }  // end( PrimalProximalHeur::new_aux_solver )

/*--------------------------------------------------------------------------*/

CDASolver * PrimalProximalHeur::new_warm_start_solver( void )
{
 auto slvr = new_aux_solver( WarmStartBSC );
 auto cda = dynamic_cast< CDASolver * >( slvr );
 if( ! cda ) {
  delete slvr;
  throw( std::runtime_error( "PrimalProximalHeur::new_warm_start_solver: the"
                             " Solver in " + WarmStartBSC +
                             " is not a CDASolver" ) );
  }

 return( cda );

 }  // end( PrimalProximalHeur::new_warm_start_solver )

/*--------------------------------------------------------------------------*/

double PrimalProximalHeur::time_left( void ) const
{
 if( MaxTime >= Inf< double >() )
  return( Inf< double >() );

 const std::chrono::duration< double > el =
  std::chrono::steady_clock::now() - f_start;
 return( MaxTime - f_reserve - el.count() );

 }  // end( PrimalProximalHeur::time_left )

/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::give_time_left( Solver * slvr ) const
{
 const double tl = time_left();
 if( tl >= Inf< double >() )
  return( true );

 if( tl <= 0 )
  return( false );

 slvr->set_par( dblMaxTime , std::min( slvr->get_dbl_par( dblMaxTime ) ,
                                       tl ) );
 return( true );

 }  // end( PrimalProximalHeur::give_time_left )

/*--------------------------------------------------------------------------*/

double PrimalProximalHeur::recovery_reserve( void )
{
 // no time limit, or no final recovery: nothing to keep
 if( ( MaxTime >= Inf< double >() ) || RecoveryBSC.empty() ||
     ( f_NoHeur && ( NumStatVar > 0 ) ) )
  return( 0 );

 // the time limit of the recovery is that of its Solver, which is made for
 // reading it only
 auto recovery = new_aux_solver( RecoveryBSC );
 const double own = recovery->get_dbl_par( dblMaxTime );
 delete recovery;

 return( std::min( own , MaxTime / 2 ) );

 }  // end( PrimalProximalHeur::recovery_reserve )

/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::is_physical_feasible( void ) const
{
 SimpleConfiguration< double > feasibility( FeasTol );
 return( f_Block->is_feasible( false , & feasibility ) );
}

/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::is_recovered_feasible( double value ,
                                                 bool check_bound )
{
 if( ! std::isfinite( value ) )
  return( false );

 // The rows below include relaxed coupling constraints, but cannot see
 // physical constraints owned by nested Blocks (e.g. a flow's delay).
 // Check those too, using the tolerance of this heuristic rather than
 // the unrelated accuracy of its inner dual solver.
 if( ! is_physical_feasible() ) {
  LOG_VERB( 1 )
   *f_log << "  the recovered point fails physical feasibility at tolerance "
          << FeasTol << ": discarded" << std::endl;
  return( false );
  }
 /* What the recovery leaves in the Block is the optimum of a restriction of
  * the original problem, hence a feasible point with its true cost: this
  * checks that it is one before it is recorded, since a point that is not
  * would be handed over as a solution and its cost taken as a bound. Two
  * things say that it is not: the value, which for a feasible point cannot
  * be better than the bound the dual gives, and the Block itself, whose
  * Constraint include the ones the Lagrangian relaxation dualizes. */

  // the bound the Lagrangian Dual gives is the lower one when minimizing and
 // the upper one when maximizing, the other one being the best feasible
 // value found so far [see get_lb() and get_ub()]
 const auto bound = f_max ? get_ub() : get_lb();
 if( check_bound && std::isfinite( bound ) ) {
  // the bound of the Lagrangian Dual is not known to more than the relative
  // accuracy the dual was solved with, so a feasible point cannot be told
  // to be past it by less than that
  const auto slack = std::abs( bound ) *
   ( f_PenConstr ? std::max( 1e-9 , double( RelAcc ) ) : 1e-9 );
  if( f_max ? ( value > bound + slack ) : ( value < bound - slack ) ) {
   LOG_VERB( 2 )
    *f_log << "  the recovered point is worth " << value
           << ", past the bound " << bound << ": discarded" << std::endl;
   return( false );
   }
  }

 /* The physical check above is not sufficient: the Constraint the
  * Lagrangian Dual dualizes are relaxed, and is_feasible() passes over
  * them. The rows of the Block are
  * therefore measured one by one, as whoever checks a reconstruction does,
  * and the largest relative violation decides. */

 double viol = 0;
 auto see = [ & viol ]( FRowConstraint & cnst ) {
  if( const auto ret = cnst.compute() ;
      ( ret <= FRowConstraint::kUnEval ) || ( ret > FRowConstraint::kOK ) ) {
   viol = Inf< double >();
   return;
   }
  const double v = cnst.rel_viol();
  viol = std::isfinite( v ) ? std::max( viol , v ) : Inf< double >();
  };

 f_Block->for_each_constraint_group( [ & see ]( const BaseGroup & group ) {
   group.for_each_as< FRowConstraint >( see ); } );

 if( viol > FeasTol ) {
  LOG_VERB( 1 )
   *f_log << "  the recovered point violates the rows of the Block by "
          << viol << ": discarded" << std::endl;
  return( false );
  }

 return( true );
 }

/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::direct_feasible( double & cost )
{
 if( ! NoRecIfFeas )
  return( false );

 // the true cost of the point as it is [see solution_value()], accepted if
 // it passes the test the recovered points pass
 const double value = solution_value();
 if( ! is_recovered_feasible( value ) )
  return( false );

 LOG_VERB( 2 )
  *f_log << "  the point is feasible, no recovery: cost = " << value
         << std::endl;
 cost = value;
 return( true );
 }

/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::recover_primal( double & cost )
{
 // with no BlockSolverConfig for it there is no primal recovery
 if( RecoveryBSC.empty() )
  return( false );

 // the current multipliers as the duals of the relaxed Constraint, for a
 // recovery Solver that prices by them [see intRecoveryPrices]
 if( RecPrices )
  write_relaxed_duals();

 // fix the proximal binaries at their rounded values; eNoMod keeps the
 // fixing invisible to the Solver attached to f_Block, and it is undone
 // below before anyone else can compute(); a binary that is fixed already
 // (by the instance, or by a Branch-and-Bound) keeps its value, and stays
 // fixed afterwards; the fixings are undone also if anything throws
 std::vector< char > was_fixed;
 FixingsBack fixings;
 for( const auto & sbd : idx_to_var_sbi1 )
  for( const auto & dv : sbd ) {
   const auto pv = dv.second;
   was_fixed.push_back( pv->is_fixed() );
   if( ! pv->is_fixed() )
    fixings.fix( pv , std::round( pv->get_value() ) );
   }

 // solve the restricted problem with the recovery Solver, which sees the
 // fixed binaries as bounds and enforces the coupling constraints
 // with intRecoveryStart the stages start from the best solution found so
 // far: "free", which fixes nothing, whatever the Solver is, the others if
 // it is not a :MILPSolver
 auto solve_restricted = [ & ]( const char * stage , int start ) -> bool {
  return( PrimalProximalHeur::solve_restricted( RecoveryBSC , stage ,
                                                cost , RecBCfg ,
                                                RecStart ? start : 0 ) );
  };

 bool ok = solve_restricted( "full" , 1 );

 if( ! ok ) {
  // the fully-fixed point admits no feasible completion: relax the
  // restriction one-sidedly, keeping only the binaries at 1 fixed, so
  // more can be activated (e.g. more units committed to cover a demand
  // the fixed set cannot); the problem remains a restriction of the
  // original one, so any of its solutions still yields a valid bound.
  // Note that with equality couplings this direction does not always
  // help (an over-active set can be as infeasible as an under-active
  // one), whence the last resort below.
  Index k = 0;
  for( const auto & sbd : idx_to_var_sbi1 )
   for( const auto & dv : sbd )
    if( ( ! was_fixed[ k++ ] ) && ( dv.second->get_value() < 0.5 ) )
     dv.second->is_fixed( false , eNoMod );

  ok = solve_restricted( "ones" , 1 );
  }

 // un-fix the proximal binaries that were not fixed before
 fixings.back();

 if( ! ok )
  // last resort: nothing fixed, i.e. the original problem within the
  // recovery Solver's own budget; whatever incumbent it finds is still
  // a valid bound, only no longer tied to the proximal point
  ok = solve_restricted( "free" , 2 );

 return( ok );

 }  // end( PrimalProximalHeur::recover_primal )

/*--------------------------------------------------------------------------*/
// takes the father away from the LagBFunction holding the sub-Block for its
// lifetime: the proximal term is written over the Lagrangian costs, which
// the Solver of f_Block have not seen [see LagBFunction::add_Modification()],
// and is gone before compute() returns, so its Modification are for the
// LagBFunction only. Forwarded to f_Block, they would add to the costs of
// its Solver the difference from costs these never had

namespace {

class ProximalUnseen {
 public:
  ProximalUnseen( const std::vector< LagBFunction * > & lbfs ,
		  Block * father , bool on )
   : f_lbfs( on ? lbfs : std::vector< LagBFunction * >() ) ,
     f_father( father ) {
   for( auto lbf : f_lbfs )
    lbf->set_f_Block( nullptr );
   }
  ~ProximalUnseen() {
   for( auto lbf : f_lbfs )
    lbf->set_f_Block( f_father );
   }
  ProximalUnseen( const ProximalUnseen & ) = delete;
  ProximalUnseen & operator=( const ProximalUnseen & ) = delete;
 private:
  std::vector< LagBFunction * > f_lbfs;
  Block * f_father;
 };

}  // end( anonymous namespace )

/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::solve_restricted( const std::string & bsc ,
					   const char * stage , double & cost ,
					   const std::string & bcfg , int start ,
					   bool mip_start , Solver * kept )
{
 // the copy of f_Block, if any, outlives the recovery Solver, which is
 // deleted when it is not a kept one; however this method is left, a kept
 // Solver is given back its own time limit, and it is not left on a copy
 std::unique_ptr< Block > copy;
 std::unique_ptr< Solver > own( kept ? nullptr : new_aux_solver( bsc ) );
 const auto recovery = kept ? kept : own.get();
 const double own_time = recovery->get_dbl_par( dblMaxTime );
 Block * blk = f_Block;
 ScopeExit done_with( [ & ]() {
  if( ! kept )
   return;
  if( blk != f_Block )
   kept->set_Block( nullptr );
  kept->set_par( dblMaxTime , own_time );
  } );

 // the true costs, written over the proximal term, are for the LagBFunction
 // only, as the term itself [see ProximalUnseen]
 {
  // the components are written, and the father of the LagBFunction
  // changed, with the components owned [see ComponentsLock]
  ComponentsLock locked( f_Block , v_component , f_id );
  ProximalUnseen unseen( v_LBF , f_Block , ! iBCopy );
  Index index = 0;

  for( const auto & sbi : v_component ) {
   const auto chnl = sbi->open_channel();
   const auto mp = Observer::make_par( eModBlck , chnl );
   auto fobj = static_cast< Function * >(
                   static_cast< p_FRO >( sbi->get_objective()
                                         )->get_function() );

   if( ! is_linear[ index ] ) {
    auto qf = static_cast< p_DQF >( fobj );
    for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar ) {
     const auto idx_in_obj = fobj->is_active(
                               idx_to_var_sbi1[ index ][ ivar ].second );
     const auto c1 = idx_to_var_sbi1[ index ][ ivar ].first;
     const auto c2 = idx_to_var_sbi2[ index ][ ivar ].first;
     if( qf->get_num_active_var() > idx_in_obj )
     #ifdef BIN_VARS
       qf->modify_linear_coefficient( idx_in_obj , c1 , mp );
     #else
       qf->modify_term( idx_in_obj , c1 , c2 , mp );
     #endif
     }
    }
   else {
    auto lf = static_cast< p_LF >( fobj );
    for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar ) {
     const auto idx_in_obj = fobj->is_active(
                               idx_to_var_sbi1[ index ][ ivar ].second );
     const auto c1 = idx_to_var_sbi1[ index ][ ivar ].first;
     if( lf->get_num_active_var() > idx_in_obj )
      lf->modify_coefficient( idx_in_obj , c1 , mp );
     }
    }

   sbi->close_channel( chnl );
   ++index;
  }
 }

 // with no time left to the heuristic the stage is not run, and it fails
 if( ! give_time_left( recovery ) ) {
  LOG_VERB( 2 )
   *f_log << "  recover_primal[ " << stage << " ]: out of time" << std::endl;
  return( false );
  }

 // with a BlockConfig, the problem is solved on a copy of f_Block that it
 // configures, made now that the components have their true costs, to
 // which the fixings of f_Block (of the branching, which the copy of a
 // component may also carry, and of the caller) are given by position
 if( ! bcfg.empty() ) {
  // f_Block is read from here to the fixings given to the copy, which
  // another Solver could be writing: it is read_lock()-ed, unless f_id owns
  // it already (compute() only holds it while processing the Modification)
  BlockLock lck( f_Block , f_id , true );
  if( ! lck )
   throw( std::runtime_error( "PrimalProximalHeur::solve_restricted: "
			      "unable to lock the Block to copy it" ) );
  try {
   copy.reset( f_Block->get_R3_Block() );
   }
  catch( std::exception & e ) {
   LOG_VERB( 1 )
    *f_log << "  recover_primal[ " << stage << " ]: no copy of the Block ("
	   << e.what() << ")" << std::endl;
   }
  if( copy.get() == f_Block )
   copy.release();
  if( ! copy )
   return( false );

  std::unique_ptr< Configuration > c( Configuration::deserialize( bcfg ) );
  auto bc = dynamic_cast< BlockConfig * >( c.get() );
  if( ! bc )
   throw( std::invalid_argument( "PrimalProximalHeur::solve_restricted: " +
				 bcfg + " is not a BlockConfig" ) );
  bc->apply( copy.get() );
  c.reset();

  // the copy is the same problem, the weights of f_Block and of its
  // sub-Block at any depth comprised, which get_R3_Block() does not carry;
  // those of the sub-Block once its abstract Variable are generated, since
  // some sub-Block may only appear then
  copy->set_objective_weight( f_Block->get_objective_weight() , eNoMod );
  copy->set_constraints_weight( f_Block->get_constraints_weight() ,
                                eNoMod );
  copy->generate_abstract_variables();
  try {
   copy_weights( f_Block , copy.get() );
   }
  catch( std::exception & e ) {
   LOG_VERB( 1 )
    *f_log << "  recover_primal[ " << stage << " ]: " << e.what()
	   << std::endl;
   return( false );
   }

  const auto from = static_col_variables( f_Block );
  const auto to = static_col_variables( copy.get() );
  if( from.size() != to.size() ) {
   LOG_VERB( 1 )
    *f_log << "  recover_primal[ " << stage << " ]: the copy has "
	   << to.size() << " Variable, the Block " << from.size()
	   << std::endl;
   return( false );
   }
  for( Index i = 0 ; i < from.size() ; ++i )
   if( from[ i ]->is_fixed() ) {
    to[ i ]->set_value( from[ i ]->get_value() );
    to[ i ]->is_fixed( true , eNoMod );
    }

  lck.unlock();
  blk = copy.get();
  }

 recovery->set_Block( blk );

 // the best solution found so far is a feasible point of the original
 // problem: it is the MIP start of the recovery (of no use to a restriction
 // that fixes the binaries elsewhere, which the solver then ignores, but
 // it is for the last attempt, which fixes none); it is a solution of
 // f_Block, so a copy is given none
 const auto best = best_start();
 if( ( RecMIPStart || mip_start ) && ( blk == f_Block ) && best )
  if( auto milp = dynamic_cast< MILPSolver * >( recovery ) ) {
   const auto why = give_mip_start( milp , f_Block , best );
   if( ! why.empty() )
    LOG_VERB( 1 )
     *f_log << "  no MIP start for the recovery: " << why << std::endl;
   }

 // the best solution found so far in the Variable that are not fixed, for
 // a Solver that starts from the point they hold [see intRecoveryStart];
 // the values they had are back before its solution is read
 std::unique_ptr< Solution > held;
 if( start && ( blk == f_Block ) && best &&
     ( ( start > 1 ) || ( ! dynamic_cast< MILPSolver * >( recovery ) ) ) ) {
  held.reset( current_solution( f_Block ) );
  write_where_free( f_Block , best );
  }
 ScopeExit restore( [ & ]() {
  if( held )
   write_where_free( f_Block , held.get() );
  } , true );

 const auto rec_t0 = std::chrono::steady_clock::now();
 const auto rc = recovery->compute( true );
 f_rec_time += std::chrono::duration< double >(
 		    std::chrono::steady_clock::now() - rec_t0 )
 		    .count();
 ++f_rec_calls;

 if( held )
  write_where_free( f_Block , held.get() );

 // kLowPrecision is a heuristic that has found a solution, which is what
 // a recovery is asked for
 const bool ok = ( rc >= kOK ) &&
                 ( ( rc < kError ) || ( rc == kLowPrecision ) ) &&
                 recovery->has_var_solution();
 if( ok ) {
  recovery->get_var_solution();  // the completion into the Block Variables
  if( blk != f_Block )
   f_Block->map_back_solution( blk );

  // evaluate the recovered solution on the pristine copies of the inner
  // objectives: the live ones only had the true costs restored on the
  // binary Variables, so their value is not the true cost of the solution
  cost = solution_value();
  }

 LOG_VERB( 2 ) {
  *f_log << "  recover_primal[ " << stage << " ]: ";
  if( ok )
   *f_log << "cost = " << cost << std::endl;
  else
   *f_log << "infeasible" << std::endl;
  }

 return( ok );
 }  // end( PrimalProximalHeur::solve_restricted )

/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::rins_recovery( double & cost )
{
 if( ! f_incumbent )
  return( false );

 // the reference point: the convexified solution, or else the Lagrangian
 // one, in the order of idx_to_var_sbi1
 const auto & ref = v_LagrConvSol.size() == NumStatVar ? v_LagrConvSol
                                                       : v_LagrInitSol;
 if( ref.size() != NumStatVar )
  return( false );

 // the values of the binaries in the incumbent, read out of the Variable
 // it is written into, which are then given back what they held
 std::vector< double > inc( NumStatVar );
 {
  std::unique_ptr< Solution > held( current_solution( f_Block ) );
  ScopeExit back( [ & ]() { write_where_free( f_Block , held.get() ); } );
  write_where_free( f_Block , f_incumbent );
  Index k = 0;
  for( const auto & sbd : idx_to_var_sbi1 )
   for( const auto & dv : sbd )
    inc[ k++ ] = std::round( dv.second->get_value() );
  }

 // the binaries that agree are fixed to their value in the incumbent;
 // eNoMod keeps the fixing invisible to the Solver attached to f_Block, and
 // it is undone before returning, also if anything throws
 FixingsBack fixings;
 Index k = 0;
 Index nfree = 0;
 for( const auto & sbd : idx_to_var_sbi1 )
  for( const auto & dv : sbd ) {
   const auto pv = dv.second;
   const Index h = k++;
   if( pv->is_fixed() )
    continue;
   if( std::abs( ref[ h ] - inc[ h ] ) > RINSTol ) {
    ++nfree;
    continue;
    }
   fixings.fix( pv , inc[ h ] );
   }

 LOG_VERB( 2 )
  *f_log << "  rins_recovery: " << nfree << " of " << NumStatVar
         << " binaries free" << std::endl;

 bool ok = false;
 if( nfree > 0 )
  ok = solve_restricted( RINSBSC , "RINS" , cost , RecBCfg , 0 , true );

 fixings.back();
 return( ok );

 }  // end( PrimalProximalHeur::rins_recovery )

/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::improve_incumbent( double & cost )
{
 if( ImproveBSC.empty() )
  return( false );

 if( ! f_improver )
  f_improver = new_aux_solver( ImproveBSC );

 // the current multipliers as the duals of the relaxed Constraint, for a
 // Solver that prices by them [see intRecoveryPrices]
 if( RecPrices )
  write_relaxed_duals();

 return( solve_restricted( ImproveBSC , "improve" , cost , {} , 2 , false ,
                           f_improver ) );

 }  // end( PrimalProximalHeur::improve_incumbent )

/*--------------------------------------------------------------------------*/

Solution * PrimalProximalHeur::best_start( void ) const
{
 if( v_best_sol.empty() )
  return( f_incumbent );
 const double value = v_best_sol.front().second;
 if( f_incumbent && ( f_max ? ( f_inc_value > value )
                            : ( f_inc_value < value ) ) )
  return( f_incumbent );
 return( v_best_sol.front().first );
 }

/*--------------------------------------------------------------------------*/

void PrimalProximalHeur::keep_incumbent( void )
{
 if( ( ImproveBSC.empty() && ( RINSFreq == 0 ) ) || v_best_sol.empty() )
  return;

 const double value = v_best_sol.front().second;
 if( f_incumbent && ( f_max ? ( value <= f_inc_value )
                            : ( value >= f_inc_value ) ) )
  return;

 delete f_incumbent;
 f_incumbent = v_best_sol.front().first->clone();
 f_inc_value = value;
 }

/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::incumbent_better( double value ) const
{
 if( ! f_incumbent )
  return( false );
 if( ! std::isfinite( value ) )
  return( true );
 const double tol = 1e-9 * std::max( 1.0 , std::abs( value ) );
 return( f_max ? ( f_inc_value > value + tol )
               : ( f_inc_value < value - tol ) );
 }

/*--------------------------------------------------------------------------*/

void PrimalProximalHeur::release_incumbent( void )
{
 delete f_improver;
 f_improver = nullptr;
 delete f_incumbent;
 f_incumbent = nullptr;
 f_inc_value = f_imp_value = f_rins_value =
  f_max ? - Inf< double >() : Inf< double >();
 }

/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::penalty_recovery( double & cost )
{
 if( PenRecBSC.empty() || ( PenRecFrac <= 0 ) )
  return( false );

 // the penalties of the binaries of the components at the current
 // multipliers, which their Objective hold after an unpenalized solve; a
 // component that cannot give them leaves the recovery undone
 std::vector< std::tuple< ColVariable * , double , double > > pen;
 for( auto sbi : f_Block->get_nested_Blocks() )
  if( ! sbi->get_fixing_penalties( pen ) ) {
   LOG_VERB( 1 )
    *f_log << "  penalty_recovery: a component gives no penalties"
           << std::endl;
   return( false );
   }

 // the binaries of smallest penalty at 1 stay free, up to the fraction
 // PenRecFrac of them, the others are fixed to 0 (or to 1, when they cannot
 // be 0); eNoMod keeps the fixing invisible to the Solver attached to
 // f_Block, and it is undone before returning
 std::vector< Index > ord( pen.size() );
 std::iota( ord.begin() , ord.end() , 0 );
 std::stable_sort( ord.begin() , ord.end() , [ & ]( Index a , Index b ) {
   return( std::get< 2 >( pen[ a ] ) < std::get< 2 >( pen[ b ] ) ); } );
 const Index keep = Index( std::ceil( PenRecFrac * pen.size() ) );
 std::vector< ColVariable * > fixed;
 for( Index h = keep ; h < ord.size() ; ++h ) {
  const auto & [ v , p0 , p1 ] = pen[ ord[ h ] ];
  if( v->is_fixed() )
   continue;
  v->set_value( p0 == Inf< double >() ? 1 : 0 );
  v->is_fixed( true , eNoMod );
  fixed.push_back( v );
  }

 LOG_VERB( 2 )
  *f_log << "  penalty_recovery: " << keep << " of " << pen.size()
         << " binaries free" << std::endl;

 const bool ok = solve_restricted( PenRecBSC , "penalty" , cost ,
                                   PenRecBCfg );

 for( auto v : fixed )
  v->is_fixed( false , eNoMod );

 return( ok );

 }  // end( PrimalProximalHeur::penalty_recovery )

/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::consensus_recovery( double & cost )
{
 if( RecoveryBSC.empty() )
  return( false );

 // the Variable tied by a relaxed x_a - x_b = 0, grouped by those Constraint
 std::unordered_map< ColVariable * , ColVariable * > parent;
 std::function< ColVariable * ( ColVariable * ) > find =
  [ & ]( ColVariable * v ) -> ColVariable * {
   auto it = parent.find( v );
   if( it == parent.end() ) {
    parent[ v ] = v;
    return( v );
    }
   if( it->second == v )
    return( v );
   auto root = find( it->second );
   parent[ v ] = root;
   return( root );
   };

 for( auto rb : v_relaxed )
  for( const auto & group : rb->get_static_constraint_groups() ) {
   if( ! group )
    continue;
   group->for_each_run_as< FRowConstraint >(
    [ & ]( FRowConstraint * first , Index n ) {
     for( Index k = 0 ; k < n ; ++k ) {
      const auto & c = first[ k ];
      if( ( c.get_lhs() != 0 ) || ( c.get_rhs() != 0 ) )
       continue;
      auto lf = dynamic_cast< LinearFunction * >( c.get_function() );
      if( ( ! lf ) || ( lf->get_num_active_var() != 2 ) )
       continue;
      const auto & vv = lf->get_v_var();
      if( vv[ 0 ].second != - vv[ 1 ].second )
       continue;
      auto a = find( vv[ 0 ].first );
      auto b = find( vv[ 1 ].first );
      if( a != b )
       parent[ a ] = b;
      }
     } );
   }

 if( parent.empty() )
  return( false );

 // each group is fixed to its mean, rounded if its Variable are integer, or
 // to the value of one of its Variable that is fixed already, which is the
 // only one the group can take [see ColVariable::set_value()]
 std::unordered_map< ColVariable * , std::vector< ColVariable * > > groups;
 for( const auto & vp : parent )
  groups[ find( vp.first ) ].push_back( vp.first );

 // the fixings are undone also if anything throws
 FixingsBack fixings;
 for( const auto & g : groups ) {
  double mean = 0;
  bool integer = false;
  ColVariable * already = nullptr;
  for( auto v : g.second ) {
   mean += v->get_value();
   integer = integer || v->is_integer();
   if( v->is_fixed() && ( ! already ) )
    already = v;
   }
  mean /= g.second.size();
  if( integer )
   mean = std::round( mean );
  if( already )
   mean = already->get_value();
  for( auto v : g.second )
   if( v->is_fixed() )
    v->set_value( mean );
   else
    fixings.fix( v , mean );
  }

 // the components are independent now: each is solved alone, by the
 // calling thread and MaxThread more, and its value is the one of its whole
 // subtree
 const auto & sbs = f_Block->get_nested_Blocks();
 const Index K = sbs.size();
 std::vector< double > value( K , 0 );
 std::vector< char > solved( K , 0 );

 auto one = [ & ]( Index k ) {
  auto recovery = new_aux_solver( RecoveryBSC );
  if( ! give_time_left( recovery ) ) {
   delete recovery;
   return;
   }
  recovery->set_Block( sbs[ k ] );
  const auto rc = recovery->compute( true );
  if( ( rc >= kOK ) && ( ( rc < kError ) || ( rc == kLowPrecision ) ) &&
      recovery->has_var_solution() ) {
   recovery->get_var_solution();
   value[ k ] = recovery->get_ub();
   solved[ k ] = 1;
   }
  delete recovery;
  };

 const Index nt = std::min( Index( max_thread( MaxThread ) ) , K );
 std::atomic< Index > next( 0 );
 std::exception_ptr error;
 std::mutex error_mutex;
 auto worker = [ & ]( void ) {
  for( Index k ; ( k = next++ ) < K ; )
   try {
    one( k );
    }
   catch( ... ) {
    std::lock_guard< std::mutex > guard( error_mutex );
    if( ! error )
     error = std::current_exception();
    next = K;
    return;
    }
  };

 // a thread that cannot be created (std::system_error) is left out, and
 // those that have been, this one included, do all the components
 std::vector< std::thread > pool;
 pool.reserve( nt - 1 );
 try {
  for( Index th = 1 ; th < nt ; ++th )
   pool.emplace_back( worker );
  }
 catch( const std::system_error & ) {}
 worker();
 for( auto & th : pool )
  th.join();

 fixings.back();

 if( error )
  std::rethrow_exception( error );

 // the value of each component is that of its subtree, times the weight of
 // its Objective [see Block::set_objective_weight()], which the Solver of
 // the component does not see, and to which the constant term of the
 // Objective of f_Block is added once
 cost = block_constant();
 for( Index k = 0 ; k < K ; ++k ) {
  if( ! solved[ k ] )
   return( false );
  cost += sbs[ k ]->get_objective_weight() * value[ k ];
  }

 LOG_VERB( 2 )
  *f_log << "  consensus_recovery: " << groups.size() << " decisions , "
         << K << " components , cost = " << cost << std::endl;

 return( true );

 }  // end( PrimalProximalHeur::consensus_recovery )

/*--------------------------------------------------------------------------*/

bool PrimalProximalHeur::add_solution( void )
{
 if( ! f_Block )
  return( false );

 ComponentHold hold( *this );

 const double value = solution_value();   // the true cost of the point
 // (no bound of the Lagrangian Dual is known before compute() runs, so the
 // value is not compared with it: only the rows of the Block are checked)
 if( ! is_recovered_feasible( value , false ) )
  return( false );

 auto sol_cmp = [ this ]( const sol_value & a , const sol_value & b ) {
  return( worse_sol( a , b ) );
  };

 if( v_best_sol.size() >= f_MaxSol ) {
  // the pool is full: the point is worth keeping only if it beats the worst
  // entry, which it replaces
  auto bad = v_best_sol.begin();
  for( auto it = v_best_sol.begin() ; it != v_best_sol.end() ; ++it )
   if( sol_cmp( *it , *bad ) )   // *it is worse than the worst so far
    bad = it;
  if( ! sol_cmp( *bad , sol_value( nullptr , value ) ) )
   return( false );
  delete bad->first;
  v_best_sol.erase( bad );
  }

 v_best_sol.emplace_back( current_solution( f_Block ) , value );
 std::make_heap( v_best_sol.begin() , v_best_sol.end() , sol_cmp );

 best_bound = v_best_sol.front().second;
 f_Seeded = true;
 worst_bound = best_bound;
 for( const auto & s : v_best_sol )
  worst_bound = f_max ? std::min( worst_bound , s.second )
                      : std::max( worst_bound , s.second );

 return( true );

 }  // end( PrimalProximalHeur::add_solution )

/*--------------------------------------------------------------------------*/

void PrimalProximalHeur::add_penalty_terms( void )
{
 // add the proximal penalty term to the (quadratic) inner objective Function
 // of every sub-Block, using the dictionaries built in initialize(). The
 // update is bundled inside an Observer channel so all the Modification land
 // atomically as one GroupModification.

 // the components are written, and the father of the LagBFunction
 // changed, with the components owned [see ComponentsLock]
 ComponentsLock locked( f_Block , v_component , f_id );
 ProximalUnseen unseen( v_LBF , f_Block , ! iBCopy );

 Index pos   = 0;
 Index index = 0;

 for( const auto & sbi : v_component ) {
  const auto chnl = sbi->open_channel();
  const auto mp = Observer::make_par( eModBlck , chnl );
  auto fobj = static_cast< Function * >(
                  static_cast< p_FRO >( sbi->get_objective()
                                        )->get_function() );

  if( ! is_linear[ index ] ) {
   // quadratic inner objective: update both linear and (BIN_VARS off only)
   // quadratic coefficients
   auto qf = static_cast< p_DQF >( fobj );
   for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar ) {
    const auto idx_in_obj = fobj->is_active(
                              idx_to_var_sbi1[ index ][ ivar ].second );
    const auto c1 = idx_to_var_sbi1[ index ][ ivar ].first;
    const auto c2 = idx_to_var_sbi2[ index ][ ivar ].first;
    if( qf->get_num_active_var() > idx_in_obj ) {
     #ifdef BIN_VARS
      qf->modify_linear_coefficient(
                              idx_in_obj ,
                              c1 + R * ( 1.0 - 2.0 * previous_sol[ pos ] ) ,
                              mp );
     #else
      qf->modify_term( idx_in_obj ,
                       c1 - R * 2.0 * previous_sol[ pos ] ,
                       c2 + R ,
                       mp );
     #endif
     }
    else if( R > 0 )
     #ifdef BIN_VARS
      qf->add_variable( idx_to_var_sbi1[ index ][ ivar ].second ,
                        R * ( 1.0 - 2.0 * previous_sol[ pos ] ) ,
                        0.0 ,
                        mp );
     #else
      qf->add_variable( idx_to_var_sbi1[ index ][ ivar ].second ,
                        - R * 2.0 * previous_sol[ pos ] ,
                        R ,
                        mp );
     #endif
    ++pos;
    }
   }
  else {
   // linear inner objective: only the linear coefficient changes
   auto lf = static_cast< p_LF >( fobj );
   for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar ) {
    const auto idx_in_obj = fobj->is_active(
                              idx_to_var_sbi1[ index ][ ivar ].second );
    const auto c1 = idx_to_var_sbi1[ index ][ ivar ].first;
    if( lf->get_num_active_var() > idx_in_obj )
     lf->modify_coefficient(
                       idx_in_obj ,
                       c1 + R * ( 1.0 - 2.0 * previous_sol[ pos ] ) ,
                       mp );
    else if( R > 0 )
     lf->add_variable( idx_to_var_sbi1[ index ][ ivar ].second ,
                       R * ( 1.0 - 2.0 * previous_sol[ pos ] ) ,
                       mp );
    ++pos;
    }
   }

  sbi->close_channel( chnl );
  ++index;
  }
 }  // end( PrimalProximalHeur::add_penalty_terms )

/*--------------------------------------------------------------------------*/

void PrimalProximalHeur::remove_penalty_terms( void )
{
 // restore the original linear (and quadratic, when BIN_VARS is undefined)
 // coefficients of every sub-Block's inner objective Function, using the
 // dictionaries built in initialize(). Bundled inside an Observer channel
 // like add_penalty_terms().

 // the components are written, and the father of the LagBFunction
 // changed, with the components owned [see ComponentsLock]
 ComponentsLock locked( f_Block , v_component , f_id );
 ProximalUnseen unseen( v_LBF , f_Block , ! iBCopy );

 Index index = 0;

 for( const auto & sbi : v_component ) {
  const auto chnl = sbi->open_channel();
  const auto mp = Observer::make_par( eModBlck , chnl );
  auto fobj = static_cast< Function * >(
                  static_cast< p_FRO >( sbi->get_objective()
                                        )->get_function() );

  if( ! is_linear[ index ] ) {
   auto qf = static_cast< p_DQF >( fobj );
   for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar ) {
    const auto idx_in_obj = fobj->is_active(
                              idx_to_var_sbi1[ index ][ ivar ].second );
    const auto c1 = idx_to_var_sbi1[ index ][ ivar ].first;
    const auto c2 = idx_to_var_sbi2[ index ][ ivar ].first;
    if( qf->get_num_active_var() > idx_in_obj )
     #ifdef BIN_VARS
      qf->modify_linear_coefficient( idx_in_obj , c1 , mp );
     #else
      qf->modify_term( idx_in_obj , c1 , c2 , mp );
     #endif
    }
   }
  else {
   auto lf = static_cast< p_LF >( fobj );
   for( Index ivar = 0 ; ivar < pos_id_sbi[ index ] ; ++ivar ) {
    const auto idx_in_obj = fobj->is_active(
                              idx_to_var_sbi1[ index ][ ivar ].second );
    const auto c1 = idx_to_var_sbi1[ index ][ ivar ].first;
    if( lf->get_num_active_var() > idx_in_obj )
     lf->modify_coefficient( idx_in_obj , c1 , mp );
    }
   }

  sbi->close_channel( chnl );
  ++index;
  }
 }  // end( PrimalProximalHeur::remove_penalty_terms )

/*--------------------------------------------------------------------------*/

void PrimalProximalHeur::guts_of_destructor( void )
{
 for( auto & el : v_best_sol )
  delete el.first;
 v_best_sol.clear();

 idx_to_var_sbi1.clear();
 idx_to_var_sbi2.clear();
 Funct_sbi.clear();
 Funct_sbi_quad.clear();
 Funct_nested.clear();
 Funct_nested_quad.clear();
 Obj_nested.clear();
 W_sbi.clear();
 W_nested.clear();
 W_nested_quad.clear();
 W_Obj_nested.clear();
 is_linear.clear();
 previous_sol.clear();
 v_LagrInitSol.clear();
 v_LagrConvSol.clear();
 pos_id_sbi.clear();

 }  // end( PrimalProximalHeur::guts_of_destructor )

/*--------------------------------------------------------------------------*/
/*------------------- End File PrimalProximalHeur.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
