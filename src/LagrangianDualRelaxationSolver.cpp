/*--------------------------------------------------------------------------*/
/*--------------- File LagrangianDualRelaxationSolver.cpp ------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Implementation of the classes LagrangianDualRelaxationSolver and
 * LagrangianChange.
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
/*---------------------------- IMPLEMENTATION ------------------------------*/
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>

#include <array>

#include <cmath>

#include <cctype>

#include <functional>

#include <unordered_map>

#include <unordered_set>

#include "LagrangianDualRelaxationSolver.h"

#include "FRealObjective.h"

#include "LinearFunction.h"

/*--------------------------------------------------------------------------*/
/*------------------------- NAMESPACE AND USING ----------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using Index = Block::Index;

using OFValue = Solver::OFValue;

/*--------------------------------------------------------------------------*/
/*-------------------------------- CONSTANTS -------------------------------*/
/*--------------------------------------------------------------------------*/

// how far from the closest integer a value has to be to be fractional
static constexpr double FracEps = 1e-6;

/*--------------------------------------------------------------------------*/
/*----------------------------- STATIC MEMBERS -----------------------------*/
/*--------------------------------------------------------------------------*/

// register LagrangianDualRelaxationSolver to the Solver factory, and
// LagrangianChange to the Change one

SMSpp_insert_in_factory_cpp_0( LagrangianDualRelaxationSolver );

SMSpp_insert_in_factory_cpp_0( LagrangianChange );

namespace
{

// Run cleanup on every exit, including stack unwinding. The actions below
// restore an existing parameter, queue a shared snapshot, or undo a branch.
template< class Action >
class ScopeExit
{
 public:
 explicit ScopeExit( Action action ) : f_action( std::move( action ) ) { }
 ScopeExit( const ScopeExit & ) = delete;
 ScopeExit & operator=( const ScopeExit & ) = delete;
 ~ScopeExit() noexcept( noexcept( f_action() ) ) { f_action(); }

 private:
 Action f_action;
 };

// A restart is scoped to exactly one solve, including its error exits.
// PPH dispatches its inner iterations through compute_inner_solver(); the
// no-binary path and strong branching solve through LagrangianDualSolver.
class RestartParameter
{
 public:
 RestartParameter( CDASolver * solver , bool & pending ) : f_solver( solver ) {
  if( ! pending )
   return;
  const auto par = solver->int_par_str2idx( "intRstAlg" );
  if( par != Inf< ThinComputeInterface::idx_type >() ) {
   const int saved = solver->get_int_par( par );
   solver->set_par( par , saved | 2 | 4 );
   f_par = par;
   f_saved = saved;
   }
  pending = false;
  }
 RestartParameter( const RestartParameter & ) = delete;
 RestartParameter & operator=( const RestartParameter & ) = delete;
 ~RestartParameter() {
  if( f_par != Inf< ThinComputeInterface::idx_type >() )
   f_solver->set_par( f_par , f_saved );
  }

 private:
 CDASolver * f_solver;
 ThinComputeInterface::idx_type f_par =
   Inf< ThinComputeInterface::idx_type >();
 int f_saved = 0;
 };

}  // anonymous namespace

/*--------------------------------------------------------------------------*/
/*---------------- METHODS OF LagrangianDualRelaxationSolver ---------------*/
/*--------------------------------------------------------------------------*/
/*-------------------------- OTHER INITIALIZATIONS -------------------------*/
/*--------------------------------------------------------------------------*/

void LagrangianDualRelaxationSolver::set_Block( Block * block )
{
 // The base class destroys the old LagBFunction and their terms. Forget
 // the non-owning pointers first; keep their multipliers alive until the
 // old dual and its inner Solver have been detached and destroyed.
 map_varToLF.clear();
 f_restart_pending = false;
 f_requested_center.reset();
 f_fresh_center.reset();
 f_pending.reset();
 f_estimates.clear();
 f_pc = PseudoCosts();
 f_n_branch = 0;
 f_ncompute = 0;
 f_solved = false;
 f_NoHeur = false;
 // the records of the nodes refer to the old Block
 f_node = nullptr;
 f_costs.reset();
 f_delta_bound = std::numeric_limits< double >::quiet_NaN();
 ++f_region_epoch;
 PrimalProximalHeur::set_Block( block );
 f_bound_multipliers.clear();
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualRelaxationSolver::set_par( idx_type par , int value )
{
 switch( par ) {
  case( intApplyStrategy ):  f_apply_strategy = value;  break;
  case( intBranchStrategy ): f_branch_strategy = value; break;
  case( intStrongCands ):    f_strong_cands = value;    break;
  case( intBranchEstimate ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument( "LagrangianDualRelaxationSolver::set_par: "
				  "intBranchEstimate is neither 0 nor 1" ) );
   f_branch_estimate = value;
   break;
  case( intHeurFreq ):
   if( value < 0 )
    throw( std::invalid_argument( "LagrangianDualRelaxationSolver::set_par: "
				  "intHeurFreq is negative" ) );
   f_heur_freq = value;
   break;
  case( intDeltaCutOff ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument( "LagrangianDualRelaxationSolver::set_par: "
				  "intDeltaCutOff is neither 0 nor 1" ) );
   f_delta_cutoff = value;
   break;
  case( intLagFixing ):
   if( ( value < 0 ) || ( value > 1 ) )
    throw( std::invalid_argument( "LagrangianDualRelaxationSolver::set_par: "
				  "intLagFixing is neither 0 nor 1" ) );
   f_lag_fixing = value;
   break;
  default: PrimalProximalHeur::set_par( par , value );
  }
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualRelaxationSolver::set_par( idx_type par , double value )
{
 if( par == dblUpCutOff )
  f_up_cutoff = value;
 else
  if( par == dblLwCutOff )
   f_lw_cutoff = value;
 PrimalProximalHeur::set_par( par , value );
 }

/*--------------------------------------------------------------------------*/

int LagrangianDualRelaxationSolver::get_dflt_int_par( idx_type par ) const
{
 switch( par ) {
  case( intApplyStrategy ):  return( eMaster );
  case( intBranchStrategy ): return( eMostFractional );
  case( intStrongCands ):    return( 10 );
  case( intBranchEstimate ): return( 0 );
  case( intHeurFreq ):       return( 1 );
  case( intDeltaCutOff ):    return( 0 );
  case( intLagFixing ):      return( 0 );
  default: return( PrimalProximalHeur::get_dflt_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

int LagrangianDualRelaxationSolver::get_int_par( idx_type par ) const
{
 switch( par ) {
  case( intApplyStrategy ):  return( f_apply_strategy );
  case( intBranchStrategy ): return( f_branch_strategy );
  case( intStrongCands ):    return( f_strong_cands );
  case( intBranchEstimate ): return( f_branch_estimate );
  case( intHeurFreq ):       return( f_heur_freq );
  case( intDeltaCutOff ):    return( f_delta_cutoff );
  case( intLagFixing ):      return( f_lag_fixing );
  default: return( PrimalProximalHeur::get_int_par( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type LagrangianDualRelaxationSolver::int_par_str2idx(
					       const std::string & name ) const
{
 if( name == "intApplyStrategy" )
  return( intApplyStrategy );
 if( name == "intBranchStrategy" )
  return( intBranchStrategy );
 if( name == "intStrongCands" )
  return( intStrongCands );
 if( name == "intBranchEstimate" )
  return( intBranchEstimate );
 if( name == "intHeurFreq" )
  return( intHeurFreq );
 if( name == "intDeltaCutOff" )
  return( intDeltaCutOff );
 if( name == "intLagFixing" )
  return( intLagFixing );
 return( PrimalProximalHeur::int_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & LagrangianDualRelaxationSolver::int_par_idx2str(
						       idx_type par ) const
{
 static const std::string apply = "intApplyStrategy";
 static const std::string branch = "intBranchStrategy";
 static const std::string cands = "intStrongCands";
 static const std::string estimate = "intBranchEstimate";
 static const std::string heur = "intHeurFreq";
 static const std::string delta = "intDeltaCutOff";
 static const std::string lagfix = "intLagFixing";
 switch( par ) {
  case( intApplyStrategy ):  return( apply );
  case( intBranchStrategy ): return( branch );
  case( intStrongCands ):    return( cands );
  case( intBranchEstimate ): return( estimate );
  case( intHeurFreq ):       return( heur );
  case( intDeltaCutOff ):    return( delta );
  case( intLagFixing ):      return( lagfix );
  default: return( PrimalProximalHeur::int_par_idx2str( par ) );
  }
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualRelaxationSolver::set_par( idx_type par ,
					      std::string && value )
{
 if( par == strStrongLog )
  f_strong_log = std::move( value );
 else
  if( par == strBranchModel ) {
   f_branch_model = std::move( value );
   f_model = LearnedBranching();  // read again at the next use
   }
 else
  if( par == strEstimateModel ) {
   f_estimate_model = std::move( value );
   f_pc_model = LearnedPseudoCosts();  // read again at the next use
   }
 else
  if( par == strNodeISCfg ) {
   if( f_node_iscfg != value ) {
    f_node_iscfg = std::move( value );
    f_node_cc.reset();  // read again at the next use
    }
   }
 else
  PrimalProximalHeur::set_par( par , std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & LagrangianDualRelaxationSolver::get_dflt_str_par(
						     idx_type par ) const
{
 static const std::string empty;
 if( ( par == strStrongLog ) || ( par == strBranchModel ) ||
     ( par == strEstimateModel ) || ( par == strNodeISCfg ) )
  return( empty );
 return( PrimalProximalHeur::get_dflt_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & LagrangianDualRelaxationSolver::get_str_par(
						     idx_type par ) const
{
 if( par == strStrongLog )
  return( f_strong_log );
 if( par == strBranchModel )
  return( f_branch_model );
 if( par == strEstimateModel )
  return( f_estimate_model );
 if( par == strNodeISCfg )
  return( f_node_iscfg );
 return( PrimalProximalHeur::get_str_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type LagrangianDualRelaxationSolver::str_par_str2idx(
					      const std::string & name ) const
{
 if( name == "strStrongLog" )
  return( strStrongLog );
 if( name == "strBranchModel" )
  return( strBranchModel );
 if( name == "strEstimateModel" )
  return( strEstimateModel );
 if( name == "strNodeISCfg" )
  return( strNodeISCfg );
 return( PrimalProximalHeur::str_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & LagrangianDualRelaxationSolver::str_par_idx2str(
						     idx_type par ) const
{
 static const std::string log = "strStrongLog";
 static const std::string model = "strBranchModel";
 static const std::string emodel = "strEstimateModel";
 static const std::string nodecfg = "strNodeISCfg";
 if( par == strNodeISCfg )
  return( nodecfg );
 if( par == strStrongLog )
  return( log );
 if( par == strBranchModel )
  return( model );
 if( par == strEstimateModel )
  return( emodel );
 return( PrimalProximalHeur::str_par_idx2str( par ) );
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualRelaxationSolver::set_par( idx_type par ,
				      std::vector< std::string > && value )
{
 if( par == vstrBranchGroups )
  f_branch_groups = std::move( value );
 else  // PrimalProximalHeur has none of its own
  LagrangianDualSolver::set_par( par , std::move( value ) );
 }

/*--------------------------------------------------------------------------*/

const std::vector< std::string > &
LagrangianDualRelaxationSolver::get_dflt_vstr_par( idx_type par ) const
{
 static const std::vector< std::string > empty;
 if( par == vstrBranchGroups )
  return( empty );
 return( PrimalProximalHeur::get_dflt_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/

const std::vector< std::string > &
LagrangianDualRelaxationSolver::get_vstr_par( idx_type par ) const
{
 if( par == vstrBranchGroups )
  return( f_branch_groups );
 return( PrimalProximalHeur::get_vstr_par( par ) );
 }

/*--------------------------------------------------------------------------*/

Solver::idx_type LagrangianDualRelaxationSolver::vstr_par_str2idx(
					      const std::string & name ) const
{
 if( name == "vstrBranchGroups" )
  return( vstrBranchGroups );
 return( PrimalProximalHeur::vstr_par_str2idx( name ) );
 }

/*--------------------------------------------------------------------------*/

const std::string & LagrangianDualRelaxationSolver::vstr_par_idx2str(
						     idx_type par ) const
{
 static const std::string groups = "vstrBranchGroups";
 if( par == vstrBranchGroups )
  return( groups );
 return( PrimalProximalHeur::vstr_par_idx2str( par ) );
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualRelaxationSolver::set_global_information(
						    GlobalInformation * gi )
{
 ChangeSolver::set_global_information( gi );
 map_varToSol = nullptr;
 if( ! gi )
  return;

 if( ! gi->exists( str_VarToSol ) )
  gi->add_to_Universe< PurgedColumn >( str_VarToSol );
 map_varToSol = gi->get_from_Universe< PurgedColumn >( str_VarToSol );
 if( map_varToSol && ( ! map_varToSol->contains( str_PurgedColumns ) ) )
  map_varToSol->write( str_PurgedColumns , PurgedColumn{} );

 }  // end( LagrangianDualRelaxationSolver::set_global_information )

/*--------------------------------------------------------------------------*/

void LagrangianDualRelaxationSolver::add_Modification( sp_Mod & mod )
{
 // one that may change the region, from outside this Solver, makes the
 // bounds recorded so far unusable [see intDeltaCutOff]; the changes of a
 // GroupModification are those of its parts
 if( f_delta_cutoff && ( f_own == 0 ) ) {
  std::function< bool( const Modification & ) > region =
   [ & ]( const Modification & m ) -> bool {
   if( auto g = dynamic_cast< const GroupModification * >( & m ) ) {
    for( const auto & sub : g->sub_Modifications() )
     if( region( *sub ) )
      return( true );
    return( false );
    }
   return( m.may_shrink_region() || m.may_grow_region() );
   };
  if( region( *mod ) )
   ++f_region_epoch;
  }

 PrimalProximalHeur::add_Modification( mod );

 }  // end( LagrangianDualRelaxationSolver::add_Modification )

/*--------------------------------------------------------------------------*/
/*--------------------- METHODS FOR SOLVING THE MODEL ----------------------*/
/*--------------------------------------------------------------------------*/

int LagrangianDualRelaxationSolver::compute_inner_solver( bool changedvars )
{
 prepare_center();
 RestartParameter restart( InnerSolver , f_restart_pending );
 return( PrimalProximalHeur::compute_inner_solver( changedvars ) );
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualRelaxationSolver::node_inner_ComputeConfig( bool node )
{
 if( node ) {
  if( f_node_iscfg.empty() || ( f_node_cc_on == InnerSolver ) )
   return;
  if( ! f_node_cc ) {
   auto c = Configuration::deserialize( f_node_iscfg );
   auto cc = dynamic_cast< ComputeConfig * >( c );
   if( ! cc ) {
    delete c;
    throw( std::invalid_argument(
		  "LagrangianDualRelaxationSolver::node_inner_ComputeConfig: " +
		  f_node_iscfg + " is not a readable ComputeConfig" ) );
    }
   f_node_cc.reset( cc );
   }
  f_root_cc.reset( InnerSolver->get_ComputeConfig( true ) );
  InnerSolver->set_ComputeConfig( f_node_cc.get() );
  f_node_cc_on = InnerSolver;
  return;
  }

 // a first call: the inner Solver gets back what it had at the root
 if( f_node_cc_on && ( f_node_cc_on == InnerSolver ) && f_root_cc )
  InnerSolver->set_ComputeConfig( f_root_cc.get() );
 f_node_cc_on = nullptr;
 f_root_cc.reset();

 }  // end( LagrangianDualRelaxationSolver::node_inner_ComputeConfig )

/*--------------------------------------------------------------------------*/

int LagrangianDualRelaxationSolver::compute( bool changedvars )
{
 ++f_own;
 ScopeExit own( [ this ] { --f_own; } );
 // the node of the last apply() is that of this call only: a Change may not
 // outlive its node
 ScopeExit consume( [ this ] { f_node = nullptr; } );

 // the node may be fenced by the bound of its last solve and the change of
 // the Objective since then [see intDeltaCutOff]; this is no solve, and
 // the count of the heuristic, the pseudocosts and the branching are left
 // as they are
 f_delta_bound = std::numeric_limits< double >::quiet_NaN();
 if( f_delta_cutoff ) {
  auto now = costs();
  if( ! ( now && f_costs && ( *now == *f_costs ) ) )
   f_costs = std::move( now );  // a new one, shared by the records under it
  if( fence_by_delta() ) {
   f_pending.reset();
   f_solved = false;
   return( kCutOff );
   }
  }

 // the heuristic runs at the first call and at one every f_heur_freq
 f_NoHeur = ( f_ncompute > 0 ) &&
            ( ( f_heur_freq == 0 ) || ( f_ncompute % f_heur_freq != 0 ) );
 node_inner_ComputeConfig( f_ncompute > 0 );
 ++f_ncompute;
 f_solved = false;
 f_lag_fix.clear();
 int status;
 if( NumStatVar == 0 ) {
  // PPH delegates this single solve to LagrangianDualSolver, bypassing the
  // hook used by its proximal iterations.
  prepare_center();
  RestartParameter restart( InnerSolver , f_restart_pending );
  status = PrimalProximalHeur::compute( changedvars );
  }
 else
  status = PrimalProximalHeur::compute( changedvars );

 // the bound of the node, if valid, is recorded with the Objective it has
 // been computed with [see intDeltaCutOff]
 if( f_delta_cutoff && f_node && f_costs &&
     ( ( status == kCutOff ) ||
       ( ( status >= kOK ) &&
	 ( ( status < kError ) || ( status == kLowPrecision ) ) ) ) ) {
  const double bound = f_max ? PrimalProximalHeur::get_ub()
                             : PrimalProximalHeur::get_lb();
  if( std::isfinite( bound ) )
   f_node->set_record( { this , bound , f_costs , f_region_epoch.load() } );
  }

 // the bound of a child just after its parent branched is an observation
 // of the pseudocost of the variable branched upon [see intBranchEstimate];
 // an infeasible child (an infinite bound) is none
 if( f_pending ) {
  const auto & b = *f_pending;
  f_pc.record( b.k , b.dir , b.moved , f_max ? b.node - valid_bound
		                             : valid_bound - b.node );
  f_pending.reset();
  }

 // beyond the cutoff [see dblUpCutOff]: the node is fenced, which is what
 // whoever set the cutoff needs to know
 if( status == kCutOff )
  return( status );

 const bool done = ( status >= kOK ) &&
                   ( ( status == kLowPrecision ) || ( status < kError ) );
 if( ! done )
  return( status );

 // a node that can be neither branched nor fenced says kLowPrecision when
 // the Lagrangian Dual has stopped short of its accuracy (by a budget, say):
 // a status in ( kOK , kError ) would let a caller that branches on partial
 // results branch it, and branch() has nothing to branch upon
 const int ld_status = get_Lagrangian_initial_status();
 const int partial = ( ld_status > kOK ) && ( ld_status < kError ) ?
                     int( kLowPrecision ) : ld_status;

 // without the convexified solution (say, the master problem of the inner
 // Solver failed, leaving no linearization to combine, or the time ran out
 // before it was formed) the node cannot be branched: what the inner Solver
 // returned is said, as above, or kError if it said kOK
 const auto & sol = get_Lagrangian_convexified_solution();
 if( sol.size() != NumStatVar )
  return( ld_status == kOK ? int( kError ) : partial );

 // the node is branched on a variable fractional in the convexified
 // solution, among those branched upon, as candidates() does
 const auto rank = branchable();
 bool frac = false;
 for( Index k = 0 ; ( ! frac ) && ( k < sol.size() ) ; ++k )
  frac = ( rank[ k ] < Inf< Index >() ) &&
         ( std::abs( sol[ k ] - std::round( sol[ k ] ) ) > FracEps );
 if( frac )
  return( kOK );

 // with none, the node is solved if the Lagrangian Dual is and a feasible
 // solution is within the accuracy of its bound (the convexified solution
 // itself, if integral and feasible [see PrimalProximalHeur::compute()]),
 // and branch() gives no Change; otherwise it can be neither branched nor
 // fenced, and the status is kLowPrecision, as above, or that of the
 // Lagrangian Dual if it has failed
 if( ld_status != kOK )
  return( partial );
 if( ! gap_closed() )
  return( kLowPrecision );
 f_solved = true;
 return( kOK );

 }  // end( LagrangianDualRelaxationSolver::compute )

/*--------------------------------------------------------------------------*/
/*---------------------- METHODS FOR READING RESULTS -----------------------*/
/*--------------------------------------------------------------------------*/

Solution * LagrangianDualRelaxationSolver::get_Solution( Configuration * solc )
{
 f_Block->lock( this );
 LagrangianDualSolver::get_var_solution( solc );
 auto solution = f_Block->get_Solution( solc , false );  // loaded
 f_Block->unlock( this );
 return( solution );
 }

/*--------------------------------------------------------------------------*/

Solution * LagrangianDualRelaxationSolver::get_true_solution(
						      Configuration * solc )
{
 if( ! solc ) {
  if( v_best_sol.empty() )
   return( nullptr );
  return( v_best_sol.front().first->clone() );  // the caller owns it
  }

 f_Block->lock( this );
 get_true_var_solution( solc );
 auto solution = f_Block->get_Solution( solc , false );  // loaded
 f_Block->unlock( this );
 return( solution );
 }

/*--------------------------------------------------------------------------*/
/*------------- METHODS FOR ADDING / REMOVING / CHANGING DATA --------------*/
/*--------------------------------------------------------------------------*/

std::vector< Change * > LagrangianDualRelaxationSolver::branch( void )
{
 ++f_own;
 ScopeExit own( [ this ] { --f_own; } );
 if( f_solved )
  return( std::vector< Change * >() );
 auto cands = candidates();
 ++f_n_branch;
 f_estimates.clear();
 const auto all = f_branch_estimate ? cands : std::vector< Cand >();
 const Index c = choose( cands );   // it may shorten cands
 auto changes = branchings( cands[ c ].var , cands[ c ].value );

 // the fixings by reduced cost go to both children, the branching variable
 // apart [see intLagFixing]
 if( f_lag_fixing && ( f_apply_strategy == eSubproblem ) ) {
  auto fix = std::move( f_lag_fix );
  f_lag_fix.clear();
  std::erase_if( fix , [ & ]( const auto & f ) {
   return( f.first == cands[ c ].var ); } );
  if( ! fix.empty() ) {
   f_n_lag_fixed += fix.size();
   for( auto & ch : changes ) {
    auto lc = static_cast< LagrangianChange * >( ch );
    auto paths = lc->get_paths();
    auto data = lc->get_data();
    for( const auto & f : fix ) {
     paths.emplace_back( f.first , f_Block );
     data.push_back( f.second );
     }
    auto nc = new LagrangianChange( lc->get_type() , std::move( data ) ,
				    std::move( paths ) );
    nc->set_center( lc->shared_center() );
    delete lc;
    ch = nc;
    }
   }
  if( f_log && ( logVerb >= 1 ) )
   *f_log << "  branch " << f_n_branch << ": " << fix.size()
          << " fixed by reduced cost, " << f_n_lag_fixed << " so far"
          << std::endl;
  }
 if( f_branch_estimate ) {
  // the children record what their bound will tell of the pseudocosts,
  // the "down" one first [see branchings()]
  const Cand & cb = cands[ c ];
  static_cast< LagrangianChange * >( changes[ 0 ] )->set_branching(
		 { cb.k , 0 , cb.value - std::floor( cb.value ) , valid_bound } );
  static_cast< LagrangianChange * >( changes[ 1 ] )->set_branching(
		 { cb.k , 1 , std::ceil( cb.value ) - cb.value , valid_bound } );
  f_estimates = estimates( all , cb.k );
  }
 return( changes );

 }  // end( LagrangianDualRelaxationSolver::branch )

/*--------------------------------------------------------------------------*/

std::vector< double > LagrangianDualRelaxationSolver::estimates(
				    const std::vector< Cand > & cands , Index k )
{
 auto bc = describe( cands );
 std::size_t b = bc.size();
 for( std::size_t i = 0 ; i < bc.size() ; ++i ) {
  bc[ i ].id = cands[ i ].k;    // the same variable at all the nodes
  if( cands[ i ].k == k )
   b = i;
  }
 if( b == bc.size() )
  throw( std::logic_error( "LagrangianDualRelaxationSolver::estimates: the "
			   "variable branched upon is not a candidate" ) );

 PseudoCosts::Prior prior;
 std::vector< Features > x;
 if( ! f_estimate_model.empty() ) {
  if( f_pc_model.empty() )
   f_pc_model.load( f_estimate_model );
  x = features( cands );
  prior = [ & ]( std::size_t i ) {
   return( f_pc_model.prior( x[ i ] , valid_bound ) );
   };
  }
 const auto e = f_pc.estimates( bc , b , valid_bound , f_max , prior );
 return( std::vector< double >{ e[ 0 ] , e[ 1 ] } );

 }  // end( LagrangianDualRelaxationSolver::estimates )

/*--------------------------------------------------------------------------*/

double LagrangianDualRelaxationSolver::fixed_fraction( void ) const
{
 Index n_fixed = 0;
 for( const auto & sbd : idx_to_var_sbi1 )
  for( const auto & dv : sbd )
   if( dv.second->is_fixed() )
    ++n_fixed;
 return( NumStatVar ? double( n_fixed ) / NumStatVar : 0.0 );
 }

/*--------------------------------------------------------------------------*/

std::vector< BranchCandidate >
LagrangianDualRelaxationSolver::describe( const std::vector< Cand > & cands )
 const
{
 const auto & lagr = get_Lagrangian_initial_solution();
 std::vector< BranchCandidate > bc;
 bc.reserve( cands.size() );
 for( const auto & cd : cands ) {
  const auto n_sb = idx_to_var_sbi1[ cd.sb ].size();
  bc.push_back( { std::size_t( &cd - cands.data() ) , cd.value ,
		  cd.k < lagr.size() ? lagr[ cd.k ] : cd.value , cd.cost ,
		  n_sb > 1 ? double( cd.pos ) / ( n_sb - 1 ) : 0.0 ,
		  static_cast< unsigned int >( cd.sb ) } );
  }
 return( bc );

 }  // end( LagrangianDualRelaxationSolver::describe )

/*--------------------------------------------------------------------------*/

std::vector< LagrangianDualRelaxationSolver::Cand >
LagrangianDualRelaxationSolver::candidates( void )
{
 // the convexified Lagrangian solution, one value per binary variable of
 // the sub-Blocks: that of the sub-Blocks alone is integral whenever they
 // are, and it says nothing about where the relaxation is fractional
 const auto & sol = get_Lagrangian_convexified_solution();
 if( sol.empty() )
  throw( std::runtime_error( "LagrangianDualRelaxationSolver::candidates: "
			     "no Lagrangian solution available" ) );
 if( sol.size() != NumStatVar )
  throw( std::runtime_error( "LagrangianDualRelaxationSolver::candidates: "
			     "the Lagrangian solution has the wrong size" ) );

 // the candidates: the fractional variables among those that may be
 // branched upon [see vstrBranchGroups], the most fractional first
 std::vector< Cand > cands;
 {
  const auto rank = branchable();
  Index k = 0;
  for( Index sb = 0 ; sb < idx_to_var_sbi1.size() ; ++sb )
   for( Index pos = 0 ; pos < idx_to_var_sbi1[ sb ].size() ; ++pos , ++k ) {
    const auto & dv = idx_to_var_sbi1[ sb ][ pos ];
    const double v = sol[ k ];
    const double frac = std::abs( v - std::round( v ) );
    if( ( rank[ k ] < Inf< Index >() ) && ( frac > FracEps ) )
     cands.push_back( { dv.second , v , frac , k , sb , pos , dv.first ,
			rank[ k ] } );
    }
  }

 // no fractional variable: compute() says kOK for such a node only if it
 // has solved it, and then branch() asks for no candidate, so being asked
 // for them is an error of the caller, which has branched a node whose
 // compute() said it cannot be [see compute()]
 if( cands.empty() )
  throw( std::logic_error( "LagrangianDualRelaxationSolver::candidates: no "
			   "variable branched upon is fractional, and the "
			   "node cannot be branched" ) );

 // those of the first entry of vstrBranchGroups that has any, the most
 // fractional first [see vstrBranchGroups]
 std::stable_sort( cands.begin() , cands.end() ,
		   []( const Cand & a , const Cand & b ) {
		    return( a.rank != b.rank ? a.rank < b.rank
			                     : a.frac > b.frac ); } );
 const auto first = cands.front().rank;
 cands.erase( std::find_if( cands.begin() , cands.end() ,
			    [ first ]( const Cand & c ) {
			     return( c.rank != first ); } ) , cands.end() );
 return( cands );

 }  // end( LagrangianDualRelaxationSolver::candidates )

/*--------------------------------------------------------------------------*/

std::vector< LagrangianDualRelaxationSolver::Features >
LagrangianDualRelaxationSolver::features( const std::vector< Cand > & cands )
 const
{
 return( BranchingFeatures::features( describe( cands ) , fixed_fraction() ) );

 }  // end( LagrangianDualRelaxationSolver::features )

/*--------------------------------------------------------------------------*/

std::vector< LagrangianDualRelaxationSolver::StrongEval >
LagrangianDualRelaxationSolver::strong_branching(
					       const std::vector< Cand > & cands )
{
 const auto parent_center = f_requested_center ? f_requested_center : center();
 ScopeExit restore_parent(
   [ & ]() noexcept { f_requested_center = parent_center; } );

 // the children of a candidate: its two LagrangianChange, each applied,
 // solved and undone, within the time left to the node [see dblMaxTime]
 std::vector< std::array< bool , 2 > > tried( cands.size() ,
					      { false , false } );
 auto children = [ & ]( const BranchCandidate & bc ) {
  const auto & cd = cands[ bc.id ];
  auto changes = branchings( cd.var , cd.value );
  std::array< std::unique_ptr< Change > , 2 > owned{
   std::unique_ptr< Change >( changes[ 0 ] ) ,
   std::unique_ptr< Change >( changes[ 1 ] )
   };
  for( const auto & ch : owned )
   static_cast< LagrangianChange * >( ch.get() )->set_center( parent_center );
  std::array< double , 2 > bounds{ valid_bound , valid_bound };
  for( int d = 0 ; d < 2 ; ++d ) {
   // the trials are given what is left of dblMaxTime, a child not tried
   // counting as no improvement, and as no observation of the pseudocosts
   const double inner_time = InnerSolver->get_dbl_par( Solver::dblMaxTime );
   ScopeExit restore_time( [ & ]() {
    InnerSolver->set_par( Solver::dblMaxTime , inner_time ); } );
   if( ! give_time_left( InnerSolver ) )
    break;
   bounds[ d ] = child_bound( owned[ d ].get() );
   tried[ bc.id ][ d ] = true;
   }
  return( bounds );
  };

 auto evals = StrongBranching::evaluate( describe( cands ) , children ,
					 valid_bound , f_max ,
					 ( f_log && ( logVerb >= 1 ) ) ?
					 f_log : nullptr );

 // the bounds of the children are observations of the pseudocosts too
 if( f_branch_estimate )
  for( std::size_t i = 0 ; i < cands.size() ; ++i ) {
   const double v = cands[ i ].value;
   for( int d = 0 ; d < 2 ; ++d )
    if( tried[ i ][ d ] )
     f_pc.record( cands[ i ].k , d , d ? std::ceil( v ) - v
		                        : v - std::floor( v ) ,
		  f_max ? valid_bound - evals[ i ][ d ]
		        : evals[ i ][ d ] - valid_bound );
   }
 return( evals );

 }  // end( LagrangianDualRelaxationSolver::strong_branching )

/*--------------------------------------------------------------------------*/

void LagrangianDualRelaxationSolver::write_strong_log(
					   const std::vector< Cand > & cands ,
					   const std::vector< StrongEval > & evals ,
					   Index chosen )
{
 if( f_strong_log.empty() )
  return;

 StrongBranching::write_log( f_strong_log , f_n_branch , valid_bound ,
			     describe( cands ) , features( cands ) , evals ,
			     chosen );

 }  // end( LagrangianDualRelaxationSolver::write_strong_log )

/*--------------------------------------------------------------------------*/

LagrangianDualRelaxationSolver::Index
LagrangianDualRelaxationSolver::choose( std::vector< Cand > & cands )
{
 if( f_branch_strategy == eMostFractional )
  return( 0 );

 if( ( f_branch_strategy != eStrongBranching ) &&
     ( f_branch_strategy != eLearned ) ) {
  if( f_branch_strategy == eOnline )
   throw( std::invalid_argument( "LagrangianDualRelaxationSolver::choose: "
				 "intBranchStrategy eOnline needs "
				 "LagrangianDualRelaxationSolverML" ) );
  throw( std::invalid_argument( "LagrangianDualRelaxationSolver::choose: "
				"unknown intBranchStrategy" ) );
  }

 if( f_strong_cands <= 0 )
  throw( std::invalid_argument( "LagrangianDualRelaxationSolver::choose: "
				"intStrongCands must be positive" ) );
 if( cands.size() > Index( f_strong_cands ) )
  cands.resize( f_strong_cands );

 if( f_branch_strategy == eStrongBranching ) {
  const auto evals = strong_branching( cands );
  const Index best_c = StrongBranching::best( evals );
  write_strong_log( cands , evals , best_c );
  return( best_c );
  }

 // eLearned: the candidate the model of strBranchModel scores best
 if( f_model.empty() ) {
  if( f_branch_model.empty() )
   throw( std::invalid_argument( "LagrangianDualRelaxationSolver::choose: "
				 "eLearned needs strBranchModel" ) );
  f_model.load( f_branch_model );
  }
 return( f_model.best( features( cands ) ) );

 }  // end( LagrangianDualRelaxationSolver::choose )

/*--------------------------------------------------------------------------*/

std::vector< LagrangianDualRelaxationSolver::Index >
LagrangianDualRelaxationSolver::branchable( void ) const
{
 std::vector< Index > rank( NumStatVar ,
			    f_branch_groups.empty() ? 0 : Inf< Index >() );
 if( f_branch_groups.empty() )
  return( rank );

 // each entry is "name", "name[ i ]" or "name[ i : j ]", blanks being
 // allowed anywhere [see vstrBranchGroups]
 struct Entry {
  std::string name;
  Index lo , hi;
  };
 std::vector< Entry > entries;
 for( const auto & e : f_branch_groups ) {
  std::string s;
  for( auto c : e )
   if( ! std::isspace( static_cast< unsigned char >( c ) ) )
    s.push_back( c );
  const auto br = s.find( '[' );
  if( br == std::string::npos ) {
   entries.push_back( { s , 0 , Inf< Index >() } );
   continue;
   }
  if( s.back() != ']' )
   throw( std::invalid_argument( "LagrangianDualRelaxationSolver::"
				 "branchable: invalid entry " + e +
				 " of vstrBranchGroups" ) );
  const auto in = s.substr( br + 1 , s.size() - br - 2 );
  const auto col = in.find( ':' );
  const Index lo = std::stoul( in.substr( 0 , col ) );
  const Index hi = ( col == std::string::npos ) ? lo + 1
                   : Index( std::stoul( in.substr( col + 1 ) ) );
  entries.push_back( { s.substr( 0 , br ) , lo , hi } );
  }

 // the first entry that has each variable of the groups of the sub-Blocks,
 // then the ranks in the order in which PrimalProximalHeur has registered
 // the variables
 std::unordered_map< const ColVariable * , Index > first;
 std::vector< bool > named( entries.size() , false );
 std::vector< bool > hit( entries.size() , false );
 for( const auto & sbi : f_Block->get_nested_Blocks() )
  for( const auto & group : sbi->get_static_variable_groups() ) {
   if( ! group )
    continue;
   Index pos = 0;
   for( Index h = 0 ; h < entries.size() ; ++h )
    named[ h ] = named[ h ] || ( entries[ h ].name == group->get_name() );
   group->for_each_as< ColVariable >( [ & ]( ColVariable & var ) {
     for( Index h = 0 ; h < entries.size() ; ++h )
      if( ( entries[ h ].name == group->get_name() ) &&
	  ( pos >= entries[ h ].lo ) && ( pos < entries[ h ].hi ) ) {
       first.try_emplace( & var , h );
       hit[ h ] = true;
       }
     ++pos;
     } );
   }

 // an entry that has no variable of the sub-Blocks, its group having none
 // in its range or no group having its name, branches upon nothing, which
 // is a mistake of the configuration rather than a node with nothing
 // fractional
 for( Index h = 0 ; h < entries.size() ; ++h )
  if( ! hit[ h ] )
   throw( std::invalid_argument( "LagrangianDualRelaxationSolver::"
				 "branchable: entry " + f_branch_groups[ h ] +
				 " of vstrBranchGroups has no variable, " +
				 ( named[ h ] ? "the range being past the "
				                "end of the group"
				              : "no group of the sub-Blocks "
				                "being named " +
				                entries[ h ].name ) ) );

 Index k = 0;
 for( const auto & sbv : idx_to_var_sbi1 )
  for( const auto & dv : sbv ) {
   if( const auto it = first.find( dv.second ) ; it != first.end() )
    rank[ k ] = it->second;
   ++k;
   }

 return( rank );

 }  // end( LagrangianDualRelaxationSolver::branchable )

/*--------------------------------------------------------------------------*/

std::vector< Change * > LagrangianDualRelaxationSolver::branchings(
				      ColVariable * var , double value ) const
{
 // the variable is one of the sub-Blocks of f_Block [see the class notes],
 // while the Lagrangian Dual solves their copies
 if( iBCopy )
  throw( std::invalid_argument( "LagrangianDualRelaxationSolver::branchings: "
				"the branching on a variable needs the "
				"sub-Blocks not to be copied, see "
				"int_LDSlv_iBCopy" ) );
 const std::vector< AbstractPath > path{ AbstractPath( var , f_Block ) };
 const double lo = std::floor( value );
 const double up = std::ceil( value );
 std::vector< Change * > changes;
 switch( f_apply_strategy ) {
  case( eMaster ):
   changes.push_back( new LagrangianChange( AbstractChange::eChgUB ,
					    { lo } , path ) );
   changes.push_back( new LagrangianChange( AbstractChange::eChgLB ,
					    { up } , path ) );
   break;
  case( eSubproblem ):
   changes.push_back( new LagrangianChange( AbstractChange::eFixX ,
					    { lo } , path ) );
   changes.push_back( new LagrangianChange( AbstractChange::eFixX ,
					    { up } , path ) );
   break;
  default:
   throw( std::invalid_argument( "LagrangianDualRelaxationSolver::"
				 "branchings: unknown intApplyStrategy" ) );
  }

 // Children share the multipliers of their parent, also across best-first
 // jumps to another branch.
 const auto cntr = f_requested_center ? f_requested_center : center();
 for( auto ch : changes )
  static_cast< LagrangianChange * >( ch )->set_center( cntr );
 // After strong branching the parent centre is queued, not loaded yet.
 if( ! f_requested_center )
  f_fresh_center = cntr;

 return( changes );

 }  // end( LagrangianDualRelaxationSolver::branchings )

/*--------------------------------------------------------------------------*/

void LagrangianDualRelaxationSolver::after_Lagrangian_dual( void )
{
 if( f_lag_fixing && ( f_apply_strategy == eSubproblem ) )
  lagrangian_fixings( f_lag_fix );
 }

/*--------------------------------------------------------------------------*/



/*--------------------------------------------------------------------------*/

std::shared_ptr< const LagrangianChange::Center >
                       LagrangianDualRelaxationSolver::center( void ) const
{
 auto cntr = std::make_shared< LagrangianChange::Center >( v_LBF.size() );
 for( Index h = 0 ; h < v_LBF.size() ; ++h )
  if( auto lbf = v_LBF[ h ] ) {
   auto & values = ( *cntr )[ h ];
   values.resize( lbf->get_num_active_var() );
   for( Index i = 0 ; i < values.size() ; ++i )
    if( auto y = static_cast< ColVariable * >( lbf->get_active_var( i ) ) )
     values[ i ] = y->get_value();
   }
 return( cntr );

 }  // end( LagrangianDualRelaxationSolver::center )

/*--------------------------------------------------------------------------*/

bool LagrangianDualRelaxationSolver::restore_center(
  const LagrangianChange::Center & cntr )
{
 // Without a way of telling the inner Solver to read its Variable, merely
 // writing them would leave its internal centre unchanged.
 if( InnerSolver->int_par_str2idx( "intRstAlg" ) == Inf< idx_type >() )
  return( false );

 for( Index h = 0 ; h < v_LBF.size() ; ++h )
  if( auto lbf = v_LBF[ h ] ) {
   const auto values = h < cntr.size() ? &cntr[ h ] : nullptr;
   for( Index i = 0 ; i < lbf->get_num_active_var() ; ++i )
    if( auto y = static_cast< ColVariable * >( lbf->get_active_var( i ) ) )
     y->set_value( ( values && ( i < values->size() ) ) ? ( *values )[ i ]
		                                            : 0 );
   }

 f_restart_pending = true;
 f_fresh_center.reset();
 return( true );
 }

/*--------------------------------------------------------------------------*/

void LagrangianDualRelaxationSolver::prepare_center( void )
{
 if( f_requested_center ) {
  if( f_requested_center != f_fresh_center )
   restore_center( *f_requested_center );
  f_requested_center.reset();
  }
 // The solve about to start may move the multipliers, including on failure.
 f_fresh_center.reset();
 }

/*--------------------------------------------------------------------------*/

double LagrangianDualRelaxationSolver::child_bound( Change * change )
{
 // the node is still the one that branches, once the child is undone
 const auto node = f_node;
 ScopeExit keep_node( [ this , node ] { f_node = node; } );
 std::unique_ptr< Change > undo( apply( change , true ) );
 ScopeExit restore_branch( [ & ] { apply( undo.get() , false ); } );
 prepare_center();
 RestartParameter restart( InnerSolver , f_restart_pending );
 const int res = LagrangianDualSolver::compute( false );
 return( res == kInfeasible ? ( f_max ? -Inf< double >() : Inf< double >() )
			     : ( f_max ? LagrangianDualSolver::get_ub()
				       : LagrangianDualSolver::get_lb() ) );

 }  // end( LagrangianDualRelaxationSolver::child_bound )

/*--------------------------------------------------------------------------*/

Change * LagrangianDualRelaxationSolver::apply( Change * change ,
						bool doUndo )
{
 auto c = dynamic_cast< LagrangianChange * >( change );
 if( ! c )
  throw( std::invalid_argument( "LagrangianDualRelaxationSolver::apply: "
				"the Change is not a LagrangianChange" ) );

 ++f_own;
 ScopeExit own( [ this ] { --f_own; } );

 // the next compute() solves the node this Change leads to if it is a
 // forward one, which has a centre, and an undo one leads to none whose
 // bound is recorded [see intDeltaCutOff]
 f_node = c->get_center() ? c : nullptr;

 // the next compute() solves the child of this branching, if any, as the
 // Changes of the path to a node are applied from the root down
 f_pending.reset();
 if( f_branch_estimate )
  f_pending = c->get_branching();

 // Navigation only replaces a shared pointer. The last forward Change
 // supplies the selected node's parent centre; undo Changes carry none.
 // Loading it (and zeroing newer coordinates) waits until the next solve.
 if( c->get_center() )
  f_requested_center = c->shared_center();

 const auto type = c->get_type();
 if( ( type != AbstractChange::eChgLB ) &&
     ( type != AbstractChange::eChgUB ) &&
     ( type != AbstractChange::eFixX ) &&
     ( type != AbstractChange::eUnfixX ) )
  return( c->apply( f_Block , doUndo ) );  // not a branching: to the Block

 if( c->get_paths().empty() )
  throw( std::invalid_argument( "LagrangianDualRelaxationSolver::apply: "
				"the LagrangianChange has no path" ) );
 auto pv = c->get_paths()[ 0 ].get_element< ColVariable >( f_Block );
 if( ! pv )
  throw( std::invalid_argument( "LagrangianDualRelaxationSolver::apply: "
				"the variable is not in the Block" ) );
 auto lbf = LagBF_of( pv );

 const auto undo = [ & ]( int utype , std::vector< double > data )
  -> Change * {
  if( ! doUndo )
   return( nullptr );
  return( new LagrangianChange( utype , std::move( data ) ,
				c->get_paths() ) );
  };

 // the bounds, in the Lagrangian Dual: a new dual pair of the LagBFunction,
 // or the constant term of the one already there - - - - - - - - - - - - -

 if( ( type == AbstractChange::eChgLB ) ||
     ( type == AbstractChange::eChgUB ) ) {
  if( f_apply_strategy != eMaster )
   throw( std::invalid_argument( "LagrangianDualRelaxationSolver::apply: a "
				 "bound Change needs intApplyStrategy == "
				 "eMaster" ) );
  if( c->get_data().empty() )
   throw( std::invalid_argument( "LagrangianDualRelaxationSolver::apply: "
				 "the bound Change has no data" ) );
  const double value = c->get_data()[ 0 ];
  const bool lb = ( type == AbstractChange::eChgLB );

  // the pair of the bound: g( x ) = value - x <= 0 for a lower bound,
  // g( x ) = x - value <= 0 for an upper one, the opposite for a
  // maximization problem (as the relaxed constraints are reversed [see
  // to_be_reversed()])
  const bool rev = ( lb != f_max );
  auto & pair = map_varToLF[ pv ];
  auto & g = lb ? pair.second : pair.first;
  double old;
  if( g ) {
   old = rev ? g->get_constant_term() : - g->get_constant_term();
   g->set_constant_term( rev ? value : - value );
   }
  else {
   old = lb ? pv->get_lb() : pv->get_ub();
   g = new LinearFunction( LinearFunction::v_coeff_pair{
					   { pv , rev ? -1.0 : 1.0 } } ,
			   rev ? value : - value );
   auto y = std::make_unique< ColVariable >();
   y->is_positive( true );
   f_bound_multipliers.push_back( std::move( y ) );
   lbf->add_dual_pairs(
     LagBFunction::v_dual_pair{ { f_bound_multipliers.back().get() , g } } );
   }
  return( undo( type , { old } ) );
  }

 // the fixings, in the sub-Block - - - - - - - - - - - - - - - - - - - - -

 if( f_apply_strategy != eSubproblem )
  throw( std::invalid_argument( "LagrangianDualRelaxationSolver::apply: a "
				"fixing Change needs intApplyStrategy == "
				"eSubproblem" ) );
 if( ! f_global_information )
  throw( std::logic_error( "LagrangianDualRelaxationSolver::apply: no "
			   "GlobalInformation" ) );
 if( ! map_varToSol )
  throw( std::logic_error( "LagrangianDualRelaxationSolver::apply: no "
			   "Collection of the purged columns" ) );

 // one variable per path, the data holding the value each is fixed to; with
 // more than one, those already fixed are left as they are (and out of the
 // undo), as the fixings by reduced cost [see intLagFixing] only add to the
 // branching [see branch()]
 const auto & paths = c->get_paths();
 const bool many = ( paths.size() > 1 );
 if( ( type == AbstractChange::eFixX ) &&
     ( c->get_data().size() < paths.size() ) )
  throw( std::invalid_argument( "LagrangianDualRelaxationSolver::apply: "
				"the fixing Change has fewer data than "
				"paths" ) );

 std::vector< AbstractPath > upaths;
 std::vector< double > udata;
 int undo_type = AbstractChange::eUnfixX;

 for( Index i = 0 ; i < paths.size() ; ++i ) {
  auto v = i ? paths[ i ].get_element< ColVariable >( f_Block ) : pv;
  if( ! v )
   throw( std::invalid_argument( "LagrangianDualRelaxationSolver::apply: "
				 "the variable is not in the Block" ) );
  auto vlbf = i ? LagBF_of( v ) : lbf;

  if( type == AbstractChange::eFixX ) {
   if( v->is_fixed() ) {
    if( many )
     continue;
    undo_type = AbstractChange::eFixX;  // the undo gives back its value
    udata.push_back( v->get_value() );
    }
   upaths.push_back( paths[ i ] );

   // the columns that the fixing purges from the global pool are kept, by
   // the variable, in the GlobalInformation: the handler is in place while
   // the fixing is done, as the LagBFunction purges them right then
   auto mvts = map_varToSol;
   const auto id = vlbf->set_event_handler( LagBFunction::eColumnPurged ,
					    [ vlbf , v , mvts ]( void ) -> int {
    auto el = vlbf->release_current_purged_solution();
    if( el.sol )
     mvts->write_with( str_PurgedColumns , [ & ]( PurgedColumn & pc ) {
      pc[ v ].push_back( std::move( el ) );
      } );
    return( eContinue );
    } );
   v->set_value( c->get_data()[ i ] );
   v->is_fixed( true );
   vlbf->reset_event_handler( LagBFunction::eColumnPurged , id );
   continue;
   }

  // eUnfixX: the columns purged by the fixing of the variable go back
  if( many && ( ! v->is_fixed() ) )
   continue;
  undo_type = AbstractChange::eFixX;
  upaths.push_back( paths[ i ] );
  udata.push_back( v->get_value() );
  v->is_fixed( false );
  std::vector< LagBFunction::gpool_el > purged;
  map_varToSol->write_with( str_PurgedColumns , [ & ]( PurgedColumn & pc ) {
   if( auto it = pc.find( v ) ; it != pc.end() ) {
    purged = std::move( it->second );
    pc.erase( it );
    }
   } );
  vlbf->restore_purged_solutions( std::move( purged ) );
  }

 if( ( ! doUndo ) || upaths.empty() )
  return( nullptr );
 if( undo_type == AbstractChange::eUnfixX )
  udata.clear();
 return( new LagrangianChange( undo_type , std::move( udata ) ,
			       std::move( upaths ) ) );

 }  // end( LagrangianDualRelaxationSolver::apply )

/*--------------------------------------------------------------------------*/
/*--------------------------- PRIVATE METHODS ------------------------------*/
/*--------------------------------------------------------------------------*/

std::shared_ptr< LagrangianChange::Costs >
LagrangianDualRelaxationSolver::costs( void ) const
{
 auto c = std::make_shared< LagrangianChange::Costs >();
 if( auto obj = dynamic_cast< RealObjective * >( f_Block->get_objective() ) )
  c->constant = obj->get_constant_term();

 // the Objective of the Block below f_Block, at any depth, each with the
 // product of the weights from the sub-Block of f_Block down to its Block
 std::function< bool( Block * , double ) > scan =
  [ & ]( Block * b , double w ) -> bool {
  for( auto nb : b->get_nested_Blocks() ) {
   const double wb = w * nb->get_objective_weight();
   if( auto obj = nb->get_objective() ) {
    const auto fro = dynamic_cast< FRealObjective * >( obj );
    const auto lf = fro ? dynamic_cast< LinearFunction * >(
					     fro->get_function() ) : nullptr;
    if( ! lf )
     return( false );
    for( const auto & el : lf->get_v_var() )
     c->coef[ el.first ] += wb * el.second;
    c->constant += wb * lf->get_constant_term();
    }
   if( ! scan( nb , wb ) )
    return( false );
   }
  return( true );
  };

 if( ! scan( f_Block , 1 ) )
  return( nullptr );
 return( c );

 }  // end( LagrangianDualRelaxationSolver::costs )

/*--------------------------------------------------------------------------*/

double LagrangianDualRelaxationSolver::delta(
					  const LagrangianChange::Costs & from ,
					  const LagrangianChange::Costs & to )
 const
{
 double d = to.constant - from.constant;

 // the term of a variable whose cost changes by dc: dc x at the end of the
 // box where it is the smallest (the largest for a maximization problem)
 const auto term = [ & ]( const ColVariable * x , double dc ) {
  if( dc == 0 )
   return;
  const bool low = ( dc > 0 ) != f_max;
  const double v = x->is_fixed() ? x->get_value()
                                 : ( low ? x->get_lb() : x->get_ub() );
  d += dc * v;
  };

 for( const auto & [ x , c ] : to.coef ) {
  const auto it = from.coef.find( x );
  term( x , c - ( it == from.coef.end() ? 0 : it->second ) );
  }
 for( const auto & [ x , c ] : from.coef )
  if( to.coef.find( x ) == to.coef.end() )
   term( x , - c );

 if( std::isnan( d ) )  // an unbounded box in both directions
  return( f_max ? Inf< double >() : -Inf< double >() );
 return( d );

 }  // end( LagrangianDualRelaxationSolver::delta )

/*--------------------------------------------------------------------------*/

bool LagrangianDualRelaxationSolver::fence_by_delta( void )
{
 // a node whose last solve is recorded, under the same feasible region
 if( ( ! f_node ) || ( ! f_costs ) )
  return( false );
 const auto & rec = f_node->get_record();
 if( ( ! rec ) || ( rec->solver != this ) || ( ! rec->costs ) ||
     ( rec->epoch != f_region_epoch.load() ) )
  return( false );

 const double cutoff = f_max ? f_lw_cutoff : f_up_cutoff;
 if( ! std::isfinite( cutoff ) )
  return( false );
 const double bound = rec->bound + delta( *rec->costs , *f_costs );
 if( std::isnan( bound ) || ( f_max ? bound > cutoff : bound < cutoff ) )
  return( false );

 f_delta_bound = bound;
 return( true );

 }  // end( LagrangianDualRelaxationSolver::fence_by_delta )

/*--------------------------------------------------------------------------*/

LagBFunction * LagrangianDualRelaxationSolver::LagBF_of( Variable * var )
 const
{
 // the LagBFunction whose inner Block is the Block of the variable or one
 // of its ancestors
 for( Block * b = var->get_Block() ; b ; b = b->get_f_Block() )
  for( auto lbf : v_LBF )
   if( lbf && ( lbf->get_inner_block() == b ) )
    return( lbf );

 throw( std::invalid_argument( "LagrangianDualRelaxationSolver::LagBF_of: "
			       "the variable is in no sub-Block" ) );

 }  // end( LagrangianDualRelaxationSolver::LagBF_of )

/*--------------------------------------------------------------------------*/
/*------------- End File LagrangianDualRelaxationSolver.cpp ----------------*/
/*--------------------------------------------------------------------------*/
