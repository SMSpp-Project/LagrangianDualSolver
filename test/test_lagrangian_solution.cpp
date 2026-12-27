/*--------------------------------------------------------------------------*/
/*------------------- File test_lagrangian_solution.cpp --------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks vstr_LDSl_LagrSol of LagrangianDualSolver, with which
 * get_var_solution() writes in the chosen sub-Block an optimal solution of
 * the Lagrangian relaxation at the multipliers of the bound rather than that
 * of the "convexified" problem. The Block is the linear program
 *
 *     Q( u ) = min \sum_k c_k x_k
 *              \sum_k x_k >= D                 (relaxed)
 *              0 <= x_k <= u_k , k = 0 .. 3    (one component each)
 *
 * with c = ( 1 , 2 , 3 , 4 ), u = ( 1 , 1 , 1 , 1 ) and D = 3.4, whose
 * Lagrangian Dual is stopped before the optimum with the components left at
 * the last trial point. Each case is one LagrangianDualSolver of
 * BSPar-lagr.txt, called on a Block of its own, and is read from it
 * (vstr_LDSl_LagrSol, intDoEasy, intMaxIter). The Lagrangian cost
 * ( c_k - y ) x_k of an optimal solution of the k-th component is
 * min{ 0 , c_k - y } u_k, y being the multiplier of the bound:
 *
 * - after 3 iterations the solution that is written without
 *   vstr_LDSl_LagrSol costs more than that;
 *
 * - with vstr_LDSl_LagrSol each x_k has that cost, after 3 iterations and
 *   after 5, where y is not nearly 0, with all the components hard and with
 *   the first two easy, in the master problem as they are or through a copy
 *   (bit 4 of intDoEasy), get_var_solution() being called before any
 *   get_dual_solution() or after it. The dual of x_k <= u_k is
 *   min{ 0 , c_k - y } too, which that of the master problem is not after 3
 *   iterations;
 *
 * - no trace is left: the dual solution is the same before and after, and
 *   the master problem sees no Modification of the easy components;
 *
 * - then u_0 becomes 0.5, the coefficient of x_2 in the relaxed row 1.5, and
 *   the limit on the iterations is lifted [see LDCfg-go.txt]: compute()
 *   gives the new optimal value, that of x = ( 0.5 , 1 , 1 , 0.4 ), i.e.,
 *   7.1. The new coefficient makes the constants of the linearizations be
 *   read again, which is where a trace left in the LagBFunction would show
 *   up;
 *
 * - in the cases that go to the optimum, when another thread changes u_0
 *   while get_var_solution() is solving the easy components, the next
 *   compute() gives the new optimal value: the master problem has not
 *   missed the change. A miss depends on the time of the change, hence
 *   many are made.
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "CDASolver.h"

#include "FakeSolver.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

static const std::vector< double > C = { 1 , 2 , 3 , 4 };
static constexpr double D = 3.4;

/*--------------------------------------------------------------------------*/
/// an AbstractBlock that deletes its Objective, which an AbstractBlock does
/// not do with one given to it by set_objective() [see Block::set_objective()]

class OwnBlock : public AbstractBlock
{
 public:
 explicit OwnBlock( Block * father = nullptr ) : AbstractBlock( father ) { }
 ~OwnBlock() override {
  const auto obj = get_objective();
  reset_objective();
  delete obj;
  }
 };

/*--------------------------------------------------------------------------*/
/// tells the Block whose groups are groups that the storage c of the last of
/// them is its own, which it then deletes [see
/// BaseGroup::set_storage_deleter()]

template< class C >
static void owned( const Vec_Group & groups , C * c )
{
 groups.back()->set_storage_deleter( [ c ]( void ) { delete c; } );
 }

/*--------------------------------------------------------------------------*/
/// the Block, its Variable, the rows x_k <= u_k and the relaxed row

struct Problem
{
 AbstractBlock * root;
 std::vector< ColVariable * > vars;
 std::vector< FRowConstraint * > caps;
 FRowConstraint * demand;
 };

/*--------------------------------------------------------------------------*/

static Problem make_problem( void )
{
 Problem pb;
 pb.root = new OwnBlock;
 LinearFunction::v_coeff_pair link;

 for( std::size_t k = 0 ; k < C.size() ; ++k ) {
  auto b = new OwnBlock( pb.root );
  pb.root->add_nested_Block( b );

  auto x = new ColVariable;
  x->set_type( ColVariable::kContinuous );
  x->is_positive( true , eNoMod );
  b->add_static_variable( *x , ( "x" + std::to_string( k ) ).c_str() );
  owned( b->get_static_variable_groups() , x );

  auto cap = new FRowConstraint;
  cap->set_function(
    new LinearFunction( LinearFunction::v_coeff_pair{ { x , 1.0 } } ) );
  cap->set_lhs( -Inf< double >() );
  cap->set_rhs( 1 );
  b->add_static_constraint( *cap , ( "cap" + std::to_string( k ) ).c_str() );
  owned( b->get_static_constraint_groups() , cap );

  auto of = new FRealObjective(
    b , new LinearFunction( LinearFunction::v_coeff_pair{ { x , C[ k ] } } ) );
  of->set_sense( Objective::eMin );
  b->set_objective( of );

  pb.vars.push_back( x );
  pb.caps.push_back( cap );
  link.push_back( { x , 1.0 } );
  }

 pb.demand = new FRowConstraint;
 pb.demand->set_function( new LinearFunction( std::move( link ) ) );
 pb.demand->set_lhs( D );
 pb.demand->set_rhs( Inf< double >() );
 pb.root->add_static_constraint( *pb.demand , "demand" );
 owned( pb.root->get_static_constraint_groups() , pb.demand );

 auto of = new FRealObjective( pb.root , new LinearFunction() );
 of->set_sense( Objective::eMin );
 pb.root->set_objective( of );

 return( pb );
 }

/*--------------------------------------------------------------------------*/
/// the Solver of BSPar-lagr.txt on a Block of its own, the h-th of them
/** Each case has a Block of its own, on which only its Solver is called;
 * \p bsc gets the BlockSolverConfig, clear()-ed, which detach() applies.
 * Returns nullptr if the file does not hold a BlockSolverConfig, or if it
 * has no h-th Solver. */

static CDASolver * attach( Problem & pb , BlockSolverConfig *& bsc ,
			   std::size_t h )
{
 bsc = dynamic_cast< BlockSolverConfig * >(
   Configuration::deserialize( "BSPar-lagr.txt" ) );
 if( ! bsc ) {
  std::cout << "BSPar-lagr.txt does not hold a BlockSolverConfig" << std::endl;
  return( nullptr );
  }

 pb = make_problem();
 bsc->apply( pb.root );
 bsc->clear();
 const auto & slvs = pb.root->get_registered_solvers();
 if( h >= slvs.size() )
  return( nullptr );
 return( static_cast< CDASolver * >( *std::next( slvs.begin() , h ) ) );
 }

/*--------------------------------------------------------------------------*/
/// the Solver of attach() given back, and the Block deleted

static void detach( Problem & pb , BlockSolverConfig * bsc )
{
 if( ! bsc )
  return;
 bsc->apply( pb.root );
 delete bsc;
 delete pb.root;
 }

/*--------------------------------------------------------------------------*/
/// solves the problem and checks the solution, returns the failures

static int check( CDASolver * solver , Problem & pb )
{
 // the case is read from the Solver [see BSPar-lagr.txt]
 const bool lagr =
   ! solver->get_vstr_par( solver->vstr_par_str2idx( "vstr_LDSl_LagrSol" ) )
       .empty();
 const int easy =
   solver->get_int_par( solver->int_par_str2idx( "intDoEasy" ) );
 const int iter = solver->get_int_par( Solver::intMaxIter );
 int failures = 0;
 auto fail = [ & ]( const std::string & what ) {
  std::cout << ( lagr ? "Lagrangian" : "convexified" ) << ", intDoEasy "
	    << easy << ", " << iter << " iterations: " << what << std::endl;
  ++failures;
  };

 // the master problem, which is the father of the easy components (and that
 // of the copies of them) only during compute(), with a Solver that records
 // the Modification it is given
 FakeSolver spy;
 Block * master = nullptr;
 if( easy )
  solver->set_event_handler( Solver::eEverykIteration , [ & ]() {
   if( ! master ) {
    master = pb.caps.front()->get_Block()->get_f_Block();
    master->register_Solver( &spy );
    }
   return( int( Solver::eContinue ) );
   } );

 if( solver->compute() != Solver::kStopIter )
  fail( "compute() did not stop at the iteration limit" );

 // after 3 iterations the dual solution is read before the components are
 // solved for their solution, after 5 only later
 std::vector< double > pi;
 auto check_duals = [ & ]() {
  solver->get_dual_solution();
  for( std::size_t k = 0 ; k < C.size() ; ++k )
   if( pi.size() <= k )
    pi.push_back( pb.caps[ k ]->get_dual() );
   else if( std::abs( pb.caps[ k ]->get_dual() - pi[ k ] ) > 1e-7 )
    fail( "the dual of cap" + std::to_string( k ) + " has changed" );
  };
 if( iter == 3 )
  check_duals();

 spy.get_Modification_list().clear();
 solver->get_var_solution();
 if( master ) {
  if( ! spy.get_Modification_list().empty() )
   fail( "the master problem has seen the costs of a component" );
  master->unregister_Solver( &spy );
  }
 std::vector< double > x;
 for( auto v : pb.vars )
  x.push_back( v->get_value() );

 check_duals();
 const double y = std::abs( pb.demand->get_dual() );

 double bound = D * y;
 double excess = 0;
 for( std::size_t k = 0 ; k < C.size() ; ++k ) {
  const double best = std::min( 0.0 , C[ k ] - y );
  bound += best;
  const double ek = ( C[ k ] - y ) * x[ k ] - best;
  if( lagr && ( std::abs( ek ) > 1e-7 ) )
   fail( "x" + std::to_string( k ) + " = " + std::to_string( x[ k ] ) +
	 " costs " + std::to_string( ek ) +
	 " more than the optimum at y = " + std::to_string( y ) );
  excess += ek;
  if( lagr && ( std::abs( std::abs( pi[ k ] ) + best ) > 1e-7 ) )
   fail( "the dual of cap" + std::to_string( k ) + " is " +
	 std::to_string( pi[ k ] ) +
	 " and not that at y = " + std::to_string( y ) );
  }
 if( std::abs( bound - solver->get_lb() ) > 1e-7 )
  fail( "the multiplier is not that of the bound" );
 if( ( ! lagr ) && ( excess < 1e-3 ) )
  fail( "the convexified solution is optimal for the relaxation" );

 solver->get_var_solution();
 check_duals();

 pb.caps[ 0 ]->set_rhs( 0.5 );
 static_cast< LinearFunction * >( pb.demand->get_function() )
   ->modify_coefficient( 2 , 1.5 );
 auto go = dynamic_cast< ComputeConfig * >(
   Configuration::deserialize( "LDCfg-go.txt" ) );
 if( ! go ) {
  fail( "LDCfg-go.txt does not hold a ComputeConfig" );
  return( failures );
  }
 solver->set_ComputeConfig( go );
 delete go;
 if( solver->compute() != Solver::kOK )
  fail( "the second compute() did not end with kOK" );
 if( std::abs( solver->get_lb() - 7.1 ) > 1e-5 )
  fail( "the value is " + std::to_string( solver->get_lb() ) +
	" and not 7.1 after the changes" );

 return( failures );
 }

/*--------------------------------------------------------------------------*/
/// changes u_0 in another thread during get_var_solution()

static int check_change( CDASolver * solver , Problem & pb )
{
 const int easy =
   solver->get_int_par( solver->int_par_str2idx( "intDoEasy" ) );
 solver->compute();

 int failures = 0;
 for( int i = 0 ; i < 100 ; ++i ) {
  const double u = i % 2 ? 0.5 : 0.9;
  std::atomic< bool > reading( false ) , changed( false );
  std::thread other( [ & ]() {
   while( ! reading )
    std::this_thread::yield();
   std::this_thread::sleep_for( std::chrono::microseconds( 10 * i ) );
   const auto b = pb.caps[ 0 ]->get_Block();
   const bool owned = b->lock( &changed );
   pb.caps[ 0 ]->set_rhs( u );
   if( owned )
    b->unlock( &changed );
   changed = true;
   } );
  reading = true;
  do
   solver->get_var_solution();
  while( ! changed );
  other.join();

  // x = ( u , 1 , 1 , 1.4 - u )
  solver->compute();
  if( std::abs( solver->get_lb() - ( 10.6 - 3 * u ) ) > 1e-5 )
   ++failures;
  }

 if( failures )
  std::cout << "intDoEasy " << easy << ": " << failures
	    << " changes made during get_var_solution() are lost" << std::endl;

 return( failures );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 // the sub-Block and the master problems are Gurobi's [see
 // InnerBSCfg-sol.txt and MPBCfg-sol.txt]
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing to do"
	    << std::endl;
  return( 77 );
  }

 // the Solver stopped at an iteration limit are checked on the solution,
 // those that go to the optimum on the changes of another thread
 int failures = 0;
 for( std::size_t h = 0 ; ; ++h ) {
  Problem pb;
  BlockSolverConfig * bsc = nullptr;
  auto solver = attach( pb , bsc , h );
  if( ! solver ) {
   if( ! bsc )
    return( 1 );
   detach( pb , bsc );
   break;
   }
  if( solver->get_int_par( Solver::intMaxIter ) < 1000 )
   failures += check( solver , pb );
  else
   failures += check_change( solver , pb );
  detach( pb , bsc );
  }
 if( failures )
  std::cout << failures << " checks failed" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*----------------- End File test_lagrangian_solution.cpp ------------------*/
/*--------------------------------------------------------------------------*/
