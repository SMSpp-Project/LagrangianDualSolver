/*--------------------------------------------------------------------------*/
/*---------------------- File test_component_lock.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that a LagrangianDualSolver with the sub-Block not copied changes
 * the father of its components only while it owns its Block [see
 * LagrangianDualSolver::hold_components()], as whoever issues a
 * Modification in a component reads it. The Block is the linear program of
 * test_reweight.cpp, with unit weights,
 *
 *     min \sum_k c_k x_k
 *         \sum_k x_k >= D               (relaxed)
 *         0 <= x_k <= u_k , k = 0 .. 3   (one component each)
 *
 * whose Lagrangian Dual is solved; then another thread owns the Block for
 * a while, during which get_var_solution() and get_dual_solution(), called
 * in turn, have to wait, and after which they have to end. The check cannot
 * fail spuriously: the call can end while the Block is owned by the other
 * thread only if it changes the fathers without owning the Block; were it
 * so, the call might still be slower than the time the Block is owned, in
 * which case the check would miss it.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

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

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

static const std::vector< double > C = { 1 , 2 , 3 , 4 };
static const std::vector< double > U = { 1 , 1 , 1 , 1 };
static constexpr double D = 2.5;

// D filled with the cheapest items
static constexpr double Q = 1 + 2 + 3 * 0.5;

static const std::string File = "BSPar-sol.txt";

/*--------------------------------------------------------------------------*/
/// the Block, the components and the sub-Block that hold the x_k

struct Problem {
 AbstractBlock * root = nullptr;
 std::vector< AbstractBlock * > comp;
 std::vector< AbstractBlock * > item;
 };

/*--------------------------------------------------------------------------*/

static Problem make_problem( void )
{
 Problem pb;
 pb.root = new AbstractBlock;
 LinearFunction::v_coeff_pair link;

 for( std::size_t k = 0 ; k < C.size() ; ++k ) {
  auto b = new AbstractBlock( pb.root );
  pb.root->add_nested_Block( b );
  auto e = new AbstractBlock( b );
  b->add_nested_Block( e );

  auto x = new ColVariable;
  x->set_type( ColVariable::kContinuous );
  x->is_positive( true , eNoMod );
  e->add_static_variable( * x , ( "x" + std::to_string( k ) ).c_str() );

  auto cap = new FRowConstraint;
  cap->set_function( new LinearFunction(
                        LinearFunction::v_coeff_pair{ { x , 1.0 } } ) );
  cap->set_lhs( - Inf< double >() );
  cap->set_rhs( U[ k ] );
  e->add_static_constraint( * cap , ( "cap" + std::to_string( k ) ).c_str()
                            );

  auto of = new FRealObjective( e , new LinearFunction(
                        LinearFunction::v_coeff_pair{ { x , C[ k ] } } ) );
  of->set_sense( Objective::eMin );
  e->set_objective( of );

  auto bof = new FRealObjective( b , new LinearFunction() );
  bof->set_sense( Objective::eMin );
  b->set_objective( bof );

  pb.comp.push_back( b );
  pb.item.push_back( e );
  link.push_back( { x , 1.0 } );
  }

 auto row = new FRowConstraint;
 row->set_function( new LinearFunction( std::move( link ) ) );
 row->set_lhs( D );
 row->set_rhs( Inf< double >() );
 pb.root->add_static_constraint( * row , "demand" );

 auto of = new FRealObjective( pb.root , new LinearFunction() );
 of->set_sense( Objective::eMin );
 pb.root->set_objective( of );

 return( pb );
 }

/*--------------------------------------------------------------------------*/
/// calls get( solver ) while another thread owns the Block, returning the
/// number of failures

template< class F >
static int check( Block * root , CDASolver * solver , F get ,
                  const std::string & what )
{
 int owner = 0;  // the identity of the other thread
 std::atomic< bool > owned( false ) , done( false ) , early( false );

 std::thread other( [ & ] {
  if( ! root->lock( & owner ) )
   return;
  owned = true;
  std::this_thread::sleep_for( std::chrono::milliseconds( 300 ) );
  early = done.load();
  root->unlock( & owner );
  } );

 while( ! owned )
  std::this_thread::yield();

 get( solver );
 done = true;
 other.join();

 if( early ) {
  std::cout << what << " has ended while another thread owned the Block"
            << std::endl;
  return( 1 );
  }
 return( 0 );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 // the master problem and the components are Gurobi's [see BSPar-sol.txt]
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing to do"
            << std::endl;
  return( 77 );
  }

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                                     Configuration::deserialize( File ) );
 if( ! bsc ) {
  std::cout << File << " does not hold a BlockSolverConfig" << std::endl;
  return( 1 );
  }

 auto pb = make_problem();
 bsc->apply( pb.root );
 auto solver = static_cast< CDASolver * >(
                                pb.root->get_registered_solvers().front() );

 int failures = 0;
 const int status = solver->compute();
 if( ( status != Solver::kOK ) || ( std::abs( solver->get_lb() - Q ) > 1e-6 )
     ) {
  std::cout << "status " << status << ", bound " << solver->get_lb()
            << ", Q = " << Q << std::endl;
  ++failures;
  }

 failures += check( pb.root , solver ,
                    [] ( CDASolver * s ) { s->get_var_solution(); } ,
                    "get_var_solution()" );
 failures += check( pb.root , solver ,
                    [] ( CDASolver * s ) { s->get_dual_solution(); } ,
                    "get_dual_solution()" );

 // the components are with their fathers again: the Lagrangian Dual is
 // solved again to the same bound
 if( ( solver->compute() != Solver::kOK ) ||
     ( std::abs( solver->get_lb() - Q ) > 1e-6 ) ) {
  std::cout << "second solve: bound " << solver->get_lb() << ", Q = " << Q
            << std::endl;
  ++failures;
  }

 bsc->clear();
 bsc->apply( pb.root );
 delete bsc;
 delete pb.root;

 if( failures )
  std::cout << failures << " checks failed" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*-------------------- End File test_component_lock.cpp --------------------*/
/*--------------------------------------------------------------------------*/
