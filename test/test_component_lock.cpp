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
 * Finally, the Block is locked by the caller, who gives its identity to the
 * Solver, so that the components are unlocked while the inner Solver runs
 * [see LagrangianDualSolver::ComponentUnlock], and when the inner Solver
 * stops another owner of the same thread takes a component: compute() has
 * to throw, saying that the component cannot be locked again, rather than
 * leave the Block with a component of someone else, whose unlock() would
 * then throw half way. It has to say so also when the inner Solver throws
 * (here, from the same event), the exception of the inner Solver being then
 * nested in its own. These checks are deterministic, all of them running in
 * one thread.
 *
 * First of all, and also when Gurobi is not there, ComponentsLock alone:
 * with a component read-locked by this thread its constructor has to throw
 * and release the other components, while with a component owned for
 * writing by another entity of this thread it leaves that one to its owner
 * and owns the others.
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
#include <exception>
#include <stdexcept>
#include <iostream>
#include <string>
#include <thread>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "CDASolver.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LagrangianDualSolver.h"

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
/// an AbstractBlock that deletes its Objective, which an AbstractBlock does
/// not do with one given to it by set_objective() [see Block::set_objective()]

class OwnBlock : public AbstractBlock {
 public:
 explicit OwnBlock( Block * father = nullptr ) : AbstractBlock( father ) {}
 ~OwnBlock() override {
  const auto obj = get_objective();
  reset_objective();
  delete obj;
  }
 };

/*--------------------------------------------------------------------------*/
/// tells the Block whose groups are groups that the container c of the
/// last of them is its own, which it then deletes [see
/// BaseGroup::set_storage_deleter()]

template< class C >
static void owned( const Vec_Group & groups , C * c )
{
 groups.back()->set_storage_deleter( [ c ]( void ) { delete c; } );
 }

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
 pb.root = new OwnBlock;
 LinearFunction::v_coeff_pair link;

 for( std::size_t k = 0 ; k < C.size() ; ++k ) {
  auto b = new OwnBlock( pb.root );
  pb.root->add_nested_Block( b );
  auto e = new OwnBlock( b );
  b->add_nested_Block( e );

  auto x = new ColVariable;
  x->set_type( ColVariable::kContinuous );
  x->is_positive( true , eNoMod );
  e->add_static_variable( * x , ( "x" + std::to_string( k ) ).c_str() );
  owned( e->get_static_variable_groups() , x );

  auto cap = new FRowConstraint;
  cap->set_function( new LinearFunction(
                        LinearFunction::v_coeff_pair{ { x , 1.0 } } ) );
  cap->set_lhs( - Inf< double >() );
  cap->set_rhs( U[ k ] );
  e->add_static_constraint( * cap , ( "cap" + std::to_string( k ) ).c_str()
                            );
  owned( e->get_static_constraint_groups() , cap );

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
 owned( pb.root->get_static_constraint_groups() , row );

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
/// whether \p e, or an exception nested in it, says \p what

static bool says( const std::exception & e , const std::string & what )
{
 if( std::string( e.what() ).find( what ) != std::string::npos )
  return( true );
 try {
  std::rethrow_if_nested( e );
  }
 catch( const std::exception & n ) {
  return( says( n , what ) );
  }
 catch( ... ) {}
 return( false );
 }

/*--------------------------------------------------------------------------*/
/// compute() with the Block locked by the caller, and a component taken by
/// another owner of the same thread when the inner Solver stops, which then
/// throws if \p raise, returning the number of failures

static int check_relock( const Problem & pb , CDASolver * solver ,
                         bool raise )
{
 static const std::string Raised = "exception of the event of the test";

 int caller = 0 , other = 0;  // the identities of the two owners
 if( ! pb.root->lock( & caller ) ) {
  std::cout << "the Block cannot be locked" << std::endl;
  return( 1 );
  }
 solver->set_id( & caller );

 bool taken = false;
 const auto ev = solver->set_event_handler( Solver::eBeforeTermination ,
                                            [ & ]() {
  if( ! taken )
   taken = pb.comp[ 0 ]->lock( & other );
  if( raise )
   throw( std::runtime_error( Raised ) );
  return( Solver::eContinue );
  } );

 int failures = 0;
 bool thrown = false;
 try {
  solver->compute();
  }
 catch( const std::exception & e ) {
  thrown = true;
  if( ( ! says( e , "unable to lock a component again" ) ) ||
      ( raise && ( ! says( e , Raised ) ) ) ) {
   std::cout << "compute() threw " << e.what() << std::endl;
   ++failures;
   }
  }

 solver->reset_event_handler( Solver::eBeforeTermination , ev );

 if( ! taken ) {
  std::cout << "the other owner could not take the component" << std::endl;
  ++failures;
  }
 else {
  if( ! thrown ) {
   std::cout << "compute() did not say that a component was taken"
             << std::endl;
   ++failures;
   }
  // the component goes back to the caller, who can then unlock the Block
  pb.comp[ 0 ]->unlock( & other );
  pb.comp[ 0 ]->lock( & caller );
  }

 solver->set_id();
 pb.root->unlock( & caller );
 return( failures );
 }

/*--------------------------------------------------------------------------*/
/// ComponentsLock with a component that Block::lock() refuses

struct Probe : public LagrangianDualSolver {
 using LagrangianDualSolver::ComponentsLock;
 };

static int check_components_lock( void )
{
 int failures = 0;
 AbstractBlock root;
 auto c0 = new OwnBlock( & root );
 auto c1 = new OwnBlock( & root );
 root.add_nested_Block( c0 );
 root.add_nested_Block( c1 );
 const std::vector< Block * > comp = { c0 , c1 };
 int id , other;

 // c0 read-locked by this thread: no writing under the readers
 if( ! c0->read_lock() ) {
  std::cout << "read_lock() of a free Block failed" << std::endl;
  return( 1 );
  }
 bool thrown = false;
 try {
  Probe::ComponentsLock locked( & root , comp , & id );
  }
 catch( const std::logic_error & e ) {
  thrown = says( e , "read-locked" );
  }
 c0->read_unlock();
 if( ! thrown ) {
  std::cout << "ComponentsLock owned the components with one of them "
	    << "read-locked by this thread" << std::endl;
  ++failures;
  }
 if( c1->is_owned_by( & id ) ) {
  std::cout << "ComponentsLock threw keeping a component" << std::endl;
  ++failures;
  }

 // c0 owned for writing by another entity of this thread
 if( ! c0->lock( & other ) ) {
  std::cout << "lock() of a free Block failed" << std::endl;
  return( failures + 1 );
  }
 try {
  Probe::ComponentsLock locked( & root , comp , & id );
  if( ( ! c1->is_owned_by( & id ) ) || ( ! c0->is_owned_by( & other ) ) ) {
   std::cout << "ComponentsLock did not own the free component, or took "
	     << "the one of another owner" << std::endl;
   ++failures;
   }
  }
 catch( const std::exception & e ) {
  std::cout << "ComponentsLock threw with a component owned by another "
	    << "entity of this thread: " << e.what() << std::endl;
  ++failures;
  }
 c0->unlock( & other );
 if( c1->is_owned_by( & id ) ) {
  std::cout << "ComponentsLock did not release a component" << std::endl;
  ++failures;
  }

 if( ! failures )
  std::cout << "ComponentsLock with a refused component: OK" << std::endl;
 return( failures );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 // ComponentsLock alone needs no MILP solver
 const int lock_failures = check_components_lock();

 // the master problem and the components are Gurobi's [see BSPar-sol.txt]
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing else to do"
            << std::endl;
  return( lock_failures ? 1 : 77 );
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

 int failures = lock_failures;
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

 failures += check_relock( pb , solver , false );
 failures += check_relock( pb , solver , true );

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
