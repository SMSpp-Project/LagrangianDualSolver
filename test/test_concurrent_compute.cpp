/*--------------------------------------------------------------------------*/
/*-------------------- File test_concurrent_compute.cpp --------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that two LagrangianDualSolver attached to the same Block, with
 * the sub-Block themselves as components (int_LDSlv_iBCopy 0), never hold
 * the components at the same time when they compute in two threads. The
 * Block is
 *
 *     R    the row x_0 + x_1 + x_2 >= 2
 *     |- C0    x_0 binary , cost 1
 *     |- C1    x_1 binary , cost 2
 *     `- C2    x_2 binary , cost 3
 *
 * to which BSPar-race.txt attaches two LagrangianDualSolver whose inner
 * Solver is GateCDASolver, defined here: it solves nothing, and checks that
 * each C_i is the son of the LagBFunction of the Lagrangian Dual it is
 * attached to, i.e., that the LagrangianDualSolver that is computing holds
 * the C_i [see LagrangianDualSolver::hold_components()]. While the inner
 * Solver of the first is in its compute(), the second computes in another
 * thread, and the first waits for it for 2 seconds: the second has to wait
 * until the first gives the C_i back, rather than take them from the
 * LagBFunction of the first, which would record the wrong father when it
 * gives them back; the C_i must then be the sons of R, and either one
 * computes again holding them. The same happens with the caller of the
 * second, which has to wait for R, owned by the first for as long as it
 * computes, before it can lock it and lend its identity to the second.
 * Another thread that only reads R has to wait as well, rather than find
 * the C_i under the LagBFunction of the first, with their Lagrangian costs.
 *
 * Then R gets the sub-Block C_i0 and C_i1 under each C_i, and the second
 * LagrangianDualSolver intRecursive 1 (BSPar-overlap.txt), so that its
 * components are the C_ij: while the first holds the C_i, the second has
 * to wait in the same way, rather than take the C_ij from them.
 *
 * Without the wait, the second ends well within the 2 seconds; with it, the
 * check that the second has not ended while the first holds the C_i cannot
 * fail spuriously, while a very slow machine could make the test miss the
 * fault.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <chrono>
#include <functional>
#include <future>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "CDASolver.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LagBFunction.h"

#include "LinearFunction.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

static const double INF = Inf< double >();

static int failures = 0;  // number of failed checks

static std::vector< Block * > Comp;  // the C_i

// the components that the LagrangianDualSolver computing in this thread
// works on
static thread_local const std::vector< Block * > * Held = & Comp;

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

static void check( bool ok , const std::string & what )
{
 if( ! ok ) {
  ++failures;
  std::cout << "FAILED: " << what << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
/// whether each of *Held is the son of a LagBFunction of the Lagrangian
/// Dual \p ld

static bool held_by( Block * ld )
{
 std::size_t sons = 0;
 for( auto sb : ld->get_nested_Blocks() ) {
  auto lbf = dynamic_cast< LagBFunction * >( static_cast< FRealObjective * >(
					      sb->get_objective() )->get_function() );
  if( ! lbf )
   return( false );
  auto ib = lbf->get_inner_block();
  if( ib->get_f_Block() != static_cast< Block * >( lbf ) )
   return( false );
  for( auto c : *Held )
   if( c == ib )
    ++sons;
  }
 return( sons == Held->size() );
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS GateCDASolver ---------------------------*/
/*--------------------------------------------------------------------------*/
/// a CDASolver that solves nothing, and checks who holds the components

class GateCDASolver : public CDASolver {
 public:

 /// what the next compute() of any GateCDASolver runs, once
 static std::function< void( void ) > Inside;

 /// what the compute() of the LagrangianDualSolver is called
 static thread_local std::string Who;

 int compute( bool changedvars = true ) override {
  check( held_by( f_Block ) , Who + ": the components are not held" );
  if( auto in = std::exchange( Inside , nullptr ) ) {
   in();
   check( held_by( f_Block ) , Who + ": the components are not held any "
	  "longer after the other compute()" );
   }
  return( kOK );
  }

 bool has_var_solution( void ) override { return( false ); }
 void get_var_solution( Configuration * solc = nullptr ) override {}
 bool has_dual_solution( void ) override { return( false ); }
 void get_dual_solution( Configuration * solc = nullptr ) override {}
 void add_Modification( sp_Mod & mod ) override {}

 SMSpp_insert_in_factory_h;
 };

std::function< void( void ) > GateCDASolver::Inside;
thread_local std::string GateCDASolver::Who;

SMSpp_insert_in_factory_cpp_0( GateCDASolver );

/*--------------------------------------------------------------------------*/
/// whether each C_i is the son of \p root

static void with_fathers( Block * root , const std::string & what )
{
 for( std::size_t i = 0 ; i < Comp.size() ; ++i )
  check( Comp[ i ]->get_f_Block() == root , what + ": C" +
	 std::to_string( i ) + " is not the son of R" );
 }

/*--------------------------------------------------------------------------*/
/// the compute() of \p s, which must end well, under the name \p who

static void compute( Solver * s , const std::string & who )
{
 GateCDASolver::Who = who;
 try {
  const int status = s->compute();
  check( ( status >= Solver::kOK ) && ( status < Solver::kError ) ,
	 who + " gives status " + std::to_string( status ) );
  }
 catch( const std::exception & e ) {
  check( false , who + " throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/

static void test( void )
{
 const double c[] = { 1 , 2 , 3 };

 auto root = new OwnBlock;
 std::vector< ColVariable * > x;
 for( int i = 0 ; i < 3 ; ++i ) {
  auto b = new OwnBlock( root );
  root->add_nested_Block( b );
  auto xi = new ColVariable;
  xi->set_type( ColVariable::kBinary );
  b->add_static_variable( * xi , "x" );
  owned( b->get_static_variable_groups() , xi );
  b->set_objective( new FRealObjective( b , new LinearFunction(
			   LinearFunction::v_coeff_pair{ { xi , c[ i ] } } ) ) );
  x.push_back( xi );
  Comp.push_back( b );
  }

 auto link = new FRowConstraint;
 link->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
		    { x[ 0 ] , 1.0 } , { x[ 1 ] , 1.0 } , { x[ 2 ] , 1.0 } } ) );
 link->set_lhs( 2 );
 link->set_rhs( INF );
 root->add_static_constraint( * link , "link" );
 owned( root->get_static_constraint_groups() , link );
 root->set_objective( new FRealObjective( root , new LinearFunction() ) );

 auto c0 = Configuration::deserialize( "BSPar-race.txt" );
 auto bsc = dynamic_cast< BlockSolverConfig * >( c0 );
 if( ! bsc ) {
  delete c0;
  delete root;
  throw( std::invalid_argument( "BSPar-race.txt does not hold a "
				"BlockSolverConfig" ) );
  }
 bsc->apply( root );
 bsc->clear();

 const auto & solvers = root->get_registered_solvers();
 if( solvers.size() != 2 ) {
  bsc->apply( root );
  delete bsc;
  delete root;
  throw( std::invalid_argument( "BSPar-race.txt does not register two "
				"LagrangianDualSolver" ) );
  }
 const std::vector< Solver * > lds( solvers.begin() , solvers.end() );

 // the second computes in another thread while the first holds the C_i
 bool ended = false;
 std::future< void > second;
 GateCDASolver::Inside = [ & ] ( void ) {
  second = std::async( std::launch::async , [ & ] ( void ) {
   compute( lds[ 1 ] , "the second, in another thread" ); } );
  ended = ( second.wait_for( std::chrono::seconds( 2 ) ) ==
	    std::future_status::ready );
  };
 compute( lds[ 0 ] , "the first" );
 second.get();
 check( ! ended , "the second has computed while the first held the "
	"components" );
 with_fathers( root , "after both" );

 // either one holds the C_i at its next compute()
 compute( lds[ 0 ] , "the first, again" );
 compute( lds[ 1 ] , "the second, again" );
 with_fathers( root , "after both again" );

 // another thread reads R while the first holds the C_i
 std::future< bool > reader;
 GateCDASolver::Inside = [ & ] ( void ) {
  reader = std::async( std::launch::async , [ & ] ( void ) {
   if( ! root->read_lock() )
    return( false );
   bool sons = true;
   for( auto c : Comp )
    sons = sons && ( c->get_f_Block() == root );
   root->read_unlock();
   return( sons );
   } );
  ended = ( reader.wait_for( std::chrono::seconds( 2 ) ) ==
	    std::future_status::ready );
  };
 compute( lds[ 0 ] , "the first, with another thread reading R" );
 check( reader.get() , "the thread reading R finds a C_i that is not the "
	"son of R" );
 check( ! ended , "another thread has read R while the first held the "
	"components" );

 // the caller of the second, in another thread, owns R and lends it its
 // identity once the first is done
 std::future< void > caller;
 GateCDASolver::Inside = [ & ] ( void ) {
  caller = std::async( std::launch::async , [ & ] ( void ) {
   int owner = 0;
   if( ! root->lock( & owner ) ) {
    check( false , "R cannot be locked by the caller of the second" );
    return;
    }
   lds[ 1 ]->set_id( & owner );
   compute( lds[ 1 ] , "the second, its caller owning R" );
   lds[ 1 ]->set_id();
   root->unlock( & owner );
   } );
  ended = ( caller.wait_for( std::chrono::seconds( 2 ) ) ==
	    std::future_status::ready );
  };
 compute( lds[ 0 ] , "the first, with the caller of the second" );
 caller.get();
 check( ! ended , "the caller of the second has owned R while the first "
	"held the components" );
 with_fathers( root , "after the second with its caller owning R" );

 try {
  bsc->apply( root );  // detaches and deletes the Solver
  }
 catch( const std::exception & e ) {
  check( false , std::string( "detaching the Solver throws " ) + e.what() );
  }
 with_fathers( root , "after detaching" );

 delete bsc;
 delete root;
 }

/*--------------------------------------------------------------------------*/

static void test_overlap( void )
{
 const double c[] = { 1 , 2 , 3 , 4 };

 // R of C0 and C1, each of two sub-Block with a binary Variable, each
 // Block with a row asking one of the Variable below it
 auto root = new OwnBlock;
 std::vector< Block * > grand;
 std::vector< ColVariable * > top;
 const auto row = [ & ]( AbstractBlock * b ,
			 const std::vector< ColVariable * > & x ) {
  LinearFunction::v_coeff_pair cp;
  for( auto xi : x )
   cp.push_back( { xi , 1.0 } );
  auto link = new FRowConstraint;
  link->set_function( new LinearFunction( std::move( cp ) ) );
  link->set_lhs( 1 );
  link->set_rhs( INF );
  b->add_static_constraint( * link , "link" );
  owned( b->get_static_constraint_groups() , link );
  b->set_objective( new FRealObjective( b , new LinearFunction() ) );
  };
 Comp.clear();
 for( int k = 0 ; k < 2 ; ++k ) {
  auto b = new OwnBlock( root );
  root->add_nested_Block( b );
  Comp.push_back( b );
  std::vector< ColVariable * > x;
  for( int h = 0 ; h < 2 ; ++h ) {
   auto g = new OwnBlock( b );
   b->add_nested_Block( g );
   auto xi = new ColVariable;
   xi->set_type( ColVariable::kBinary );
   g->add_static_variable( * xi , "x" );
   owned( g->get_static_variable_groups() , xi );
   g->set_objective( new FRealObjective( g , new LinearFunction(
		      LinearFunction::v_coeff_pair{ { xi , c[ 2 * k + h ] } } ) ) );
   x.push_back( xi );
   grand.push_back( g );
   }
  row( b , x );
  top.push_back( x.front() );
  }
 row( root , top );

 auto c0 = Configuration::deserialize( "BSPar-overlap.txt" );
 auto bsc = dynamic_cast< BlockSolverConfig * >( c0 );
 if( ! bsc ) {
  delete c0;
  delete root;
  throw( std::invalid_argument( "BSPar-overlap.txt does not hold a "
				"BlockSolverConfig" ) );
  }
 bsc->apply( root );
 bsc->clear();

 const auto & solvers = root->get_registered_solvers();
 if( solvers.size() != 2 ) {
  bsc->apply( root );
  delete bsc;
  delete root;
  throw( std::invalid_argument( "BSPar-overlap.txt does not register two "
				"LagrangianDualSolver" ) );
  }
 const std::vector< Solver * > lds( solvers.begin() , solvers.end() );

 // the one with intRecursive computes in another thread while the first
 // holds the C_i, the fathers of its components
 bool ended = false;
 std::future< void > second;
 GateCDASolver::Inside = [ & ] ( void ) {
  second = std::async( std::launch::async , [ & ] ( void ) {
   Held = & grand;
   compute( lds[ 1 ] , "the recursive one, in another thread" ); } );
  ended = ( second.wait_for( std::chrono::seconds( 2 ) ) ==
	    std::future_status::ready );
  };
 compute( lds[ 0 ] , "the first, overlapping" );
 second.get();
 check( ! ended , "the recursive one has computed while the first held the "
	"fathers of its components" );
 with_fathers( root , "after both, overlapping" );
 for( std::size_t j = 0 ; j < grand.size() ; ++j )
  check( grand[ j ]->get_f_Block() == Comp[ j / 2 ] , "after both, "
	 "overlapping: a C_ij is not the son of C_i" );

 try {
  bsc->apply( root );  // detaches and deletes the Solver
  }
 catch( const std::exception & e ) {
  check( false , std::string( "detaching the overlapping Solver throws " ) +
	 e.what() );
  }

 delete bsc;
 delete root;
 Comp.clear();
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 try {
  test();
  test_overlap();
  }
 catch( const std::exception & e ) {
  std::cout << "FAILED: exception " << e.what() << std::endl;
  ++failures;
  }

 if( failures )
  std::cout << failures << " checks failed" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------- End File test_concurrent_compute.cpp -----------------*/
/*--------------------------------------------------------------------------*/
