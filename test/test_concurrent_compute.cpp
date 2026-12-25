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
 * second owning R and lending it its identity, in which case the second
 * cannot wait, since the inner Solver of the first could no longer lock the
 * C_i: its compute() has to throw, touching nothing.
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

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 if( ! ok ) {
  ++failures;
  std::cout << "FAILED: " << what << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
/// whether each C_i is the son of a LagBFunction of the Lagrangian Dual \p ld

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
  for( auto c : Comp )
   if( c == ib )
    ++sons;
  }
 return( sons == Comp.size() );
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

 auto root = new AbstractBlock;
 std::vector< ColVariable * > x;
 for( int i = 0 ; i < 3 ; ++i ) {
  auto b = new AbstractBlock( root );
  root->add_nested_Block( b );
  auto xi = new ColVariable;
  xi->set_type( ColVariable::kBinary );
  b->add_static_variable( * xi , "x" );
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

 // the caller of the second owns R, and the second cannot wait
 bool thrown = false;
 GateCDASolver::Inside = [ & ] ( void ) {
  std::async( std::launch::async , [ & ] ( void ) {
   int owner = 0;
   if( ! root->lock( & owner ) ) {
    check( false , "R cannot be locked by the caller of the second" );
    return;
    }
   lds[ 1 ]->set_id( & owner );
   try {
    lds[ 1 ]->compute();
    }
   catch( const std::runtime_error & ) {
    thrown = true;
    }
   catch( const std::exception & e ) {
    check( false , std::string( "the second, its caller owning R, throws " )
	   + e.what() );
    }
   lds[ 1 ]->set_id();
   root->unlock( & owner );
   } ).get();
  };
 compute( lds[ 0 ] , "the first, with the caller of the second owning R" );
 check( thrown , "the second, its caller owning R, does not throw" );
 with_fathers( root , "after the second has thrown" );
 compute( lds[ 1 ] , "the second, after it has thrown" );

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

int main( void )
{
 try {
  test();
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
