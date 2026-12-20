/*--------------------------------------------------------------------------*/
/*-------------------- File test_shared_components.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that two LagrangianDualSolver attached to the same Block, with
 * the sub-Block themselves as components (int_LDSlv_iBCopy 0), can compute
 * in turn: each gives the bound it gives alone, and while one computes the
 * inner Solver of the other are not registered to the components, so that
 * they do not queue the Modification of the Lagrangian costs. The Block is
 *
 *     R    the row x_0 + x_1 + x_2 >= 2
 *     |- C0    x_0 binary , cost 1
 *     |- C1    x_1 binary , cost 2
 *     `- C2    x_2 binary , cost 3
 *
 * to which BSPar-share.txt attaches two LagrangianDualSolver, each of which
 * gives each C_i a GRBMILPSolver; they compute three times each, in turn,
 * and then are detached.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LagrangianDualSolver.h"

#include "LinearFunction.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

static const double INF = Inf< double >();

static int failures = 0;  // number of failed checks

/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 if( ! ok ) {
  ++failures;
  std::cout << "FAILED: " << what << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/

static void test( void )
{
 const double c[] = { 1 , 2 , 3 };
 const double opt = 3;

 auto root = new AbstractBlock;
 std::vector< ColVariable * > x;
 std::vector< Block * > comp;
 for( int i = 0 ; i < 3 ; ++i ) {
  auto b = new AbstractBlock( root );
  root->add_nested_Block( b );
  auto xi = new ColVariable;
  xi->set_type( ColVariable::kBinary );
  b->add_static_variable( * xi , "x" );
  b->set_objective( new FRealObjective( b , new LinearFunction(
			   LinearFunction::v_coeff_pair{ { xi , c[ i ] } } ) ) );
  x.push_back( xi );
  comp.push_back( b );
  }

 auto link = new FRowConstraint;
 link->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
		    { x[ 0 ] , 1.0 } , { x[ 1 ] , 1.0 } , { x[ 2 ] , 1.0 } } ) );
 link->set_lhs( 2 );
 link->set_rhs( INF );
 root->add_static_constraint( * link , "link" );
 root->set_objective( new FRealObjective( root , new LinearFunction() ) );

 auto c0 = Configuration::deserialize( "BSPar-share.txt" );
 auto bsc = dynamic_cast< BlockSolverConfig * >( c0 );
 if( ! bsc ) {
  delete c0;
  delete root;
  throw( std::invalid_argument( "BSPar-share.txt does not hold a "
				"BlockSolverConfig" ) );
  }
 bsc->apply( root );
 bsc->clear();

 const auto & solvers = root->get_registered_solvers();
 if( solvers.size() != 2 ) {
  bsc->apply( root );
  delete bsc;
  delete root;
  throw( std::invalid_argument( "BSPar-share.txt does not register two "
				"LagrangianDualSolver" ) );
  }
 const std::vector< Solver * > lds( solvers.begin() , solvers.end() );

 for( int round = 0 ; round < 3 ; ++round )
  for( int k = 0 ; k < 2 ; ++k ) {
   const std::string what = "round " + std::to_string( round ) + ", " +
                            "LagrangianDualSolver " + std::to_string( k );
   try {
    const int status = lds[ k ]->compute();
    check( ( status >= Solver::kOK ) && ( status < Solver::kError ) &&
	   ( std::abs( lds[ k ]->get_lb() - opt ) < 1e-6 ) ,
	   what + " gives " + std::to_string( lds[ k ]->get_lb() ) +
	   ", status " + std::to_string( status ) );
    }
   catch( const std::exception & e ) {
    check( false , what + " throws " + e.what() );
    }

   // only the inner Solver of the one that has just computed are there
   for( int i = 0 ; i < 3 ; ++i )
    check( comp[ i ]->get_registered_solvers().size() == 1 , what +
	   ": C" + std::to_string( i ) + " has " +
	   std::to_string( comp[ i ]->get_registered_solvers().size() ) +
	   " Solver" );
   }

 try {
  bsc->apply( root );  // detaches and deletes the Solver
  }
 catch( const std::exception & e ) {
  check( false , std::string( "detaching the Solver throws " ) + e.what() );
  }

 for( int i = 0 ; i < 3 ; ++i )
  check( comp[ i ]->get_registered_solvers().empty() , "after detaching, C" +
	 std::to_string( i ) + " has " +
	 std::to_string( comp[ i ]->get_registered_solvers().size() ) +
	 " Solver" );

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
/*------------------- End File test_shared_components.cpp ------------------*/
/*--------------------------------------------------------------------------*/
