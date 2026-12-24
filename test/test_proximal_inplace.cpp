/*--------------------------------------------------------------------------*/
/*-------------------- File test_proximal_inplace.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that a PrimalProximalHeur working on the sub-Block themselves
 * (int_LDSlv_iBCopy 0) leaves the Block as it found it, for itself and for
 * the other Solver attached to it. The Block is
 *
 *     R    the row x_0 + x_1 + x_2 >= 2 (<= 2 when maximizing)
 *     |- C0    x_0 binary , cost 1
 *     |- C1    x_1 binary , cost 2
 *     `- C2    x_2 binary , cost 3
 *
 * to which BSPar-prox.txt attaches a GRBMILPSolver and a PrimalProximalHeur
 * whose Lagrangian Dual, that of the row, is solved for real. The
 * MILPSolver solves R, the PrimalProximalHeur runs, whose proximal term is
 * written over the Lagrangian costs in the Objective of each C_i, and the
 * MILPSolver solves R again: its optimum, 3 (5 when maximizing), has to be
 * the same, and the cost of each x_i has to be the one it had.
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

#include "LinearFunction.h"

#include "PrimalProximalHeur.h"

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

static void test( bool max )
{
 const std::string what = max ? "max" : "min";
 const double c[] = { 1 , 2 , 3 };
 const double opt = max ? 5 : 3;

 auto root = new AbstractBlock;
 std::vector< ColVariable * > x;
 std::vector< LinearFunction * > cost;
 for( int i = 0 ; i < 3 ; ++i ) {
  auto b = new AbstractBlock( root );
  root->add_nested_Block( b );
  auto xi = new ColVariable;
  xi->set_type( ColVariable::kBinary );
  b->add_static_variable( * xi , "x" );
  auto lf = new LinearFunction(
			   LinearFunction::v_coeff_pair{ { xi , c[ i ] } } );
  auto of = new FRealObjective( b , lf );
  of->set_sense( max ? Objective::eMax : Objective::eMin );
  b->set_objective( of );
  x.push_back( xi );
  cost.push_back( lf );
  }

 auto link = new FRowConstraint;
 link->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
		    { x[ 0 ] , 1.0 } , { x[ 1 ] , 1.0 } , { x[ 2 ] , 1.0 } } ) );
 link->set_lhs( max ? - INF : 2 );
 link->set_rhs( max ? 2 : INF );
 root->add_static_constraint( * link , "link" );

 auto of = new FRealObjective( root , new LinearFunction() );
 of->set_sense( max ? Objective::eMax : Objective::eMin );
 root->set_objective( of );

 auto c0 = Configuration::deserialize( "BSPar-prox.txt" );
 auto bsc = dynamic_cast< BlockSolverConfig * >( c0 );
 if( ! bsc ) {
  delete c0;
  delete root;
  throw( std::invalid_argument( "BSPar-prox.txt does not hold a "
				"BlockSolverConfig" ) );
  }
 bsc->apply( root );
 bsc->clear();

 const auto & solvers = root->get_registered_solvers();
 if( ( solvers.size() != 2 ) ||
     ( ! dynamic_cast< PrimalProximalHeur * >( solvers.back() ) ) ) {
  bsc->apply( root );
  delete bsc;
  delete root;
  throw( std::invalid_argument( "BSPar-prox.txt does not register a "
				"MILPSolver and a PrimalProximalHeur" ) );
  }
 auto milp = solvers.front();
 auto pph = solvers.back();

 const auto value = [ & ]( void ) {
  return( max ? milp->get_lb() : milp->get_ub() );
  };

 int status = milp->compute();
 check( ( status == Solver::kOK ) && ( std::abs( value() - opt ) < 1e-6 ) ,
	what + ": the first solve of the MILPSolver gives " +
	std::to_string( value() ) + ", status " + std::to_string( status ) );

 status = pph->compute();
 check( ( status >= Solver::kOK ) && ( ( status < Solver::kError ) ||
				     ( status == Solver::kLowPrecision ) ) ,
	what + ": the PrimalProximalHeur ends with status " +
	std::to_string( status ) );

 for( int i = 0 ; i < 3 ; ++i )
  check( cost[ i ]->get_coefficient( 0 ) == c[ i ] , what + ": the cost "
	 "of x_" + std::to_string( i ) + " is " +
	 std::to_string( cost[ i ]->get_coefficient( 0 ) ) );

 status = milp->compute();
 check( ( status == Solver::kOK ) && ( std::abs( value() - opt ) < 1e-6 ) ,
	what + ": the MILPSolver after the PrimalProximalHeur gives " +
	std::to_string( value() ) + ", status " + std::to_string( status ) );

 bsc->apply( root );
 delete bsc;
 delete root;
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

 try {
  for( bool max : { false , true } )
   test( max );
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
/*-------------------- End File test_proximal_inplace.cpp ------------------*/
/*--------------------------------------------------------------------------*/
