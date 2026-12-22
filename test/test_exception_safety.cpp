/*--------------------------------------------------------------------------*/
/*-------------------- File test_exception_safety.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that an exception crossing LagrangianDualSolver::compute() leaves
 * the Block, the sub-Block and the LagrangianDualSolver as they were, with
 * the sub-Block themselves as components (int_LDSlv_iBCopy 0). The Block is
 *
 *     R    the row x_0 + x_1 + x_2 >= 2
 *     |- C0    x_0 binary , cost 1
 *     |- C1    x_1 binary , cost 2
 *     `- C2    x_2 binary , cost 3
 *
 * to which BSPar-trip.txt attaches a GRBMILPSolver and a
 * LagrangianDualSolver, which gives each C_i a GRBMILPSolver, that solves
 * it, and a TripwireSolver, that throws a std::bad_alloc on the first
 * Modification it receives once armed: the first one is that of the
 * Lagrangian costs, which the LagBFunction writes with the sub-Block
 * locked. After the exception the cost of each x_i has to be the one it
 * had, the MILPSolver has to solve R again (it locks R, hence the C_i), the
 * LagrangianDualSolver has to solve its Lagrangian Dual (it locks its
 * mutex), and detaching it must not throw.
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
#include <new>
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
/*------------------------- CLASS TripwireSolver ---------------------------*/
/*--------------------------------------------------------------------------*/
/// a Solver that solves nothing and throws on a Modification once armed

class TripwireSolver : public Solver
{
 public:

 /// how many Modification, from now on, make the next one throw
 static int armed;

 int compute( bool changedvars = true ) override { return( kOK ); }

 void get_var_solution( Configuration * solc = nullptr ) override {}

 void add_Modification( sp_Mod & mod ) override {
  if( armed > 0 ) {
   --armed;
   throw( std::bad_alloc() );
   }
  }

 SMSpp_insert_in_factory_h;

 };  // end( class( TripwireSolver ) )

int TripwireSolver::armed = 0;

SMSpp_insert_in_factory_cpp_0( TripwireSolver );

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
 std::vector< LinearFunction * > cost;
 for( int i = 0 ; i < 3 ; ++i ) {
  auto b = new AbstractBlock( root );
  root->add_nested_Block( b );
  auto xi = new ColVariable;
  xi->set_type( ColVariable::kBinary );
  b->add_static_variable( * xi , "x" );
  auto lf = new LinearFunction(
			   LinearFunction::v_coeff_pair{ { xi , c[ i ] } } );
  b->set_objective( new FRealObjective( b , lf ) );
  x.push_back( xi );
  cost.push_back( lf );
  }

 auto link = new FRowConstraint;
 link->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
		    { x[ 0 ] , 1.0 } , { x[ 1 ] , 1.0 } , { x[ 2 ] , 1.0 } } ) );
 link->set_lhs( 2 );
 link->set_rhs( INF );
 root->add_static_constraint( * link , "link" );
 root->set_objective( new FRealObjective( root , new LinearFunction() ) );

 auto c0 = Configuration::deserialize( "BSPar-trip.txt" );
 auto bsc = dynamic_cast< BlockSolverConfig * >( c0 );
 if( ! bsc ) {
  delete c0;
  delete root;
  throw( std::invalid_argument( "BSPar-trip.txt does not hold a "
				"BlockSolverConfig" ) );
  }
 bsc->apply( root );
 bsc->clear();

 const auto & solvers = root->get_registered_solvers();
 if( ( solvers.size() != 2 ) ||
     ( ! dynamic_cast< LagrangianDualSolver * >( solvers.back() ) ) ) {
  bsc->apply( root );
  delete bsc;
  delete root;
  throw( std::invalid_argument( "BSPar-trip.txt does not register a "
				"MILPSolver and a LagrangianDualSolver" ) );
  }
 auto milp = solvers.front();
 auto lds = solvers.back();

 int status = milp->compute();
 check( ( status == Solver::kOK ) &&
	( std::abs( milp->get_ub() - opt ) < 1e-6 ) ,
	"the first solve of the MILPSolver gives " +
	std::to_string( milp->get_ub() ) + ", status " +
	std::to_string( status ) );

 // the exception comes while the LagBFunction writes the Lagrangian costs
 TripwireSolver::armed = 1;
 bool thrown = false;
 try {
  lds->compute();
  }
 catch( const std::bad_alloc & ) {
  thrown = true;
  }
 check( thrown , "the LagrangianDualSolver does not pass on the exception" );
 TripwireSolver::armed = 0;

 for( int i = 0 ; i < 3 ; ++i )
  check( cost[ i ]->get_coefficient( 0 ) == c[ i ] , "after the exception "
	 "the cost of x_" + std::to_string( i ) + " is " +
	 std::to_string( cost[ i ]->get_coefficient( 0 ) ) );

 try {
  status = milp->compute();
  check( ( status == Solver::kOK ) &&
	 ( std::abs( milp->get_ub() - opt ) < 1e-6 ) ,
	 "the MILPSolver after the exception gives " +
	 std::to_string( milp->get_ub() ) + ", status " +
	 std::to_string( status ) );
  }
 catch( const std::exception & e ) {
  check( false , std::string( "the MILPSolver after the exception throws " )
	 + e.what() );
  }

 try {
  status = lds->compute();
  check( ( status >= Solver::kOK ) && ( status < Solver::kError ) &&
	 ( std::abs( lds->get_lb() - opt ) < 1e-6 ) ,
	 "the LagrangianDualSolver after the exception gives " +
	 std::to_string( lds->get_lb() ) + ", status " +
	 std::to_string( status ) );
  }
 catch( const std::exception & e ) {
  check( false , std::string( "the LagrangianDualSolver after the "
			      "exception throws " ) + e.what() );
  }

 try {
  bsc->apply( root );  // detaches and deletes the Solver
  }
 catch( const std::exception & e ) {
  check( false , std::string( "detaching the Solver throws " ) + e.what() );
  }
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
/*-------------------- End File test_exception_safety.cpp ------------------*/
/*--------------------------------------------------------------------------*/
