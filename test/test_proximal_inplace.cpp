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
 * to which BSPar-prox.txt attaches a GRBMILPSolver, a PrimalProximalHeur
 * and a LagrangianDualSolver, both on the sub-Block themselves and both
 * solving for real the Lagrangian Dual of the row, whose optimum is that of
 * R since the continuous relaxation of R has integer vertices. The
 * MILPSolver solves R, the PrimalProximalHeur runs, whose proximal term is
 * written over the Lagrangian costs in the Objective of each C_i, and the
 * MILPSolver solves R again: its optimum, 3 (5 when maximizing), has to be
 * the same, and the cost of each x_i has to be the one it had.
 *
 * Then the cost of x_0 becomes 4 and the PrimalProximalHeur, the
 * LagrangianDualSolver and the MILPSolver solve again, in this order: the
 * cost of x_0 has to stay 4, which the PrimalProximalHeur has to read again
 * before writing its proximal term over it and taking it off, and the
 * bound of the LagrangianDualSolver and the optimum of the MILPSolver have
 * to be 5 (7 when maximizing), the optimum with the new cost.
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

static void test( bool max )
{
 const std::string what = max ? "max" : "min";
 const double c[] = { 1 , 2 , 3 };
 const double opt = max ? 5 : 3;

 auto root = new OwnBlock;
 std::vector< ColVariable * > x;
 std::vector< LinearFunction * > cost;
 for( int i = 0 ; i < 3 ; ++i ) {
  auto b = new OwnBlock( root );
  root->add_nested_Block( b );
  auto xi = new ColVariable;
  xi->set_type( ColVariable::kBinary );
  b->add_static_variable( * xi , "x" );
  owned( b->get_static_variable_groups() , xi );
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
 owned( root->get_static_constraint_groups() , link );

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

 const auto & reg = root->get_registered_solvers();
 const std::vector< Solver * > solvers( reg.begin() , reg.end() );
 if( ( solvers.size() != 3 ) ||
     ( ! dynamic_cast< PrimalProximalHeur * >( solvers[ 1 ] ) ) ||
     ( ! dynamic_cast< LagrangianDualSolver * >( solvers[ 2 ] ) ) ||
     dynamic_cast< PrimalProximalHeur * >( solvers[ 2 ] ) ) {
  bsc->apply( root );
  delete bsc;
  delete root;
  throw( std::invalid_argument( "BSPar-prox.txt does not register a "
				"MILPSolver, a PrimalProximalHeur and a "
				"LagrangianDualSolver" ) );
  }
 auto milp = solvers[ 0 ];
 auto pph = solvers[ 1 ];
 auto lds = solvers[ 2 ];

 const auto value = [ & ]( void ) {
  return( max ? milp->get_lb() : milp->get_ub() );
  };

 // the bound of the LagrangianDualSolver
 const auto bound = [ & ]( void ) {
  return( max ? lds->get_ub() : lds->get_lb() );
  };

 const auto ended = [ & ]( int st ) {
  return( ( st >= Solver::kOK ) && ( ( st < Solver::kError ) ||
				     ( st == Solver::kLowPrecision ) ) );
  };

 int status = milp->compute();
 check( ( status == Solver::kOK ) && ( std::abs( value() - opt ) < 1e-6 ) ,
	what + ": the first solve of the MILPSolver gives " +
	std::to_string( value() ) + ", status " + std::to_string( status ) );

 status = pph->compute();
 check( ended( status ) , what + ": the PrimalProximalHeur ends with "
	"status " + std::to_string( status ) );

 for( int i = 0 ; i < 3 ; ++i )
  check( cost[ i ]->get_coefficient( 0 ) == c[ i ] , what + ": the cost "
	 "of x_" + std::to_string( i ) + " is " +
	 std::to_string( cost[ i ]->get_coefficient( 0 ) ) );

 status = milp->compute();
 check( ( status == Solver::kOK ) && ( std::abs( value() - opt ) < 1e-6 ) ,
	what + ": the MILPSolver after the PrimalProximalHeur gives " +
	std::to_string( value() ) + ", status " + std::to_string( status ) );

 status = lds->compute();
 check( ended( status ) && ( std::abs( bound() - opt ) < 1e-6 ) ,
	what + ": the LagrangianDualSolver gives " +
	std::to_string( bound() ) + ", status " + std::to_string( status ) );

 // the cost of x_0 changes between two compute() of the PrimalProximalHeur,
 // which is registered before the LagrangianDualSolver
 const double newc = 4;
 const double opt0 = max ? 7 : 5;
 cost[ 0 ]->modify_coefficient( 0 , newc );

 status = pph->compute();
 check( ended( status ) , what + ": the PrimalProximalHeur after the "
	"change of the cost ends with status " + std::to_string( status ) );

 check( cost[ 0 ]->get_coefficient( 0 ) == newc , what + ": after the "
	"PrimalProximalHeur the cost of x_0 is " +
	std::to_string( cost[ 0 ]->get_coefficient( 0 ) ) );

 status = lds->compute();
 check( ended( status ) && ( std::abs( bound() - opt0 ) < 1e-6 ) ,
	what + ": the LagrangianDualSolver after the change of the cost "
	"gives " + std::to_string( bound() ) + ", status " +
	std::to_string( status ) );

 status = milp->compute();
 check( ( status == Solver::kOK ) && ( std::abs( value() - opt0 ) < 1e-6 ) ,
	what + ": the MILPSolver after the change of the cost gives " +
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
