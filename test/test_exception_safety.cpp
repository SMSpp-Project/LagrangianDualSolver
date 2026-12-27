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
 * Then a PrimalProximalHeur, of BSPar-lock.txt, has to give back the lock
 * of its queue of Modification when processing them issues Modification
 * that come back to it, or throws [see test_pph()]: a later Modification
 * and compute() have to end.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <functional>
#include <future>
#include <iostream>
#include <new>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LagrangianDualSolver.h"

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
 owned( root->get_static_constraint_groups() , link );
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
/// runs \p f in a thread of its own; if it is not over within a minute the
/// Solver is spinning on its own lock, and the tester ends there

static void in_time( const std::function< void( void ) > & f ,
		     const std::string & what )
{
 std::promise< void > done;
 auto over = done.get_future();
 std::thread t( [ & ]( void ) {
   try {
    f();
    done.set_value();
    }
   catch( ... ) {
    done.set_exception( std::current_exception() );
    }
   } );

 if( over.wait_for( std::chrono::seconds( 60 ) ) !=
     std::future_status::ready ) {
  std::cout << "FAILED: " << what << " does not end" << std::endl;
  std::_Exit( 1 );
  }
 t.join();
 over.get();  // passes on the exception of f, if any
 }

/*--------------------------------------------------------------------------*/
/// an AbstractBlock whose R3 Block, the copy of the sub-Block, is a mirror

class MirroredBlock : public OwnBlock
{
 public:

 explicit MirroredBlock( Block * father ) : OwnBlock( father ) {}

 Block * get_R3_Block( Configuration * r3bc = nullptr ,
		       Block * base = nullptr ,
		       Block * father = nullptr ) override {
  auto m = new AbstractBlock( father );
  m->mirror( this );
  return( m );
  }
 };

/*--------------------------------------------------------------------------*/
/** The PrimalProximalHeur of BSPar-lock.txt on
 *
 *     R    the row x_0 + x_1 + x_2 >= 2
 *     |- C0    x_0 , y_0 binary , y_0 <= x_0 , cost x_0
 *     |- C1    x_1 , y_1 binary , y_1 <= x_1 , cost 2 x_1
 *     `- C2    x_2 , y_2 binary , y_2 <= x_2 , cost 3 x_2
 *
 * whose C_i are MirroredBlock, copied by the Lagrangian Dual, penalizes
 * the y_i too, which are only in the Constraint, adding them to the
 * Objective of the C_i. Once y_0 is taken out of it, the next compute()
 * adds it back while it processes its Modification, and the Modification
 * of that comes back to the PrimalProximalHeur: this has to end. Then the
 * TripwireSolver attached to R after it throws on that Modification: the
 * exception has to come out of compute(), and a later Modification and
 * compute() have to end. */

static void test_pph( void )
{
 const double c[] = { 1 , 2 , 3 };

 auto root = new OwnBlock;
 std::vector< ColVariable * > x;
 std::vector< ColVariable * > y;
 std::vector< LinearFunction * > cost;
 for( int i = 0 ; i < 3 ; ++i ) {
  auto b = new MirroredBlock( root );
  root->add_nested_Block( b );
  auto xi = new ColVariable;
  xi->set_type( ColVariable::kBinary );
  b->add_static_variable( * xi , "x" );
  owned( b->get_static_variable_groups() , xi );
  auto yi = new ColVariable;
  yi->set_type( ColVariable::kBinary );
  b->add_static_variable( * yi , "y" );
  owned( b->get_static_variable_groups() , yi );
  auto yx = new FRowConstraint;
  yx->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
				     { yi , 1.0 } , { xi , -1.0 } } ) );
  yx->set_lhs( - INF );
  yx->set_rhs( 0 );
  b->add_static_constraint( * yx , "yx" );
  owned( b->get_static_constraint_groups() , yx );
  auto lf = new LinearFunction(
			   LinearFunction::v_coeff_pair{ { xi , c[ i ] } } );
  b->set_objective( new FRealObjective( b , lf ) );
  x.push_back( xi );
  y.push_back( yi );
  cost.push_back( lf );
  }

 auto link = new FRowConstraint;
 link->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
	      { x[ 0 ] , 1.0 } , { x[ 1 ] , 1.0 } , { x[ 2 ] , 1.0 } } ) );
 link->set_lhs( 2 );
 link->set_rhs( INF );
 root->add_static_constraint( * link , "link" );
 owned( root->get_static_constraint_groups() , link );
 root->set_objective( new FRealObjective( root , new LinearFunction() ) );

 const auto read = []( const std::string & file ) {
  auto c0 = Configuration::deserialize( file );
  auto bsc = dynamic_cast< BlockSolverConfig * >( c0 );
  if( ! bsc ) {
   delete c0;
   throw( std::invalid_argument( file + " does not hold a "
				 "BlockSolverConfig" ) );
   }
  return( bsc );
  };

 auto bsc = read( "BSPar-lock.txt" );
 bsc->apply( root );
 bsc->clear();

 const auto & solvers = root->get_registered_solvers();
 auto pph = solvers.empty() ? nullptr :
	     dynamic_cast< PrimalProximalHeur * >( solvers.front() );
 check( pph , "BSPar-lock.txt does not register a PrimalProximalHeur" );

 // takes y_0 out of the Objective of C0, telling the PrimalProximalHeur
 const auto drop_y0 = [ & ]( void ) {
  const auto i = cost[ 0 ]->is_active( y[ 0 ] );
  check( i < cost[ 0 ]->get_num_active_var() , "the PrimalProximalHeur "
	 "has not put y_0 in the Objective of C0" );
  if( i < cost[ 0 ]->get_num_active_var() )
   cost[ 0 ]->remove_variable( i , eModBlck );
  };

 if( pph ) {
  const auto computed = [ & ]( const std::string & what ) {
   int status = Solver::kError;
   in_time( [ & ]( void ) { status = pph->compute(); } , what );
   const bool ok = ( status >= Solver::kOK ) &&
		   ( ( status < Solver::kError ) ||
		     ( status == Solver::kLowPrecision ) );
   check( ok , what + " ends with status " + std::to_string( status ) );
   };

  computed( "the first compute() of the PrimalProximalHeur" );

  drop_y0();
  computed( "the compute() that puts y_0 back" );

  drop_y0();
  TripwireSolver::armed = 1;
  bool thrown = false;
  try {
   in_time( [ & ]( void ) { pph->compute(); } ,
	    "the compute() whose Modification throws" );
   }
  catch( const std::bad_alloc & ) {
   thrown = true;
   }
  check( thrown , "the PrimalProximalHeur does not pass on the exception" );
  TripwireSolver::armed = 0;

  in_time( [ & ]( void ) { cost[ 1 ]->modify_coefficient( 0 , 4 ); } ,
	   "a Modification after the exception" );
  computed( "the compute() after the exception" );
  }

 bsc->apply( root );  // detaches and deletes the Solver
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
  test_pph();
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
