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
 * to which BSPar-share.txt attaches two LagrangianDualSolver: the first
 * gives each C_i a GRBMILPSolver and a TripwireSolver, which throws on any
 * Modification it receives while armed, the second a GRBMILPSolver. They
 * compute three times each, in turn, the TripwireSolver being armed while
 * the second computes, so that the second fails if the Solver of the first
 * receive the Modification of its Lagrangian costs; after each compute()
 * the C_i must have the Solver of the one that has just computed, and only
 * them. Then the first is made to fail while it registers its Solver again
 * (the TripwireSolver throws in set_Block(), after taking the Block, as a
 * Solver that fails to load it), and computes again: its TripwireSolver
 * must then be loaded, not left half-loaded. After detaching, the C_i must
 * have no Solver.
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
/// a Solver that solves nothing and throws on a Modification while armed

class TripwireSolver : public Solver
{
 public:

 /// how many Modification, from now on, make the next one throw
 static int armed;

 /// how many loads, from now on, make the next one throw
 static int armed_load;

 /// whether the Block was loaded after set_Block() took it
 bool loaded = false;

 void set_Block( Block * block ) override {
  const bool same = block && ( block == f_Block );
  Solver::set_Block( block );  // takes the Block, as a real Solver does
  if( same )
   return;
  loaded = false;
  if( block && ( armed_load > 0 ) ) {
   --armed_load;
   throw( std::bad_alloc() );  // ... and then fails to load it
   }
  loaded = ( block != nullptr );
  }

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
int TripwireSolver::armed_load = 0;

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
 std::vector< Block * > comp;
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
  comp.push_back( b );
  }

 auto link = new FRowConstraint;
 link->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
		    { x[ 0 ] , 1.0 } , { x[ 1 ] , 1.0 } , { x[ 2 ] , 1.0 } } ) );
 link->set_lhs( 2 );
 link->set_rhs( INF );
 root->add_static_constraint( * link , "link" );
 owned( root->get_static_constraint_groups() , link );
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
   // the Solver of the first must hear nothing while the second computes
   TripwireSolver::armed = ( k == 1 ) ? 1000000 : 0;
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
   TripwireSolver::armed = 0;

   // only the inner Solver of the one that has just computed are there:
   // two of the first, one of the second
   const std::size_t own = ( k == 0 ) ? 2 : 1;
   for( int i = 0 ; i < 3 ; ++i )
    check( comp[ i ]->get_registered_solvers().size() == own , what +
	   ": C" + std::to_string( i ) + " has " +
	   std::to_string( comp[ i ]->get_registered_solvers().size() ) +
	   " Solver" );
   }

 // the first registers its Solver again, failing on one of them
 TripwireSolver::armed_load = 1;
 bool thrown = false;
 try {
  lds[ 0 ]->compute();
  }
 catch( const std::bad_alloc & ) {
  thrown = true;
  }
 TripwireSolver::armed_load = 0;
 check( thrown , "a failed reload does not reach the caller" );

 try {
  const int status = lds[ 0 ]->compute();
  check( ( status >= Solver::kOK ) && ( status < Solver::kError ) &&
	 ( std::abs( lds[ 0 ]->get_lb() - opt ) < 1e-6 ) ,
	 "after a failed reload LagrangianDualSolver 0 gives " +
	 std::to_string( lds[ 0 ]->get_lb() ) + ", status " +
	 std::to_string( status ) );
  }
 catch( const std::exception & e ) {
  check( false , std::string( "after a failed reload LagrangianDualSolver 0 "
			      "throws " ) + e.what() );
  }
 for( int i = 0 ; i < 3 ; ++i ) {
  const auto & rs = comp[ i ]->get_registered_solvers();
  check( rs.size() == 2 , "after a failed reload C" + std::to_string( i ) +
	 " has " + std::to_string( rs.size() ) + " Solver" );
  for( auto sl : rs )
   if( auto t = dynamic_cast< TripwireSolver * >( sl ) )
    check( t->loaded , "after a failed reload the TripwireSolver of C" +
	   std::to_string( i ) + " is half-loaded" );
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
/*------------------- End File test_shared_components.cpp ------------------*/
/*--------------------------------------------------------------------------*/
