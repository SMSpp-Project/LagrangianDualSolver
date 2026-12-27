/*--------------------------------------------------------------------------*/
/*---------------------- File test_delta_cutoff.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks intDeltaCutOff of LagrangianDualRelaxationSolver, which fences a
 * node with no solve when the bound of its last solve, changed by what the
 * change of the Objective since then can change it, is beyond the cutoff.
 * The Block is
 *
 *     R    the row x_0 + x_1 >= 1 (<= 1 when maximizing), relaxed
 *     |- C0    x_0 binary , cost 1
 *     `- C1    x_1 binary , cost 2
 *
 * whose Lagrangian Dual is solved for real by one of the two Solver of
 * BSPar-delta.txt, the first with intDeltaCutOff 1 and the second with the
 * default 0, at the node that a LagrangianChange of its own leads to (the
 * bound x_0 <= 1, which changes nothing), each case on a Block of its own
 * and with one Solver at a time. After a first solve, whose bound z is
 * recorded, the Block is changed and the cutoff is set, as a
 * Branch-and-Bound does, before the node is solved again:
 *
 * - the constant term of the Objective of C0 increased by 10 (decreased by
 *   10 when maximizing), with the cutoff at 5 (-5): the first Solver fences
 *   the node with no solve, its bound being z + 10 (z - 10) and with no
 *   solution, while the second solves it, giving a bound no better than
 *   that;
 *
 * - the cost of x_0 from 1 to 0.5 (that of x_1 from 2 to 2.5 when
 *   maximizing), which leaves z - 0.5 (z + 0.5) on the box, the optimum,
 *   with the cutoff at 0.75 (2.25): neither Solver fences the node;
 *
 * - x_0 (x_1 when maximizing) fixed to 0 before the first solve and unfixed
 *   after it, a change of the region, with the cutoff at 1.5: z is 2 (1),
 *   and the node, whose optimum is now 1 (2), is fenced by neither Solver,
 *   which a bound kept across the change would do;
 *
 * - as the previous case, but x_0 (x_1) is unfixed by another thread while
 *   the Solver is held in its apply() of a LagrangianChange that is no
 *   branching, a change of the region issued by another thread while the
 *   Solver changes the Block itself: the node is fenced by neither Solver;
 *
 * - as the previous case, but x_0 (x_1) is unfixed by another thread into
 *   a channel of the Block, which the Solver closes in its apply(): the
 *   node is fenced by neither Solver;
 *
 * - as the third case, for the first Solver only, but x_0 (x_1) is
 *   unfixed while its intDeltaCutOff is 0, and it is 1 again before the
 *   node is solved again: the node is not fenced;
 *
 * - the side of R from 1 to 2, before the first solve and after it, with
 *   no cutoff: the bound is 3, the optimum of the changed problem (both
 *   variables at 1), and not that of the side the Lagrangian Dual was
 *   built with.
 *
 * Each case is run on a minimization and on a maximization problem; the
 * value of intDeltaCutOff that each Solver reads back is checked, and so is
 * that a value other than 0 and 1 is refused. Last, get_Solution() after
 * the first solve, on a minimization problem, has to leave the Block owned
 * by the Solver if it was, and to throw std::runtime_error, leaving the
 * Block to its owner, if another entity of the same thread owns it.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
#include <future>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LagrangianDualRelaxationSolver.h"

#include "LinearFunction.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using LDRS = LagrangianDualRelaxationSolver;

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
/// whether a is b up to the relative tolerance tol

static bool near( double a , double b , double tol )
{
 return( std::abs( a - b ) <= tol * std::max( 1.0 , std::abs( b ) ) );
 }

/*--------------------------------------------------------------------------*/
/// whether the status of compute() gives a bound of the node

static bool usable( int status )
{
 return( ( status >= Solver::kOK ) &&
	 ( ( status < Solver::kError ) || ( status == Solver::kLowPrecision ) ) );
 }

/*--------------------------------------------------------------------------*/
/// the Block, the Solver of BSPar-delta.txt registered to it, and the node
/// of each of them

struct Run {
 AbstractBlock * root = nullptr;
 std::vector< ColVariable * > x;        ///< x_0 , x_1
 std::vector< LinearFunction * > cost;  ///< the Objective of C0 , C1
 FRowConstraint * link = nullptr;       ///< R
 BlockSolverConfig * bsc = nullptr;     ///< clear()-ed, to unregister them
 std::vector< LDRS * > solver;
 std::vector< std::unique_ptr< LagrangianChange > > node;
 bool max = false;
 };

/*--------------------------------------------------------------------------*/

static void start( Run & r , bool max )
{
 r.max = max;
 r.root = new OwnBlock;
 const double c[] = { 1 , 2 };
 for( int i = 0 ; i < 2 ; ++i ) {
  auto b = new OwnBlock( r.root );
  r.root->add_nested_Block( b );
  auto x = new ColVariable;
  x->set_type( ColVariable::kBinary );
  b->add_static_variable( * x , "x" );
  owned( b->get_static_variable_groups() , x );
  auto lf = new LinearFunction(
			    LinearFunction::v_coeff_pair{ { x , c[ i ] } } );
  auto of = new FRealObjective( b , lf );
  of->set_sense( max ? Objective::eMax : Objective::eMin );
  b->set_objective( of );
  r.x.push_back( x );
  r.cost.push_back( lf );
  }

 auto link = new FRowConstraint;
 link->set_function( new LinearFunction( LinearFunction::v_coeff_pair{
				 { r.x[ 0 ] , 1.0 } , { r.x[ 1 ] , 1.0 } } ) );
 link->set_lhs( max ? - INF : 1 );
 link->set_rhs( max ? 1 : INF );
 r.root->add_static_constraint( * link , "link" );
 owned( r.root->get_static_constraint_groups() , link );
 r.link = link;

 auto of = new FRealObjective( r.root , new LinearFunction() );
 of->set_sense( max ? Objective::eMax : Objective::eMin );
 r.root->set_objective( of );

 auto c0 = Configuration::deserialize( "BSPar-delta.txt" );
 r.bsc = dynamic_cast< BlockSolverConfig * >( c0 );
 if( ! r.bsc ) {
  delete c0;
  throw( std::invalid_argument( "BSPar-delta.txt does not hold a "
				"BlockSolverConfig" ) );
  }
 r.bsc->apply( r.root );
 r.bsc->clear();

 for( auto s : r.root->get_registered_solvers() ) {
  auto ldrs = dynamic_cast< LDRS * >( s );
  if( ! ldrs )
   throw( std::invalid_argument( "BSPar-delta.txt registers a Solver that "
				 "is not a LagrangianDualRelaxationSolver" ) );
  r.solver.push_back( ldrs );
  auto chg = std::make_unique< LagrangianChange >( AbstractChange::eChgUB ,
		  std::vector< double >{ 1 } ,
		  std::vector< AbstractPath >{ AbstractPath( r.x[ 0 ] ,
							     r.root ) } );
  chg->set_center( std::make_shared< const LagrangianChange::Center >() );
  r.node.push_back( std::move( chg ) );
  }
 if( r.solver.size() != 2 )
  throw( std::invalid_argument( "BSPar-delta.txt does not register two "
				"Solver" ) );
 }

/*--------------------------------------------------------------------------*/

static void finish( Run & r )
{
 r.bsc->apply( r.root );
 delete r.bsc;
 delete r.root;
 }

/*--------------------------------------------------------------------------*/
/// solve the node of the k-th Solver with the given cutoff, as a
/// Branch-and-Bound does: the Change that leads to it, the cutoff, compute()

static int solve( Run & r , std::size_t k , double cutoff )
{
 auto s = r.solver[ k ];
 s->apply( r.node[ k ].get() , false );
 s->set_par( r.max ? Solver::dblLwCutOff : Solver::dblUpCutOff , cutoff );
 return( s->compute() );
 }

/*--------------------------------------------------------------------------*/
/// the bound of the node of the k-th Solver, on the side of the relaxation

static double bound( Run & r , std::size_t k )
{
 return( r.max ? r.solver[ k ]->get_ub() : r.solver[ k ]->get_lb() );
 }

/*--------------------------------------------------------------------------*/
/// the first solve of the node of the k-th Solver, whose bound has to be z

static double first_solve( Run & r , std::size_t k , double z ,
			   const std::string & what )
{
 const int status = solve( r , k , r.max ? - INF : INF );
 const double b = bound( r , k );
 check( usable( status ) && near( b , z , 1e-6 ) ,
	what + ": first solve, status " + std::to_string( status ) +
	", bound " + std::to_string( b ) );
 return( b );
 }

/*--------------------------------------------------------------------------*/
/// the name of a case, with the sense and the Solver

static std::string name( const char * c , bool max , std::size_t k )
{
 return( std::string( max ? "max" : "min" ) + ", " + c + ", Solver " +
	 std::to_string( k ) );
 }

/*--------------------------------------------------------------------------*/

static void test_constant( bool max , std::size_t k )
{
 const auto what = name( "constant" , max , k );
 Run r;
 start( r , max );
 const double z = first_solve( r , k , max ? 2 : 1 , what );

 const double dc = max ? -10 : 10;
 r.cost[ 0 ]->set_constant_term( dc );
 const int status = solve( r , k , max ? -5 : 5 );
 const double b = bound( r , k );
 if( k == 0 )  // fenced with no solve
  check( ( status == Solver::kCutOff ) && near( b , z + dc , 1e-12 ) &&
	 ( ! r.solver[ k ]->has_true_var_solution() ) ,
	 what + ": the node is not fenced with no solve, status " +
	 std::to_string( status ) + ", bound " + std::to_string( b ) );
 else          // solved, with a valid bound
  check( usable( status ) &&
	 ( max ? ( b >= z + dc - 1e-6 ) : ( b <= z + dc + 1e-6 ) ) ,
	 what + ": no valid bound, status " + std::to_string( status ) +
	 ", bound " + std::to_string( b ) );

 finish( r );
 }

/*--------------------------------------------------------------------------*/

static void test_cost( bool max , std::size_t k )
{
 const auto what = name( "cost" , max , k );
 Run r;
 start( r , max );
 first_solve( r , k , max ? 2 : 1 , what );

 r.cost[ max ? 1 : 0 ]->modify_coefficient( 0 , max ? 2.5 : 0.5 );
 const int status = solve( r , k , max ? 2.25 : 0.75 );
 const double b = bound( r , k );
 check( ( status != Solver::kCutOff ) && usable( status ) &&
	near( b , max ? 2.5 : 0.5 , 1e-5 ) ,
	what + ": the node is fenced or the bound is wrong, status " +
	std::to_string( status ) + ", bound " + std::to_string( b ) );

 finish( r );
 }

/*--------------------------------------------------------------------------*/

static void test_region( bool max , std::size_t k )
{
 const auto what = name( "region" , max , k );
 Run r;
 start( r , max );
 auto x = r.x[ max ? 1 : 0 ];
 x->set_value( 0 );
 x->is_fixed( true );
 first_solve( r , k , max ? 1 : 2 , what );

 x->is_fixed( false );
 const int status = solve( r , k , 1.5 );
 const double b = bound( r , k );
 check( ( status != Solver::kCutOff ) && usable( status ) &&
	near( b , max ? 2 : 1 , 1e-5 ) ,
	what + ": the node is fenced or the bound is wrong, status " +
	std::to_string( status ) + ", bound " + std::to_string( b ) );

 finish( r );
 }

/*--------------------------------------------------------------------------*/
/// a LagrangianChange that is no branching, which the Solver applies to the
/// Block [see LagrangianDualRelaxationSolver::apply()], and that holds it
/// there until \p go is done, having said so in \p held

class HeldChange : public LagrangianChange {
 public:
 HeldChange( std::promise< void > & held , std::future< void > go )
  : LagrangianChange( AbstractChange::eChgSense , { 0 } , {} ) ,
    f_held( held ) , f_go( std::move( go ) ) {}

 Change * apply( Block * , bool = false , ModParam = eNoBlck ,
		 ModParam = eNoBlck ) override {
  f_held.set_value();
  f_go.wait();
  return( nullptr );
  }

 private:
 std::promise< void > & f_held;
 std::future< void > f_go;
 };

/*--------------------------------------------------------------------------*/
/// as test_region(), but x_0 (x_1) is unfixed by another thread while the
/// Solver applies a Change of its own, after the first solve

static void test_foreign( bool max , std::size_t k )
{
 const auto what = name( "foreign" , max , k );
 Run r;
 start( r , max );
 auto x = r.x[ max ? 1 : 0 ];
 x->set_value( 0 );
 x->is_fixed( true );
 first_solve( r , k , max ? 1 : 2 , what );

 std::promise< void > held , changed;
 HeldChange hold( held , changed.get_future() );
 std::thread other( [ & ]( void ) {
  held.get_future().wait();
  x->is_fixed( false );
  changed.set_value();
  } );
 r.solver[ k ]->apply( & hold , false );
 other.join();

 const int status = solve( r , k , 1.5 );
 const double b = bound( r , k );
 check( ( status != Solver::kCutOff ) && usable( status ) &&
	near( b , max ? 2 : 1 , 1e-5 ) ,
	what + ": the node is fenced or the bound is wrong, status " +
	std::to_string( status ) + ", bound " + std::to_string( b ) );

 finish( r );
 }

/*--------------------------------------------------------------------------*/
/// a LagrangianChange that is no branching and that closes a channel of the
/// Block when the Solver applies it [see HeldChange]

class ClosingChange : public LagrangianChange {
 public:
 ClosingChange( Block * block , Block::ChnlName chnl )
  : LagrangianChange( AbstractChange::eChgSense , { 0 } , {} ) ,
    f_block( block ) , f_chnl( chnl ) {}

 Change * apply( Block * , bool = false , ModParam = eNoBlck ,
		 ModParam = eNoBlck ) override {
  f_block->close_channel( f_chnl );
  return( nullptr );
  }

 private:
 Block * f_block;
 Block::ChnlName f_chnl;
 };

/*--------------------------------------------------------------------------*/
/// as test_region(), but x_0 (x_1) is unfixed by another thread into a
/// channel of the Block that the Solver closes in its apply()

static void test_channel( bool max , std::size_t k )
{
 const auto what = name( "channel" , max , k );
 Run r;
 start( r , max );
 auto x = r.x[ max ? 1 : 0 ];
 x->set_value( 0 );
 x->is_fixed( true );
 first_solve( r , k , max ? 1 : 2 , what );

 const auto chnl = r.root->open_channel();
 std::thread other( [ & ]( void ) {
  x->is_fixed( false , Observer::make_par( eModBlck , chnl ) );
  } );
 other.join();
 ClosingChange close( r.root , chnl );
 r.solver[ k ]->apply( & close , false );

 const int status = solve( r , k , 1.5 );
 const double b = bound( r , k );
 check( ( status != Solver::kCutOff ) && usable( status ) &&
	near( b , max ? 2 : 1 , 1e-5 ) ,
	what + ": the node is fenced or the bound is wrong, status " +
	std::to_string( status ) + ", bound " + std::to_string( b ) );

 finish( r );
 }

/*--------------------------------------------------------------------------*/
/// as test_region(), but x_0 (x_1) is unfixed while intDeltaCutOff of the
/// first Solver is 0, set back to 1 before the node is solved again

static void test_toggle( bool max )
{
 const auto what = name( "toggle" , max , 0 );
 Run r;
 start( r , max );
 auto x = r.x[ max ? 1 : 0 ];
 x->set_value( 0 );
 x->is_fixed( true );
 first_solve( r , 0 , max ? 1 : 2 , what );

 r.solver[ 0 ]->set_par( LDRS::intDeltaCutOff , 0 );
 x->is_fixed( false );
 r.solver[ 0 ]->set_par( LDRS::intDeltaCutOff , 1 );
 const int status = solve( r , 0 , 1.5 );
 const double b = bound( r , 0 );
 check( ( status != Solver::kCutOff ) && usable( status ) &&
	near( b , max ? 2 : 1 , 1e-5 ) ,
	what + ": the node is fenced or the bound is wrong, status " +
	std::to_string( status ) + ", bound " + std::to_string( b ) );

 finish( r );
 }

/*--------------------------------------------------------------------------*/
/// the side of R from 1 to 2, before the first solve or after it: the bound
/// is the optimum 3 of the changed problem

static void test_sides( bool max , std::size_t k , bool before )
{
 const auto what = name( before ? "side before the first solve" :
			 "side after the first solve" , max , k );
 Run r;
 start( r , max );
 if( ! before )
  first_solve( r , k , max ? 2 : 1 , what );

 if( max )
  r.link->set_rhs( 2 );
 else
  r.link->set_lhs( 2 );
 const int status = solve( r , k , max ? - INF : INF );
 const double b = bound( r , k );
 check( usable( status ) && near( b , 3 , 1e-5 ) ,
	what + ": the bound is not that of the changed side, status " +
	std::to_string( status ) + ", bound " + std::to_string( b ) );

 finish( r );
 }

/*--------------------------------------------------------------------------*/
/// get_Solution() after a solve leaves the Block to whoever owns it: to the
/// Solver itself, and to another entity of this thread, which it cannot
/// lock() and which makes it throw std::runtime_error

static void test_lock( std::size_t k )
{
 const auto what = name( "lock" , false , k );
 Run r;
 start( r , false );
 first_solve( r , k , 1 , what );
 auto s = r.solver[ k ];

 if( ! r.root->lock( s->id() ) )
  throw( std::runtime_error( "unable to lock the Block" ) );
 auto sol = s->get_Solution();
 check( sol , what + ": no Solution of a Block that the Solver owns" );
 delete sol;
 check( r.root->is_owned_by( s->id() ) ,
	what + ": get_Solution() unlocks a Block that the Solver owned" );
 r.root->unlock( s->id() );

 int other = 0;
 if( ! r.root->lock( & other ) )
  throw( std::runtime_error( "unable to lock the Block" ) );
 bool refused = false;
 try {
  delete s->get_Solution();
  }
 catch( const std::runtime_error & ) {
  refused = true;
  }
 catch( const std::logic_error & e ) {
  check( false , what + ": get_Solution() unlocks a Block it does not "
	 "own: " + e.what() );
  }
 check( refused , what + ": get_Solution() of a Block it cannot lock does "
	"not throw std::runtime_error" );
 check( r.root->is_owned_by( & other ) ,
	what + ": get_Solution() takes the Block from its owner" );
 if( r.root->is_owned_by( & other ) )
  r.root->unlock( & other );

 finish( r );
 }

/*--------------------------------------------------------------------------*/

static void test_parameter( void )
{
 Run r;
 start( r , false );
 const auto par = LDRS::intDeltaCutOff;
 check( ( r.solver[ 0 ]->get_int_par( par ) == 1 ) &&
	( r.solver[ 1 ]->get_int_par( par ) == 0 ) &&
	( r.solver[ 1 ]->get_dflt_int_par( par ) == 0 ) ,
	"intDeltaCutOff is not read back as set" );
 check( ( r.solver[ 1 ]->int_par_str2idx( "intDeltaCutOff" ) == par ) &&
	( r.solver[ 1 ]->int_par_idx2str( par ) == "intDeltaCutOff" ) ,
	"intDeltaCutOff has not its name" );
 for( int value : { -1 , 2 } ) {
  bool refused = false;
  try {
   r.solver[ 1 ]->set_par( par , value );
   }
  catch( const std::invalid_argument & ) {
   refused = true;
   }
  check( refused , "intDeltaCutOff " + std::to_string( value ) +
	 " is not refused" );
  }
 finish( r );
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
  test_parameter();
  for( bool max : { false , true } ) {
   for( std::size_t k : { 0 , 1 } ) {
    test_constant( max , k );
    test_cost( max , k );
    test_region( max , k );
    test_foreign( max , k );
    test_channel( max , k );
    for( bool before : { true , false } )
     test_sides( max , k , before );
    }
   test_toggle( max );
   }
  for( std::size_t k : { 0 , 1 } )
   test_lock( k );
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
/*---------------------- End File test_delta_cutoff.cpp --------------------*/
/*--------------------------------------------------------------------------*/
