/*--------------------------------------------------------------------------*/
/*---------------------- File test_primal_stages.cpp -----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks the improvement of the incumbent (strImproveBSC) and the restricted
 * problem of RINS (strRINSBSC, intRINSFreq) of PrimalProximalHeur on small
 * random instances of the Generalized Assignment Problem, written as
 *
 *     R    the rows sum_i x_ij = 1 of each job j, relaxed
 *     |- A_0    x_0j binary , sum_j a_0j x_0j <= b_0 , cost sum_j c_0j x_0j
 *     |- ...
 *     `- A_m-1  the same for agent m - 1
 *
 * to which BSPar-stage.txt attaches a GRBMILPSolver, which gives the
 * optimum, and six PrimalProximalHeur, whose Lagrangian Dual is solved for
 * real: one with the parameters of PPHCfg-sol.txt, one with strRINSBSC but
 * intRINSFreq 0, which has to give the same solution, and four with
 * PPHCfg-weak.txt, whose primal recovery stops at the first feasible
 * solution: by itself, with strImproveBSC, whose Solver (a GRBMILPSolver on
 * the whole Block) has to give the optimum at the first compute() and does
 * not run at a second one, where the incumbent does not improve, with
 * RINS at every compute(), which has to give a solution no worse than the
 * weak one, and with strImproveBSC and intImproveAfter 1, which has to give
 * the weak solution at the first compute() and the optimum at the second.
 * Each solution has to be a feasible assignment worth what the Solver
 * says.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>
#include <cstdint>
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
// a random integer in [ lo , hi ], the same on every platform

static std::uint64_t f_seed = 1;

static int rnd( int lo , int hi )
{
 f_seed = f_seed * 6364136223846793005ULL + 1442695040888963407ULL;
 return( lo + int( ( f_seed >> 33 ) % std::uint64_t( hi - lo + 1 ) ) );
 }

/*--------------------------------------------------------------------------*/
// the instance, of type D: resources in [ 1 , 100 ], costs 111 minus the
// resource plus [ -10 , 10 ], capacities 80% of the resource of the jobs
// over the number of agents

struct Instance {
 int m , n;
 std::vector< double > c , a , b;
 std::vector< std::vector< ColVariable * > > x;  // x[ i ][ j ]
 };

static AbstractBlock * build( Instance & in )
{
 in.c.resize( in.m * in.n );
 in.a.resize( in.m * in.n );
 in.b.assign( in.m , 0 );
 for( int k = 0 ; k < in.m * in.n ; ++k ) {
  in.a[ k ] = rnd( 1 , 100 );
  in.c[ k ] = 111 - in.a[ k ] + rnd( -10 , 10 );
  in.b[ k / in.n ] += in.a[ k ];
  }
 for( auto & bi : in.b )
  bi = std::floor( 0.8 * bi / in.m );

 auto root = new OwnBlock;
 in.x.assign( in.m , {} );
 for( int i = 0 ; i < in.m ; ++i ) {
  auto blk = new OwnBlock( root );
  root->add_nested_Block( blk );
  auto xi = new std::vector< ColVariable >( in.n );
  LinearFunction::v_coeff_pair cost , load;
  for( int j = 0 ; j < in.n ; ++j ) {
   auto xij = & ( *xi )[ j ];
   xij->set_type( ColVariable::kBinary );
   in.x[ i ].push_back( xij );
   cost.push_back( { xij , in.c[ i * in.n + j ] } );
   load.push_back( { xij , in.a[ i * in.n + j ] } );
   }
  blk->add_static_variable( *xi , "x" );
  owned( blk->get_static_variable_groups() , xi );
  auto cap = new FRowConstraint;
  cap->set_function( new LinearFunction( std::move( load ) ) );
  cap->set_lhs( - INF );
  cap->set_rhs( in.b[ i ] );
  blk->add_static_constraint( * cap , "capacity" );
  owned( blk->get_static_constraint_groups() , cap );
  auto of = new FRealObjective( blk , new LinearFunction( std::move( cost )
							  ) );
  of->set_sense( Objective::eMin );
  blk->set_objective( of );
  }

 auto assign = new std::vector< FRowConstraint >( in.n );
 for( int j = 0 ; j < in.n ; ++j ) {
  LinearFunction::v_coeff_pair sum;
  for( int i = 0 ; i < in.m ; ++i )
   sum.push_back( { in.x[ i ][ j ] , 1.0 } );
  ( *assign )[ j ].set_function( new LinearFunction( std::move( sum ) ) );
  ( *assign )[ j ].set_both( 1 );
  }
 root->add_static_constraint( * assign , "assign" );
 owned( root->get_static_constraint_groups() , assign );

 auto of = new FRealObjective( root , new LinearFunction() );
 of->set_sense( Objective::eMin );
 root->set_objective( of );
 return( root );
 }

/*--------------------------------------------------------------------------*/
// the assignment the Variable hold, if it is a feasible one worth value

static bool feasible( const Instance & in , double value ,
		      std::vector< double > & sol )
{
 sol.clear();
 double cost = 0;
 std::vector< double > load( in.m , 0 );
 for( int j = 0 ; j < in.n ; ++j ) {
  double sum = 0;
  for( int i = 0 ; i < in.m ; ++i ) {
   const double v = in.x[ i ][ j ]->get_value();
   if( std::abs( v - std::round( v ) ) > 1e-6 )
    return( false );
   sol.push_back( v );
   sum += v;
   cost += in.c[ i * in.n + j ] * v;
   load[ i ] += in.a[ i * in.n + j ] * v;
   }
  if( std::abs( sum - 1 ) > 1e-6 )
   return( false );
  }
 for( int i = 0 ; i < in.m ; ++i )
  if( load[ i ] > in.b[ i ] + 1e-6 )
   return( false );
 return( std::abs( cost - value ) <= 1e-6 * std::max( 1.0 , cost ) );
 }

/*--------------------------------------------------------------------------*/
// computes s and checks that it ends well with a feasible assignment, whose
// value it returns and whose Variable it leaves in sol

static double run( Solver * s , const Instance & in ,
		   const std::string & what , std::vector< double > & sol )
{
 const int status = s->compute();
 const bool ok = ( status >= Solver::kOK ) &&
                 ( ( status < Solver::kError ) ||
		   ( status == Solver::kLowPrecision ) ) &&
                 s->has_var_solution();
 check( ok , what + ": status " + std::to_string( status ) );
 if( ! ok )
  return( INF );
 s->get_var_solution();
 const double value = s->get_ub();
 check( feasible( in , value , sol ) , what + ": no feasible assignment "
	"worth " + std::to_string( value ) );
 return( value );
 }

/*--------------------------------------------------------------------------*/

static void test( int m , int n )
{
 const std::string tag = "d" + std::to_string( m ) + "x" + std::to_string( n );
 Instance in{ m , n };
 auto root = build( in );

 auto c0 = Configuration::deserialize( "BSPar-stage.txt" );
 auto bsc = dynamic_cast< BlockSolverConfig * >( c0 );
 if( ! bsc ) {
  delete c0;
  delete root;
  throw( std::invalid_argument( "BSPar-stage.txt does not hold a "
				"BlockSolverConfig" ) );
  }
 bsc->apply( root );
 bsc->clear();

 const std::vector< Solver * > s( root->get_registered_solvers().begin() ,
				  root->get_registered_solvers().end() );
 if( s.size() != 7 ) {
  bsc->apply( root );
  delete bsc;
  delete root;
  throw( std::invalid_argument( "BSPar-stage.txt does not register seven "
				"Solver" ) );
  }

 std::vector< double > sopt , sdef , soff , sweak , simp , srins , slate;
 const double opt = run( s[ 0 ] , in , tag + " MILPSolver" , sopt );
 const double def = run( s[ 1 ] , in , tag + " default" , sdef );
 const double off = run( s[ 2 ] , in , tag + " RINS off" , soff );
 const double weak = run( s[ 3 ] , in , tag + " weak" , sweak );
 const double imp = run( s[ 4 ] , in , tag + " improvement" , simp );
 const double rins = run( s[ 5 ] , in , tag + " RINS" , srins );

 check( ( off == def ) && ( soff == sdef ) , tag + ": RINS off gives " +
	std::to_string( off ) + ", the default " + std::to_string( def ) );
 check( std::abs( imp - opt ) <= 1e-6 , tag + ": the improvement gives " +
	std::to_string( imp ) + ", the optimum is " + std::to_string( opt ) );
 check( ( rins <= weak + 1e-6 ) && ( rins >= opt - 1e-6 ) , tag +
	": RINS gives " + std::to_string( rins ) + ", the weak one " +
	std::to_string( weak ) + ", the optimum " + std::to_string( opt ) );

 // again, with nothing changed: the incumbent has not improved, and the
 // improvement does not run, so that what is found is whatever the weak
 // heuristic finds, which has to be feasible all the same
 const double imp2 = run( s[ 4 ] , in , tag + " improvement again" , simp );
 check( imp2 >= opt - 1e-6 , tag + ": the improvement gives " +
	std::to_string( imp2 ) + " at the second call" );
 const double rins2 = run( s[ 5 ] , in , tag + " RINS again" , srins );
 check( rins2 >= opt - 1e-6 , tag + ": RINS gives " + std::to_string( rins2 )
	+ " at the second call" );

 // the improvement from the second compute() on: at the first one the
 // weak heuristic alone, at the second the optimum
 const double late = run( s[ 6 ] , in , tag + " late improvement" , slate );
 check( ( late == weak ) && ( slate == sweak ) , tag + ": the late "
	"improvement gives " + std::to_string( late ) + " at the first call, "
	"the weak one " + std::to_string( weak ) );
 const double late2 = run( s[ 6 ] , in , tag + " late improvement again" ,
			   slate );
 check( std::abs( late2 - opt ) <= 1e-6 , tag + ": the late improvement "
	"gives " + std::to_string( late2 ) + " at the second call, the "
	"optimum is " + std::to_string( opt ) );

 std::cout << tag << ": optimum " << opt << ", default " << def
	   << ", weak " << weak << ", improvement " << imp << " and then "
	   << imp2 << ", RINS " << rins << " and then " << rins2
	   << ", late improvement " << late << " and then " << late2
	   << std::endl;

 bsc->apply( root );
 delete bsc;
 delete root;
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 try {
  for( const auto & [ m , n ] : { std::pair< int , int >{ 3 , 12 } ,
				  { 5 , 25 } , { 8 , 40 } , { 10 , 50 } } )
   test( m , n );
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
/*-------------------- End File test_primal_stages.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
