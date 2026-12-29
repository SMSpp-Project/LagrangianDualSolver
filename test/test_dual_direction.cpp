/*--------------------------------------------------------------------------*/
/*---------------------- File test_dual_direction.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks get_dual_direction() of LagrangianDualSolver, which writes in the
 * Block a proof that it is empty. The Block is the linear program
 *
 *     min \sum_k c_k x_k + 100 s
 *         \sum_k x_k + s >= D                 (relaxed)
 *         x_0 + x_1 <= 1.5                    (relaxed)
 *         0 <= x_k <= 1 , k = 0 .. 3          (one component each)
 *         0 <= s <= S                         (another, not always there)
 *
 * with c = ( 1 , 2 , 3 , 4 ), or the maximization of the opposite, which
 * without s is empty if and only if D > 3.5. Then, with multipliers y and
 * z >= 0 of the relaxed rows the Lagrangian function with the costs at 0 is
 *
 *     L( y , z ) = y D - 1.5 z - 2 max{ 0 , y - z } - 2 y ,
 *
 * which is positive only if the Block is empty, and only for some ( y , z ).
 * Each LagrangianDualSolver of BSPar-dir.txt is called on a Block of its own:
 *
 * - with D = 4 and with D = 3.501, also where the inner Solver stops at the
 *   limit on the iterations before the bound says that the Block is empty,
 *   compute() returns kInfeasible, the value of the direction is positive and
 *   is L( y , z ) at the multipliers written in the relaxed rows, and also
 *   what the duals of all the rows sum up to;
 *
 * - with D = 3.4 compute() does not return kInfeasible, and there is no dual
 *   direction; nor with D = 3.5 and 5 iterations, where a multiplier z a bit
 *   smaller than y makes L( y , z ) positive within the accuracy of Gurobi;
 *
 * - with D = 4 and S infinite neither, the component of s being unbounded
 *   with the costs at 0;
 *
 * - with D = 3.501 and S = 0 the Block is empty, but the component of s
 *   refuses to have no cost, as a ThermalUnitBlock with a reference schedule
 *   does: compute() returns kInfeasible only if the bound says so, and there
 *   is no value of the direction;
 *
 * - then D changes, from a value where the Block is empty to one where it is
 *   not, and compute() gives the optimal value: no trace is left of the
 *   costs at 0, nor of the value of the direction.
 *
 * Last, with D = 3.4, intPushCostToOwner == 0 and a cost in a sub-Block of the
 * component of x_0, which stays when the others are 0, compute() does not
 * return kInfeasible, wherever it stops.
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <cmath>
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

#include "LinearFunction.h"

#include "OneVarConstraint.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

static const std::vector< double > C = { 1 , 2 , 3 , 4 };
static constexpr double P = 1.5;

/*--------------------------------------------------------------------------*/
/// an AbstractBlock that deletes its Objective, which an AbstractBlock does
/// not do with one given to it by set_objective() [see Block::set_objective()]

class OwnBlock : public AbstractBlock
{
 public:
 explicit OwnBlock( Block * father = nullptr ) : AbstractBlock( father ) { }
 ~OwnBlock() override {
  const auto obj = get_objective();
  reset_objective();
  delete obj;
  }

 bool refuses = false;  ///< whether a cost of 0 is refused

 void add_Modification( sp_Mod mod , ChnlName chnl = 0 ) override {
  if( refuses ) {
   const auto of = static_cast< FRealObjective * >( get_objective() );
   const auto lf = static_cast< LinearFunction * >( of->get_function() );
   if( lf->get_coefficient( 0 ) == 0 ) {
    lf->modify_coefficient( 0 , cost , eNoMod );
    throw( std::invalid_argument( "OwnBlock: the cost cannot be 0" ) );
    }
   }
  AbstractBlock::add_Modification( mod , chnl );
  }

 double cost = 0;  ///< the cost that is put back
 };

/*--------------------------------------------------------------------------*/
/// tells the Block whose groups are groups that the storage c of the last of
/// them is its own, which it then deletes [see
/// BaseGroup::set_storage_deleter()]

template< class C >
static void owned( const Vec_Group & groups , C * c )
{
 groups.back()->set_storage_deleter( [ c ]( void ) { delete c; } );
 }

/*--------------------------------------------------------------------------*/
/// the Block, the bounds x_k <= 1 and the relaxed rows

struct Problem
{
 AbstractBlock * root;
 std::vector< BoxConstraint * > caps;
 FRowConstraint * demand;
 FRowConstraint * pair;
 };

/*--------------------------------------------------------------------------*/

static FRowConstraint * add_row( AbstractBlock * b , const char * name ,
				 LinearFunction::v_coeff_pair && lhs ,
				 double lo , double up )
{
 auto row = new FRowConstraint;
 row->set_function( new LinearFunction( std::move( lhs ) ) );
 row->set_lhs( lo );
 row->set_rhs( up );
 b->add_static_constraint( *row , name );
 owned( b->get_static_constraint_groups() , row );
 return( row );
 }

/*--------------------------------------------------------------------------*/

/// s is there if S >= 0, and refuses to have no cost if S == 0

static Problem make_problem( double D , bool max , double S )
{
 Problem pb;
 pb.root = new OwnBlock;
 const auto sense = max ? Objective::eMax : Objective::eMin;
 LinearFunction::v_coeff_pair demand;
 LinearFunction::v_coeff_pair pair;

 for( std::size_t k = 0 ; k < C.size() + ( S >= 0 ) ; ++k ) {
  auto b = new OwnBlock( pb.root );
  pb.root->add_nested_Block( b );

  auto x = new ColVariable;
  x->set_type( ColVariable::kContinuous );
  x->is_positive( true , eNoMod );
  b->add_static_variable( *x , ( "x" + std::to_string( k ) ).c_str() );
  owned( b->get_static_variable_groups() , x );

  const double u = k < C.size() ? 1 : S;
  if( u < Inf< double >() ) {
   auto cap = new BoxConstraint( b , x , 0 , u );
   b->add_static_constraint( *cap , ( "cap" + std::to_string( k ) ).c_str() );
   owned( b->get_static_constraint_groups() , cap );
   pb.caps.push_back( cap );
   }

  b->cost = ( max ? -1 : 1 ) * ( k < C.size() ? C[ k ] : 100 );
  auto of = new FRealObjective( b ,
				new LinearFunction( { { x , b->cost } } ) );
  of->set_sense( sense );
  b->set_objective( of );
  b->refuses = ( u == 0 );

  demand.push_back( { x , 1.0 } );
  if( k < 2 )
   pair.push_back( { x , 1.0 } );
  }

 pb.demand =
   add_row( pb.root , "demand" , std::move( demand ) , D , Inf< double >() );
 pb.pair = add_row( pb.root , "pair" , std::move( pair ) , -Inf< double >() ,
		    P );

 auto of = new FRealObjective( pb.root , new LinearFunction() );
 of->set_sense( sense );
 pb.root->set_objective( of );

 return( pb );
 }

/*--------------------------------------------------------------------------*/
/// solves the problem and checks the direction, returns the failures

static int check( CDASolver * solver , const Problem & pb , double D ,
		  double S ,
		  const std::string & name )
{
 int failures = 0;
 auto fail = [ & ]( const std::string & what ) {
  std::cout << name << ": " << what << std::endl;
  ++failures;
  };

 const int status = solver->compute();
 bool empty = ( D > 3.5 ) && ( S <= 0 );
 if( S == 0 )
  empty = ( solver->get_int_par( Solver::intMaxIter ) > 10 );
 if( ( status == Solver::kInfeasible ) != empty )
  fail( "compute() returned " + std::to_string( status ) );
 if( solver->has_dual_direction() != empty )
  fail( "has_dual_direction() is wrong" );
 if( failures || ( ! empty ) )
  return( failures );

 solver->get_dual_direction();
 if( solver->has_dual_direction_value() != ( S < 0 ) )
  fail( "has_dual_direction_value() is wrong" );
 if( failures || ( S == 0 ) )
  return( failures );
 const double value = solver->get_dual_direction_value();

 // the multiplier of a >= row and that of a <= one have opposite signs
 double y = pb.demand->get_dual();
 double z = -pb.pair->get_dual();
 double sum = y * D - z * P;
 for( auto cap : pb.caps )
  sum += cap->get_dual();
 if( y < 0 ) {
  y = -y;
  z = -z;
  sum = -sum;
  }
 if( ( z < 0 ) || ( std::abs( std::max( y , z ) - 1 ) > 1e-12 ) )
  fail( "the multipliers are " + std::to_string( y ) + " and " +
	std::to_string( z ) );

 // the value is out of the bounds of Gurobi, which Gurobi 14.0 gives 2.4e-9
 // above L at D = 3.501
 const double L = y * D - P * z - 2 * std::max( 0.0 , y - z ) - 2 * y;
 if( ( value <= 0 ) || ( std::abs( value - L ) > 1e-7 ) )
  fail( "the value is " + std::to_string( value ) + " and not " +
	std::to_string( L ) );
 if( std::abs( value - sum ) > 1e-5 )  // within the tolerance of the duals
  fail( "the value is " + std::to_string( value ) + " and the duals sum to " +
	std::to_string( sum ) );

 return( failures );
 }

/*--------------------------------------------------------------------------*/
/// gives a Block to the h-th Solver of BSPar-dir.txt, and checks it
/** Returns the failures, -1 if there is no h-th Solver. */

static int run( std::size_t h , bool max )
{
 int failures = 0;
 for( const auto & [ D , S ] :
      std::vector< std::pair< double , double > >{ { 4 , -1 } ,
						  { 3.501 , -1 } ,
						  { 3.4 , -1 } ,
						  { 3.5 , -1 } ,
						  { 4 , Inf< double >() } ,
						  { 3.501 , 0 } } ) {
  auto bsc = dynamic_cast< BlockSolverConfig * >(
    Configuration::deserialize( "BSPar-dir.txt" ) );
  if( ! bsc ) {
   std::cout << "BSPar-dir.txt does not hold a BlockSolverConfig" << std::endl;
   return( 1 );
   }

  auto pb = make_problem( D , max , S );
  bsc->apply( pb.root );
  bsc->clear();
  const auto & slvs = pb.root->get_registered_solvers();
  if( h >= slvs.size() )
   failures = -1;
  else {
   const auto solver =
     static_cast< CDASolver * >( *std::next( slvs.begin() , h ) );
   if( D == 3.5 )
    solver->set_par( Solver::intMaxIter , 5 );
   const std::string name = "Solver " + std::to_string( h ) +
			    ( max ? ", max" : ", min" ) +
			    ", D = " + std::to_string( D ) +
			    ( S < 0 ? "" : ", S = " + std::to_string( S ) );
   failures += check( solver , pb , D , S , name );

   // x = ( 1 , 0.5 , 1 , 0.5 ), if it is let go to the optimum
   pb.demand->set_lhs( 3 );
   auto go = dynamic_cast< ComputeConfig * >(
     Configuration::deserialize( "LDCfg-go.txt" ) );
   solver->set_ComputeConfig( go );
   delete go;
   const int status = solver->compute();
   const double v = max ? -solver->get_ub() : solver->get_lb();
   if( ( status != Solver::kOK ) || ( std::abs( v - 7 ) > 1e-5 ) ) {
    std::cout << name << ": then compute() returned " << status
	      << " with value " << v << " and not 7" << std::endl;
    ++failures;
    }
   if( solver->has_dual_direction_value() ) {
    std::cout << name << ": the value of the direction is still there"
	      << std::endl;
    ++failures;
    }
   }

  bsc->apply( pb.root );
  delete bsc;
  delete pb.root;
  if( failures < 0 )
   break;
  }

 return( failures );
 }

/*--------------------------------------------------------------------------*/
/// a cost in a sub-Block of a component is not a proof, returns the failures

static int run_sub_cost( bool max )
{
 int failures = 0;
 for( int it = 1 ; it <= 10 ; ++it ) {
  auto bsc = dynamic_cast< BlockSolverConfig * >(
    Configuration::deserialize( "BSPar-dir.txt" ) );
  if( ! bsc ) {
   std::cout << "BSPar-dir.txt does not hold a BlockSolverConfig" << std::endl;
   return( 1 );
   }

  auto pb = make_problem( 3.4 , max , -1 );
  auto father =
    static_cast< AbstractBlock * >( pb.root->get_nested_Blocks().front() );
  auto b = new OwnBlock( father );
  father->add_nested_Block( b );
  auto w = new ColVariable;
  b->add_static_variable( *w , "w" );
  owned( b->get_static_variable_groups() , w );
  auto box = new BoxConstraint( b , w , 1 , 2 );
  b->add_static_constraint( *box , "box" );
  owned( b->get_static_constraint_groups() , box );
  auto of = new FRealObjective(
    b , new LinearFunction( { { w , max ? -10.0 : 10.0 } } ) );
  of->set_sense( max ? Objective::eMax : Objective::eMin );
  b->set_objective( of );

  bsc->apply( pb.root );
  bsc->clear();
  const auto solver = pb.root->get_registered_solvers().front();
  solver->set_par( solver->int_par_str2idx( "intPushCostToOwner" ) , 0 );
  solver->set_par( Solver::intMaxIter , it );
  if( solver->compute() == Solver::kInfeasible ) {
   std::cout << "cost in a sub-Block" << ( max ? ", max" : ", min" )
	     << ": kInfeasible after " << it << " iterations" << std::endl;
   ++failures;
   }

  bsc->apply( pb.root );
  delete bsc;
  delete pb.root;
  }

 return( failures );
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

 int failures = 0;
 for( std::size_t h = 0 ; ; ++h ) {
  const int f = run( h , false );
  if( f < 0 )
   break;
  failures += f + run( h , true );
  }

 failures += run_sub_cost( false ) + run_sub_cost( true );

 if( failures )
  std::cout << failures << " checks failed" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------- End File test_dual_direction.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
