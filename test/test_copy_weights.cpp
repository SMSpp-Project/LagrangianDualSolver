/*--------------------------------------------------------------------------*/
/*---------------------- File test_copy_weights.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that the copies of a Block made by LagrangianDualSolver, with
 * int_LDSlv_iBCopy, and by PrimalProximalHeur, with strRecoveryBCfg, have
 * the weights of the Objective [see Block::set_objective_weight()] of the
 * sub-Block of the copied Block at any depth, which get_R3_Block() does
 * not carry. The Block is
 *
 *     min \sum_k w_k c_k y_k
 *         \sum_k y_k >= D                (relaxed)
 *         0 <= y_k <= x_k , x_k \in { 0 , 1 } , k = 0 .. 2
 *
 * with c = ( 1 , 2 , 4 ), w = ( 2.5 , 1 , 1 ) and D = 1.5: each component
 * holds x_k, which opens the item k at no cost, and the row y_k <= x_k, and
 * its sub-Block holds y_k and its Objective, which has the weight w_k,
 * i.e., the weights are two levels below the root and one below a
 * component. The optimum is 3.25 (y_1 = 1, y_0 = 1 / 2), which is also
 * the bound of the Lagrangian Dual, while without the weights the bound is
 * 2 and the cheapest items are taken in the other order, y_0 = 1 and
 * y_1 = 1 / 2, worth 3.5 (whatever items are open, as long as the first
 * two are). The root and the components give as their copy a mirror [see
 * AbstractBlock::mirror()] whose sub-Block have weight 1, as a Block that
 * builds its copy out of its data has. The weights are not constraints
 * weights, which the UpdateSolver of a copied component refuses [see
 * UpdateSolver]. BSPar-weights.txt attaches a GRBMILPSolver, which gives
 * the optimum, two LagrangianDualSolver, the second of which copies the
 * components, and two PrimalProximalHeur, the second of which solves the
 * primal recovery on a copy of the Block: each copy has to give what the
 * original gives.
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
#include <string>
#include <vector>

#include "AbstractBlock.h"

#include "BlockSolverConfig.h"

#include "CDASolver.h"

#include "FRealObjective.h"

#include "FRowConstraint.h"

#include "LinearFunction.h"

/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

static const std::vector< double > C = { 1 , 2 , 4 };
static const std::vector< double > W = { 2.5 , 1 , 1 };
static constexpr double D = 1.5;
static constexpr double Opt = 3.25;
static constexpr double Bound = 3.25;

static const std::string File = "BSPar-weights.txt";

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

static bool close( double a , double b )
{
 return( std::abs( a - b ) <= 1e-6 * std::max( 1.0 , std::abs( b ) ) );
 }

/*--------------------------------------------------------------------------*/
/// an AbstractBlock whose copy is a mirror with no weight below it

class UnweightedCopyBlock : public AbstractBlock {

 public:

 explicit UnweightedCopyBlock( Block * father = nullptr )
  : AbstractBlock( father ) {}

 Block * get_R3_Block( Configuration * r3bc = nullptr ,
                       Block * base = nullptr ,
                       Block * father = nullptr ) override {
  if( r3bc || base )
   return( AbstractBlock::get_R3_Block( r3bc , base , father ) );
  auto m = new AbstractBlock( father );
  m->mirror( this );
  unweigh( m );
  return( m );
  }

 private:

 static void unweigh( Block * b ) {
  for( auto sb : b->get_nested_Blocks() ) {
   sb->set_weight( 1 , eNoMod );
   unweigh( sb );
   }
  }

 };  // end( class( UnweightedCopyBlock ) )

/*--------------------------------------------------------------------------*/
/// the Block, the x_k and the y_k

static Block * make_problem( std::vector< ColVariable * > & x ,
                             std::vector< ColVariable * > & y )
{
 auto root = new UnweightedCopyBlock;
 LinearFunction::v_coeff_pair link;

 for( std::size_t k = 0 ; k < C.size() ; ++k ) {
  auto b = new UnweightedCopyBlock( root );
  root->add_nested_Block( b );
  auto e = new AbstractBlock( b );
  b->add_nested_Block( e );

  auto xk = new ColVariable;
  xk->set_type( ColVariable::kBinary );
  b->add_static_variable( * xk , ( "x" + std::to_string( k ) ).c_str() );
  x.push_back( xk );

  auto yk = new ColVariable;
  yk->set_type( ColVariable::kContinuous );
  yk->is_positive( true , eNoMod );
  e->add_static_variable( * yk , ( "y" + std::to_string( k ) ).c_str() );
  y.push_back( yk );

  auto of = new FRealObjective( e , new LinearFunction(
                        LinearFunction::v_coeff_pair{ { yk , C[ k ] } } ) );
  of->set_sense( Objective::eMin );
  e->set_objective( of );
  e->set_objective_weight( W[ k ] , eNoMod );

  // y_k <= x_k, in the component
  auto on = new FRowConstraint;
  on->set_function( new LinearFunction(
              LinearFunction::v_coeff_pair{ { yk , 1.0 } , { xk , -1.0 } } ) );
  on->set_lhs( - Inf< double >() );
  on->set_rhs( 0 );
  b->add_static_constraint( * on , ( "on" + std::to_string( k ) ).c_str() );

  // x_k in the Objective of the component, which the proximal term of the
  // PrimalProximalHeur penalizes
  auto bof = new FRealObjective( b , new LinearFunction(
                        LinearFunction::v_coeff_pair{ { xk , 0.0 } } ) );
  bof->set_sense( Objective::eMin );
  b->set_objective( bof );

  link.push_back( { yk , 1.0 } );
  }

 auto row = new FRowConstraint;
 row->set_function( new LinearFunction( std::move( link ) ) );
 row->set_lhs( D );
 row->set_rhs( Inf< double >() );
 root->add_static_constraint( * row , "demand" );

 auto of = new FRealObjective( root , new LinearFunction() );
 of->set_sense( Objective::eMin );
 root->set_objective( of );

 return( root );
 }

/*--------------------------------------------------------------------------*/
/// computes s, returning the solution of the Variable and its value, or
/// a failed check and Inf< double >()

static double run( Solver * s , const std::vector< ColVariable * > & x ,
                   const std::vector< ColVariable * > & y ,
                   const std::string & what , std::vector< double > & sol )
{
 const int status = s->compute();
 const bool ok = ( status >= Solver::kOK ) &&
                 ( ( status < Solver::kError ) ||
                   ( status == Solver::kLowPrecision ) ) &&
                 s->has_var_solution();
 check( ok , what + ": status " + std::to_string( status ) );
 if( ! ok )
  return( Inf< double >() );
 s->get_var_solution();
 sol.clear();
 double cost = 0 , demand = 0;
 for( std::size_t k = 0 ; k < x.size() ; ++k ) {
  if( y[ k ]->get_value() > x[ k ]->get_value() + 1e-6 )
   demand = - Inf< double >();
  sol.push_back( y[ k ]->get_value() );
  cost += W[ k ] * C[ k ] * sol.back();
  demand += sol.back();
  }
 const double value = s->get_ub();
 check( ( demand >= D - 1e-6 ) && close( cost , value ) ,
        what + ": the solution has demand " + std::to_string( demand ) +
        " and cost " + std::to_string( cost ) + ", the value is " +
        std::to_string( value ) );
 return( value );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 // the MILP, the master problems and the components are Gurobi's [see
 // BSPar-weights.txt]
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing to do"
            << std::endl;
  return( 77 );
  }

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                                     Configuration::deserialize( File ) );
 if( ! bsc ) {
  std::cout << File << " does not hold a BlockSolverConfig" << std::endl;
  return( 1 );
  }

 std::vector< ColVariable * > x , y;
 auto root = make_problem( x , y );
 bsc->apply( root );
 const std::vector< Solver * > s( root->get_registered_solvers().begin() ,
                                   root->get_registered_solvers().end() );
 if( s.size() != 5 ) {
  std::cout << File << " attaches " << s.size() << " Solver, not 5"
            << std::endl;
  return( 1 );
  }

 std::vector< double > sol;
 const double opt = run( s[ 0 ] , x , y , "GRBMILPSolver" , sol );
 check( close( opt , Opt ) , "GRBMILPSolver: value " + std::to_string( opt )
        + ", optimum " + std::to_string( Opt ) );

 // the bounds of the Lagrangian Dual, of the components and of their copies
 for( int i : { 1 , 2 } ) {
  const std::string what = i == 1 ? "LagrangianDualSolver"
                                  : "LagrangianDualSolver, copies";
  auto lds = static_cast< CDASolver * >( s[ i ] );
  const int status = lds->compute();
  check( status == Solver::kOK , what + ": status " +
         std::to_string( status ) );
  check( close( lds->get_lb() , Bound ) , what + ": bound " +
         std::to_string( lds->get_lb() ) + ", Q = " +
         std::to_string( Bound ) );
  }

 // the heuristic, its recovery in place and on the copy
 std::vector< double > in_place , copy;
 const double v_in = run( s[ 3 ] , x , y , "PrimalProximalHeur" , in_place );
 const double v_copy = run( s[ 4 ] , x , y , "PrimalProximalHeur, copy" ,
                           copy );
 check( close( v_copy , v_in ) , "PrimalProximalHeur: value on the copy " +
        std::to_string( v_copy ) + ", in place " + std::to_string( v_in ) );
 check( v_in >= Opt - 1e-6 , "PrimalProximalHeur: value " +
        std::to_string( v_in ) + " below the optimum" );

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;

 if( failures )
  std::cout << failures << " checks failed" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_copy_weights.cpp --------------------*/
/*--------------------------------------------------------------------------*/
