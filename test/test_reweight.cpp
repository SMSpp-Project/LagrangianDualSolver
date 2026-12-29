/*--------------------------------------------------------------------------*/
/*------------------------- File test_reweight.cpp -------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks a LagrangianDualSolver solved again after the weights of a Block
 * of one of its components have changed [see Block::set_weight()]. The
 * Block is the linear program
 *
 *     Q( w ) = min \sum_k w_k c_k x_k
 *              \sum_k w_k x_k >= D            (relaxed)
 *              0 <= x_k <= u_k , k = 0 .. 3   (one component each)
 *
 * with c = ( 1 , 2 , 3 , 4 ), u = ( 1 , 1 , 1 , 1 ) and D = 2.5, i.e.,
 * w_k copies of item k, whose value is that of the greedy filling of D
 * with the cheapest copies. Each component is a Block whose sub-Block
 * holds x_k, its row and its Objective, and w_k is the product of the
 * weights of the two. The weight of the component Block changes the weight
 * of all the Objective of the component by the same ratio, that of the
 * sub-Block only that of one of them: in both cases the constants of the
 * linearizations kept by each component [see LagBFunction] have to follow
 * the weights, else the BundleSolver, which by default keeps its bundle
 * from a call to the next one, ends with a wrong bound. For each case the
 * Lagrangian Dual is solved, the weights are changed and it is solved
 * again; the bound has to be Q( w ), which is also checked against a
 * Lagrangian Dual solved from scratch with the new weights.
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
#include <iostream>
#include <numeric>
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

static const std::vector< double > C = { 1 , 2 , 3 , 4 };
static const std::vector< double > U = { 1 , 1 , 1 , 1 };
static constexpr double D = 2.5;

static const std::string File = "BSPar-sol.txt";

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
/// the Block, the components and the sub-Block that hold the x_k

struct Problem {
 AbstractBlock * root = nullptr;
 std::vector< AbstractBlock * > comp;
 std::vector< AbstractBlock * > item;
 };

/*--------------------------------------------------------------------------*/

static Problem make_problem( void )
{
 Problem pb;
 pb.root = new OwnBlock;
 LinearFunction::v_coeff_pair link;

 for( std::size_t k = 0 ; k < C.size() ; ++k ) {
  auto b = new OwnBlock( pb.root );
  pb.root->add_nested_Block( b );
  auto e = new OwnBlock( b );
  b->add_nested_Block( e );

  auto x = new ColVariable;
  x->set_type( ColVariable::kContinuous );
  x->is_positive( true , eNoMod );
  e->add_static_variable( * x , ( "x" + std::to_string( k ) ).c_str() );
  owned( e->get_static_variable_groups() , x );

  auto cap = new FRowConstraint;
  cap->set_function( new LinearFunction(
                        LinearFunction::v_coeff_pair{ { x , 1.0 } } ) );
  cap->set_lhs( - Inf< double >() );
  cap->set_rhs( U[ k ] );
  e->add_static_constraint( * cap , ( "cap" + std::to_string( k ) ).c_str()
                            );
  owned( e->get_static_constraint_groups() , cap );

  auto of = new FRealObjective( e , new LinearFunction(
                        LinearFunction::v_coeff_pair{ { x , C[ k ] } } ) );
  of->set_sense( Objective::eMin );
  e->set_objective( of );

  auto bof = new FRealObjective( b , new LinearFunction() );
  bof->set_sense( Objective::eMin );
  b->set_objective( bof );

  pb.comp.push_back( b );
  pb.item.push_back( e );
  link.push_back( { x , 1.0 } );
  }

 auto row = new FRowConstraint;
 row->set_function( new LinearFunction( std::move( link ) ) );
 row->set_lhs( D );
 row->set_rhs( Inf< double >() );
 pb.root->add_static_constraint( * row , "demand" );
 owned( pb.root->get_static_constraint_groups() , row );

 auto of = new FRealObjective( pb.root , new LinearFunction() );
 of->set_sense( Objective::eMin );
 pb.root->set_objective( of );

 return( pb );
 }

/*--------------------------------------------------------------------------*/
/// Q( w ): D filled with the cheapest copies, C being sorted

static double value( const std::vector< double > & w )
{
 double left = D , q = 0;
 for( std::size_t k = 0 ; k < C.size() ; ++k ) {
  const double x = std::min( left , w[ k ] * U[ k ] );
  q += C[ k ] * x;
  left -= x;
  }
 return( q );
 }

/*--------------------------------------------------------------------------*/
/// solves, returning the number of failures

static int check( CDASolver * solver , double q , const std::string & what )
{
 const int status = solver->compute();
 if( ( status != Solver::kOK ) ||
     ( std::abs( solver->get_lb() - q ) > 1e-6 * std::max( 1.0 ,
                                                           std::abs( q ) ) )
     ) {
  std::cout << what << ": status " << status << ", bound "
            << solver->get_lb() << ", Q = " << q << std::endl;
  return( 1 );
  }
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/// weight k of the component (inner == false) or of its sub-Block

static int check_weight( double k , bool inner )
{
 const std::string what = std::string( inner ? "sub-Block" : "component" )
                          + " weight " + std::to_string( k );
 int failures = 0;
 std::vector< double > w( C.size() , 1 );

 auto bsc = dynamic_cast< BlockSolverConfig * >(
                                     Configuration::deserialize( File ) );
 if( ! bsc ) {
  std::cout << File << " does not hold a BlockSolverConfig" << std::endl;
  return( 1 );
  }

 // solved, the weight changed, solved again
 auto pb = make_problem();
 bsc->apply( pb.root );
 auto solver = static_cast< CDASolver * >(
                                pb.root->get_registered_solvers().front() );
 failures += check( solver , value( w ) , what + ", first solve" );

 w[ 0 ] = k;
 if( inner )
  pb.item[ 0 ]->set_weight( k );
 else
  pb.comp[ 0 ]->set_weight( k );
 failures += check( solver , value( w ) , what + ", warm solve" );

 // and with the weight given before the first solve
 auto cold = make_problem();
 if( inner )
  cold.item[ 0 ]->set_weight( k );
 else
  cold.comp[ 0 ]->set_weight( k );
 bsc->apply( cold.root );
 auto csolver = static_cast< CDASolver * >(
                              cold.root->get_registered_solvers().front() );
 failures += check( csolver , value( w ) , what + ", cold solve" );

 bsc->clear();
 bsc->apply( pb.root );
 bsc->apply( cold.root );
 delete bsc;
 delete pb.root;
 delete cold.root;
 return( failures );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 // the master problem and the components are Gurobi's [see BSPar-sol.txt]
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing to do"
            << std::endl;
  return( 77 );
  }

 int failures = 0;
 for( const double k : { 2.0 , 0.5 , 3.0 } )
  for( const bool inner : { false , true } )
   failures += check_weight( k , inner );

 if( failures )
  std::cout << failures << " checks failed" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ End File test_reweight.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
