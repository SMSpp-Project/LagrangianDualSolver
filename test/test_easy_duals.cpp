/*--------------------------------------------------------------------------*/
/*------------------------ File test_easy_duals.cpp ------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks get_dual_solution() of a LagrangianDualSolver whose inner
 * BundleSolver treats the components as easy, i.e., solves them in its
 * master problem, so that their duals can only be written by the inner
 * Solver [see int_InnerS_WVarSCfg]. The Block is the linear program
 *
 *     Q( u ) = min \sum_k c_k x_k
 *              \sum_k x_k >= D                 (relaxed)
 *              0 <= x_k <= u_k , k = 0 .. 3    (one component each)
 *
 * with c = ( 1 , 2 , 3 , 4 ), u = ( 1 , 1 , 1 , 1 ) and D = 2.5, whose
 * value Q( u ) is that of the greedy filling of D with the cheapest items,
 * and every component is easy (intDoEasy 7, LDCfg-easy.txt):
 *
 * - without int_InnerS_WVarSCfg (BSPar-easy.txt) get_dual_solution() with
 *   nullptr throws std::logic_error, since the duals of the components
 *   would stay with whatever value they had, while with
 *   { relaxed : nullptr } it writes those of the relaxed row alone, which
 *   need nothing of the components;
 *
 * - with int_InnerS_WVarSCfg pointing to GetInnerVarSolConfig.txt
 *   (BSPar-easy-duals.txt) it writes the duals pi_k of the rows x_k <= u_k,
 *   which have to be finite and give a cut get_lb() - \sum_k pi_k ( u'_k -
 *   u_k ) not above Q( u' ) for each u' of a set of capacities, i.e., the
 *   duals of the optimum, as the bound is the optimal value.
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
#include <limits>
#include <map>
#include <stdexcept>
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
/// the Block, its Variable, the rows x_k <= u_k and the relaxed row

struct Problem {
 AbstractBlock * root;
 std::vector< ColVariable * > vars;
 std::vector< FRowConstraint * > caps;
 FRowConstraint * demand;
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

  auto x = new ColVariable;
  x->set_type( ColVariable::kContinuous );
  x->is_positive( true , eNoMod );
  b->add_static_variable( * x , ( "x" + std::to_string( k ) ).c_str() );
  owned( b->get_static_variable_groups() , x );

  auto cap = new FRowConstraint;
  cap->set_function( new LinearFunction(
                        LinearFunction::v_coeff_pair{ { x , 1.0 } } ) );
  cap->set_lhs( - Inf< double >() );
  cap->set_rhs( U[ k ] );
  b->add_static_constraint( * cap , ( "cap" + std::to_string( k ) ).c_str()
                            );
  owned( b->get_static_constraint_groups() , cap );

  auto of = new FRealObjective( b , new LinearFunction(
                        LinearFunction::v_coeff_pair{ { x , C[ k ] } } ) );
  of->set_sense( Objective::eMin );
  b->set_objective( of );

  pb.vars.push_back( x );
  pb.caps.push_back( cap );
  link.push_back( { x , 1.0 } );
  }

 auto row = new FRowConstraint;
 row->set_function( new LinearFunction( std::move( link ) ) );
 row->set_lhs( D );
 row->set_rhs( Inf< double >() );
 pb.root->add_static_constraint( * row , "demand" );
 owned( pb.root->get_static_constraint_groups() , row );
 pb.demand = row;

 auto of = new FRealObjective( pb.root , new LinearFunction() );
 of->set_sense( Objective::eMin );
 pb.root->set_objective( of );

 return( pb );
 }

/*--------------------------------------------------------------------------*/
/// Q( u ): D filled with the cheapest items, C being sorted

static double value( const std::vector< double > & u )
{
 double left = D , q = 0;
 for( std::size_t k = 0 ; k < C.size() ; ++k ) {
  const double x = std::min( left , u[ k ] );
  q += C[ k ] * x;
  left -= x;
  }
 return( left > 1e-12 ? Inf< double >() : q );
 }

/*--------------------------------------------------------------------------*/
/// applies file to a new Block and solves it, nullptr if it fails

static CDASolver * solve( const std::string & file , Problem & pb ,
			  BlockSolverConfig * & bsc )
{
 bsc = dynamic_cast< BlockSolverConfig * >(
                                     Configuration::deserialize( file ) );
 if( ! bsc ) {
  std::cout << file << " does not hold a BlockSolverConfig" << std::endl;
  return( nullptr );
  }

 pb = make_problem();
 bsc->apply( pb.root );
 bsc->clear();  // kept, clear()-ed, for the final cleanup

 auto solver = static_cast< CDASolver * >(
                                pb.root->get_registered_solvers().front() );
 const int status = solver->compute();
 if( status != Solver::kOK ) {
  std::cout << file << ": status " << status << ", not kOK" << std::endl;
  return( nullptr );
  }

 if( std::abs( solver->get_lb() - value( U ) ) > 1e-6 ) {
  std::cout << file << ": bound " << solver->get_lb() << ", not the value "
            << value( U ) << std::endl;
  return( nullptr );
  }

 if( ! solver->has_dual_solution() ) {
  std::cout << file << ": no dual solution" << std::endl;
  return( nullptr );
  }

 return( solver );
 }

/*--------------------------------------------------------------------------*/
/// without int_InnerS_WVarSCfg: the throw, and the relaxed row alone

static int check_throw( void )
{
 const std::string file = "BSPar-easy.txt";
 BlockSolverConfig * bsc = nullptr;
 Problem pb{};
 int failures = 0;

 if( auto solver = solve( file , pb , bsc ) ) {
  bool thrown = false;
  try {
   solver->get_dual_solution();
   }
  catch( const std::logic_error & e ) {
   thrown = std::string( e.what() ).starts_with(
                                "LagrangianDualSolver::get_dual_solution" );
   if( ! thrown )
    std::cout << file << ": wrong exception: " << e.what() << std::endl;
   }
  if( ! thrown ) {
   std::cout << file << ": get_dual_solution() has not thrown"
             << std::endl;
   ++failures;
   }

  // the duals of the relaxed row alone need nothing of the components
  SimpleConfiguration< std::map< std::string , Configuration * > > rel;
  rel.f_value = { { "relaxed" , nullptr } };
  auto row = pb.demand;
  row->set_dual( 0 );
  try {
   solver->get_dual_solution( & rel );
   if( std::abs( std::abs( row->get_dual() ) - C[ 2 ] ) > 1e-6 ) {
    std::cout << file << ": dual " << row->get_dual() << " of the relaxed "
              << "row, not of absolute value " << C[ 2 ] << std::endl;
    ++failures;
    }
   }
  catch( const std::exception & e ) {
   std::cout << file << ": { relaxed : nullptr } has thrown: " << e.what()
             << std::endl;
   ++failures;
   }
  }
 else
  ++failures;

 if( bsc ) {
  if( pb.root )
   bsc->apply( pb.root );
  delete bsc;
  }
 delete pb.root;
 return( failures );
 }

/*--------------------------------------------------------------------------*/
/// with int_InnerS_WVarSCfg: the duals of the easy components

static int check_duals( void )
{
 const std::string file = "BSPar-easy-duals.txt";
 BlockSolverConfig * bsc = nullptr;
 Problem pb{};
 int failures = 0;

 if( auto solver = solve( file , pb , bsc ) ) {
  for( auto r : pb.caps )
   r->set_dual( std::numeric_limits< double >::quiet_NaN() );

  solver->get_dual_solution();
  std::vector< double > pi;
  for( auto r : pb.caps )
   pi.push_back( r->get_dual() );

  for( std::size_t k = 0 ; k < pi.size() ; ++k )
   if( ! std::isfinite( pi[ k ] ) ) {
    std::cout << file << ": dual " << pi[ k ] << " of cap" << k
              << std::endl;
    ++failures;
    }

  const double lb = solver->get_lb();
  const std::vector< std::vector< double > > up = { U ,
   { 2 , 1 , 1 , 1 } , { 0.5 , 0.5 , 1 , 1 } , { 3 , 0 , 0 , 1 } ,
   { 0 , 0 , 2 , 1 } , { 1 , 2 , 0 , 0 } , { 0.2 , 0.3 , 1 , 2 } };
  if( ! failures )
   for( const auto & u : up ) {
    double cut = lb;
    for( std::size_t k = 0 ; k < u.size() ; ++k )
     cut -= pi[ k ] * ( u[ k ] - U[ k ] );
    const double qu = value( u );
    if( cut > qu + 1e-6 * std::max( 1.0 , std::abs( qu ) ) ) {
     std::cout << file << ": the cut " << cut << " is above Q( u' ) = "
               << qu << " at u' = (";
     for( auto v : u )
      std::cout << " " << v;
     std::cout << " )" << std::endl;
     ++failures;
     }
    }
  }
 else
  ++failures;

 if( bsc ) {
  if( pb.root )
   bsc->apply( pb.root );
  delete bsc;
  }
 delete pb.root;
 return( failures );
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 // the master problem is Gurobi's [see MPBCfg-sol.txt]
 if( ! Solver::has_Solver( "GRBMILPSolver" ) ) {
  std::cout << "GRBMILPSolver is not in this build: nothing to do"
            << std::endl;
  return( 77 );
  }

 int failures = check_throw();
 failures += check_duals();

 if( failures )
  std::cout << failures << " checks failed" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*----------------------- End File test_easy_duals.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
