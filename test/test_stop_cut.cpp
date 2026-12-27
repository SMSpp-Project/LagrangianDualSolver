/*--------------------------------------------------------------------------*/
/*------------------------ File test_stop_cut.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks that the bound and the dual solution of a LagrangianDualSolver
 * stopped at its iteration limit describe the same dual point, so that the
 * cut made of them is valid [see CDASolver::has_dual_solution()]. The Block
 * is the linear program
 *
 *     Q( u ) = min \sum_k c_k x_k
 *              \sum_k x_k >= D                 (relaxed)
 *              0 <= x_k <= u_k , k = 0 .. 3    (one component each)
 *
 * with c = ( 1 , 2 , 3 , 4 ), u = ( 1 , 1 , 1 , 1 ) and D = 2.5, whose
 * value Q( u ) is that of the greedy filling of D with the cheapest items.
 * Its Lagrangian Dual is solved by a BundleSolver with intMaxIter 4 [see
 * BSPar-stop.txt], which stops with kStopIter far from the optimum:
 *
 * - with bit 0 of intFrcLstSS (BSPar-stop.txt) the dual solution is there,
 *   and for each u' of a set of capacities the cut made of the bound and of
 *   the duals pi_k of the rows x_k <= u_k, get_lb() - \sum_k pi_k ( u'_k -
 *   u_k ), is not above Q( u' ), as the dual function at any multipliers is
 *   a lower bound of the value and is linear in u with slope - pi (the dual
 *   of a RowConstraint of a minimization is that of its upper side minus
 *   that of its lower one [see RowConstraint.h]);
 *
 * - without it (BSPar-stop0.txt) the components are left at the last
 *   trial point, a null step at the 4th iteration, whose duals would give a
 *   cut above Q( u' ) at u' = ( 3 , 0 , 0 , 1 ), and get_dual_solution()
 *   has to solve them again at the returned multipliers for the cut to be
 *   valid all the same.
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
/// the Block, its Variable and the rows x_k <= u_k

struct Problem {
 AbstractBlock * root;
 std::vector< ColVariable * > vars;
 std::vector< FRowConstraint * > caps;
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
/// solves pb with the BlockSolverConfig of file, returns the failures

static int check( const std::string & file )
{
 auto bsc = dynamic_cast< BlockSolverConfig * >(
                                     Configuration::deserialize( file ) );
 if( ! bsc ) {
  std::cout << file << " does not hold a BlockSolverConfig" << std::endl;
  return( 1 );
  }

 auto pb = make_problem();
 bsc->apply( pb.root );
 bsc->clear();  // kept, clear()-ed, for the final cleanup

 auto solver = static_cast< CDASolver * >(
                                pb.root->get_registered_solvers().front() );
 int failures = 0;
 const int status = solver->compute();
 const double lb = solver->get_lb();
 const double q = value( U );

 if( status != Solver::kStopIter ) {
  std::cout << file << ": status " << status << ", not kStopIter"
            << std::endl;
  ++failures;
  }
 else
  if( ! ( lb < q - 1e-3 ) ) {
   std::cout << file << ": bound " << lb << " not below the value " << q
             << ", the stop is not before the optimum" << std::endl;
   ++failures;
   }
  else
   if( ! solver->has_dual_solution() ) {
    std::cout << file << ": no dual solution" << std::endl;
    ++failures;
    }
   else {
    solver->get_dual_solution();
    std::vector< double > pi;
    for( auto r : pb.caps )
     pi.push_back( r->get_dual() );

    // the cut at u , and at capacities around it
    const std::vector< std::vector< double > > up = { U ,
     { 2 , 1 , 1 , 1 } , { 0.5 , 0.5 , 1 , 1 } , { 3 , 0 , 0 , 1 } ,
     { 0 , 0 , 2 , 1 } , { 1 , 2 , 0 , 0 } , { 0.2 , 0.3 , 1 , 2 } };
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

 bsc->apply( pb.root );
 delete bsc;
 delete pb.root;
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

 int failures = check( "BSPar-stop.txt" );
 failures += check( "BSPar-stop0.txt" );

 if( failures )
  std::cout << failures << " checks failed" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------ End File test_stop_cut.cpp ----------------------*/
/*--------------------------------------------------------------------------*/
