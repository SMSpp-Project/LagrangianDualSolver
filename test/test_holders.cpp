/*--------------------------------------------------------------------------*/
/*------------------------- File test_holders.cpp --------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Checks a LagrangianDualSolver with the sub-Block themselves as components
 * (int_LDSlv_iBCopy 0) when another Solver moves them as well, the two
 * cases being:
 *
 * - a LagrangianDualSolver inside another one, which gives it as the
 *   Solver of each sub-Block (BSPar-nest.txt). The Block is
 *
 *       R    the row x_00 + x_10 >= 1
 *       |- B0    the row x_00 + x_01 >= 1
 *       |  |- C00    x_00 binary , cost 1
 *       |  `- C01    x_01 binary , cost 2
 *       `- B1    the row x_10 + x_11 >= 1
 *          |- C10    x_10 binary , cost 3
 *          `- C11    x_11 binary , cost 4
 *
 *   and while the inner one computes, holding the C_kh under its own
 *   LagBFunction, the weight of the Objective of C00 changes: the
 *   LagBFunction of B0 in the outer one, which hears it through B0, has to
 *   take it without looking for the father of C00 among its sub-Block;
 *
 * - two LagrangianDualSolver on the same Block (BSPar-graft.txt), whose
 *   components C_i get as their Solver, beside a BoxSolver, a GraftSolver,
 *   defined here, which moves its Block under a Block of its own as long
 *   as it is registered, as BendersDecompositionSolver does with its
 *   master. The Block is
 *
 *       R    the row x_0 + x_1 + x_2 >= 2
 *       |- C0    x_0 binary , cost 1
 *       |- C1    x_1 binary , cost 2
 *       `- C2    x_2 binary , cost 3
 *
 *   and they compute in turn, each one unregistering the Solver of the
 *   components of the other: the Block of the GraftSolver of the other one
 *   is gone, hence the other one has to hold the components again under its
 *   LagBFunction, where its GraftSolver finds them when it is registered
 *   again, rather than under that Block. The same holds when the
 *   GraftSolver of one of them are deleted while the components are with
 *   their father, as a change of their BlockSolverConfig does: then the
 *   GraftSolver are gone for good, and the components are held under the
 *   LagBFunction.
 *
 * - a LagrangianDualSolver whose components B0 and B1 of the first Block
 *   get as their Solver, beside a BoxSolver, a SubGraftSolver, defined here,
 *   which moves the first sub-Block of its Block under a Block of its own
 *   as long as it is registered, as BendersBFunction does with each
 *   subproblem (BSPar-subgraft.txt): the weight of B0 changes while the
 *   components are with their father and that of B1 while they are held,
 *   and the LagBFunction of each has to take it without looking for the
 *   father of its first sub-Block among its sub-Block.
 *
 * The inner Solver of the LagrangianDualSolver is HolderCDASolver, defined
 * here, which solves nothing and runs what the test gives it.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <functional>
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

#include "LagBFunction.h"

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

static void check( bool ok , const std::string & what )
{
 if( ! ok ) {
  ++failures;
  std::cout << "FAILED: " << what << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
/// the LagBFunction of each sub-Block of the Lagrangian Dual \p ld

static std::vector< LagBFunction * > LBF_of( Block * ld )
{
 std::vector< LagBFunction * > lbf;
 for( auto sb : ld->get_nested_Blocks() )
  lbf.push_back( dynamic_cast< LagBFunction * >( static_cast<
		  FRealObjective * >( sb->get_objective() )->get_function() ) );
 return( lbf );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- CLASS HolderCDASolver --------------------------*/
/*--------------------------------------------------------------------------*/
/// a CDASolver that solves nothing, and runs what the test gives it

class HolderCDASolver : public CDASolver {
 public:

 /// what compute() runs with the Lagrangian Dual, at each depth of nesting
 static std::vector< std::function< void( Block * ) > > Act;

 int compute( bool changedvars = true ) override {
  static thread_local std::size_t depth = 0;
  struct Depth {
   std::size_t & d;
   ~Depth() { --d; }
   } nest{ depth };
  const auto d = depth++;
  if( ( d < Act.size() ) && Act[ d ] )
   Act[ d ]( f_Block );
  return( kOK );
  }

 bool has_var_solution( void ) override { return( false ); }
 void get_var_solution( Configuration * solc = nullptr ) override {}
 bool has_dual_solution( void ) override { return( false ); }
 void get_dual_solution( Configuration * solc = nullptr ) override {}
 void add_Modification( sp_Mod & mod ) override {}

 SMSpp_insert_in_factory_h;
 };

std::vector< std::function< void( Block * ) > > HolderCDASolver::Act;

SMSpp_insert_in_factory_cpp_0( HolderCDASolver );

/*--------------------------------------------------------------------------*/
/*--------------------------- CLASS GraftSolver ----------------------------*/
/*--------------------------------------------------------------------------*/
/// a Solver that holds its Block under a Block of its own while registered
/** As BendersDecompositionSolver does with its master: the Block of its own
 * has the father of the Block as its father, so that the Modification of
 * the Block go there as well, and when the Solver is unregistered the Block
 * goes back to that father, if it is still under the Block of its own, and
 * the latter is deleted. */

class GraftSolver : public Solver {
 public:

 /// the Block of its own, under which it holds its Block
 Block * f_master = nullptr;

 /// the father its Block had when it took it
 Block * f_father = nullptr;

 /// the Block it moves, its Block or a sub-Block of it [see graft_of()]
 Block * f_graft = nullptr;

 ~GraftSolver() override { set_Block( nullptr ); }

 void set_Block( Block * block ) override {
  if( block == f_Block )
   return;
  if( f_graft ) {
   if( f_graft->get_f_Block() == f_master )
    f_graft->set_f_Block( f_father );
   delete f_master;
   f_master = f_father = f_graft = nullptr;
   }
  Solver::set_Block( block );
  if( block ) {
   f_graft = graft_of( block );
   f_father = f_graft->get_f_Block();
   f_master = new AbstractBlock( f_father );
   f_graft->set_f_Block( f_master );
   }
  }

 /// the Block it moves out of its Block \p block: \p block itself
 virtual Block * graft_of( Block * block ) { return( block ); }

 int compute( bool changedvars = true ) override { return( kOK ); }
 void get_var_solution( Configuration * solc = nullptr ) override {}
 void add_Modification( sp_Mod & mod ) override {}

 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( GraftSolver );

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS SubGraftSolver --------------------------*/
/*--------------------------------------------------------------------------*/
/// a GraftSolver that moves the first sub-Block of its Block
/** As BendersBFunction does with each subproblem, for as long as the master
 * of BendersDecompositionSolver lasts. */

class SubGraftSolver : public GraftSolver {
 public:

 Block * graft_of( Block * block ) override {
  return( block->get_nested_Block( 0 ) );
  }

 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( SubGraftSolver );

/*--------------------------------------------------------------------------*/
/// a sub-Block of \p father with a binary Variable of cost \p c

static ColVariable * component( AbstractBlock * father , double c ,
				std::vector< Block * > & comp )
{
 auto b = new OwnBlock( father );
 father->add_nested_Block( b );
 auto x = new ColVariable;
 x->set_type( ColVariable::kBinary );
 b->add_static_variable( * x , "x" );
 owned( b->get_static_variable_groups() , x );
 b->set_objective( new FRealObjective( b , new LinearFunction(
			    LinearFunction::v_coeff_pair{ { x , c } } ) ) );
 comp.push_back( b );
 return( x );
 }

/*--------------------------------------------------------------------------*/
/// the row of \p b, the sum of \p x >= \p lhs, and its empty Objective

static void link( AbstractBlock * b , const std::vector< ColVariable * > & x ,
		  double lhs )
{
 LinearFunction::v_coeff_pair cp;
 for( auto xi : x )
  cp.emplace_back( xi , 1.0 );
 auto row = new FRowConstraint;
 row->set_function( new LinearFunction( std::move( cp ) ) );
 row->set_lhs( lhs );
 row->set_rhs( INF );
 b->add_static_constraint( * row , "link" );
 owned( b->get_static_constraint_groups() , row );
 b->set_objective( new FRealObjective( b , new LinearFunction() ) );
 }

/*--------------------------------------------------------------------------*/
/// the BlockSolverConfig of \p file applied to \p root, with \p n Solver

static BlockSolverConfig * attach( Block * root , const std::string & file ,
				   std::size_t n )
{
 auto c = Configuration::deserialize( file );
 auto bsc = dynamic_cast< BlockSolverConfig * >( c );
 if( ! bsc ) {
  delete c;
  throw( std::invalid_argument( file + " does not hold a "
				"BlockSolverConfig" ) );
  }
 bsc->apply( root );
 bsc->clear();
 if( root->get_registered_solvers().size() != n ) {
  bsc->apply( root );
  delete bsc;
  throw( std::invalid_argument( file + " does not register " +
				std::to_string( n ) + " Solver" ) );
  }
 return( bsc );
 }

/*--------------------------------------------------------------------------*/
/// the compute() of \p s, which must end well, under the name \p who

static void compute( Solver * s , const std::string & who )
{
 try {
  const int status = s->compute();
  check( ( status >= Solver::kOK ) && ( status < Solver::kError ) ,
	 who + " gives status " + std::to_string( status ) );
  }
 catch( const std::exception & e ) {
  check( false , who + " throws " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/
/// whether each of \p comp is the son of \p father

static void with_fathers( const std::vector< Block * > & comp ,
			  const std::vector< Block * > & father ,
			  const std::string & what )
{
 for( std::size_t i = 0 ; i < comp.size() ; ++i )
  check( comp[ i ]->get_f_Block() == father[ i ] , what + ": component " +
	 std::to_string( i ) + " is not with its father" );
 }

/*--------------------------------------------------------------------------*/
/// the Block R of B0 and B1, each of two leaves, whose leaves are put in
/// \p comp and their fathers in \p father

static AbstractBlock * two_levels( std::vector< Block * > & comp ,
				   std::vector< Block * > & father )
{
 const double c[] = { 1 , 2 , 3 , 4 };

 auto root = new OwnBlock;
 std::vector< ColVariable * > top;
 for( int k = 0 ; k < 2 ; ++k ) {
  auto b = new OwnBlock( root );
  root->add_nested_Block( b );
  std::vector< ColVariable * > x;
  for( int h = 0 ; h < 2 ; ++h ) {
   x.push_back( component( b , c[ 2 * k + h ] , comp ) );
   father.push_back( b );
   }
  link( b , x , 1 );
  top.push_back( x.front() );
  }
 link( root , top , 1 );
 return( root );
 }

/*--------------------------------------------------------------------------*/
/// a LagrangianDualSolver inside another one, and a weight changed while
/// the inner one computes

static void test_nested( void )
{
 std::vector< Block * > comp , father;
 auto root = two_levels( comp , father );

 auto bsc = attach( root , "BSPar-nest.txt" , 1 );
 auto lds = root->get_registered_solvers().front();

 // the outer one computes the LagBFunction of B0 and B1, whose Solver is
 // the inner one; the first time the inner one computes, the weight of C00
 // changes
 bool changed = false;
 HolderCDASolver::Act = {
  [ & ] ( Block * ld ) {
   for( auto lbf : LBF_of( ld ) )
    try {
     lbf->compute();
     }
    catch( const std::exception & e ) {
     check( false , std::string( "nested: the LagBFunction of the outer "
				 "one throws " ) + e.what() );
     }
   } ,
  [ & ] ( Block * ld ) {
   if( std::exchange( changed , true ) )
    return;
   try {
    comp[ 0 ]->set_objective_weight( 2 );
    }
   catch( const std::exception & e ) {
    check( false , std::string( "nested: the weight of C00 changed while "
				"the inner one computes throws " ) +
	   e.what() );
    }
   } };

 compute( lds , "nested: the outer one" );
 check( changed , "nested: the inner one has not computed" );
 with_fathers( comp , father , "nested: after compute()" );

 // and back, now that nobody computes
 try {
  comp[ 0 ]->set_objective_weight( 1 );
  }
 catch( const std::exception & e ) {
  check( false , std::string( "nested: the weight of C00 changed back "
			      "throws " ) + e.what() );
  }
 compute( lds , "nested: the outer one, again" );
 with_fathers( comp , father , "nested: after compute() again" );

 HolderCDASolver::Act.clear();
 try {
  bsc->apply( root );  // detaches and deletes the Solver
  }
 catch( const std::exception & e ) {
  check( false , std::string( "nested: detaching the Solver throws " ) +
	 e.what() );
  }
 with_fathers( comp , father , "nested: after detaching" );

 delete bsc;
 delete root;
 }

/*--------------------------------------------------------------------------*/
/// a Solver of each component that moves its first sub-Block under a Block
/// of its own for as long as it is registered, and the weights of the
/// components changed while they are with their father and while they are
/// held

static void test_subgraft( void )
{
 std::vector< Block * > comp , father;
 auto root = two_levels( comp , father );
 auto bsc = attach( root , "BSPar-subgraft.txt" , 1 );
 auto lds = root->get_registered_solvers().front();

 // the first compute() registers the SubGraftSolver; the second one changes
 // the weight of B1 while it holds the components
 bool hold = false;
 HolderCDASolver::Act = { [ & ] ( Block * ld ) {
  for( auto lbf : LBF_of( ld ) )
   try {
    lbf->compute();
    }
   catch( const std::exception & e ) {
    check( false , std::string( "subgraft: a LagBFunction throws " ) +
	   e.what() );
    }
  if( hold )
   try {
    root->get_nested_Block( 1 )->set_objective_weight( 3 );
    }
   catch( const std::exception & e ) {
    check( false , std::string( "subgraft: the weight of B1 changed while "
				"the components are held throws " ) +
	   e.what() );
    }
  } };

 compute( lds , "subgraft: the first compute()" );

 // each first leaf is with the Block of the SubGraftSolver of its father
 for( std::size_t i = 0 ; i < comp.size() ; i += 2 )
  father[ i ] = comp[ i ]->get_f_Block();
 check( father[ 0 ] != root->get_nested_Block( 0 ) ,
	"subgraft: the SubGraftSolver has not moved C00" );

 // the weight of B0 changed while it is with its father reaches its
 // LagBFunction at the next compute()
 try {
  root->get_nested_Block( 0 )->set_objective_weight( 2 );
  }
 catch( const std::exception & e ) {
  check( false , std::string( "subgraft: the weight of B0 changed while "
			      "the components are given back throws " ) +
	 e.what() );
  }
 hold = true;
 compute( lds , "subgraft: the second compute()" );
 with_fathers( comp , father , "subgraft: after compute()" );

 HolderCDASolver::Act.clear();
 try {
  bsc->apply( root );  // detaches and deletes the Solver
  }
 catch( const std::exception & e ) {
  check( false , std::string( "subgraft: detaching the Solver throws " ) +
	 e.what() );
  }
 for( std::size_t i = 0 ; i < comp.size() ; i += 2 )
  father[ i ] = root->get_nested_Block( i / 2 );
 with_fathers( comp , father , "subgraft: after detaching" );

 delete bsc;
 delete root;
 }

/*--------------------------------------------------------------------------*/
/// two LagrangianDualSolver on the same Block, whose components have each a
/// GraftSolver, computing in turn

static void test_graft( void )
{
 const double c[] = { 1 , 2 , 3 };

 auto root = new OwnBlock;
 std::vector< Block * > comp;
 std::vector< ColVariable * > x;
 for( int i = 0 ; i < 3 ; ++i )
  x.push_back( component( root , c[ i ] , comp ) );
 link( root , x , 2 );
 const std::vector< Block * > father( comp.size() , root );

 auto bsc = attach( root , "BSPar-graft.txt" , 2 );
 const auto & solvers = root->get_registered_solvers();
 const std::vector< Solver * > lds( solvers.begin() , solvers.end() );

 // the one that computes holds each component under the Block of its
 // GraftSolver, which has taken it from its LagBFunction, or under the
 // latter if it has none
 std::string who;
 std::size_t cur = 0;
 std::vector< bool > want( 2 , true );
 HolderCDASolver::Act = { [ & ] ( Block * ld ) {
  for( auto lbf : LBF_of( ld ) ) {
   try {
    lbf->compute();  // the first time, the Solver are registered
    }
   catch( const std::exception & e ) {
    check( false , who + ": its LagBFunction throws " + e.what() );
    continue;
    }
   auto ib = lbf->get_inner_block();
   GraftSolver * graft = nullptr;
   for( auto s : ib->get_registered_solvers() )
    if( auto g = dynamic_cast< GraftSolver * >( s ) )
     graft = g;
   if( ! graft ) {
    check( ! want[ cur ] , who + ": a component has no GraftSolver" );
    check( ib->get_f_Block() == static_cast< Block * >( lbf ) ,
	   who + ": a component is not under its LagBFunction" );
    continue;
    }
   check( graft->f_father == static_cast< Block * >( lbf ) ,
	  who + ": the GraftSolver has taken a component from another "
	  "father than its LagBFunction" );
   check( ib->get_f_Block() == graft->f_master ,
	  who + ": a component is not under the Block of its GraftSolver" );
   }
  } };

 for( int round = 0 ; round < 2 ; ++round )
  for( std::size_t k = 0 ; k < 2 ; ++k ) {
   who = "graft: solver " + std::to_string( k ) + " in round " +
    std::to_string( round );
   cur = k;
   compute( lds[ k ] , who );
   with_fathers( comp , father , who + ", after compute()" );
   }

 // the GraftSolver of the second one are deleted while the components are
 // with their father, as a change of their BlockSolverConfig does: the
 // components stay there, and the second one holds them under its
 // LagBFunction, also after the first one has suspended its Solver
 for( auto c : comp )
  for( auto s : c->get_registered_solvers() )
   if( dynamic_cast< GraftSolver * >( s ) ) {
    c->unregister_Solver( s , true );
    break;
    }
 with_fathers( comp , father , "graft: the GraftSolver of the second one "
	       "deleted" );
 want[ 1 ] = false;
 for( std::size_t k = 0 ; k < 2 ; ++k ) {
  who = "graft: solver " + std::to_string( k ) + " after the GraftSolver "
   "of the second one are deleted";
  cur = k;
  compute( lds[ k ] , who );
  with_fathers( comp , father , who + ", after compute()" );
  }

 HolderCDASolver::Act.clear();
 try {
  bsc->apply( root );  // detaches and deletes the Solver
  }
 catch( const std::exception & e ) {
  check( false , std::string( "graft: detaching the Solver throws " ) +
	 e.what() );
  }
 with_fathers( comp , father , "graft: after detaching" );

 delete bsc;
 delete root;
 }

/*--------------------------------------------------------------------------*/

int main( void )
{
 for( auto test : { test_nested , test_subgraft , test_graft } )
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
/*-------------------------- End File test_holders.cpp ---------------------*/
/*--------------------------------------------------------------------------*/
