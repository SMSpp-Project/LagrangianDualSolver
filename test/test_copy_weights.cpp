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
 * original gives. The same Block is then built by GeneratedBlock, whose
 * sub-Block only appear when its abstract Variable are generated, and
 * whose copy has none of them until its own are: the weights have to be
 * given to the copy after that.
 *
 * The PrimalProximalHeur that solves the primal recovery on a copy makes
 * it with the Block read_lock()-ed with its identity [see Solver::id()],
 * unless the identity owns it already: a Block owned by the entity whose
 * identity is lent to the Solver is solved and stays owned, one owned by
 * another entity of the same thread makes compute() throw
 * std::runtime_error and is left to that entity, and once free it is
 * solved again and left free. Then the BlockConfig of its copy is made a
 * file that is not one, so that compute() throws in the middle of the
 * heuristic: the exception has to leave the Solver unlocked (another thread
 * takes its mutex), the x_k not fixed, the cost of the x_k in the Objective
 * of the components 0 (the proximal term taken off) and the Block free, and
 * once the BlockConfig is given back the Solver has to solve it again.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */

/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <cmath>
#include <future>
#include <iostream>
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

static const std::vector< double > C = { 1 , 2 , 4 };
static const std::vector< double > W = { 2.5 , 1 , 1 };
static constexpr double D = 1.5;
static constexpr double Opt = 3.25;
static constexpr double Bound = 3.25;

static const std::string File = "BSPar-weights.txt";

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

static bool close( double a , double b )
{
 return( std::abs( a - b ) <= 1e-6 * std::max( 1.0 , std::abs( b ) ) );
 }

/*--------------------------------------------------------------------------*/
/// an AbstractBlock whose copy is a mirror with no weight below it

class UnweightedCopyBlock : public OwnBlock {

 public:

 explicit UnweightedCopyBlock( Block * father = nullptr )
  : OwnBlock( father ) {}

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
  auto e = new OwnBlock( b );
  b->add_nested_Block( e );

  auto xk = new ColVariable;
  xk->set_type( ColVariable::kBinary );
  b->add_static_variable( * xk , ( "x" + std::to_string( k ) ).c_str() );
  owned( b->get_static_variable_groups() , xk );
  x.push_back( xk );

  auto yk = new ColVariable;
  yk->set_type( ColVariable::kContinuous );
  yk->is_positive( true , eNoMod );
  e->add_static_variable( * yk , ( "y" + std::to_string( k ) ).c_str() );
  owned( e->get_static_variable_groups() , yk );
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
  owned( b->get_static_constraint_groups() , on );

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
 owned( root->get_static_constraint_groups() , row );

 auto of = new FRealObjective( root , new LinearFunction() );
 of->set_sense( Objective::eMin );
 root->set_objective( of );

 return( root );
 }

/*--------------------------------------------------------------------------*/
/// the same Block as make_problem(), with the root and each component that
/// build their sub-Block, Variable, Constraint and Objective only when their
/// abstract Variable are generated, as a Block whose structure is decided
/// by its formulation, and whose copy [see get_R3_Block()] is a
/// GeneratedBlock of the same data, which has therefore no sub-Block (nor
/// their weights) until its own are generated

class GeneratedBlock : public OwnBlock {

 public:

 /// the root with \p k < 0, else the component k
 explicit GeneratedBlock( int k , Block * father = nullptr )
  : OwnBlock( father ) , f_k( k ) {}

 void generate_abstract_variables( Configuration * stvv = nullptr )
  override {
  if( f_built )
   return;
  f_built = true;
  if( f_k < 0 )
   for( std::size_t k = 0 ; k < C.size() ; ++k )
    add_nested_Block( new GeneratedBlock( int( k ) , this ) );
  else
   build_component();
  AbstractBlock::generate_abstract_variables( stvv );
  if( f_k < 0 )
   build_root();
  }

 Block * get_R3_Block( Configuration * r3bc = nullptr ,
                       Block * base = nullptr ,
                       Block * father = nullptr ) override {
  if( r3bc || base )
   return( AbstractBlock::get_R3_Block( r3bc , base , father ) );
  return( new GeneratedBlock( f_k , father ) );
  }

 /// the values of the x_k and of the y_k of the copy \p R3B
 void map_back_solution( Block * R3B , Configuration * r3bc = nullptr ,
                         Configuration * solc = nullptr ) override {
  copy_values( static_cast< GeneratedBlock * >( R3B ) , this );
  }

 /// the values of the x_k and of the y_k given to the copy \p R3B
 void map_forward_solution( Block * R3B , Configuration * r3bc = nullptr ,
                            Configuration * solc = nullptr ) override {
  copy_values( this , static_cast< GeneratedBlock * >( R3B ) );
  }

 ColVariable * f_x = nullptr;  ///< x_k of the component k
 ColVariable * f_y = nullptr;  ///< y_k of the component k

 private:

 /// x_k, y_k <= x_k and the sub-Block with y_k and its Objective
 void build_component( void ) {
  const auto k = std::size_t( f_k );
  auto e = new OwnBlock( this );
  add_nested_Block( e );

  f_x = new ColVariable;
  f_x->set_type( ColVariable::kBinary );
  add_static_variable( * f_x , ( "x" + std::to_string( k ) ).c_str() );
  owned( get_static_variable_groups() , f_x );

  f_y = new ColVariable;
  f_y->set_type( ColVariable::kContinuous );
  f_y->is_positive( true , eNoMod );
  e->add_static_variable( * f_y , ( "y" + std::to_string( k ) ).c_str() );
  owned( e->get_static_variable_groups() , f_y );

  auto of = new FRealObjective( e , new LinearFunction(
                       LinearFunction::v_coeff_pair{ { f_y , C[ k ] } } ) );
  of->set_sense( Objective::eMin );
  e->set_objective( of );

  auto on = new FRowConstraint;
  on->set_function( new LinearFunction(
            LinearFunction::v_coeff_pair{ { f_y , 1.0 } , { f_x , -1.0 } } ) );
  on->set_lhs( - Inf< double >() );
  on->set_rhs( 0 );
  add_static_constraint( * on , ( "on" + std::to_string( k ) ).c_str() );
  owned( get_static_constraint_groups() , on );

  auto bof = new FRealObjective( this , new LinearFunction(
                        LinearFunction::v_coeff_pair{ { f_x , 0.0 } } ) );
  bof->set_sense( Objective::eMin );
  set_objective( bof );
  }

 /// the demand row and the Objective of the root
 void build_root( void ) {
  LinearFunction::v_coeff_pair link;
  for( auto b : get_nested_Blocks() )
   link.push_back( { static_cast< GeneratedBlock * >( b )->f_y , 1.0 } );
  auto row = new FRowConstraint;
  row->set_function( new LinearFunction( std::move( link ) ) );
  row->set_lhs( D );
  row->set_rhs( Inf< double >() );
  add_static_constraint( * row , "demand" );
  owned( get_static_constraint_groups() , row );

  auto of = new FRealObjective( this , new LinearFunction() );
  of->set_sense( Objective::eMin );
  set_objective( of );
  }

 /// the values of the x_k and of the y_k of \p from given to \p to
 static void copy_values( GeneratedBlock * from , GeneratedBlock * to ) {
  if( from->f_k >= 0 ) {
   to->f_x->set_value( from->f_x->get_value() );
   to->f_y->set_value( from->f_y->get_value() );
   return;
   }
  using GB = GeneratedBlock;
  for( Index k = 0 ; k < from->get_number_nested_Blocks() ; ++k )
   copy_values( static_cast< GB * >( from->get_nested_Block( k ) ) ,
                static_cast< GB * >( to->get_nested_Block( k ) ) );
  }

 int f_k;              ///< the root if < 0, else the component f_k
 bool f_built = false;  ///< whether the content has been built

 };  // end( class( GeneratedBlock ) )

/*--------------------------------------------------------------------------*/
/// the Block of GeneratedBlock, its abstract Variable generated, with the
/// weights of the sub-Block of the components, the x_k and the y_k

static Block * make_generated_problem( std::vector< ColVariable * > & x ,
                                       std::vector< ColVariable * > & y )
{
 auto root = new GeneratedBlock( -1 );
 root->generate_abstract_variables();
 for( std::size_t k = 0 ; k < C.size() ; ++k ) {
  auto b = static_cast< GeneratedBlock * >( root->get_nested_Block( k ) );
  b->get_nested_Block( 0 )->set_objective_weight( W[ k ] , eNoMod );
  x.push_back( b->f_x );
  y.push_back( b->f_y );
  }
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
/// the PrimalProximalHeur \p s, which solves the primal recovery on a copy
/// of \p root, on \p root owned by the entity whose identity is lent to
/// it, owned by another entity of the same thread, and free

static void copy_locked( Solver * s , Block * root ,
                         const std::vector< ColVariable * > & x ,
                         const std::vector< ColVariable * > & y ,
                         const std::string & tag )
{
 static int owner = 0;
 const std::string sn = "PrimalProximalHeur, copy" + tag + ", ";
 std::vector< double > sol;

 const auto value = [ & ]( const std::string & what ) {
  try {
   const double v = run( s , x , y , sn + what , sol );
   check( v >= Opt - 1e-6 , sn + what + ": value " + std::to_string( v ) +
          " below the optimum" );
   }
  catch( const std::exception & e ) {
   check( false , sn + what + ": " + e.what() );
   }
  };

 const auto give_back = [ & ]( const std::string & what ) {
  const bool owned = root->is_owned_by( & owner );
  check( owned , sn + what + ", the Block is taken from its owner" );
  if( owned )
   root->unlock( & owner );
  };

 if( ! root->lock( & owner ) ) {
  check( false , sn + "identity lent, lock() failed" );
  return;
  }
 s->set_id( & owner );
 value( "identity lent" );
 give_back( "identity lent" );
 s->set_id();

 if( ! root->lock( & owner ) ) {
  check( false , sn + "owned, lock() failed" );
  return;
  }
 std::string what;
 try {
  s->compute();
  }
 catch( const std::runtime_error & e ) {
  what = e.what();
  }
 catch( const std::exception & e ) {
  check( false , sn + "owned: " + e.what() );
  }
 check( what.find( "unable to lock" ) != std::string::npos ,
        sn + "owned, no std::runtime_error (" + what + ")" );
 give_back( "owned" );

 value( "solved again when free" );
 check( root->lock( & owner ) , sn + "the Block is not left free" );
 if( root->is_owned_by( & owner ) )
  root->unlock( & owner );
 }

/*--------------------------------------------------------------------------*/
/// the PrimalProximalHeur \p s of copy_locked(), whose compute() throws in
/// the middle of the heuristic, on what it leaves behind

static void throw_midway( Solver * s , Block * root ,
                          const std::vector< ColVariable * > & x ,
                          const std::vector< ColVariable * > & y ,
                          const std::string & tag )
{
 const std::string sn = "PrimalProximalHeur, copy" + tag + ", exception: ";
 s->set_par( s->str_par_str2idx( "strRecoveryBCfg" ) ,
	     std::string( "PPHCfg-sol.txt" ) );
 std::string what;
 try {
  s->compute();
  }
 catch( const std::invalid_argument & e ) {
  what = e.what();
  }
 catch( const std::exception & e ) {
  check( false , sn + e.what() );
  }
 check( what.find( "is not a BlockConfig" ) != std::string::npos ,
        sn + "no std::invalid_argument (" + what + ")" );

 auto other = std::async( std::launch::async , [ s ]() {
  if( ! s->try_lock() )
   return( false );
  s->unlock();
  return( true );
  } );
 check( other.get() , sn + "the Solver is left locked" );

 for( std::size_t k = 0 ; k < x.size() ; ++k ) {
  check( ! x[ k ]->is_fixed() , sn + "x" + std::to_string( k ) +
         " is left fixed" );
  auto of = static_cast< FRealObjective * >(
                         root->get_nested_Block( k )->get_objective() );
  auto lf = static_cast< LinearFunction * >( of->get_function() );
  for( const auto & [ var , coef ] : lf->get_v_var() )
   check( ( var != x[ k ] ) || ( coef == 0 ) , sn + "x" +
          std::to_string( k ) + " is left the cost " +
          std::to_string( coef ) );
  }

 static int owner = 0;
 check( root->lock( & owner ) , sn + "the Block is not left free" );
 if( root->is_owned_by( & owner ) )
  root->unlock( & owner );

 s->set_par( s->str_par_str2idx( "strRecoveryBCfg" ) ,
	     std::string( "RecBCfg.txt" ) );
 std::vector< double > sol;
 try {
  const double v = run( s , x , y , sn + "solved again" , sol );
  check( v >= Opt - 1e-6 , sn + "solved again: value " +
         std::to_string( v ) + " below the optimum" );
  }
 catch( const std::exception & e ) {
  check( false , sn + "solved again: " + e.what() );
  }
 }

/*--------------------------------------------------------------------------*/

/// the Solver of BSPar-weights.txt on the Block of make_problem(), or of
/// make_generated_problem() with \p generated; false if they cannot be
/// attached

static bool battery( bool generated )
{
 const std::string tag = generated ? ", generated sub-Block" : "";
 auto bsc = dynamic_cast< BlockSolverConfig * >(
                                     Configuration::deserialize( File ) );
 if( ! bsc ) {
  std::cout << File << " does not hold a BlockSolverConfig" << std::endl;
  return( false );
  }

 std::vector< ColVariable * > x , y;
 auto root = generated ? make_generated_problem( x , y )
                       : make_problem( x , y );
 try {
  bsc->apply( root );
  }
 catch( const std::exception & e ) {
  check( false , File + tag + ": " + e.what() );
  return( true );  // what is half attached is left as it is
  }
 const std::vector< Solver * > s( root->get_registered_solvers().begin() ,
                                   root->get_registered_solvers().end() );
 if( s.size() != 5 ) {
  std::cout << File << " attaches " << s.size() << " Solver, not 5"
            << std::endl;
  return( false );
  }

 std::vector< double > sol;
 const double opt = run( s[ 0 ] , x , y , "GRBMILPSolver" + tag , sol );
 check( close( opt , Opt ) , "GRBMILPSolver" + tag + ": value " +
        std::to_string( opt ) + ", optimum " + std::to_string( Opt ) );

 // the bounds of the Lagrangian Dual, of the components and of their copies
 for( int i : { 1 , 2 } ) {
  const std::string what = ( i == 1 ? "LagrangianDualSolver"
                                    : "LagrangianDualSolver, copies" ) + tag;
  auto lds = static_cast< CDASolver * >( s[ i ] );
  int status = Solver::kError;
  try {
   status = lds->compute();
   }
  catch( const std::exception & e ) {
   check( false , what + ": " + e.what() );
   continue;
   }
  check( status == Solver::kOK , what + ": status " +
         std::to_string( status ) );
  check( close( lds->get_lb() , Bound ) , what + ": bound " +
         std::to_string( lds->get_lb() ) + ", Q = " +
         std::to_string( Bound ) );
  }

 // the heuristic, its recovery in place and on the copy
 std::vector< double > in_place , copy;
 const double v_in = run( s[ 3 ] , x , y , "PrimalProximalHeur" + tag ,
                          in_place );
 const double v_copy = run( s[ 4 ] , x , y ,
                            "PrimalProximalHeur, copy" + tag , copy );
 check( close( v_copy , v_in ) , "PrimalProximalHeur" + tag +
        ": value on the copy " + std::to_string( v_copy ) + ", in place " +
        std::to_string( v_in ) );
 check( v_in >= Opt - 1e-6 , "PrimalProximalHeur" + tag + ": value " +
        std::to_string( v_in ) + " below the optimum" );

 copy_locked( s[ 4 ] , root , x , y , tag );
 throw_midway( s[ 4 ] , root , x , y , tag );

 bsc->clear();
 bsc->apply( root );
 delete bsc;
 delete root;
 return( true );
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

 for( bool generated : { false , true } )
  if( ! battery( generated ) )
   return( 1 );

 if( failures )
  std::cout << failures << " checks failed" << std::endl;
 else
  std::cout << "All tests passed!!" << std::endl;
 return( failures ? 1 : 0 );
 }

/*--------------------------------------------------------------------------*/
/*---------------------- End File test_copy_weights.cpp --------------------*/
/*--------------------------------------------------------------------------*/
