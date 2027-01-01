/*--------------------------------------------------------------------------*/
/*---------------------------- File test.cpp -------------------------------*/
/*--------------------------------------------------------------------------*/
/** @file
 * Unit test of LagrangianDualSolver on Block built in memory.
 *
 * What is checked is the Lagrangian Dual that LagrangianDualSolver forms,
 * as it is handed to the inner Solver. This is ProbeCDASolver, defined
 * here: it solves nothing, and at each compute() it records, for each
 * Lagrangian multiplier, the coefficient in the Objective of the Lagrangian
 * Dual, the sign constraint, and the coefficient of the Variable of the
 * first component in the Lagrangian term. These have to be the ones that
 * the class comments of LagrangianDualSolver.h prescribe after (9), for an
 * equality, a <=, a >= and a free row, in a minimization and in a
 * maximization problem, with int_LDSlv_NNMult 0 and 1 (the two
 * LagrangianDualSolver of BSPar.txt).
 *
 * The cases are the edge ones of the relaxation of a row:
 *
 * - a ranged row, which has to be refused when the Solver is attached and
 *   when it is added as a dynamic row, with either value of
 *   int_LDSlv_NNMult;
 *
 * - a ConeConstraint of the root, in a static group and in an empty
 *   dynamic one, which has to be refused when the Solver is attached with
 *   a message naming the cone (its multiplier would lie in the dual cone);
 *
 * - changes of the sides that keep the type of a row, sequences whose
 *   intermediate state is ranged included, which change the coefficient of
 *   the multiplier alone;
 *
 * - changes that change the type of a row (a finite LHS given to a <= row,
 *   as setting a minimum budget does to a pollutant row of a UCBlock, the
 *   two sides of an equality moved apart, a side set to infinity, a row
 *   relaxed), which have to be refused by compute(), and again by each
 *   following call until the row gets its type back, after which the
 *   Lagrangian Dual has to be the right one;
 *
 * - dynamic rows added and removed, after which a change of a remaining
 *   one has to reach its own multiplier;
 *
 * - with intRecursive, the rows of the Block below the root, whose changes
 *   have to reach the Lagrangian Dual as those of the root do, and the
 *   weights of the Block relaxed above each component, which have to be on
 *   the component while the Lagrangian Dual holds it and not after;
 *
 * - the constant term of the Objective of the root, which has to be that of
 *   the Objective of the Lagrangian Dual, also after it changes;
 *
 * - the conditional bound given to the Lagrangian Dual, i.e., the value of
 *   the components on their box with the opposite sense, which has to
 *   count the constant term of the Objective of the root (once, as that of
 *   a component), of either sign, also after it changes, and be infinite
 *   if a component is unbounded on its box;
 *
 * - intPushCostToOwner together with vintWhichPushCost, unsorted and with
 *   an index given twice, which has to give intPushCostToOwner 0 to the
 *   LagBFunction of the components listed and 1 to all the others;
 *
 * - intLogVerb of PrimalProximalHeur, which has to read back as it was
 *   set, the two bits of the heuristic and the rest of LagrangianDualSolver;
 *
 * - str_LagBF_CCfg, which has to give its ComputeConfig to every
 *   LagBFunction (BSPar-ccfg.txt), and to make set_ComputeConfig() throw
 *   std::invalid_argument, with the message of the case, for each of the
 *   wrong files LDCfg-<case>.txt;
 *
 * - intPoolLog and str_LagBF_CCfg, and the parameters of the derived
 *   classes whose indices follow them, which have to read back by index as
 *   they are set and have an index of their own;
 *
 * - the sub-Block copied (int_LDSlv_iBCopy 1), each of which has the
 *   UpdateSolver that forwards its Modification to its copy as long as the
 *   Solver is attached, and no Solver after it is detached, so that a
 *   change of a sub-Block reaches no deleted copy;
 *
 * - str_LagBF_BSCfg read again at each set_Block(): attached again with the
 *   same file, the LagrangianDualSolver has to keep one copy of its default
 *   BlockSolverConfig, deleting that of the previous Block, and with a
 *   plain BlockSolverConfig in place of a "meta" one it has to give it to
 *   every LagBFunction, which the "meta" one gave to none (BSPar-reread.txt,
 *   LDCfg-plain.txt);
 *
 * - set_Block() called twice and the Solver then detached, with the
 *   sub-Block evicted and copied, which have to give back all the memory
 *   they take, the LagBFunction, their FRealObjective and the containers
 *   of the Lagrangian variables comprised: operator new is replaced here by
 *   one that counts the live allocations;
 *
 * - set_Block() refused before any LagBFunction is made (a sub-Block with
 *   no R3 Block to copy), once part of them are (a sub-Block of the other
 *   sense, or the second one with no R3 Block) and once all are (a relaxed
 *   cone), with the sub-Block evicted and copied, which has to leave the
 *   components with their fathers and the Solver without a Block, and
 *   deletable without leaving anything behind;
 *
 * - set_Block() out of memory at each of its allocations in turn, the
 *   operator new of the test throwing std::bad_alloc at the chosen one:
 *   the components have to be with their fathers, and another Solver has
 *   to take them once the first one is deleted.
 *
 * The test needs nothing but the core SMS++ and this module; the
 * Configuration files are read from the working directory.
 *
 * \author Donato Meoli \n
 *         Dipartimento di Informatica \n
 *         Universita' di Pisa \n
 */
/*--------------------------------------------------------------------------*/
/*------------------------------ INCLUDES ----------------------------------*/
/*--------------------------------------------------------------------------*/

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <list>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>

#include "AbstractBlock.h"
#include "BlockSolverConfig.h"
#include "ConeConstraint.h"
#include "OneVarConstraint.h"
#include "CDASolver.h"
#include "FRealObjective.h"
#include "FRowConstraint.h"
#include "LagBFunction.h"
#include "LagrangianDualSolver.h"
#include "LinearFunction.h"

/*--------------------------------------------------------------------------*/
/*-------------------------------- USING -----------------------------------*/
/*--------------------------------------------------------------------------*/

using namespace SMSpp_di_unipi_it;

using Index = Block::Index;

/*--------------------------------------------------------------------------*/
/*-------------------------------- GLOBALS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static const double INF = Inf< double >();

static int failures = 0;  // number of failed checks

/// what the inner Solver sees of one Lagrangian multiplier
struct Multiplier {
 double coef;  ///< the coefficient in the Objective of the Lagrangian Dual
 int sign;     ///< +1 if it is >= 0, -1 if it is <= 0, 0 if it is free
 double term;  ///< the coefficient of the Variable of the first component
               ///< in its Lagrangian term, 0 if it has none
 };

/// what each compute() of ProbeCDASolver has seen, the last one at the end
static std::vector< std::vector< Multiplier > > Records;

/// the constant term of the Objective of the Lagrangian Dual at each
/// compute() of ProbeCDASolver, the last one at the end
static std::vector< double > Constants;

/// the conditional bound of the Lagrangian Dual at each compute() of
/// ProbeCDASolver, the upper one if it is a maximization problem and the
/// lower one otherwise, the last one at the end
static std::vector< double > Bounds;

/// intPushCostToOwner of the LagBFunction of each component at each
/// compute() of ProbeCDASolver, the last one at the end
static std::vector< std::vector< int > > PushCosts;

/// the weight of the Objective of each LagBFunction and of its inner Block
/// at each compute() of ProbeCDASolver, the last one at the end
static std::vector< std::vector< std::pair< double , double > > > Weights;

/// the allocations made by operator new and not yet given back to operator
/// delete [see test_no_leak_on_set_Block()]
static std::atomic< long > Live{ 0 };

/// if not negative, operator new throws std::bad_alloc when this many more
/// allocations have been made [see test_bad_alloc_in_set_Block()]
static std::atomic< long > FailIn{ -1 };

/*--------------------------------------------------------------------------*/
/*------------------------ REPLACEMENT operator new ------------------------*/
/*--------------------------------------------------------------------------*/
/// operator new and operator delete count the live allocations in Live; the
/// array, nothrow and sized forms of the standard library go through these,
/// and they are not inlined, so that a tool that replaces them in turn
/// (e.g., valgrind) sees every allocation and deallocation of this file

[[gnu::noinline]] void * operator new( std::size_t size )
{
 if( ( FailIn.load() >= 0 ) && ( FailIn.fetch_sub( 1 ) == 0 ) )
  throw( std::bad_alloc() );
 if( auto p = std::malloc( size ? size : 1 ) ) {
  ++Live;
  return( p );
  }
 throw( std::bad_alloc() );
 }

[[gnu::noinline]] void operator delete( void * p ) noexcept
{
 if( p ) {
  --Live;
  std::free( p );
  }
 }

/*--------------------------------------------------------------------------*/
/*-------------------------- CLASS ProbeCDASolver --------------------------*/
/*--------------------------------------------------------------------------*/
/// the inner Solver of the LagrangianDualSolver: records what it is given

class ProbeCDASolver : public CDASolver {
 public:
 ProbeCDASolver( void ) : CDASolver() {}
 ~ProbeCDASolver() override = default;

 int compute( bool changedvars = true ) override {
  std::vector< Multiplier > rec;
  auto obj = static_cast< FRealObjective * >( f_Block->get_objective() );
  auto lf = static_cast< LinearFunction * >( obj->get_function() );
  auto lbf = static_cast< LagBFunction * >( static_cast< FRealObjective * >(
	      f_Block->get_nested_Block( 0 )->get_objective() )->get_function() );

  for( const auto & el : lf->get_v_var() ) {
   Multiplier m{ el.second , 0 , 0 };
   if( el.first->is_positive() )
    m.sign = 1;
   else
    if( el.first->is_negative() )
     m.sign = -1;
   const auto i = lbf->is_active( el.first );
   if( i < Inf< Index >() )
    if( auto t = static_cast< LinearFunction * >(
					   lbf->get_Lagrangian_term( i ) ) )
     if( t->get_num_active_var() )
      m.term = t->get_v_var().front().second;
   rec.push_back( m );
   }

  std::vector< int > push;
  for( auto sb : f_Block->get_nested_Blocks() )
   push.push_back(
     static_cast< LagBFunction * >(
       static_cast< FRealObjective * >( sb->get_objective() )->get_function() )
       ->get_int_par( LagBFunction::intPushCostToOwner ) );
  PushCosts.push_back( std::move( push ) );

  std::vector< std::pair< double , double > > wgt;
  for( auto sb : f_Block->get_nested_Blocks() ) {
   auto o = static_cast< FRealObjective * >( sb->get_objective() );
   auto l = static_cast< LagBFunction * >( o->get_function() );
   wgt.emplace_back( l->get_objective_weight() ,
		     l->get_inner_block()->get_objective_weight() );
   }
  Weights.push_back( std::move( wgt ) );

  Records.push_back( std::move( rec ) );
  Constants.push_back( lf->get_constant_term() );
  Bounds.push_back( obj->get_sense() == Objective::eMax ?
		    f_Block->get_valid_upper_bound( true ) :
		    f_Block->get_valid_lower_bound( true ) );
  return( kOK );
  }

 bool has_var_solution( void ) override { return( false ); }
 void get_var_solution( Configuration * solc = nullptr ) override {}
 bool has_dual_solution( void ) override { return( false ); }
 void get_dual_solution( Configuration * solc = nullptr ) override {}
 void add_Modification( sp_Mod & mod ) override {}

 /// intLogVerb is kept, so that what a Solver above passes is read back
 using CDASolver::set_par;
 using CDASolver::get_int_par;
 void set_par( idx_type par , int value ) override {
  if( par == intLogVerb )
   LogVerb = value;
  else
   CDASolver::set_par( par , value );
  }

 [[nodiscard]] int get_int_par( idx_type par ) const override {
  return( par == intLogVerb ? LogVerb : CDASolver::get_int_par( par ) );
  }

 int LogVerb = 0;

 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( ProbeCDASolver );

/*--------------------------------------------------------------------------*/
/*----------------------------- CLASS CountCfg -----------------------------*/
/*--------------------------------------------------------------------------*/
/// a SimpleConfiguration< int > that counts how many of its kind are alive,
/// the "extra" Configuration of InnerBSCfg-count.txt

class CountCfg : public SimpleConfiguration< int > {
 public:
 static inline int alive = 0;

 CountCfg( void ) : SimpleConfiguration< int >() { ++alive; }

 explicit CountCfg( int v ) : SimpleConfiguration< int >( v ) { ++alive; }

 ~CountCfg() override { --alive; }

 [[nodiscard]] CountCfg * clone( void ) const override {
  return( new CountCfg( f_value ) );
  }

 SMSpp_insert_in_factory_h;
 };

SMSpp_insert_in_factory_cpp_0( CountCfg );

/*--------------------------------------------------------------------------*/
/*------------------------------ FUNCTIONS ---------------------------------*/
/*--------------------------------------------------------------------------*/

static void check( bool ok , const std::string & what )
{
 if( ! ok ) {
  ++failures;
  std::cout << "FAILED: " << what << std::endl;
  }
 }

/*--------------------------------------------------------------------------*/
/// a relaxed row: lhs <= a0 x_0 + a1 x_1 <= rhs, with x_0 the Variable of
/// the first component, which is not in the row if a0 == 0; relaxed if it
/// is so (Constraint::relax())

struct Row {
 double lhs , rhs , a0 , a1;
 bool relaxed = false;
 };

/*--------------------------------------------------------------------------*/
/// the multiplier that the class comments of LagrangianDualSolver.h
/// prescribe for a row in a minimization (max == false) or maximization
/// problem, with int_LDSlv_NNMult nnmult

static Multiplier expected( const Row & d , bool max , bool nnmult )
{
 if( d.relaxed || ( ( d.lhs == -INF ) && ( d.rhs == INF ) ) )
  return( Multiplier{ 0 , 0 , 0 } );  // a free row, with no Lagrangian term

 if( d.lhs == d.rhs )       // an equality, with a free multiplier
  return( Multiplier{ - d.rhs , 0 , d.a0 } );

 const bool le = ( d.lhs == -INF );
 const double r = le ? d.rhs : d.lhs;
 // the natural sign: >= 0 for <= in a minimization and for >= in a
 // maximization, <= 0 for the other two
 const int sign = ( le != max ) ? 1 : -1;
 if( nnmult && ( sign < 0 ) )  // the row is reversed
  return( Multiplier{ r , 1 , - d.a0 } );

 return( Multiplier{ - r , sign , d.a0 } );
 }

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
/// the address of the Variable of a component

static ColVariable * var_of( Block * b )
{
 return( & ( *b->get_static_variable_v< ColVariable >( "x" ) )[ 0 ] );
 }

/*--------------------------------------------------------------------------*/
/// a component: one ColVariable with cost c

static AbstractBlock * component( double c , bool max )
{
 auto b = new OwnBlock();
 auto x = new std::vector< ColVariable >( 1 );
 b->add_static_variable( *x , "x" );
 owned( b->get_static_variable_groups() , x );
 auto obj = new FRealObjective();
 obj->set_function( new LinearFunction(
		    LinearFunction::v_coeff_pair( { { & ( *x )[ 0 ] , c } } ) ) );
 obj->set_sense( max ? Objective::eMax : Objective::eMin , eNoMod );
 b->set_objective( obj );
 return( b );
 }

/*--------------------------------------------------------------------------*/
/// writes the row d over the Variable of the Block x0 and x1 in r

static void set_row( FRowConstraint & r , const Row & d , Block * x0 ,
		     Block * x1 )
{
 LinearFunction::v_coeff_pair vp;
 if( d.a0 != 0 )
  vp.push_back( { var_of( x0 ) , d.a0 } );
 vp.push_back( { var_of( x1 ) , d.a1 } );
 r.set_function( new LinearFunction( std::move( vp ) ) , eNoMod );
 r.set_lhs( d.lhs , eNoMod );
 r.set_rhs( d.rhs , eNoMod );
 if( d.relaxed )
  r.relax( true , eNoMod );
 }

/*--------------------------------------------------------------------------*/
/// an Objective of the given sense with no Variable and the constant term
/// ct, as the root has to have

static void empty_objective( Block * b , bool max , double ct = 0 )
{
 auto obj = new FRealObjective();
 obj->set_function( new LinearFunction( {} , ct ) );
 obj->set_sense( max ? Objective::eMax : Objective::eMin , eNoMod );
 b->set_objective( obj );
 }

/*--------------------------------------------------------------------------*/
/// the root Block: two components and the rows over them, static in the
/// group "link" and dynamic (none at the beginning) in the group "dlink"

static AbstractBlock * root( const std::vector< Row > & rows , bool max ,
			     double ct = 0 )
{
 auto b = new OwnBlock();
 b->add_nested_Block( component( 1 , max ) );
 b->add_nested_Block( component( 2 , max ) );

 auto link = new std::vector< FRowConstraint >( rows.size() );
 for( Index i = 0 ; i < rows.size() ; ++i )
  set_row( ( *link )[ i ] , rows[ i ] , b->get_nested_Block( 0 ) ,
	   b->get_nested_Block( 1 ) );
 b->add_static_constraint( *link , "link" );
 owned( b->get_static_constraint_groups() , link );
 auto dlink = new std::list< FRowConstraint >();
 b->add_dynamic_constraint( *dlink , "dlink" );
 owned( b->get_dynamic_constraint_groups() , dlink );
 empty_objective( b , max , ct );
 return( b );
 }

/*--------------------------------------------------------------------------*/
/// the static rows of the root

static std::vector< FRowConstraint > & link( Block * b )
{
 return( *b->get_static_constraint_v< FRowConstraint >( "link" ) );
 }

/*--------------------------------------------------------------------------*/
/// registers the Solver of the given BlockSolverConfig file to b, and
/// returns the (clear()-ed) BlockSolverConfig that unregisters them

static BlockSolverConfig * attach( Block * b , const std::string & file )
{
 auto c = Configuration::deserialize( file );
 auto bsc = dynamic_cast< BlockSolverConfig * >( c );
 if( ! bsc ) {
  delete c;
  throw( std::invalid_argument( "cannot read " + file ) );
  }
 try {
  bsc->apply( b );
  }
 catch( ... ) {
  delete bsc;
  throw;
  }
 bsc->clear();
 return( bsc );
 }

/*--------------------------------------------------------------------------*/
/// unregisters and deletes the Solver, then deletes the Block

static void detach( Block * b , BlockSolverConfig * bsc )
{
 bsc->apply( b );
 delete bsc;
 delete b;
 }

/*--------------------------------------------------------------------------*/
/// calls compute() of each Solver of b and compares what its inner Solver
/// sees with the rows rows; nnmult[ k ] is int_LDSlv_NNMult of the k-th
/// Solver (by default, those of BSPar.txt), and with term == false the
/// Lagrangian terms are not checked, the first component not being the
/// one of the rows

static void check_dual( Block * b , const std::vector< Row > & rows ,
			bool max , const std::string & what ,
			bool term = true ,
			const std::vector< bool > & nnmult_of = { false ,
								  true } )
{
 Index k = 0;
 for( auto s : b->get_registered_solvers() ) {
  const bool nnmult = nnmult_of[ k++ ];
  const std::string w = what + " (int_LDSlv_NNMult " +
                        std::to_string( nnmult ) + ")";
  try {
   s->compute();
   }
  catch( const std::exception & e ) {
   check( false , w + ": compute() throws " + e.what() );
   continue;
   }

  const auto & rec = Records.back();
  check( rec.size() == rows.size() , w + ": " +
	 std::to_string( rec.size() ) + " multipliers instead of " +
	 std::to_string( rows.size() ) );
  for( Index i = 0 ; ( i < rec.size() ) && ( i < rows.size() ) ; ++i ) {
   const auto e = expected( rows[ i ] , max , nnmult );
   const auto & m = rec[ i ];
   check( ( m.coef == e.coef ) && ( m.sign == e.sign ) &&
	  ( ( ! term ) || ( m.term == e.term ) ) ,
	  w + ": multiplier " + std::to_string( i ) + " has coefficient " +
	  std::to_string( m.coef ) + ", sign " + std::to_string( m.sign ) +
	  " and term " + std::to_string( m.term ) + " instead of " +
	  std::to_string( e.coef ) + ", " + std::to_string( e.sign ) +
	  " and " + std::to_string( e.term ) );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/// calls compute() of each Solver of b, each of which has to throw an
/// exception of type E

template< class E >
static void check_refused( Block * b , const std::string & what )
{
 Index k = 0;
 for( auto s : b->get_registered_solvers() ) {
  const std::string w = what + " (Solver " + std::to_string( k++ ) + ")";
  bool refused = false;
  try {
   s->compute();
   }
  catch( const E & ) {
   refused = true;
   }
  catch( const std::exception & e ) {
   check( false , w + ": compute() throws the wrong exception " +
	  e.what() );
   continue;
   }
  check( refused , w + ": the change is not refused" );
  }
 }

/*--------------------------------------------------------------------------*/
/*---------------------------------- TESTS ---------------------------------*/
/*--------------------------------------------------------------------------*/
/// a ranged row is refused when the Solver is attached, the first Solver
/// of BSPar.txt, which has int_LDSlv_NNMult 0, included

static void test_ranged_at_construction( void )
{
 auto b = root( { { 5 , 5 , 1 , 1 } , { 1 , 3 , 1 , 1 } } , false );
 bool refused = false;
 try {
  attach( b , "BSPar.txt" );
  }
 catch( const std::invalid_argument & ) {
  refused = true;
  }
 check( refused && b->get_registered_solvers().empty() ,
	"a ranged row is accepted when the Solver is attached" );

 // the Solver that threw is not registered, and the Block is not given
 // back to it: the test leaves both alone
 }

/*--------------------------------------------------------------------------*/
/// a ConeConstraint of the root is refused when the Solver is attached,
/// with a message naming the cone: a second-order cone over the Variable of
/// the two components in a static group, and an empty dynamic group of
/// exponential cones, which is refused from the type of its elements

static void test_cone_at_construction( void )
{
 // attaches BSPar.txt to b and checks that it is refused with a message
 // that has name in it
 auto refused = []( Block * b , const std::string & name ,
		    const std::string & what ) {
  std::string msg;
  try {
   attach( b , "BSPar.txt" );
   }
  catch( const std::invalid_argument & e ) {
   msg = e.what();
   }
  check( ! msg.empty() && b->get_registered_solvers().empty() ,
	 what + " is accepted when the Solver is attached" );
  check( msg.empty() || ( msg.find( name ) != std::string::npos ) ,
	 what + " is refused with the message \"" + msg +
	 "\", which does not name the " + name );
  };

 auto b = root( { { 5 , 5 , 1 , 1 } } , false );
 auto soc = new std::vector< SOConeConstraint >( 1 );
 ( *soc )[ 0 ].set_affine_map( { var_of( b->get_nested_Block( 0 ) ) ,
				 var_of( b->get_nested_Block( 1 ) ) } ,
			       { { 0 , 0 , 1 } , { 1 , 1 , 1 } } , 2 , {} ,
			       eNoMod );
 b->add_static_constraint( *soc , "soc" );
 owned( b->get_static_constraint_groups() , soc );
 refused( b , "second-order cone" , "a static second-order cone" );
 delete b;

 b = root( { { 5 , 5 , 1 , 1 } } , false );
 auto cones = new std::list< ExponentialConeConstraint >();
 b->add_dynamic_constraint( *cones , "exp" );
 owned( b->get_dynamic_constraint_groups() , cones );
 refused( b , "ConeConstraint" , "an empty dynamic group of cones" );
 delete b;
 }

/*--------------------------------------------------------------------------*/
/// rows of each type, changed in their sides without changing type, in a
/// minimization and in a maximization problem

static void test_changes_keeping_type( bool max )
{
 const std::string p = max ? "max: " : "min: ";
 std::vector< Row > rows = { { 5 , 5 , 1 , 1 } ,       // =
			     { -INF , 7 , 1 , 2 } ,    // <=
			     { -3 , INF , 1 , -1 } ,   // >=
			     { -INF , INF , 3 , 1 } ,  // free
			     { -INF , 4 , 2 , 1 , true } };  // relaxed
 auto b = root( rows , max );
 auto bsc = attach( b , "BSPar.txt" );
 check_dual( b , rows , max , p + "the rows as they are born" );

 auto & l = link( b );

 // one side at a time, and both
 l[ 0 ].set_both( 6 );
 rows[ 0 ].lhs = rows[ 0 ].rhs = 6;
 l[ 1 ].set_rhs( 8 );
 rows[ 1 ].rhs = 8;
 l[ 2 ].set_lhs( -2 );
 rows[ 2 ].lhs = -2;
 l[ 4 ].set_rhs( 9 );  // a relaxed row stays without a Lagrangian term
 rows[ 4 ].rhs = 9;
 check_dual( b , rows , max , p + "one side changed" );

 // through a ranged state that is gone by the time compute() is called:
 // the two sides of the equality one after the other, a finite LHS given
 // to the <= row and taken away, a finite RHS given to the >= row and
 // taken away
 l[ 0 ].set_rhs( 9 );
 l[ 0 ].set_lhs( 9 );
 rows[ 0 ].lhs = rows[ 0 ].rhs = 9;
 l[ 1 ].set_lhs( 1 );
 l[ 1 ].set_rhs( 10 );
 l[ 1 ].set_lhs( -INF );
 rows[ 1 ].rhs = 10;
 l[ 2 ].set_rhs( 5 );
 l[ 2 ].set_lhs( -4 );
 l[ 2 ].set_rhs( INF );
 rows[ 2 ].lhs = -4;
 check_dual( b , rows , max , p + "sides changed through a ranged row" );

 detach( b , bsc );
 }

/*--------------------------------------------------------------------------*/
/// each change of type is refused, again at the second call, and the
/// Lagrangian Dual is the right one once the type is back

static void test_changes_of_type( bool max )
{
 const std::string p = max ? "max: " : "min: ";
 std::vector< Row > rows = { { 5 , 5 , 1 , 1 } ,       // =
			     { -INF , 7 , 1 , 2 } ,    // <=
			     { -3 , INF , 1 , -1 } ,   // >=
			     { -INF , INF , 3 , 1 } };  // free
 auto b = root( rows , max );
 auto bsc = attach( b , "BSPar.txt" );
 check_dual( b , rows , max , p + "the rows as they are born" );

 auto & l = link( b );

 // a function that refuses the change twice, undoes it with undo, and
 // checks that the Lagrangian Dual is the one of rows
 const auto refused = [ & ]( const std::string & what , auto undo ) {
  check_refused< std::logic_error >( b , p + what );
  check_refused< std::logic_error >( b , p + what + ", second call" );
  undo();
  check_dual( b , rows , max , p + what + ", undone" );
  };

 // a finite LHS given to the <= row, which becomes ranged
 l[ 1 ].set_lhs( 2 );
 refused( "<= row made ranged" , [ & ]() { l[ 1 ].set_lhs( -INF ); } );

 // the same row made an equality
 l[ 1 ].set_lhs( 7 );
 refused( "<= row made an equality" , [ & ]() { l[ 1 ].set_lhs( -INF ); } );

 // the same row turned into a >= one
 l[ 1 ].set_lhs( 3 );
 l[ 1 ].set_rhs( INF );
 refused( "<= row turned into a >= one" ,
	  [ & ]() { l[ 1 ].set_rhs( 7 ); l[ 1 ].set_lhs( -INF ); } );

 // the same row made free
 l[ 1 ].set_rhs( INF );
 refused( "<= row made free" , [ & ]() { l[ 1 ].set_rhs( 7 ); } );

 // the same row relaxed
 l[ 1 ].relax( true );
 refused( "<= row relaxed" , [ & ]() { l[ 1 ].relax( false ); } );

 // a finite RHS given to the >= row, which becomes ranged
 l[ 2 ].set_rhs( 1 );
 refused( ">= row made ranged" , [ & ]() { l[ 2 ].set_rhs( INF ); } );

 // the two sides of the equality moved apart
 l[ 0 ].set_lhs( 4 );
 refused( "equality made ranged" , [ & ]() { l[ 0 ].set_lhs( 5 ); } );

 // a side of the equality set to infinity
 l[ 0 ].set_rhs( INF );
 refused( "equality made a >= row" , [ & ]() { l[ 0 ].set_rhs( 5 ); } );

 // a side given to the free row
 l[ 3 ].set_rhs( 1 );
 refused( "free row made a <= one" , [ & ]() { l[ 3 ].set_rhs( INF ); } );

 // and finally a change that is not undone, but done again in the other
 // direction: an equality that is not the original one
 l[ 0 ].set_lhs( 2 );
 check_refused< std::logic_error >( b , p + "equality made ranged again" );
 l[ 0 ].set_rhs( 2 );
 rows[ 0 ].lhs = rows[ 0 ].rhs = 2;
 check_dual( b , rows , max , p + "equality moved to another value" );

 detach( b , bsc );
 }

/*--------------------------------------------------------------------------*/
/// the constant term of the Objective of the root (which has no Variable)
/// is that of the Objective of the Lagrangian Dual, when the Solver is
/// attached and after it changes

static void test_objective_constant( bool max )
{
 const std::string p = max ? "max: " : "min: ";
 std::vector< Row > rows = { { -INF , 7 , 1 , 2 } , { 5 , 5 , 1 , 1 } };
 auto b = root( rows , max , 7 );
 auto bsc = attach( b , "BSPar.txt" );

 const auto check_constant = [ & ]( double ct , const std::string & what ) {
  check_dual( b , rows , max , p + what );
  // the last two compute() are those of the two Solver
  for( Index k = 0 ; k < 2 ; ++k ) {
   const auto c = Constants[ Constants.size() - 2 + k ];
   check( c == ct , p + what + " (Solver " + std::to_string( k ) +
	  "): the constant term of the Lagrangian Dual is " +
	  std::to_string( c ) + " instead of " + std::to_string( ct ) );
   }
  };

 check_constant( 7 , "the constant term of the root" );

 static_cast< LinearFunction * >( static_cast< FRealObjective * >(
		   b->get_objective() )->get_function() )->set_constant_term( 9 );
 link( b )[ 0 ].set_rhs( 8 );
 rows[ 0 ].rhs = 8;
 check_constant( 9 , "the constant term of the root changed" );

 detach( b , bsc );
 }

/*--------------------------------------------------------------------------*/
/// dynamic rows: removed one at a time, a range of them and a subset of
/// them, one of which has no term in the first component, and changed after
/// that; a ranged one is refused, and once it is removed it is as if it had
/// never been

static void test_dynamic_rows( void )
{
 std::vector< Row > rows = { { -INF , 7 , 1 , 2 } };
 auto b = root( rows , false );
 auto bsc = attach( b , "BSPar.txt" );
 auto dlink = b->get_dynamic_constraint< FRowConstraint >( "dlink" );

 const auto add = [ & ]( const std::vector< Row > & nr ) {
  std::list< FRowConstraint > nc( nr.size() );
  auto ncit = nc.begin();
  for( const auto & d : nr )
   set_row( *( ncit++ ) , d , b->get_nested_Block( 0 ) ,
	    b->get_nested_Block( 1 ) );
  b->add_dynamic_constraints( *dlink , nc );
  rows.insert( rows.end() , nr.begin() , nr.end() );
  };

 // five dynamic rows, the third one without the first component, which
 // therefore has no Lagrangian term there
 add( { { 4 , 4 , 1 , 3 } ,        // =
	{ -1 , INF , 2 , 1 } ,     // >=
	{ -INF , 6 , 0 , 1 } ,     // <=, second component only
	{ -INF , 5 , -1 , 1 } ,    // <=
	{ 2 , INF , 3 , 1 } } );   // >=
 check_dual( b , rows , false , "five dynamic rows added" );

 // the first two removed, which is a range of multipliers, and the fourth
 // one changed in its RHS
 b->remove_dynamic_constraint( *dlink , dlink->begin() );
 b->remove_dynamic_constraint( *dlink , dlink->begin() );
 std::next( dlink->begin() )->set_rhs( 8 );
 rows = { rows[ 0 ] , rows[ 3 ] , rows[ 4 ] , rows[ 5 ] };
 rows[ 2 ].rhs = 8;
 check_dual( b , rows , false , "a range of dynamic rows removed" );

 // the one without the first component removed alone, and the last one
 // changed in its LHS
 b->remove_dynamic_constraint( *dlink , dlink->begin() );
 dlink->back().set_lhs( 1 );
 rows = { rows[ 0 ] , rows[ 2 ] , rows[ 3 ] };
 rows[ 2 ].lhs = 1;
 check_dual( b , rows , false , "a dynamic row with no term removed" );

 // two more added, then the first and the third of the four removed, which
 // is not a range
 add( { { 0 , 0 , 1 , -1 } ,       // =
	{ -INF , 9 , 2 , 0.5 } } );  // <=
 check_dual( b , rows , false , "two more dynamic rows added" );
 b->remove_dynamic_constraint( *dlink , dlink->begin() );
 b->remove_dynamic_constraint( *dlink , std::next( dlink->begin() ) );
 rows = { rows[ 0 ] , rows[ 2 ] , rows[ 4 ] };
 check_dual( b , rows , false , "a subset of dynamic rows removed" );

 // a change of type of a dynamic row is refused as that of a static one
 dlink->front().set_rhs( 3 );
 check_refused< std::logic_error >( b , "a >= dynamic row made ranged" );
 dlink->front().set_rhs( INF );
 check_dual( b , rows , false , "the >= dynamic row back as it was" );

 // a ranged dynamic row, refused with either value of int_LDSlv_NNMult
 std::list< FRowConstraint > rc( 1 );
 set_row( rc.front() , { 1 , 3 , 1 , 1 } , b->get_nested_Block( 0 ) ,
	  b->get_nested_Block( 1 ) );
 b->add_dynamic_constraints( *dlink , rc );
 check_refused< std::invalid_argument >( b , "a ranged dynamic row" );

 // removed, it is as if it had never been
 b->remove_dynamic_constraint( *dlink , std::prev( dlink->end() ) );
 check_dual( b , rows , false , "the ranged dynamic row removed" );

 detach( b , bsc );
 }

/*--------------------------------------------------------------------------*/
/// with intRecursive, the rows of the two sons of the root, each over the
/// two components below it, are relaxed after those of the root, and their
/// changes reach the Lagrangian Dual

static void test_recursive( void )
{
 auto b = new OwnBlock();
 for( Index k = 0 ; k < 2 ; ++k ) {
  auto s = new OwnBlock();
  s->add_nested_Block( component( 1 , false ) );
  s->add_nested_Block( component( 2 , false ) );
  b->add_nested_Block( s );
  }

 auto leaf = [ & ]( Index k , Index h ) {
  return( b->get_nested_Block( k )->get_nested_Block( h ) );
  };

 std::vector< Row > rows = { { -INF , 8 , 1 , 1 } ,   // the root
			     { 2 , INF , 1 , 1 } ,    // the first son
			     { 3 , 3 , 1 , 1 } };     // the second son

 auto rl = new std::vector< FRowConstraint >( 1 );
 set_row( ( *rl )[ 0 ] , rows[ 0 ] , leaf( 0 , 0 ) , leaf( 1 , 0 ) );
 b->add_static_constraint( *rl , "link" );
 owned( b->get_static_constraint_groups() , rl );
 empty_objective( b , false );

 for( Index k = 0 ; k < 2 ; ++k ) {
  auto s = b->get_nested_Block( k );
  auto sl = new std::vector< FRowConstraint >( 1 );
  set_row( ( *sl )[ 0 ] , rows[ 1 + k ] , leaf( k , 0 ) , leaf( k , 1 ) );
  static_cast< AbstractBlock * >( s )->add_static_constraint( *sl ,
							      "link" );
  owned( s->get_static_constraint_groups() , sl );
  }

 auto bsc = attach( b , "BSPar-rec.txt" );
 check_dual( b , rows , false , "recursive: the rows as they are born" ,
	     false , { true } );

 // a change of a row of each son
 link( b->get_nested_Block( 0 ) )[ 0 ].set_lhs( 1 );
 rows[ 1 ].lhs = 1;
 link( b->get_nested_Block( 1 ) )[ 0 ].set_both( 4 );
 rows[ 2 ].lhs = rows[ 2 ].rhs = 4;
 check_dual( b , rows , false , "recursive: the rows of the sons changed" ,
	     false , { true } );

 // and a change of type there is refused
 link( b->get_nested_Block( 0 ) )[ 0 ].set_rhs( 6 );
 check_refused< std::logic_error >( b ,
				    "recursive: a row of a son made ranged" );
 link( b->get_nested_Block( 0 ) )[ 0 ].set_rhs( INF );
 check_dual( b , rows , false , "recursive: the row of the son back" ,
	     false , { true } );

 detach( b , bsc );
 }

/*--------------------------------------------------------------------------*/
/// with intRecursive, the weights of the sons of the root, 0.5 and 2, go on
/// the components below them while the Lagrangian Dual holds them, times
/// their own (3 for the second component of the first son), with the
/// LagBFunction weighing 1, and the components have their own weight back
/// when they are given back, after compute() and after the Solver is gone

static void test_recursive_weights( void )
{
 auto b = new OwnBlock();
 for( Index k = 0 ; k < 2 ; ++k ) {
  auto s = new OwnBlock();
  s->add_nested_Block( component( 1 , false ) );
  s->add_nested_Block( component( 2 , false ) );
  s->set_objective_weight( k ? 2 : 0.5 , eNoMod );
  b->add_nested_Block( s );
  }

 auto leaf = [ & ]( Index k , Index h ) {
  return( b->get_nested_Block( k )->get_nested_Block( h ) );
  };
 leaf( 0 , 1 )->set_objective_weight( 3 , eNoMod );

 std::vector< Row > rows = { { -INF , 8 , 1 , 1 } ,   // the root
			     { 2 , INF , 1 , 1 } ,    // the first son
			     { 3 , 3 , 1 , 1 } };     // the second son

 auto rl = new std::vector< FRowConstraint >( 1 );
 set_row( ( *rl )[ 0 ] , rows[ 0 ] , leaf( 0 , 0 ) , leaf( 1 , 0 ) );
 b->add_static_constraint( *rl , "link" );
 owned( b->get_static_constraint_groups() , rl );
 empty_objective( b , false );

 for( Index k = 0 ; k < 2 ; ++k ) {
  auto s = b->get_nested_Block( k );
  auto sl = new std::vector< FRowConstraint >( 1 );
  set_row( ( *sl )[ 0 ] , rows[ 1 + k ] , leaf( k , 0 ) , leaf( k , 1 ) );
  static_cast< AbstractBlock * >( s )->add_static_constraint( *sl ,
							      "link" );
  owned( s->get_static_constraint_groups() , sl );
  }

 const std::vector< double > own = { 1 , 3 , 1 , 1 };
 const std::vector< double > held = { 0.5 , 1.5 , 2 , 2 };
 auto check_own = [ & ]( const std::string & what ) {
  for( Index i = 0 ; i < 4 ; ++i ) {
   auto l = leaf( i / 2 , i % 2 );
   check( ( l->get_f_Block() == b->get_nested_Block( i / 2 ) ) &&
	  ( l->get_objective_weight() == own[ i ] ) ,
	  what + ": component " + std::to_string( i ) + " has weight " +
	  std::to_string( l->get_objective_weight() ) + " instead of " +
	  std::to_string( own[ i ] ) );
   }
  };

 auto bsc = attach( b , "BSPar-rec.txt" );
 check_own( "recursive weights: after set_Block()" );
 check_dual( b , rows , false , "recursive weights: compute()" , false ,
	     { true } );
 const auto & w = Weights.back();
 check( w.size() == 4 , "recursive weights: " + std::to_string( w.size() ) +
	" components instead of 4" );
 for( Index i = 0 ; ( i < w.size() ) && ( i < 4 ) ; ++i )
  check( ( w[ i ].first == 1 ) && ( w[ i ].second == held[ i ] ) ,
	 "recursive weights: within compute() component " +
	 std::to_string( i ) + " has weight " + std::to_string( w[ i ].second ) +
	 " and its LagBFunction " + std::to_string( w[ i ].first ) +
	 " instead of " + std::to_string( held[ i ] ) + " and 1" );
 check_own( "recursive weights: after compute()" );

 // the Solver gone, the components are with their fathers for good
 bsc->apply( b );
 delete bsc;
 check_own( "recursive weights: after the Solver is gone" );
 delete b;
 }

/*--------------------------------------------------------------------------*/
/// with intPushCostToOwner 0 and vintWhichPushCost { 3 , 1 , 3 } (those of
/// BSPar-push.txt), the LagBFunction of the components 1 and 3 of 5 have
/// intPushCostToOwner 0 and the others 1

static void test_push_cost( void )
{
 auto b = new OwnBlock();
 for( Index h = 0 ; h < 5 ; ++h )
  b->add_nested_Block( component( 1 + h , false ) );

 auto rl = new std::vector< FRowConstraint >( 1 );
 set_row( ( *rl )[ 0 ] , { -INF , 8 , 1 , 1 } , b->get_nested_Block( 0 ) ,
	  b->get_nested_Block( 1 ) );
 b->add_static_constraint( *rl , "link" );
 owned( b->get_static_constraint_groups() , rl );
 empty_objective( b , false );

 auto bsc = attach( b , "BSPar-push.txt" );
 PushCosts.clear();
 b->get_registered_solvers().front()->compute();
 const std::vector< int > expect = { 1 , 0 , 1 , 0 , 1 };
 check( ( PushCosts.size() == 1 ) && ( PushCosts.back() == expect ) ,
	"intPushCostToOwner with vintWhichPushCost" );

 detach( b , bsc );
 }

/*--------------------------------------------------------------------------*/
/// a component that can be copied, as int_LDSlv_iBCopy needs: its R3 Block
/// with no Configuration is a component with the same cost

class CopyComponent : public OwnBlock {
 public:
 explicit CopyComponent( double c , Block * father = nullptr )
  : OwnBlock( father ) , f_c( c ) {
  auto x = new std::vector< ColVariable >( 1 );
  add_static_variable( *x , "x" );
  owned( get_static_variable_groups() , x );
  auto obj = new FRealObjective();
  obj->set_function( new LinearFunction(
		   LinearFunction::v_coeff_pair( { { & ( *x )[ 0 ] , c } } ) ) );
  obj->set_sense( Objective::eMin , eNoMod );
  set_objective( obj );
  }

 Block * get_R3_Block( Configuration * r3bc = nullptr ,
		       Block * base = nullptr ,
		       Block * father = nullptr ) override {
  if( r3bc || base )
   return( AbstractBlock::get_R3_Block( r3bc , base , father ) );
  return( new CopyComponent( f_c , father ) );
  }

 private:
 double f_c;
 };

/*--------------------------------------------------------------------------*/
/// the root Block of two CopyComponent, with the static rows in "link"

static AbstractBlock * copy_root( const std::vector< Row > & rows )
{
 auto b = new OwnBlock();
 b->add_nested_Block( new CopyComponent( 1 ) );
 b->add_nested_Block( new CopyComponent( 2 ) );
 auto l = new std::vector< FRowConstraint >( rows.size() );
 for( Index i = 0 ; i < rows.size() ; ++i )
  set_row( ( *l )[ i ] , rows[ i ] , b->get_nested_Block( 0 ) ,
	   b->get_nested_Block( 1 ) );
 b->add_static_constraint( *l , "link" );
 owned( b->get_static_constraint_groups() , l );
 empty_objective( b , false );
 return( b );
 }

/*--------------------------------------------------------------------------*/
/// with the sub-Block copied (int_LDSlv_iBCopy 1, BSPar-copy.txt) each
/// sub-Block has the UpdateSolver that forwards its Modification to the
/// copy, which has to go with the LagrangianDualSolver: after detaching it
/// the sub-Block have no Solver, and a change of the cost of one of them,
/// which would otherwise be forwarded to a deleted copy, reaches nobody;
/// then a LagrangianDualSolver can be attached again

static void test_copy_detach( void )
{
 const std::vector< Row > rows = { { 5 , 5 , 1 , 1 } };
 auto b = copy_root( rows );
 auto bsc = attach( b , "BSPar-copy.txt" );
 check_dual( b , rows , false , "copied sub-Block" , false , { false } );

 for( Index i = 0 ; i < 2 ; ++i )
  check( b->get_nested_Block( i )->get_registered_solvers().size() == 1 ,
	 "copied sub-Block: sub-Block " + std::to_string( i ) + " has " +
	 std::to_string( b->get_nested_Block( i )->get_registered_solvers()
			 .size() ) + " Solver instead of its UpdateSolver" );

 bsc->apply( b );
 delete bsc;
 for( Index i = 0 ; i < 2 ; ++i )
  check( b->get_nested_Block( i )->get_registered_solvers().empty() ,
	 "copied sub-Block: after detaching, sub-Block " + std::to_string( i ) +
	 " has " + std::to_string( b->get_nested_Block( i )
				   ->get_registered_solvers().size() ) +
	 " Solver" );

 auto lf = static_cast< LinearFunction * >( static_cast< FRealObjective * >(
		      b->get_nested_Block( 0 )->get_objective() )->get_function() );
 lf->modify_coefficient( 0 , 3 );

 bsc = attach( b , "BSPar-copy.txt" );
 check_dual( b , rows , false , "copied sub-Block attached again" , false ,
	     { false } );
 detach( b , bsc );
 }

/*--------------------------------------------------------------------------*/
/// str_LagBF_BSCfg is read again at each set_Block(): the LagrangianDualSolver
/// of BSPar-reread.txt, with the "meta" InnerBSCfg-meta.txt that matches no
/// component, is detached and attached again, after which it has to keep one
/// copy of it, not two; detached, given the plain InnerBSCfg-count.txt by
/// LDCfg-plain.txt and attached again, each LagBFunction has to have a clone
/// of it besides its own copy, and none once the Solver is gone. The copies
/// are counted by the CountCfg inside InnerBSCfg-count.txt.

static void test_default_BSCfg_reread( void )
{
 auto b = root( { { 5 , 5 , 1 , 1 } } , false );
 const int alive = CountCfg::alive;
 auto bsc = attach( b , "BSPar-reread.txt" );
 auto lds = static_cast< LagrangianDualSolver * >(
				       b->get_registered_solvers().front() );

 // the LagBFunction that have a BlockSolverConfig still to be applied
 auto pending = [ & ]( void ) {
  Index n = 0;
  for( auto sb : lds->get_inner_Solver()->get_Block()->get_nested_Blocks() ) {
   const auto lbf = static_cast< LagBFunction * >(
	  static_cast< FRealObjective * >( sb->get_objective() )->get_function() );
   if( lbf->has_inner_Solver_source() && ( ! lbf->get_inner_Solver() ) )
    ++n;
   }
  return( n );
  };

 auto expect = [ & ]( int copies , Index lbf , const std::string & what ) {
  const auto c = CountCfg::alive - alive;
  check( c == copies , "str_LagBF_BSCfg " + what + ": " + std::to_string( c )
	 + " copies of InnerBSCfg-count.txt instead of " +
	 std::to_string( copies ) );
  const auto p = pending();
  check( p == lbf , "str_LagBF_BSCfg " + what + ": " + std::to_string( p ) +
	 " LagBFunction with a BlockSolverConfig instead of " +
	 std::to_string( lbf ) );
  };

 expect( 1 , 0 , "meta" );

 lds->set_Block( nullptr );
 lds->set_Block( b );
 expect( 1 , 0 , "meta, attached again" );

 lds->set_Block( nullptr );
 std::unique_ptr< Configuration > c(
			      Configuration::deserialize( "LDCfg-plain.txt" ) );
 auto cc = dynamic_cast< ComputeConfig * >( c.get() );
 check( cc , "LDCfg-plain.txt is a ComputeConfig" );
 if( cc )
  lds->set_ComputeConfig( cc );
 lds->set_Block( b );
 expect( 3 , 2 , "plain after meta" );

 lds->set_Block( nullptr );
 lds->set_Block( b );
 expect( 3 , 2 , "plain, attached again" );

 detach( b , bsc );
 check( CountCfg::alive == alive , "str_LagBF_BSCfg: " +
	std::to_string( CountCfg::alive - alive ) +
	" copies of InnerBSCfg-count.txt left after the Solver is gone" );
 }

/*--------------------------------------------------------------------------*/
/// a component whose Variable is in [ 0 , ub ] by a BoxConstraint (none if
/// ub is infinite), with cost c and constant term ct

static AbstractBlock * box_component( double c , bool max , double ub ,
				      double ct )
{
 auto b = new OwnBlock();
 auto x = new std::vector< ColVariable >( 1 );
 b->add_static_variable( *x , "x" );
 owned( b->get_static_variable_groups() , x );
 if( ub < INF ) {
  auto box = new std::vector< BoxConstraint >( 1 );
  ( *box )[ 0 ].set_variable( & ( *x )[ 0 ] );
  ( *box )[ 0 ].set_lhs( 0 , eNoMod );
  ( *box )[ 0 ].set_rhs( ub , eNoMod );
  b->add_static_constraint( *box , "box" );
  owned( b->get_static_constraint_groups() , box );
  }
 auto obj = new FRealObjective();
 obj->set_function( new LinearFunction(
	       LinearFunction::v_coeff_pair( { { & ( *x )[ 0 ] , c } } ) , ct ) );
 obj->set_sense( max ? Objective::eMax : Objective::eMin , eNoMod );
 b->set_objective( obj );
 return( b );
 }

/*--------------------------------------------------------------------------*/
/// the conditional bound of the Lagrangian Dual: the components x_0 in
/// [ 0 , 3 ] with cost 1 and constant term 2 and x_1 in [ 0 , 3 ] (or
/// unbounded) with cost 2, the root with the constant term ct and the rows
/// x_0 + x_1 <= 4 and x_0 - x_1 = 1. The bound is the value of the
/// components on their box with the sense opposite to that of the problem,
/// i.e., 2 + 3 + 6 for a minimization and 2 + 0 + 0 for a maximization,
/// plus ct, which is not in the components; the constant term 2 of x_0 is
/// counted once. It follows a change of ct, and is infinite (+ for a
/// minimization, - for a maximization) if x_1 is unbounded.

static void test_box_bound_constant( bool max )
{
 const std::string p = max ? "max: " : "min: ";
 std::vector< Row > rows = { { -INF , 4 , 1 , 1 } , { 1 , 1 , 1 , -1 } };

 for( double ct : { 7.0 , -4.0 , 0.0 } )
  for( bool bounded : { true , false } ) {
   const auto w = p + "box bound, root constant " + std::to_string( ct ) +
                  ( bounded ? "" : ", x_1 unbounded" );
   auto b = new OwnBlock();
   b->add_nested_Block( box_component( 1 , max , 3 , 2 ) );
   b->add_nested_Block( box_component( 2 , max , bounded ? 3 : INF , 0 ) );
   auto l = new std::vector< FRowConstraint >( rows.size() );
   for( Index i = 0 ; i < rows.size() ; ++i )
    set_row( ( *l )[ i ] , rows[ i ] , b->get_nested_Block( 0 ) ,
	     b->get_nested_Block( 1 ) );
   b->add_static_constraint( *l , "link" );
   owned( b->get_static_constraint_groups() , l );
   empty_objective( b , max , ct );
   auto bsc = attach( b , "BSPar.txt" );

   const double box = max ? 2 : 2 + 3 + 6;
   const double none = max ? - INF : INF;
   const auto check_bound = [ & ]( double e , const std::string & what ) {
    check_dual( b , rows , max , what );
    // the last two compute() are those of the two Solver
    for( Index k = 0 ; k < 2 ; ++k ) {
     const auto v = Bounds[ Bounds.size() - 2 + k ];
     check( v == e , what + " (Solver " + std::to_string( k ) + "): the "
	    "bound of the Lagrangian Dual is " + std::to_string( v ) +
	    " instead of " + std::to_string( e ) );
     }
    };

   check_bound( bounded ? box + ct : none , w );

   static_cast< LinearFunction * >( static_cast< FRealObjective * >(
		b->get_objective() )->get_function() )->set_constant_term(
								     ct + 5 );
   check_bound( bounded ? box + ct + 5 : none ,
		w + ", the root constant changed by 5" );

   detach( b , bsc );
   }
 }

/*--------------------------------------------------------------------------*/
/// intLogVerb of PrimalProximalHeur reads back as it is set: v + 4 * w, v
/// the verbosity of the heuristic and w that of LagrangianDualSolver

static void test_heuristic_log_verbosity( void )
{
 std::unique_ptr< Solver > s( Solver::new_Solver( "PrimalProximalHeur" ) );
 // an inner Solver that keeps intLogVerb, the default one ignoring it
 s->set_par( s->str_par_str2idx( "str_LDSlv_ISName" ) ,
             std::string( "ProbeCDASolver" ) );
 const auto par = s->int_par_str2idx( "intLogVerb" );
 for( int value : { 0 , 1 , 2 , 3 , 4 , 7 , 12 , 14 , 25 } ) {
  s->set_par( par , value );
  check( s->get_int_par( par ) == value , "PrimalProximalHeur: intLogVerb "
         "set to " + std::to_string( value ) + " reads back as " +
         std::to_string( s->get_int_par( par ) ) );
  }
 }

/*--------------------------------------------------------------------------*/
/// str_LagBF_CCfg: the two LagrangianDualSolver of BSPar-ccfg.txt give
/// their LagBFunction intPoolSides 0 (none given) and 1 (LDCfg-sides.txt);
/// then each of the wrong files has to make set_ComputeConfig() of a new
/// LagrangianDualSolver throw std::invalid_argument with its own message

static void test_lagbf_ccfg( void )
{
 auto b = root( { { -INF , 4 , 1 , 1 } } , false );
 auto bsc = attach( b , "BSPar-ccfg.txt" );
 const std::vector< int > expect = { 0 , 1 };
 const auto & slvs = b->get_registered_solvers();
 check( slvs.size() == expect.size() , "str_LagBF_CCfg: two Solver" );
 Index k = 0;
 for( auto s : slvs ) {
  if( k >= expect.size() )
   break;
  auto lds = static_cast< LagrangianDualSolver * >( s );
  auto dual = lds->get_inner_Solver()->get_Block();
  for( auto sb : dual->get_nested_Blocks() ) {
   auto lbf = static_cast< LagBFunction * >( static_cast< FRealObjective * >(
					   sb->get_objective() )->get_function() );
   const auto v = lbf->get_int_par( LagBFunction::intPoolSides );
   check( v == expect[ k ] , "str_LagBF_CCfg: intPoolSides of Solver " +
	  std::to_string( k ) + " is " + std::to_string( v ) + ", not " +
	  std::to_string( expect[ k ] ) );
   }
  ++k;
  }
 detach( b , bsc );

 const std::string pre = "LagrangianDualSolver::set_par: str_LagBF_CCfg ";
 const std::vector< std::pair< std::string , std::string > > cases = {
  { "none" , "LBFCfg-none.txt cannot read" } ,
  { "type" , "LBFCfg-type.txt is not a ComputeConfig" } ,
  { "full" , "LBFCfg-full.txt is not differential" } ,
  { "extra" , "LBFCfg-extra.txt has an extra Configuration" } ,
  { "inner" , "LBFCfg-inner.txt intMaxIter is not a parameter that "
              "str_LagBF_CCfg may set" } ,
  { "push" , "LBFCfg-push.txt intPushCostToOwner is not a parameter that "
             "str_LagBF_CCfg may set" } ,
  { "relacc" , "LBFCfg-relacc.txt dblRelAcc is not a parameter that "
               "str_LagBF_CCfg may set" } ,
  { "chk" , "LBFCfg-chk.txt strChkCfg LBFChkCfg-none.txt cannot be read" } };

 for( const auto & [ name , msg ] : cases ) {
  const std::string file = "LDCfg-" + name + ".txt";
  std::unique_ptr< Configuration > c( Configuration::deserialize( file ) );
  auto cc = dynamic_cast< ComputeConfig * >( c.get() );
  check( cc , file + " is a ComputeConfig" );
  if( ! cc )
   continue;
  std::unique_ptr< Solver > s( Solver::new_Solver( "LagrangianDualSolver" ) );
  std::string what = "nothing";
  try {
   s->set_ComputeConfig( cc );
   }
  catch( const std::invalid_argument & e ) {
   what = e.what();
   }
  catch( const std::exception & e ) {
   what = std::string( "not std::invalid_argument: " ) + e.what();
   }
  check( what == pre + msg , file + ": thrown " + what + ", not " + pre +
	 msg );
  // the previous (empty) file is kept
  const auto idx = s->str_par_str2idx( "str_LagBF_CCfg" );
  check( s->get_str_par( idx ).empty() , file + ": str_LagBF_CCfg " +
	 s->get_str_par( idx ) + " kept" );
  }
 }

/*--------------------------------------------------------------------------*/
/// the parameters that come after those of CDASolver: intPoolLog and
/// str_LagBF_CCfg of LagrangianDualSolver, and those of the derived
/// classes, whose indices follow them, read back by index as they are set
/// and have their own index by name

static void test_parameter_indices( void )
{
 for( const std::string cls : { "LagrangianDualSolver" ,
				"PrimalProximalHeur" ,
				"LagrangianDualRelaxationSolver" } ) {
  std::unique_ptr< Solver > s( Solver::new_Solver( cls ) );
  std::vector< std::string > ints = { "intPoolLog" };
  std::vector< std::string > strs = { "str_LagBF_CCfg" };
  if( cls != "LagrangianDualSolver" ) {
   ints.push_back( "intUseWarmStartPSol" );
   strs.push_back( "strWarmStartBSC" );
   }
  if( cls == "LagrangianDualRelaxationSolver" ) {
   ints.push_back( "intApplyStrategy" );
   strs.push_back( "strStrongLog" );
   }

  std::vector< Solver::idx_type > seen;
  for( const auto & n : ints ) {
   const auto idx = s->int_par_str2idx( n );
   check( idx < Inf< Solver::idx_type >() , cls + ": " + n + " has an index" );
   if( idx == Inf< Solver::idx_type >() )
    continue;
   check( s->int_par_idx2str( idx ) == n , cls + ": " + n + " by index is " +
	  s->int_par_idx2str( idx ) );
   s->set_par( idx , 1 );
   check( s->get_int_par( idx ) == 1 , cls + ": " + n + " set to 1 reads " +
	  std::to_string( s->get_int_par( idx ) ) );
   check( std::find( seen.begin() , seen.end() , idx ) == seen.end() ,
	  cls + ": " + n + " has the index of another one" );
   seen.push_back( idx );
   }

  seen.clear();
  for( const auto & n : strs ) {
   const auto idx = s->str_par_str2idx( n );
   check( idx < Inf< Solver::idx_type >() , cls + ": " + n + " has an index" );
   if( idx == Inf< Solver::idx_type >() )
    continue;
   check( s->str_par_idx2str( idx ) == n , cls + ": " + n + " by index is " +
	  s->str_par_idx2str( idx ) );
   // str_LagBF_CCfg reads its file, so it is given one that is right
   const std::string v = n == "str_LagBF_CCfg" ? "LBFCfg-sides.txt" :
                                                 "probe.txt";
   s->set_par( idx , std::string( v ) );
   check( s->get_str_par( idx ) == v , cls + ": " + n + " set to " + v +
	  " reads " + s->get_str_par( idx ) );
   check( std::find( seen.begin() , seen.end() , idx ) == seen.end() ,
	  cls + ": " + n + " has the index of another one" );
   seen.push_back( idx );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/// set_Block() called twice and the Solver then detached, with the sub-Block
/// evicted (BSPar.txt) and copied (BSPar-copy.txt), and the Block deleted,
/// have to give back all the memory they take: the LagBFunction of the
/// components, the FRealObjective holding them and that of the Lagrangian
/// Dual, which no AbstractBlock deletes [see Block::set_objective()], and
/// the containers of the Lagrangian variables. The count of the live
/// allocations is taken after a first round, which leaves behind what is
/// made once and for all (e.g., the factories), and has to be the same
/// after each of two more rounds.

/// true if Live counts what the libraries allocate and free: it does not
/// on a platform where each shared library has its own operator new, nor
/// under a tool that replaces it in turn (e.g., valgrind)

static bool counts_allocations( void )
{
 const long before = Live.load();
 auto probe = Configuration::deserialize( "LDCfg.txt" );
 const bool counted = ( Live.load() > before );
 delete probe;
 return( counted && ( Live.load() == before ) );
 }

/*--------------------------------------------------------------------------*/
/// set_Block() twice and the detach give back all that they take, with the
/// sub-Block evicted and copied

static void test_no_leak_on_set_Block( void )
{
 if( ! counts_allocations() ) {
  std::cout << "set_Block() twice and detached: the libraries do not "
	    << "allocate through the operator new of the test, not counted"
	    << std::endl;
  return;
  }

 const std::vector< Row > rows = { { 5 , 5 , 1 , 1 } , { -INF , 7 , 1 , 2 } };

 for( bool copy : { false , true } ) {
  const auto round = [ & ]( void ) {
   auto b = copy ? copy_root( rows ) : root( rows , false );
   auto bsc = attach( b , copy ? "BSPar-copy.txt" : "BSPar.txt" );
   for( auto s : b->get_registered_solvers() )
    s->set_Block( b );
   detach( b , bsc );
   };

  round();
  const long live = Live.load();
  for( int r = 0 ; r < 2 ; ++r ) {
   round();
   const long left = Live.load() - live;  // before the message is made
   check( left == 0 , std::string( "set_Block() twice and detached, "
	  "sub-Block " ) + ( copy ? "copied" : "evicted" ) + ": round " +
	  std::to_string( r + 1 ) + " leaves " + std::to_string( left ) +
	  " allocations behind" );
   }
  }
 }

/*--------------------------------------------------------------------------*/
/// a set_Block() that throws leaves the components with their fathers and
/// the Solver without a Block, and the Solver and the Block can be deleted:
/// with the sub-Block evicted, once the LagBFunction of the second
/// component is made (its sense differs from that of the first) and once
/// all are made (a relaxed cone); with the sub-Block copied, once all are
/// made (a relaxed cone), before any is (the first component has no R3
/// Block) and once the first one is (the second component has none)

static void test_throw_in_set_Block( void )
{
 const bool counted = counts_allocations();
 const std::vector< Row > rows = { { 5 , 5 , 1 , 1 } };

 enum { eSenses , eCone , eNoR3 , eNoR3Second };
 const char * what[] = { "the senses" , "a cone" , "no R3 Block" ,
			 "no R3 Block of the second" };
 const std::vector< std::vector< int > > kinds = {
  { eSenses , eCone } , { eCone , eNoR3 , eNoR3Second } };
 for( bool copy : { false , true } )
  for( int kind : kinds[ copy ] ) {
   const std::string w = std::string( "set_Block() refused for " ) +
    what[ kind ] + ", sub-Block " + ( copy ? "copied" : "evicted" );

   auto c = Configuration::deserialize( copy ? "BSPar-copy.txt"
					      : "BSPar.txt" );
   auto bsc = dynamic_cast< BlockSolverConfig * >( c );
   if( ! bsc ) {
    delete c;
    check( false , w + ": cannot read the BlockSolverConfig" );
    continue;
    }

   AbstractBlock * b;
   if( kind == eNoR3Second ) {  // a CopyComponent, then one with no R3 Block
    b = new OwnBlock();
    b->add_nested_Block( new CopyComponent( 1 ) );
    b->add_nested_Block( component( 2 , false ) );
    auto l = new std::vector< FRowConstraint >( rows.size() );
    for( Index i = 0 ; i < rows.size() ; ++i )
     set_row( ( *l )[ i ] , rows[ i ] , b->get_nested_Block( 0 ) ,
	      b->get_nested_Block( 1 ) );
    b->add_static_constraint( *l , "link" );
    owned( b->get_static_constraint_groups() , l );
    empty_objective( b , false );
    }
   else
    b = ( copy && ( kind == eCone ) ) ? copy_root( rows )
                                      : root( rows , false );
   if( kind == eCone ) {
    auto soc = new std::vector< SOConeConstraint >( 1 );
    ( *soc )[ 0 ].set_affine_map( { var_of( b->get_nested_Block( 0 ) ) ,
				    var_of( b->get_nested_Block( 1 ) ) } ,
				  { { 0 , 0 , 1 } , { 1 , 1 , 1 } } , 2 , {} ,
				  eNoMod );
    b->add_static_constraint( *soc , "soc" );
    owned( b->get_static_constraint_groups() , soc );
    }
   if( kind == eSenses )
    static_cast< FRealObjective * >(
     b->get_nested_Block( 1 )->get_objective() )->set_sense(
						 Objective::eMax , eNoMod );

   const long live = Live.load();
   auto s = Solver::new_Solver( bsc->get_SolverName( 0 ) );
   s->set_ComputeConfig( bsc->get_SolverConfigs()[ 0 ] );
   bool thrown = false;
   try {
    s->set_Block( b );
    }
   catch( const std::exception & ) {
    thrown = true;
    }
   check( thrown , w + ": the Block is accepted" );
   check( ! s->get_Block() , w + ": the Solver keeps the Block" );
   for( Index i = 0 ; i < 2 ; ++i )
    check( b->get_nested_Block( i )->get_f_Block() == b ,
	   w + ": component " + std::to_string( i ) +
	   " is not with its father" );
   delete s;
   const long left = Live.load() - live;  // before the message is made
   check( ( ! counted ) || ( left == 0 ) , w + ": the Solver leaves " +
	  std::to_string( left ) + " allocations behind" );

   delete b;
   delete bsc;
   }
 }

/*--------------------------------------------------------------------------*/
/// a set_Block() in which the n-th allocation throws std::bad_alloc, for
/// each n up to the number of allocations it makes, with the sub-Block
/// evicted and copied: when it throws the components are with their
/// fathers and the Solver without a Block, and once the Solver is deleted
/// another one takes the components, which no claim left behind keeps

static void test_bad_alloc_in_set_Block( void )
{
 if( ! counts_allocations() ) {
  std::cout << "set_Block() out of memory: the libraries do not allocate "
	    << "through the operator new of the test, not tried" << std::endl;
  return;
  }

 const std::vector< Row > rows = { { 5 , 5 , 1 , 1 } , { -INF , 7 , 1 , 2 } };

 for( bool copy : { false , true } ) {
  const std::string w = std::string( "set_Block() out of memory, sub-Block " )
                        + ( copy ? "copied" : "evicted" );
  auto c = Configuration::deserialize( copy ? "BSPar-copy.txt"
					     : "BSPar.txt" );
  auto bsc = dynamic_cast< BlockSolverConfig * >( c );
  if( ! bsc ) {
   delete c;
   check( false , w + ": cannot read the BlockSolverConfig" );
   continue;
   }
  const auto & name = bsc->get_SolverName( 0 );
  const auto cfg = bsc->get_SolverConfigs()[ 0 ];

  bool thrown = true;
  for( long n = 0 ; thrown && ( n < 1000000 ) ; ++n ) {
   auto b = copy ? copy_root( rows ) : root( rows , false );
   auto s = Solver::new_Solver( name );
   s->set_ComputeConfig( cfg );
   thrown = false;
   FailIn = n;
   try {
    s->set_Block( b );
    }
   catch( const std::bad_alloc & ) {
    thrown = true;
    }
   FailIn = -1;
   const std::string wn = w + " at the allocation " + std::to_string( n );
   if( thrown )
    check( ! s->get_Block() , wn + ": the Solver keeps the Block" );
   for( Index i = 0 ; i < 2 ; ++i )
    check( b->get_nested_Block( i )->get_f_Block() == b ,
	   wn + ": component " + std::to_string( i ) +
	   " is not with its father" );
   delete s;

   s = Solver::new_Solver( name );
   s->set_ComputeConfig( cfg );
   try {
    s->set_Block( b );
    s->set_Block( nullptr );
    }
   catch( const std::exception & e ) {
    check( false , wn + ": another Solver cannot take the components: " +
	   e.what() );
    }
   delete s;
   delete b;
   }
  check( ! thrown , w + ": still out of memory after 1000000 allocations" );
  delete bsc;
  }
 }

/*--------------------------------------------------------------------------*/
/*---------------------------------- MAIN ----------------------------------*/
/*--------------------------------------------------------------------------*/

int main( void )
{
 try {
  test_ranged_at_construction();
  test_cone_at_construction();
  test_changes_keeping_type( false );
  test_changes_keeping_type( true );
  test_changes_of_type( false );
  test_changes_of_type( true );
  test_objective_constant( false );
  test_objective_constant( true );
  test_dynamic_rows();
  test_recursive();
  test_recursive_weights();
  test_box_bound_constant( false );
  test_box_bound_constant( true );
  test_push_cost();
  test_copy_detach();
  test_default_BSCfg_reread();
  test_heuristic_log_verbosity();
  test_lagbf_ccfg();
  test_parameter_indices();
  test_no_leak_on_set_Block();
  test_throw_in_set_Block();
  test_bad_alloc_in_set_Block();
  }
 catch( const std::exception & e ) {
  std::cout << "FAILED: exception " << e.what() << std::endl;
  return( 1 );
  }

 if( failures ) {
  std::cout << failures << " checks FAILED" << std::endl;
  return( 1 );
  }

 std::cout << "all checks passed" << std::endl;
 return( 0 );
 }

/*--------------------------------------------------------------------------*/
/*------------------------- End File test.cpp ------------------------------*/
/*--------------------------------------------------------------------------*/
