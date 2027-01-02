# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

### Added

- `holders_test` (CMake and makefile), with `BSPar-nest.txt`,
  `InnerBSCfg-nest.txt`, `BSPar-subgraft.txt`, `InnerBSCfg-subgraft.txt`,
  `BSPar-graft.txt`, `InnerBSCfg-graft.txt`, `LDCfg-graft.txt` and
  `LDCfg-hold.txt`, in which a `LagrangianDualSolver` inside another one
  sees the weight of a component changed while it computes, the weights of
  components whose `Solver` moves a sub-`Block` of theirs under a `Block`
  of its own, as `BendersBFunction` does with its subproblems, change
  while they are with their father and while they are held, and two
  `LagrangianDualSolver` share components that a `Solver` of theirs moves
  under a `Block` of its own, as `BendersDecompositionSolver` does with its
  master

- `concurrent_compute_test` (CMake and makefile), with `BSPar-race.txt` and
  `LDCfg-gate.txt`, in which two `LagrangianDualSolver` on the same `Block`
  compute in two threads, their inner `Solver` checking that the
  components are held by the one that computes

- `vstr_LDSl_LagrSol` of `LagrangianDualSolver`: in the sub-`Block` whose
  `classname()` it lists, `get_var_solution()` writes an optimal solution of
  their Lagrangian subproblem at the multipliers of the bound, rather than
  that of the convexified problem, which need not satisfy the relaxed
  constraints; empty by default; `lagrangian_solution_test` checks it, with
  one `LagrangianDualSolver` of `BSPar-lagr.txt` per case

- with `vstr_LDSl_LagrSol`, `get_dual_solution()` writes the duals of the
  easy components of those classes at the multipliers of the bound, rather
  than those of the last master problem, which are left, and the log says
  so, if the `Solver` of the component gives none; `lagrangian_solution_test`
  checks them

- `reweight_test` (CMake and makefile), which solves the Lagrangian Dual of
  a small linear program, changes the weights of a component, or of its
  sub-`Block`, with `set_weight()` and solves it again, the bound having to
  be the optimal value with the new weights, as a solve from scratch gives

- `easy_duals_test` (CMake and makefile), which solves a small linear
  program whose components are all easy in the `BundleSolver` and checks
  that `get_dual_solution()` throws without `int_InnerS_WVarSCfg` and that
  with it the duals of the components give a valid cut

- `str_LagBF_CCfg`, the file of a `ComputeConfig` (or of a "meta" one, by
  the `classname()` of the inner `Block`, as `str_LagBF_BSCfg`) that
  `set_Block()` applies to every `LagBFunction` after its
  `BlockSolverConfig`, e.g., `intPoolSides` 1; only the parameters that the
  `LagBFunction` keeps for itself may be in it, and `set_par()` reads and
  checks the file, throwing `std::invalid_argument` and keeping the previous
  one if it cannot be read, is not a differential `ComputeConfig`, has an
  "extra" `Configuration`, sets another parameter or names a `strChkCfg`
  that cannot be read

- `intPoolLog`, which at the end of each `compute()` writes in the log one
  line with the entries of the global pools of the `LagBFunction` that
  followed a change of the sides and those that a change of the inner
  `Block` made invalid, whence deleted, since the previous line

- `test_lagbf_ccfg()` and `test_parameter_indices()` in
  `LagrangianDualSolver_unit_test`, with `BSPar-ccfg.txt`,
  `LDCfg-<case>.txt` and `LBFCfg-<case>.txt`

- `stop_cut_test`, which stops the Lagrangian Dual of a small linear
  program at its iteration limit and checks that the cut made of the bound
  and of the duals of the components is below the value at other
  capacities, with the components evaluated last at the returned
  multipliers by the BundleSolver or solved there again by
  `get_dual_solution()`

- `test/makefile`, which builds `LagrangianDualSolver_unit_test`,
  `partial_solution_test`, `delta_cutoff_test` and `proximal_inplace_test`
  with `BundleSolver`

- `strImproveBSC` of `PrimalProximalHeur`: a Solver (say, a local search)
  that starts from the incumbent, the best solution found since
  `set_Block()`, runs at the end of the first `compute()` and then only at
  the end of a `compute()` where the incumbent has improved since its last
  run, also where `intHeurFreq` of `LagrangianDualRelaxationSolver` skips
  the heuristic; the Solver is made once and kept until the next
  `set_Block()`, so that what it keeps between calls (a pool of solutions)
  survives; off by default

- `intImproveAfter` and `dblImproveAfter` of `PrimalProximalHeur`: the
  first run of the improvement of `strImproveBSC` waits for more than
  `intImproveAfter` calls to `compute()` and for `dblImproveAfter` seconds
  since `set_Block()`, so that a branch-and-bound does not spend the time
  of a local search at the root of an instance it closes fast; 0, the
  default, runs it at the first call as before

- `strRINSBSC`, `intRINSFreq` and `dblRINSAgreeTol` of `PrimalProximalHeur`:
  every `intRINSFreq` calls to `compute()` since `set_Block()`, and when the
  incumbent has improved, the restricted problem where the binaries whose
  value in the convexified solution is within `dblRINSAgreeTol` of that in
  the incumbent are fixed to it, the others free, is solved by the Solver of
  `strRINSBSC` with the incumbent as MIP start (RINS of Danna, Rothberg and
  Le Pape), e.g., a `:MILPSolver` with a limit on the nodes; off by default

- `intRecoveryStart` of `PrimalProximalHeur`: the stages of the primal
  recovery of `strRecoveryBSC` start from the best solution found so far,
  written into the Variables they do not fix and taken back after the
  Solver has run: the stage "free" whatever the Solver is, the stages
  "full" and "ones" when it is not a `:MILPSolver`, so that a heuristic that
  improves the point the Variables hold starts from it

- `intRecoveryPrices` of `PrimalProximalHeur`: before each primal recovery
  the current Lagrangian multipliers are written as the duals of the
  relaxed constraints, by `write_relaxed_duals()` of
  `LagrangianDualSolver`, the last part of `get_dual_solution()`, which
  solves nothing

- `strRecoveryBCfg` of `PrimalProximalHeur`: the restricted problems of the
  primal recovery of `strRecoveryBSC` are solved on a copy of the Block
  configured by this BlockConfig, e.g., with the rows that the formulation
  of the Lagrangian Dual leaves out, the fixings of the Block carried over
  to the copy by position and its solution mapped back; off by default

- `strNodeISCfg` of `LagrangianDualRelaxationSolver`, the file of a
  `ComputeConfig` that the inner `Solver` is given at every `compute()` after
  the first one since `set_Block()`, i.e., at the nodes of a Branch-and-Bound
  whose root is the first call, e.g., fewer iterations and a coarser accuracy
  than at the root; the inner `Solver` gets back its `ComputeConfig` at the
  next first call

- `intWarmStartOnce` of `PrimalProximalHeur`, which runs the warm start of
  `strWarmStartBSC` once, in `set_Block()`, before the Lagrangian Dual is
  formed, so that in a branch-and-bound the continuous relaxation is solved
  at the root and not at every node

- `intDeltaCutOff` of `LagrangianDualRelaxationSolver`: `compute()` fences
  the node with no solve, returning `kCutOff`, when the bound of its last
  solve, recorded in the `LagrangianChange` that leads to it, plus the most
  that the change of the Objective since then can lower it on the box of
  the variables, is beyond the cutoff, provided that no Modification that
  may change the feasible region has come in between, as in a
  Branch-and-Bound within a Lagrangian relaxation, where only the costs
  change; `delta_cutoff_test` checks it on a Block solved for real

- `intHeurFreq` of `LagrangianDualRelaxationSolver`: the heuristic of
  `PrimalProximalHeur` runs at the first `compute()` and then at one every
  `intHeurFreq` of them, 0 meaning at the first only, the others solving
  only the Lagrangian Dual of the original objective, which gives the bound
  and the convexified solution the branching needs

- an entry of `vstrBranchGroups` may be "name[i]" or "name[i:j]", some of
  the variables of the group, and the order of the entries is a priority:
  the candidates are those of the first entry that has a fractional
  variable

- `PrimalProximalHeur` records an integral convexified solution that
  satisfies the rows of the Block by its true cost, which closes the gap of
  a node that it solves

### Changed

- each `LagBFunction` receives the `BlockSolverConfig` of its component
  by `set_inner_BlockSolverConfig()` and registers its inner `Solver`
  itself, at its first `compute()`: the `LagrangianDualSolver` no longer
  looks up the `Solver` it registered in the list of the component, and
  only suspends and resumes those of the `LagBFunction` when two
  `LagrangianDualSolver` share a component; `str_LDBlck_BSCfg` is applied
  to the `Block` and no longer reaches the inner `Block`s
- called by an event handler inside `compute()`, `has_var_solution()`,
  `get_var_solution()`, `has_dual_solution()` and `get_dual_solution()`
  give the current iteration of the inner `Solver`, whose event handlers
  are wrapped so that `in_event_handler()` is true while they run, as the
  rule of `ThinComputeInterface` on the events says: the multipliers are
  its iterate, a component has the solution (and the duals) of its
  `Solver` only if its `LagBFunction` has been evaluated last there, an
  easy component what the inner `Solver` gives, and no component is solved
  again; `get_var_value()` gives the infinity of the sense; outside
  `compute()` nothing changes

- the identity lent to the `BoxSolver` of `box_bound()`, and that lent to
  the `LagBFunction` while `set_Block()` holds the `Block`, are lent, and
  given back, by `Solver::LentId`, the latter also when an exception leaves

- the protected type `LagrangianDualSolver::ModLock` is gone: the active
  locks on the queue of the `Modification`, also those of
  `PrimalProximalHeur`, are taken by the `FlagLock` of SMS++, which does the
  same

- the `BoxSolver` of the conditional bound of the Lagrangian Dual (see
  `box_bound()`) is attached to the inner `Block` of each `LagBFunction`
  for its `compute()` only, and no longer registered and unregistered, so
  that the `Solver` of the `LagBFunction` is not taken for a new one at each
  `compute()` (see `Block::get_Solver_version()` in SMS++)

- the comments say that with `int_LDSlv_iBCopy` a change of a sub-`Block`
  reaches its copy only through its `map_forward_Modification()`, which
  maps the physical `Modification` and not the abstract ones, so that a
  change made to the abstract representation of the sub-`Block` alone is
  not seen by the Lagrangian Dual

- `get_dual_solution()` throws `std::logic_error` when the dual solution of
  a component that the inner Solver handles as an easy one is asked for
  (with `nullptr`, or by any `Configuration` choosing it) and
  `int_InnerS_WVarSCfg` is not a valid index into `vstr_LDSl_Cfg`: those
  duals are written only by `get_var_solution()` of the inner Solver with a
  `Configuration` asking for them, and before they were silently left with
  the values they had, say NaN, which `InvestmentFunction` then rejected;
  the duals of the relaxed constraints alone need no such `Configuration`
  (since SMS++ 0.9.0)

- `intPoolLog` comes after `intRecursive` and `str_LagBF_CCfg` after
  `str_LDBlck_BSCfg`, so the indices of the parameters of the inner `Solver`
  [see `int_par_lds()` and `str_par_lds()`] and those of the derived
  classes (`PrimalProximalHeur`, `LagrangianDualRelaxationSolver`,
  `LagrangianDualRelaxationSolverML`) shift by one; by name nothing changes

- with `intRecursive`, the weight of the `Block`s relaxed above a component
  (e.g., the probability of the scenario of a unit) is put on the component
  itself, times its own weight, while its `LagBFunction` holds it, and the
  own weight is given back with the component to its father; before, it was
  the weight of the `LagBFunction`, which the master problem of a
  `BundleSolver` did not see, so that such a component could not be easy:
  now the recursive dual of `TSSB_EC_CO_Test_TUB.nc4` has its units easy
  (since SMS++ 0.9.0)

- `get_dual_solution()` solves again a component with no dual solution, or
  with one of another point, also after kStopIter and kStopTime, with no
  time limit after kStopTime, so that the dual solution is at the
  multipliers of the bound whatever `compute()` has returned [see
  `CDASolver::has_dual_solution()`]; before, no component was solved again
  after a stop, and its duals could be those of the last trial point

- breaking: the weight of the Variable of a `Block` is renamed its
  constraints weight [see `Block::set_constraints_weight()`], with no alias
  for the old names: `LagrangianDualSolver::variable_weight()` is
  `constraints_weight()` and `handles_variable_weight()` is
  `handles_constraints_weight()`

- the documentation of `LagrangianDualSolver` gives the convexified
  relaxation it solves as a formula and cites Geoffrion 1974 for it, and
  says that `int_LDSlv_NNMult` acts on the relaxed inequality rows alone, the
  multiplier of an equality row being free with either value

- the documentation of `PrimalProximalHeur` writes the proximal term of
  `dbl_penaltyFactor`, its linearization on the binary variables and the
  three attempts of the primal recovery as formulae, and says that 0, the
  default, changes no cost

- the documentation of `LagrangianDualRelaxationSolver` gives the product
  score of `eStrongBranching` and the estimate of the pseudocosts of
  `intBranchEstimate` as formulae, with their sources (Achterberg 2007,
  Benichou et al. 1971), and that of `LagrangianDualRelaxationSolverML`
  gives its listwise loss as a formula and cites Kingma and Ba 2015 for Adam

- the message of `set_Block()` for a `ConeConstraint` of the relaxed
  `Block`, which was refused as a static or dynamic Constraint that is not
  a `FRowConstraint`, now names the cone, whose multiplier would lie in the
  dual cone

- `LagrangianDualRelaxationSolver` chooses the variable to branch upon, runs
  strong branching, writes `strStrongLog`, learns the pseudocosts and gives
  the estimates of the children through the `BranchingRule` of SMS++, which
  holds the code that it had, with the same results; the candidates, the
  evaluation of a child and the `LagrangianChange` of the children stay in
  it
- the Solver of `strRecoveryBSC` of `PrimalProximalHeur` may be any
  Solver, since only its primal solution is read; that of
  `strWarmStartBSC`, whose dual solution starts the multipliers, must still
  be a `CDASolver`

- `intMaxThread` of `PrimalProximalHeur` follows the convention of
  `ThinComputeInterface`: it counts the threads of the consensus recovery
  with the calling one, where it counted them besides it (k now gives the
  k threads that k - 1 gave), 1 is the default and solves the components
  one at a time, and 0 uses one thread per core

- the statistics of `PrimalProximalHeur` are printed on its log at
  verbosity 3 of its own part of `intLogVerb`, rather than on `std::cout`
  when the environment variable `SFDCR_STATS` is set

- the primal recovery of `PrimalProximalHeur` takes the solution of a
  Solver of `strRecoveryBSC` that returns `kLowPrecision`, as a heuristic
  that has found one does, besides those of the status in [ `kOK` ,
  `kError` )

- the makefiles give the shared library of the module by default, a DLL on
  Windows, as CMake does, and its objects with `SMSppSTATIC` [see
  `lib/makefile-shared` of SMS++]

- the "meta" Configuration of `get_var_solution()` and
  `get_dual_solution()` follows the format that `Solver::get_var_solution()`
  describes for every :Solver: a sub-Block is also chosen when a Block below
  it is, getting in `get_dual_solution()` the whole map, which its Solver
  reads from there on, and the Block of this Solver chosen, by its
  `classname()` or by "*", means all the solution, the multipliers of the
  relaxed constraints included; `partial_solution_test` checks it on a
  Block of three levels solved for real

- the library is kept in whoever links it by a source that calls its
  `SMSpp_force_load_` function, the tests and the tools take the static
  libraries whole by the `WHOLE_ARCHIVE` feature of CMake and copy the DLLs
  next to them only where there are any, and the installed run-time path is
  the one of `smspp_install_rpath()`, with no test on the system or on the
  compiler [see `SMSppModule.cmake` of SMS++]; CMake 3.24 or later is needed

- the path of the data relative to the library is the one of the programs
  where the library is a DLL, told by the import library of the platform

- `PrimalProximalHeur` finds the directory of its library, and the data
  installed next to it, by Boost.DLL instead of `dladdr()` and
  `GetModuleHandleExW()`, with no test on the operating system

- the makefiles put `LagrangianDualRelaxationSolverML` in the plugin
  `obj/libLagrangianDualSolverML.so`, as CMake puts it in
  `LagrangianDualSolverML`, so that the library of the module and whoever
  links it need no Torch, which is loaded only when that Solver is asked
  for [see `SMSppSOplugin` in `lib/makefile-shared` of SMS++]

### Fixed

- the testers of `test` delete the `Objective` and the containers of the
  `AbstractBlock` they build, which an `AbstractBlock` does not delete

- `PrimalProximalHeur::set_Block()` deletes the warm-start `Solver` of
  `intWarmStartOnce` also when its `set_Block()` or `compute()` throws,
  where it was leaked, keeping the components it might have taken

- `PrimalProximalHeur` (and `LagrangianDualRelaxationSolver`) reads again
  the coefficients of the `Objective` of the components after a change of
  them made while the components are with their father, whose
  `Modification` `LagrangianDualSolver::add_Modification()` keeps aside for
  the `LagBFunction` out of the queue: it kept the costs read before, so
  that `remove_penalty_terms()` wrote them back in the `Objective` of the
  sub-`Block`, undoing the change for the `Solver` that came after it, and
  the value of a recovered solution was that of the old costs, which a
  `BranchAndXSolver` took as optimal. The battery of
  `GeneralizedAssignmentBlock` with `-K` changing the costs checks it, and
  so does `proximal_inplace_test`, whose `BSPar-prox.txt` attaches a
  `LagrangianDualSolver` after the `PrimalProximalHeur`: the cost of a
  component changes between two `compute()`, and the bound of the
  `LagrangianDualSolver` has to be the optimum with the new cost

- `cleanup_LagrDual()`, i.e., each `set_Block()` after the first one and
  the destructor, deletes the `FRealObjective` of the Lagrangian Dual and
  of its sub-`Block`, and with the latter the `LagBFunction` of the
  components, and `set_Block()` tells the Lagrangian Dual to delete the
  containers of the Lagrangian variables: an `AbstractBlock` deletes
  neither the `Objective` given to it by `set_objective()` nor a container
  it has not been told how to dispose of, and all of them were leaked
  (`LagrangianDualSolver_unit_test` counts the live allocations around two
  `set_Block()` and the detach, with the sub-`Block` evicted and copied,
  and deletes what it builds in memory)

- a `set_Block()` that throws, as it does for a `Block` it refuses, takes
  apart what it has made of the Lagrangian Dual, gives the evicted
  components back to their fathers and leaves the `Solver` without a
  `Block`: a throw after the first `LagBFunction` and before the last one
  left null entries in `v_LBF`, on which the destructor called
  `set_inner_block()` and `set_lazy_inner_BlockSolverConfig()`, and
  components under a lost `LagBFunction`, with the sub-`Block` of the
  Lagrangian Dual of the failing component lost too; with the sub-`Block`
  copied, any throw before the `UpdateSolver` are made had the destructor
  read an empty `v_US`, and a copy that the `BlockConfig` of its component
  refused was not deleted; `cleanup_LagrDual()` skips what has not been
  made (`LagrangianDualSolver_unit_test` refuses a `Block` before any
  `LagBFunction` is made, once part of them are and once all are, with the
  sub-`Block` evicted and copied, and deletes the `Solver`)

- `cleanup_LagrDual()` gives back the claim on the components that
  `hold_components()` adds also when what puts the components back throws:
  the claim stayed, and the next claims of the `Solver` registered nothing

- a `set_Block()` out of memory at any of its allocations leaves the
  components with their fathers: a `LagBFunction` made and not yet in
  `v_LBF`, or one whose constructor threw, kept its component, and the
  vectors of the components held made in part had `cleanup_LagrDual()`
  read past their end; the exception of `set_Block()` is the one that goes
  out also if taking apart throws in turn, and the destructor gives back
  every claim on the components still standing
  (`LagrangianDualSolver_unit_test` makes each allocation of
  `set_Block()` throw `std::bad_alloc` in turn, and another `Solver` has
  to take the components once the first one is deleted)

- `set_Block()` deletes the default `BlockSolverConfig` and `BlockConfig`
  of the previous `Block` before reading `str_LagBF_BSCfg` and
  `str_LagBF_BCfg` again, which it leaked at each call, and forgets the
  "meta" `BlockSolverConfig` too, which it kept using after
  `str_LagBF_BSCfg` had become a plain one; the `LagBFunction` have clones
  of them, never these objects (`LagrangianDualSolver_unit_test`, with
  `BSPar-reread.txt`, `LDCfg-meta.txt`, `LDCfg-plain.txt`,
  `InnerBSCfg-meta.txt` and `InnerBSCfg-count.txt`)

- the destructor deletes what `LagrangianDualSolver` owns (the inner
  `Solver`, the `BoxSolver` of `box_bound()`, the `BlockConfig` and
  `BlockSolverConfig` of the Lagrangian Dual and of its sub-`Block`, the
  `ComputeConfig` of `str_LagBF_CCfg`, the `Configuration` of
  `vstr_LDSl_Cfg`): it only detached the `Solver`, and
  `guts_of_destructor()`, which deletes them, was never called; a new
  `str_LDSlv_ISName` deletes the inner `Solver` it replaces, which was
  only unregistered

- `compute()` of `PrimalProximalHeur` and of
  `LagrangianDualRelaxationSolver` hold the mutex of the `Solver` from
  their start (the former took it only for the proximal iterations, the
  latter not at all), so that two threads cannot change their own state
  (the consensus recovery, the record of the bound of the node, the
  pseudocosts) at the same time [see `Solver::compute()`]

- the `BoxSolver` by which `box_bound()` bounds the value of each
  component has the identity of the `LagrangianDualSolver` (or the one lent
  to it), which may own the component, since `BoxSolver::compute()` now
  `lock()`s its `Block` unless its identity owns it: without it, the bound
  of a `PrimalProximalHeur` on a `Block` owned by the entity whose identity
  is lent to it found the component locked
  (`test_copy_weights.cpp`, case "identity lent")

- `ComponentsLock`, which owns the components one by one when
  `Block::lock()` refuses the root, throws `std::logic_error`, releasing
  what it took, on a component that `Block::lock()` refuses because this
  thread read-locks it, instead of going on and writing it while readers
  of other threads may be reading it; a component owned for writing by
  another entity of this thread is still left to it, as that one is not
  running; `component_lock_test` checks both

- `PrimalProximalHeur` writes the proximal term, takes it off and writes
  the true costs in the `Objective` of the components, and moves the
  `LagBFunction` from their father and back, with the components owned
  (`ComponentsLock`, now a protected type of `LagrangianDualSolver`): it
  locked `f_Block` only while processing the `Modification`, so that
  another thread could change, or read, a component meanwhile; and
  `LagrangianDualSolver::compute()` locks the components again, after the
  inner `Solver`, before their `LagBFunction` give them back their
  original costs, rather than after

- `PrimalProximalHeur`, and hence `LagrangianDualRelaxationSolver`, hands
  the `Modification` it processes to `LagrangianDualSolver` as well, which
  it did not do whenever there are static binary `Variable` (i.e., the
  proximal iterations run): a change of the sides or of the coefficients
  of a relaxed row, a relaxed row added or removed, a change of the
  constant of a relaxed `Block` or of the weight of a component never
  reached the Lagrangian Dual, which was solved, before the first solve or
  after it, with the rows it had been built with; the stored solutions are
  checked again also after a change of a relaxed `Block`, with their value
  under the current `Objective`. `LagrangianDualSolver` processes a list of
  `Modification` with the new protected `process_Modification_list()`,
  which `process_outstanding_Modification()`, now protected, calls on the
  whole queue; `delta_cutoff_test` changes the side of the relaxed row
  before the first solve and after it

- `compute()` keeps the `Block` locked until the end, after the components
  are given back, and only unlocks the components while the inner `Solver`
  runs, for their `LagBFunction` to lock them, as it did already when its
  caller owned the `Block`: it unlocked the `Block` before the inner
  `Solver` ran, so that another `Solver` of the `Block` computing in
  another thread (say, another relaxation of a node of
  `BranchAndXSolver`, which computes them in parallel) could lock it, and
  find the components under the `LagBFunction` and with the Lagrangian
  costs, and another `LagrangianDualSolver` on the `Block` with
  `intRecursive` could hold the sub-`Block` of the components while they
  were held; `concurrent_compute_test`, with `BSPar-overlap.txt`, checks
  that a thread reading the `Block`, the caller of the second one and a
  second one whose components are the sub-`Block` of those of the first
  wait for it

- a `Solver` of a component that holds it under a `Block` of its own, as
  `BendersDecompositionSolver` does with its master, and that is
  unregistered while the component is with its father (suspended by
  another `LagrangianDualSolver` that shares the components, or
  unregistered and deleted by whoever changes the `BlockSolverConfig` of
  the component) disposes of that `Block`, which the
  `LagrangianDualSolver` still recorded as the father of the component
  while it holds it: its next `compute()`, or its detachment, made the
  component the son of a deleted `Block`, and a suspension unregistered a
  deleted `Solver`. The `Solver` of a component that are no longer
  registered to it are forgotten (`forget_gone_Solvers()`), and the
  component is then held by its `LagBFunction`, under which the `Solver`
  find it when they are registered again; the suspended `Solver` are
  registered again before the `Solver` is detached with the components
  held

- an exception crossing `PrimalProximalHeur::compute()` leaves the
  `Solver` unlocked, the binaries fixed by the primal recovery, by the RINS
  and by the consensus recovery free again, the `Variable` written with a
  starting point (or a MIP start) with their values back, the proximal term
  off the inner objectives (which, with `int_LDSlv_iBCopy` 0, get back the
  original ones), the inner `Solver` with its cutoffs and time limit back,
  and the auxiliary `Solver` and the copy of the `Block` deleted: before,
  it left the mutex taken and all of this half done;
  `copy_weights_test` makes `compute()` throw midway, through a
  `strRecoveryBCfg` that is not a `BlockConfig`, and checks what is left

- `PrimalProximalHeur::compute()` removes, at the end of each penalized
  iteration, the event handler it gives the inner `Solver` for it, which
  referred to the variables of that iteration: the handlers piled up, one
  per penalized iteration, and those of the past iterations and calls were
  still called with references to variables no longer there

- `LagrangianDualRelaxationSolver` counts a `GroupModification` that may
  change the region also when it is delivered within its `compute()`,
  `apply()` or `branch()`, since the thread that closes the channel
  delivers with it the `Modification` that other threads have issued into
  the channel, so that a node could be fenced by a bound of a region that
  is no longer there; `delta_cutoff_test` unfixes a variable from another
  thread into a channel that the `Solver` closes in its `apply()`

- the copy of the `Block` on which `PrimalProximalHeur` solves the
  restricted problems of the primal recovery and of the RINS
  (`strRecoveryBCfg`) is made with the `Block` `read_lock()`-ed with the
  identity of the `Solver`, unless it owns it already, and
  `std::runtime_error` is thrown if it cannot: `compute()` gives the
  `Block` back after processing the `Modification`, and `get_R3_Block()`
  then read it with no lock while another `Solver` could write it;
  `copy_weights_test` checks a `Block` owned by the entity whose identity
  is lent, one owned by another entity of the same thread, and that a free
  one is left free

- `LagrangianDualRelaxationSolver` counts the `Modification` that may
  change the region also while `intDeltaCutOff` is 0, so that a node
  recorded before is not fenced, when it is 1 again, by a bound of a region
  that has changed in between; `add_Modification()` no longer reads
  `intDeltaCutOff`, which another thread may be setting;
  `delta_cutoff_test` unfixes a variable while it is 0

- With `intDeltaCutOff`, `LagrangianDualRelaxationSolver` counts a
  `Modification` that may change the region and that another thread issues
  while its `compute()`, `apply()` or `branch()` runs, which it ignored as
  its own, so that a node could be fenced by a bound of a region that is no
  longer there; only those issued on the thread of the call are its own,
  and the bound is recorded with the region at the start of the solve
  (assuming that the thread runs nothing else meanwhile, as a pool that
  lent it to the task of another `Solver` would do);
  `delta_cutoff_test` unfixes a variable from another thread while the
  `Solver` is held in its `apply()`

- two `LagrangianDualSolver` with `int_LDSlv_iBCopy` 0 that share some
  components no longer hold them at the same time: `compute()` unlocks the
  `Block` while the inner `Solver` runs, and another one computing in
  another thread moved the components under its own `LagBFunction`, so
  that the first one recorded the wrong father when it gave them back.
  Each one now claims the components before it holds them, and the second
  waits until the first gives them back, or throws `std::runtime_error` if
  waiting could deadlock (its caller owns the `Block`, or the first one is
  in the same thread)

- `LagrangianDualSolver::set_log()`, and that of `PrimalProximalHeur`,
  give the log also to the Solver of the sub-Blocks, through
  `LagBFunction::set_inner_log()` of SMS++, which gives it also to those
  that the BlockSolverConfig of the `LagBFunction` registers only at its
  first `compute()`; before, only the inner Solver had it, and the Solver
  of the sub-Blocks logged nothing even when a tool gave the log to the
  Solver of each sub-Block (`-v3`), since they did not exist yet

- the copy of a sub-`Block` that `LagrangianDualSolver` makes with
  `int_LDSlv_iBCopy`, and the copy of the `Block` on which
  `PrimalProximalHeur` solves the restricted problems of the primal
  recovery with `strRecoveryBCfg`, are given by `copy_weights()` the
  weights of the `Objective` and the constraints weights of all the
  sub-`Block`, at any depth, and not only those of the copied `Block`
  (which `PrimalProximalHeur` did not give either): `get_R3_Block()` does
  not carry them, and the copy was a problem in which every sub-`Block`
  counted once; `copy_weights_test` checks both with weights other than 1
  below the copied `Block`. The weights are given once the abstract
  `Variable` of the copy are generated (that of `int_LDSlv_iBCopy` after
  its `BlockConfig`), since some sub-`Block` may only appear then, and a
  copy of a `Block` with weights on them would be refused;
  `copy_weights_test` also checks it with a `Block` whose sub-`Block` are
  made by `generate_abstract_variables()`

- `LagrangianDualSolver::compute()` holds its mutex by a
  `std::unique_lock< Solver >` taken before the components are held and
  unlocked, so that they are locked again and released under it, while
  before both happened after `unlock()`, when another thread could already
  run `compute()` and unlock them with the same identity; a component that
  another owner of the same thread has taken while the inner Solver ran,
  and that cannot therefore be locked again, makes `compute()`,
  `has_var_solution()`, `get_var_solution()` and `get_dual_solution()`
  throw `std::runtime_error` also when they are leaving by an exception of
  the inner Solver, which is nested into it (by `std::throw_with_nested()`)
  rather than letting the failure go unnoticed until a later `unlock()` of
  the `Block` threw half way with its mutex taken; `component_lock_test`
  checks it, and `get_dual_solution()` names itself, not
  `get_var_solution()`, when the Lagrangian Dual is not formed

- `LagrangianDualSolver::set_Block()` gives the lock of the `Block` back
  also when it refuses the `Block` by an exception, which left it locked
  forever, and so do `LagrangianDualRelaxationSolver::get_Solution()` and
  `get_true_solution()` when writing the solution throws (by the
  `BlockLock` of SMS++); the last two no longer give back the lock of an
  owner that owns the `Block` already, and throw `std::runtime_error` when
  it cannot be locked; they lock it with the identity of the `Solver` [see
  `Solver::id()`], and `delta_cutoff_test` checks both cases

- The components that `LagrangianDualSolver` unlocks for its inner
  `Solver` while it keeps `f_Block` locked are checked when they are locked
  again: one that cannot be (because another entity has taken it
  meanwhile) throws `std::runtime_error` at once, unless an exception is
  already leaving, rather than making a later `unlock()` of `f_Block` throw

- `PrimalProximalHeur` solves the components of its consensus recovery on
  the threads that the process can create, the calling one included, when it
  cannot create all of those that `intMaxThread` asks for
  (`std::system_error`); before, the process ended in `std::terminate()`

- `PrimalProximalHeur::solve_restricted()`, which writes the true costs
  over the proximal term in the `Objective` of each component before the
  restricted problem of a primal recovery (RINS, the improvement, the stages
  of `strRecoveryBSC`), does so without the father of the `LagBFunction`, as
  `add_penalty_terms()` and `remove_penalty_terms()` do: forwarded to the
  `Block`, these `Modification` reached the other `LagrangianDualSolver`
  attached to it, which from then on did not see the changes that followed
  (say, of the capacities of a `GeneralizedAssignmentBlock`) and solved the
  old problem

- `PrimalProximalHeur` and `LagrangianDualRelaxationSolver` work on the
  components of the decomposition, i.e., with `intRecursive` on the leaves
  at which it stops, and no longer on the children of the `Block`: when
  these had no `Variable` of their own (say, `MMCFNetworkDesignBlock` in
  the per-arc formulation, whose binaries are in the knapsacks two levels
  below) the heuristic had no `Variable` and the branching nothing to
  branch upon. Each component is weighted with the weights of the `Block`
  relaxed above it (`LagrangianDualSolver::component_weight()`), and the
  value of a solution has the constant terms of all of them
  (`relaxed_constant()`); with `intRecursive` off nothing changes

- `LagrangianDualRelaxationSolver` never branches upon a continuous
  variable, whatever its group: a component with continuous variables
  (say, the knapsack of an arc of `MMCFNetworkDesignBlock`, whose items are
  the flows and whose last is the design variable) made them candidates,
  and a fractional flow was branched upon by fixing it to 0 or 1

- `PrimalProximalHeur::process_outstanding_Modification()` takes the queue
  of the `Modification` under `f_mod_lock` and gives it back before
  processing it: `initialize()` with `intPenConstrBins` adds `Variable` to
  the `Objective` of the sub-`Block`, whose `Modification` came back to
  `add_Modification()` and spun forever on the lock held, and an exception
  (of `add_variable()`, of `write()` on a fixed `Variable`) left it held;
  the `Modification` taken go back to the queue if it throws, and the
  stored solutions not yet checked stay there; `compute()` gives back the
  `Block` and the mutex of the `Solver` if that throws, which were left
  taken, and sizes the vector of the binary `Variable` after the
  `Modification`, which may change their number, while it was sized before
  them and written past its end; with a test in `exception_safety_test`

- the active locks on the queue of the `Modification` of
  `LagrangianDualSolver` are given back also when an operation under them
  throws (say, the `std::bad_alloc` of a `push_back()`), by a scoped lock

- with the sub-`Block` not copied, the father of the components, and the
  count of the holds of the components that `add_Modification()` reads,
  are changed by `set_Block()`, `compute()`, `get_var_solution()` and
  `get_dual_solution()`, and when the Lagrangian Dual is dismantled, only
  with the components owned, by the caller or else by this Solver for the
  time of the change: they were changed after `set_Block()` and
  `compute()` had unlocked the `Block`, by `get_var_solution()` and
  `get_dual_solution()` without locking it, and the count was changed
  outside the change of the fathers, so that a `Modification` issued
  meanwhile by another thread in a component it owned read a father being
  written, or a component held with the count of one given back, and was
  lost or seen twice; `component_lock_test` (CMake and makefile) checks
  that `get_var_solution()` and `get_dual_solution()` wait while another
  thread owns the `Block`

- `partial_solution_test`, `delta_cutoff_test`, `proximal_inplace_test`,
  `exception_safety_test`, `shared_components_test` and `stop_cut_test`,
  whose files solve the sub-Block and the master problem with
  `GRBMILPSolver`, end with code 77, which `ctest` counts as a skip, in a
  build without Gurobi, where they failed

- with the sub-`Block` copied (`int_LDSlv_iBCopy` 1) the `UpdateSolver`
  that forwards the `Modification` of each sub-`Block` to its copy is
  unregistered from the sub-`Block`, where it is registered, and deleted
  when the Lagrangian Dual is dismantled: it was looked for in the copy, and
  therefore stayed registered to the sub-`Block`, so that the first change
  of it after the `LagrangianDualSolver` was detached was forwarded to a
  deleted copy (e.g., closing arcs of an `MCFBlock` of a depot of a
  `PublicTransportBlock` after a `LagrangianDualSolver` had been registered
  to it and detached crashed)

- `LagrangianDualSolver`, `PrimalProximalHeur`,
  `LagrangianDualRelaxationSolver` and `LagrangianDualRelaxationSolverML`
  keep in view all the `set_par()` and `get_*_par()` of their base, by index
  and by name, which those they redefine hid when the class is the static
  type of the call (e.g., `set_par( "intMaxIter" , 5 )` did not compile)

- `get_dual_solution()` solves a component again at the multipliers it
  returns also when the dual solution of its Solver is of another point
  [see `LagBFunction::computed_at_current_point()`], as it is when the inner
  Solver has not evaluated it last there (e.g., a `BundleSolver` with
  `intFrcLstSS` 0): those duals, together with the value at the returned
  multipliers, gave no valid linearization, and an `InvestmentFunction`
  over a `LagrangianDualSolver` stopped at a wrong design

- with the sub-`Block` as components (`int_LDSlv_iBCopy` 0) shared by several
  `LagrangianDualSolver`, the inner `Solver` of an idle one no longer queue
  the `Modification` of the Lagrangian costs that another writes there, which
  they never processed: `compute()` suspends them (un-registered, not
  deleted) and their own `LagrangianDualSolver` registers them again at its
  next `compute()` or before being detached, within the part of `compute()`
  that an exception leaves unlocked; `shared_components_test` checks it with
  two different configurations, one of which has a `Solver` that throws on
  any `Modification` while the other computes; only the components that the
  two share are suspended, and a `Solver` whose reload throws is detached
  again, so that the next `compute()` reloads it from scratch rather than
  registering it half-loaded

- `compute()` unlocks the `LagrangianDualSolver` when the `Block` cannot be
  locked and when the inner `Solver` throws, putting back first the original
  objective of the sub-`Block` if they are not copied; detaching the
  `LagrangianDualSolver` (and its destructor) no longer throws when the
  `Block` is owned by another entity of the same thread, but puts the
  sub-`Block` back without owning it

- the Doxygen of `PrimalProximalHeur::set_par( string )` lists
  `strRecoveryBSC`, for which "-" stands for the empty string
- `get_lb()` and `get_ub()` of `LagrangianDualSolver` and
  `PrimalProximalHeur` (hence of `LagrangianDualRelaxationSolver`) give the
  infinity of `Solver.h` after `compute()` returned `kInfeasible` (+INF for
  a minimization, -INF for a maximization) or `kUnbounded` (the opposite)
  [see `LagrangianDualSolver::proven_bound()`]; before, they gave the bound
  of the inner `Solver`, e.g., -INF with `kInfeasible` for a minimization
  when the `BundleSolver` had stopped with no evaluation
- a change of a relaxed row that carries a `Variable` of a component, e.g.,
  of an easy component that the inner `BundleSolver` keeps in its master
  between two `compute()`, no longer throws "Variable belonging to wrong
  Block": the component of the `Variable` is found from the component
  itself, not by walking its fathers up to the Lagrangian Dual

- `PrimalProximalHeur::compute()` and
  `LagrangianDualRelaxationSolver::compute()` return `kOK` when the best
  feasible solution is within `dblRelAcc` of the bound and the Lagrangian Dual
  has stopped with `kLowPrecision` (e.g., on an inexact oracle), whose bound is
  valid all the same: they returned `kLowPrecision`, and the node of a
  Branch-and-Bound was not taken as solved
- an integral convexified solution of `PrimalProximalHeur` that fails the
  feasibility check once its binary variables are rounded is passed to the
  primal recovery of `strRecoveryBSC`, binaries fixed, instead of being
  discarded: the linearizations weighted next to nothing leave a dust on the
  continuous variables (e.g., a rate on an arc that is not used) far below
  the accuracy of the Lagrangian Dual, and a node of a Branch-and-Bound whose
  bound was already the optimum stayed unresolved for it

- while the components are with their father, a `GroupModification` that
  bunches up the changes of several of them, or of them and of the father,
  as the one of a channel the father opens on itself, is split, each change
  going to the `LagBFunction` of its component; it all went to the
  component of its first change, whose `LagBFunction` threw "mod is from
  unknown Block", e.g., on the ranged changes of the transportation costs
  of a `CapacitatedFacilityLocationBlock` in its knapsack formulation

- with the `makefile`, `PrimalProximalHeur` finds its default
  `RecoveryCfg.txt` in the source tree from whatever directory the program
  runs in, and not only from the one it was compiled from

- `PrimalProximalHeur` on the sub-Block themselves (`int_LDSlv_iBCopy` 0)
  no longer leaves wrong costs to the other Solver of the Block: the
  Modification of its proximal term, written over the Lagrangian costs that
  these have never seen, reached them, and the differences they carry,
  taken from the Lagrangian costs, were added to their own, so that a
  `MILPSolver` computed after it, as after a `LagrangianDualRelaxationSolver`
  of a `BranchAndXSolver`, solved a problem with other costs; they are now
  for the `LagBFunction` holding the sub-Block only, the term being gone
  before `compute()` returns, and `proximal_inplace_test` checks it

- `get_int_par( intLogVerb )` of `PrimalProximalHeur` gives the value set,
  the verbosity of `LagrangianDualSolver` taken 4 times as `set_par()` reads
  it, not 16 times

- `LagrangianDualRelaxationSolver::compute()` gives `kLowPrecision`, not the
  status of the Lagrangian Dual, for a node that it can neither branch nor
  fence when the Lagrangian Dual has stopped by a budget: a branch-and-bound
  that branches on partial results branched such a node, cut by its time
  limit, and `branch()` threw for want of a fractional variable

- `LagrangianDualRelaxationSolver` queues the parent multipliers while
  navigating the search tree and restores them only before the next inner
  solve, with newer coordinates set to zero; the restart requested through
  `intRstAlg` lasts for that solve only, including cutoff and error exits
  and the inner iterations of `PrimalProximalHeur`

- strong branching gives the solves of the children what is left of
  `dblMaxTime` of the node, and solves no more of them once it is over, a
  child not solved counting as no improvement and as no observation of the
  pseudocosts

- strong branching starts both children from the same parent multipliers,
  queues that centre again afterwards, and undoes each trial branch also
  when its solve throws

- with `eMaster`, the Solver owns the added bound multipliers until the
  dual is dismantled, and rebuilding it clears the node-specific state

- the `dblMaxTime` of `PrimalProximalHeur` bounds every Solver it runs, the
  recovery ones included, each given the minimum between its own time limit
  and what is left to the heuristic, and not run when nothing is, its stage
  then failing, the iterations keeping for the final recovery its own time
  limit, up to half of the budget; the recovery ran with its own time limit
  only, so that the heuristic, and a `BranchAndXSolver` that gives it the
  time left to it, could go well past their budget

- the warm start of `PrimalProximalHeur` reaches the inner Solver: the
  multipliers were written in the Lambda Variables after the inner Solver
  had read them, when it was attached, so that the Lagrangian Dual started
  from where it was before the warm start; the inner Solver is attached
  again after them

- `PrimalProximalHeur` threw out of `compute()` when the convexified
  solution gave a Variable fixed by a branching another value than the one
  it is fixed at, as a solve stopped by the time limit may still weigh a
  linearization taken before the fixing: there is then no convexified
  solution, as when a component has no linearization to combine

- with `intApplyStrategy` `eMaster`, the bound that
  `LagrangianDualRelaxationSolver` relaxes in a branching has the sign of
  the relaxed constraints of a maximization problem, which it had the
  opposite of, a child then getting a bound below its optimum

- the multipliers that a `LagrangianChange` carries for the child to start
  from are by position, not by the Variable of the
  `LagrangianDualRelaxationSolver` that branched, so that the solver of an
  identical copy of the Block (say, a worker of the parallel exploration of
  `BranchAndXSolver`) starts from them too, rather than from zero

- with `int_LDSlv_iBCopy` the branching of `LagrangianDualRelaxationSolver`
  failed with "AbstractPath::build: Path not found", as it took the path of
  the variable, which is one of the sub-Blocks of the Block being solved,
  relative to the Lagrangian Dual, which has their copies: the paths are
  relative to the Block, and the branching on a variable with the
  sub-Blocks copied is refused with an exception that says why

- the time and the number of the recovery MIPs that `PrimalProximalHeur`
  prints with `SFDCR_STATS` are its own, not shared by all the instances,
  whose `compute()` run in different threads raced on them

- `LagrangianDualRelaxationSolver` said `kOK` of a node where no variable
  branched upon was fractional, and `branch()` then threw out of
  `candidates()`: such a node is solved, `kOK` with no branching Change, if
  the Lagrangian Dual is and a feasible solution is within `dblRelAcc` of
  the bound, otherwise it can be neither branched nor fenced, and the status
  is that of the Lagrangian Dual, or `kLowPrecision` if that is `kOK`; an
  entry of `vstrBranchGroups` that has no variable (no group of the
  sub-Blocks has its name, or its range is past the end of the group),
  which left its variables out of the branching, is refused with an
  exception

- the integral convexified solution that `PrimalProximalHeur` records has
  its binary Variable rounded before the rows of the Block are checked,
  which summing many values integral to within 1e-6 only saw a violation
  that is not there

## [0.7.0] - 2026-11-16

### Changed

- `LagrangianDualSolver::concerned_by()` is `eModAbst` when the
  components are copies (`iBCopy`), whose physical Modification it has no
  use for, and all the kinds when they are the sub-Block themselves, whose
  physical Modification it keeps aside for their `LagBFunction`

### Fixed

- the installed module `smspp.lagrangiandualsolver` could not be imported,
  since its package gave the interface of the module the target of the
  library by its name in the build tree, which an installed package does not
  have

- with `int_LDSlv_iBCopy` a sub-Block with no R3 Block (e.g., an
  `AbstractBlock`, whose `get_R3_Block()` gives none) made `set_Block()`
  crash: it now throws `std::logic_error`

- the sub-Block copied (`int_LDSlv_iBCopy` 1), which threw "Variable
  belonging to wrong Block" when the Solver was attached, since the relaxed
  rows were split over the Variable of the original components while the
  `LagBFunction` see those of their copies: each Variable of an original
  component is now mapped to the one of its copy, with `intRecursive` too, and
  a copy whose Variable are not laid out as those of its original is refused

- `get_dual_solution()` with the sub-Block copied, which asked for the duals
  of the components to be mapped back from copies that have no Constraint:
  the Constraint of a copy are now made before its duals are asked

## [0.6.0] - 2026-11-03

### Added

- a change of the weights of a component [see `Block::set_weight()`] after
  the Lagrangian Dual is formed (`handles_weight_change()`, false with
  `iBCopy`, whose copies do not follow the original): that of the Objective
  reaches the `LagBFunction` of the component, and that of the Variable has
  the Lagrangian terms of the component written again from the relaxed
  Constraint with the new weight (`reweight_components()`), e.g., when a
  `UCBlock` replicates one of its units while the Solver is attached

- the weight of the Objective of a `Block` [see
  `Block::set_objective_weight()`]: with `Recursive` the `LagBFunction` of a
  component has the product of the weights of the Block relaxed above it, as an
  ancestor of the component multiplying its Objective and not the Lagrangian
  term, the constant of each relaxed Block enters with its weight, the copy of
  a component (`iBCopy`) has its weight, the dual values `get_dual_solution()`
  writes in a component are multiplied by its weight, which its `Solver` does
  not see, and `PrimalProximalHeur` evaluates the objective of each sub-Block
  and of its nested Block with their weights, the value of each component
  solved alone in the consensus recovery included

- the weight of the Variable of a `Block` [see
  `Block::set_variable_weight()`]: the coefficient of a `Variable` of a
  component in a relaxed Constraint enters its Lagrangian term multiplied by
  the product of the weights from its `Block` up to the closest one that
  also contains the Constraint, in the tree as it is before the decomposition
  (`LagrangianDualSolver::variable_weight()`), when the Lagrangian terms are
  built and when the relaxed Constraint change; the copy of a component
  (`iBCopy`) has the weight of the original

- the makefiles build the C++20 module `smspp.lagrangiandualsolver` when
  `SMSppMOD` is not empty (e.g., `make SMSppMOD=1`), with clang++ 16 or
  later [see `lib/makefile-mod` of SMS++]

- `PrimalProximalHeur::add_solution()`, which records the point the
  Variable of the Block currently hold as a solution, after checking that it
  satisfies the rows of the Block; with `intRecoveryMIPStart` the best
  solution so far is given as a MIP start to the `MILPSolver` of the primal
  recovery, and the reason why a solver takes none is logged
- `PrimalProximalHeur` parameter `intPenConstrBins`, which applies the
  proximal penalty also to the binary Variable that only appear in the
  Constraint of a sub-Block (say, routing Variable whose cost is not in the
  objective), adding them to its Objective Function; a sub-Block that does
  not accept them (say, `ThermalUnitBlock`) throws, hence the default (0)
  keeps the penalty on the binary Variable of the Objective only
- `LagrangianDualRelaxationSolver` chooses the variable to branch upon by the
  components of the core (`BranchingRule.h` of SMS++): its candidates are
  described as `BranchCandidate` (the convexified solution as the point, the
  Lagrangian solution as the second point, the sub-Blocks as the blocks),
  strong branching is `StrongBranching` on the children it solves, eLearned
  is `LearnedBranching`; the choices are the same as before
- `LagrangianDualRelaxationSolver` gives the estimates of the children of
  each branching (it is a `BranchEstimator`, see `BranchingRule.h` of
  SMS++), for a best-estimate search such as that of BranchAndXSolver: with
  `intBranchEstimate` 1 they are those of the pseudocosts of the variables
  (`PseudoCosts`), learned from the bound of each child solved right after
  its parent and from the children of strong branching, a variable with no
  observation taking the prior of `strEstimateModel` (`LearnedPseudoCosts`)
  or the mean of the others; with the default 0 it gives none, and nothing
  changes

- the C++20 module `smspp.lagrangiandualsolver`
  (`src/LagrangianDualSolver.cppm`), which exports every name that the
  headers declare at namespace scope and re-exports `smspp.milpsolver`, so
  that a source file can write `import smspp.lagrangiandualsolver;` in place
  of the `#include` of the headers; it is built with the CMake option
  `SMSpp_BUILD_MODULE`, as the target `SMS++::LagrangianDualSolver_module`.
  `LagrangianDualRelaxationSolverML`, which needs Torch, is not in it

### Changed

- the README leaves the channels that distribute SMS++ to the
  installation guide of the wiki (Installing-SMS++), keeping the names
  of the packages of the module

- the pipeline builds the module also with its makefiles, after CMake, and
  runs on a change of the makefiles too [see `ci/makefile` of the umbrella]

- `SMSpp_BUILD_MODULE` no longer stops the configuration when the C++20
  module cannot be built, i.e., with a CMake older than 3.28, a generator
  other than Ninja or Visual Studio, a compiler other than Clang 16 (with
  `clang-scan-deps`) or MSVC 19.34, or a module it imports that is not
  there: the option is turned off with a warning that says why, and the
  build goes on with the headers [see `cmake/CheckModule.cmake` of SMS++]

- the Modification of the relaxed constraints reach the multiplier of a
  dynamic constraint in constant time, rather than by walking the list of
  the dynamic multipliers at each access, which made a batch of changes
  quadratic in the number of dynamic constraints

### Fixed

- on Windows, the executables that copy their DLLs next to themselves
  are linked one at a time (a job pool of Ninja), since two copies of the
  same DLL into one directory collided (e.g., with the clang++ of MSYS2)

- with the compilers of MinGW (MSYS2) the target asks whoever links it
  for the symbol that forces the module in, as with MSVC and on macOS:
  the linker imports a DLL only for the symbols asked for, so that a
  program that used none had the module left out and its classes
  missing from the factory

- `PrimalProximalHeur` finds its default `RecoveryCfg.txt` in an installed
  tree: the file is installed in `share/LagrangianDualSolver`, and when it
  is not after the filename prefix of the Configuration it is looked for
  there, relative to the shared library, before the source tree of the
  build, whose path a moved or packaged library (the conda-forge one, say)
  does not have; the error says where it was looked for

- `vintWhichPushCost` gave `intPushCostToOwner` to the wrong components,
  every second one being skipped and the last ones read past the end, and
  an index given twice gave the opposite value to the components listed
  after it

- `PrimalProximalHeur` saves a Block with no Solution of its own as a
  `ColVariableSolution`, and compares a recovered point with the bound of
  the Lagrangian Dual up to the accuracy that dual was solved with
- `LagrangianDualSolver::get_dual_solution()` solves a component again at
  the multipliers only if `compute()` has not stopped on a time or
  iteration limit, within the time it has left, and never again for a
  component whose Solver had no dual solution even after that (e.g., an
  integer MILP): a tool writing the solution with `-O` re-solved every
  integer component with its old time limit, which doubled the time of a
  run stopped on `dblMaxTime`
- `PrimalProximalHeur::get_Lagrangian_initial_status()` is the status of
  the Lagrangian Dual also when there is no binary static Variable, whose
  only solve was not recorded: it stayed kUnEval, which
  `LagrangianDualRelaxationSolver::compute()` then returned (e.g., on the
  unit commitments with no binary variable, such as the EC ones)

- `PrimalProximalHeur` counts the constant term of the `Objective` of the
  Block it is attached to in the value of its solutions: it added up those
  of the sub-Blocks alone, while the bounds of the Lagrangian Dual include
  it, so that with a constant (e.g., the network constant terms a bus
  `UCBlock` keeps in its own `Objective`) a solution was either reported at
  a value that is not its own or, being then below the Lagrangian bound,
  thrown away by the primal recovery

## [0.5.1] - 2026-10-10

### Fixed

- LagrangianDualRelaxationSolverML links on macOS: the index of the branching
  variable is read as int64_t, the type libtorch instantiates there.

## [0.5.0] - 2026-10-09

### Added

- the unit test checks the conditional bound of the Lagrangian Dual when the
  Objective of the relaxed Block has a constant term, in a minimization and in
  a maximization problem, with bounded and unbounded components and after a
  change of the constant

- `str_LDSlv_ISCfg`, the file of a ComputeConfig that is given to the inner
  Solver when it is created, and again when it is re-created by a change of
  `str_LDSlv_ISName`, or when the parameter changes; it is the way to set the
  parameters of the inner Solver that a derived class keeps for itself, as
  `PrimalProximalHeur` does with `intMaxIter` and `dblRelAcc`. Within a
  differential ComputeConfig of this Solver it is applied first, and the
  parameters forwarded to the inner Solver override it; a file that cannot
  be read or holds no ComputeConfig throws

- `test/`, the unit test of the module (`LagrangianDualSolver_unit_test`):
  an inner Solver defined there records the Lagrangian Dual it is given,
  which is checked against the class comments for every type of relaxed
  constraint, with `int_LDSlv_NNMult` 0 and 1, in a minimization and in a
  maximization problem, through changes of the sides that keep or change
  the type, dynamic constraints added and removed, and `intRecursive`

- `LagrangianDualRelaxationSolver`, the RelaxationSolver that solves the
  Lagrangian Dual of each node of a Branch-and-Bound (as in BranchAndXSolver),
  with the primal recovery of `PrimalProximalHeur`, and branches on a variable
  that is fractional in the convexified solution of the Lagrangian Dual (which
  `PrimalProximalHeur` keeps, see `get_Lagrangian_convexified_solution()`),
  the most fractional one (`intBranchStrategy` 0) or the best by strong
  branching among the `intStrongCands` most fractional ones (1), whose data
  `strStrongLog` writes in CSV for a branching rule to be learned from them,
  or the best among the same candidates for a model learned from those data
  (2, `strBranchModel`, a perceptron read from a text file), either with new
  dual pairs of the bounds of the variable (`intApplyStrategy` 0) or by fixing
  it in its sub-Block (1), the columns of the global pool that the fixing
  purges coming back at the unfixing; `vstrBranchGroups` restricts the
  candidates to the variables of the named groups of static Variable of the
  sub-Blocks; `LagrangianChange` is the Change it applies. Its bounds of the
  relaxation are, on the side of the relaxation, that of the Lagrangian Dual
  of the original objective, and, on the other, the best between the other
  bound of that Lagrangian Dual and the value of the best solution of the
  heuristic; its true bounds are those of `PrimalProximalHeur`

- `LagrangianDualRelaxationSolverML`, in the library `LagrangianDualSolverML`
  that is only built where Torch is: with `intBranchStrategy` 3 (`eOnline`)
  it branches by strong branching on the first `intLearnNodes` nodes,
  keeping the features of the candidates and their scores in the
  `GlobalInformation` of the search, so that the workers of a parallel
  Branch-and-Bound share them, then fits on them the model of
  `intBranchStrategy` 2 (`intHidden`, `intTrainEpochs`, `dblLearnRate`,
  `intLearnSeed`), which all of them use from then on and which can be
  written to `strOnlineModel` for another run; the headers of
  `PrimalProximalHeur` and `LagrangianDualRelaxationSolver` are installed

- `get_var_solution()` and `get_dual_solution()` take a
  `SimpleConfiguration< std::map< std::string , Configuration * > >`, the
  type of the "meta" Configurations, that names the sub-Block whose
  solution is written by class: only the sub-Block whose classname() is a
  key are dealt with, each with the Configuration its class is mapped to,
  and the key `relaxed` asks `get_dual_solution()` for the duals of the
  relaxed constraints too, as an invalid index does in the index-based
  forms; a configuration so names the components whose solution is needed
  for instances whose components are numbered differently

- the list of the sub-Block this Solver is told to skip, which
  `get_excluded_blocks()` gives, is handed to the inner Solver as it is: any
  sub-Block excluded here is a sub-Block of the Lagrangian dual or of one of
  its descendants, so the inner Solver has to skip it as well

- `intRecursive`, with which the decomposition does not stop at the children
  of the Block: a child having the shape the Block must have, i.e., no
  Variable and no Objective of its own and sub-Block of its own, is
  decomposed in turn, its linking Constraint relaxed together with those of
  the Block and its own children taking its place as components. The descent
  goes on as deep as the shape holds, so that the components are the leaves
  of the decomposable part of the tree and the multipliers those of every
  level

- `PrimalProximalHeur` gives a feasible solution when its relaxed Constraint
  tie copies of a decision, x_a - x_b = 0, as the non-anticipativity ones
  of a two-stage problem do: the copies are fixed to their mean, rounded if
  integer, or to the value of one of them that is fixed already, and the
  components, independent then, are solved alone with the Solver of
  `strRecoveryBSC` by the calling thread and `intMaxThread` more

### Changed

- `intMaxThread` of `PrimalProximalHeur` refers to the heuristic, as
  `intMaxIter`, `dblRelAcc` and `dblMaxTime` do, and it is no longer passed
  to the inner Solver: it is the number of threads that the consensus
  recovery spawns besides the calling one, 0 (the default) solving the
  components one at a time

- the cutoffs `dblUpCutOff` and `dblLwCutOff` are passed to the inner
  Solver as they are, a value of the Lagrangian Dual beyond one of them
  certifying the same of the problem, and the `kCutOff` of the inner Solver
  is returned as it is, by `PrimalProximalHeur` (which then stops, on the
  unpenalized iteration, the only one the cutoffs are set on) and by
  `LagrangianDualRelaxationSolver` too. The conditional bound of the
  Lagrangian Dual Block is the value of the sub-Blocks with the opposite
  sense on the box of their variables, by a `BoxSolver` (`box_bound()`),
  beyond which the Lagrangian Dual proves the problem empty, when that is
  finite (say, binary knapsacks, or thermal units with the box of their
  power); `PrimalProximalHeur` also stops if the unpenalized Lagrangian Dual
  is unbounded or infeasible

- the BlockSolverConfig of each sub-Block is given to its LagBFunction,
  which applies it at its first `compute()`: a sub-Block that the inner
  Solver never computes, as the easy components of a BundleSolver, gets no
  Solver, and `get_dual_solution()` leaves its dual values as the inner
  Solver has written them, instead of overwriting them with those of a
  Solver that has never solved it

- a sub-Block without a BlockSolverConfig is never computed by its
  LagBFunction, which is told that it has no inner Solver even if the
  sub-Block has some: if the inner Solver asks for it, i.e., it does not
  handle it as an easy one, an exception is thrown

- the class comments of LagrangianDualSolver.h describe the present behaviour
  only, write the Lagrangian Dual, the sign of the multipliers and the dual of
  a ranged constraint in Doxygen LaTeX, and say which constraints and which
  changes of them are refused; the doc of `int_InnerS_WVarSCfg` and
  `int_InnerS_WDualSCfg` says which solution each retrieves, the other way
  round than it did

- the check that the Block has no Variable of its own asks it for its groups,
  and the dictionaries of the relaxed Constraint are filled one run at a
  time, the vectors of `boost::any` they used to read not being there any
  more

- whoever links the module keeps it: the classes of a module register
  themselves in the factory from a static initialiser, and a linker that
  drops what looks unused takes the registration away with it, so the target
  now tells whoever links it to keep the symbol that forces the module in,
  and on ELF, where naming the symbol is not enough, the library as a whole

### Removed

- `intInnerMaxIter` and `dblInnerRelAcc` of `PrimalProximalHeur`, the
  `intMaxIter` and `dblRelAcc` of the inner Solver, which are now in the
  ComputeConfig of the inner Solver, given with `str_LDSlv_ISCfg`

### Fixed

- a relaxed constraint with two different finite sides (or with LHS > RHS)
  is refused with `std::invalid_argument` also with `int_LDSlv_NNMult` 0,
  which relaxed it as the equality on its RHS and returned that bound as
  the optimum, and also when it is added as a dynamic constraint

- a change of the sides of a relaxed constraint, or its relaxation, that
  changes its type (equality, <=, >=, free) is refused by `compute()` with
  `std::logic_error`, again at each call until the type is back: it was
  taken as a change of the coefficient of a multiplier whose sign was made
  for the old type, e.g., a minimum budget given to a pollutant constraint
  of a UCBlock (`set_pollutant_min_budget()`) relaxed the constraint at the
  wrong side and `compute()` returned `kOK` at the old optimum; a change
  that keeps the type is taken whatever its sequence of Modification (two
  sides moved one after the other through a ranged state threw), and a
  relaxed constraint keeps a zero coefficient when its sides change

- the constant term of the Objective of the Block whose constraints are
  relaxed (with `intRecursive`, of all of them) is the constant term of the
  Objective of the Lagrangian Dual, also after it changes, and enters
  `box_bound()`: it was left out of the dual function and of the bounds,
  which differed from those of a MILPSolver by it (e.g., the constant terms
  of the NetworkBlock that a UCBlock with a single bus keeps in its
  Objective)

- with `intRecursive` the Modification of the relaxed constraints of the
  Blocks below the root were discarded

- an exception while the Modification are processed left the Block and the
  Solver locked, so that the next `compute()` could not lock the Block

- a relaxed constraint that is free or relaxed when the Solver is attached,
  or when it is added as a dynamic constraint, crashed

- removing dynamic constraints: a subset of them that is not a range
  removed all the dynamic multipliers, a range of them one too few, with
  `intSparseLagPairs` the dual pairs of the LagBFunction were removed by
  the index of the multiplier among all of them rather than among their own,
  and a constraint added and removed before the same `compute()` was given
  a multiplier all the same

- in a Branch-and-Bound, a node of `LagrangianDualRelaxationSolver` starts
  from the Lagrangian multipliers its father ended at, which its
  `LagrangianChange` carries, the inner Solver restarting from them, rather
  than from those of the node solved last: after an infeasible node, whose
  multipliers grow without bound, the next ones were solved from there and
  their Lagrangian Dual stopped on bounds of -1e11 and below

- `has_var_solution()` gives the components the Modification kept aside
  for them, as `get_var_solution()` does, before asking the inner Solver
  for its dual solution: those of a Solver that has changed the components
  meanwhile (say, `PrimalProximalHeur` fixing some Variable and freeing
  them) may take away linearizations the primal solution is made of

- the primal recovery of `PrimalProximalHeur` (`recover_primal()`) fixes the
  binaries it rounds only if they are free, and un-fixes only those it has
  fixed: it used to un-fix all of them, so that, the sub-Blocks not being
  copied (`int_LDSlv_iBCopy` 0), the variables fixed by the instance or by a
  Branch-and-Bound were freed, with no Modification, after the first primal
  recovery

- a component given back to its father is always told that someone listens
  to it, the LagrangianDualSolver: when this happened within `set_Block()`,
  before the LagrangianDualSolver was among the Solver of its Block, the
  component was told that nobody did, and it issued no Modification

- a dynamic `FRowConstraint` added to the Block while the Solver is attached
  no longer needs the Block to be reloaded: the Constraint removed by a
  `BlockModRmv` are read by reference (taking them by value calls the copy
  constructor of `Constraint`, which throws by design), the two dictionaries
  that give the multiplier of a dynamic constraint and the constraint of a
  multiplier are indexed from the first dynamic constraint and not from the
  first constraint of all, they learn the new row before it is looked at,
  and a row that is "infinitely loose" or relaxed leaves the others to be
  dealt with instead of ending the loop over the added ones

- `compute()`, `get_var_solution()` and `get_dual_solution()` unlock the
  components that the Block, locked by the LagrangianDualSolver itself,
  keeps locked with it, and lock them again after: when whoever calls
  `compute()` has locked the Block and given its own id to the Solver, as
  the `InvestmentFunction` does, the LagBFunction of a component, which
  locks it with its own id, could not, and the inner Solver returned
  `kError` at the first evaluation

- `get_dual_solution()` asks the dual solution of a component to the Solver
  its LagBFunction uses, and if that Solver has none at the moment (its
  Objective having been put back after `compute()`) the component is solved
  again at the multipliers of the solution, where its duals belong; a
  component whose Solver cannot give duals at all (e.g., a dynamic
  programming) leaves its Constraint as they are, which a reader such as a
  `BendersBFunction` has to check

- when a linking constraint grows, the Modification the added dual pairs of
  every `LagBFunction` issue go in the channel the branch opens, as the one
  of the objective of the Lagrangian Dual already did: they are one change
  of the Lagrangian Dual and whoever observes it has to see them together,
  which is what the branch that removes them, and the one that adds a
  Variable to a constraint that is already there, do

- `compute()` holds the components before it processes the outstanding
  Modification, not after: those of the Variable of a component look for it
  through the Lagrangian Dual, which is its father only while it is held,
  and threw "Variable belonging to wrong Block"

- a `NBModification` of a sub-Block no longer empties the list of the
  Modification waiting to be processed: the Lagrangian dual discards it
  anyway, its `LagBFunction` taking care of it, while the list lost the
  changes of the coefficients of the relaxed constraints issued before it.
  An `InvestmentFunction` that scaled the units of a stage and then removed
  its cuts left the Lagrangian dual with the old coefficients, above the
  integer optimum

- several LagrangianDualSolver (a PrimalProximalHeur included) attached to
  the same Block work together: with `int_LDSlv_iBCopy 0` each of them
  evicted the sub-Block into its own LagBFunction when it was attached and
  kept them there, so that the one attached later found them in the tree of
  the first ("Variable belonging to wrong Block") or took them from it, and
  the BlockSolverConfig of its LagBFunction, applied in differential mode,
  replaced the inner Solver of the first on the same sub-Block, the first
  then computing its bound with the Solver of the second. The components are
  now held only within compute(), get_var_solution() and get_dual_solution()
  (the Modification they issue meanwhile are handed to the LagBFunction when
  they are held again), the BlockSolverConfig of the LagBFunction is applied
  in additive mode, and each LagBFunction is told the position of the inner
  Solver its configuration has registered (`intInnrSlvr`). On a TSSB of
  thermal units the dual of the scenarios, the nested and the recursive
  dual and the PrimalProximalHeur now give the bound each gives alone,
  whatever the others attached and their order

- on macOS a program linking the module lost the classes the module
  registers in the factories when the linker dropped the library, as it
  does under `-dead_strip_dylibs`, which conda sets: the target now asks the
  linker for the symbol that forces the module in (`-u`), which ld64,
  unlike the ELF linker, counts as a use of the library

- a change to a relaxed constraint, such as a coefficient rewritten by the
  scaling of a unit, reaches the right Lagrangian term also when
  `intSparseLagPairs` is on (the default): each `LagBFunction` then holds only
  the dual pairs of the constraints its sub-Block appears in, numbered among
  themselves, while the term was looked up by the index of the constraint
  among all the relaxed ones, which rewrote the wrong term or crashed; the
  term is now found through its multiplier, and a sub-Block that enters a
  relaxed constraint for the first time gets the dual pair it lacked

- `has_var_solution()` answers false after a `compute()` that returned
  `kError` or `kBlockLocked`: it asked the inner Solver whether it had a
  dual solution, which a bundle has (the multipliers of its master problem)
  also when the evaluation of a component failed, and the caller that
  believed it had `get_var_solution()` throw "no coefficients stored" on the
  component whose linearizations were never computed

- `PrimalProximalHeur` records a recovered point only if it is one: a point
  is discarded when its value beats the bound the Lagrangian Dual gives, no
  feasible point being able to do that, and when it violates the rows of the
  Block by more than a relative 1e-6. The branch that had none of these
  checks is the one without static binary Variable to put the proximal term
  on, where the heuristic skips its loop altogether and records whatever the
  consensus recovery leaves in the Block; on a unit commitment instance
  translated from PyPSA it reported an upper bound below its own lower bound
  and handed over a point violating the dualised rows by 5781, which the
  scaling of the rows of the master problem made visible by moving the
  trajectory. Note that `Block::is_feasible()` is not the question here,
  passing as it does over the relaxed Constraint, which are exactly the ones
  a recovered point can violate

- `int_par_idx2str()` names `intRecursive` too, the array of the names having
  stopped one short of the parameters and answered with the name of another
  one

- `PrimalProximalHeur` counted, as the cost of a point, only the objectives
  of the sub-Block of its Block and not those of the Block nested into them,
  e.g., the HydroUnitBlock of a HydroSystemUnitBlock, so that the value it
  reported was not that of the solution it gave; the objectives of the
  whole subtree of each sub-Block are now copied and evaluated

- the initial multipliers of a relaxed Constraint that is reversed (a >=
  one in a minimization, with `int_LDSlv_NNMult`) were read from its dual
  without changing its sign, while `get_dual_solution()` writes them with
  the sign changed, so that a warm start, and that of `PrimalProximalHeur`
  from the duals of the relaxation, gave these multipliers the wrong sign;
  they are now read back as the multipliers that were written

- `PrimalProximalHeur` looks for the BlockSolverConfig of its recovery after
  the filename prefix of all Configuration, where it then opens it

- with `intRecursive` the components are given back to their own fathers
  when the Solver is detached, rather than to the root, which is not the
  father of a component taken below it and made the detach read past the
  end of its sub-Block

- makefile-c and makefile-s bring in MILPSolver, which PrimalProximalHeur
  needs, rather than leaving $(MILPSINC) to the including makefile

## [0.4.0] - 2026-09-13

### Changed

- `intLogVerb` of `PrimalProximalHeur` is one composite value, v + 4 * w,
  carrying the verbosity of the heuristic and that of its inner Solver

## [0.3.0] - 2026-09-12

### Changed

- the first iteration of PrimalProximalHeur is not penalized, so that
  the bound it produces is the one of the original problem: get_lb() /
  get_ub() report it and it is what the accuracy the heuristic is asked
  for is measured against. intUseWarmStartPSol asks for the previous
  behaviour, i.e. that the primal solution of the warm start be the
  proximal center of the first iteration

- the parameters of PrimalProximalHeur named after the base Solver refer
  to the heuristic itself: intMaxIter is the number of its iterations and
  dblMaxTime the time it is given as a whole, out of which each call to
  the inner Solver gets what is left; the inner Solver is given
  intInnerMaxIter and dblInnerRelAcc (was dbl_LDSRelAcc), and the
  configuration files of the Solver of the warm start and of the primal
  recovery are strWarmStartBSC (empty, i.e. no warm start, by default)
  and strRecoveryBSC

- the trace of PrimalProximalHeur is compiled in and silent by default,
  intLogVerb turning it on at runtime, rather than the other way around

- the version of the module is the git tag of its repository, or the
  VERSION.txt of a release tarball, and the shared library carries it: its
  SONAME is major.minor while the major is 0, and it is installed with an
  RPATH relative to itself, so that an installed tree keeps working wherever
  it is moved

### Fixed

- the warm start of PrimalProximalHeur asked the auxiliary Solver for the
  dual solution whatever happened to it: a relaxation stopped by the time
  limit has none, and the query threw. What the Solver has is asked for,
  and if the duals are not there the multipliers stay where set_Block()
  put them, exactly as with no warm start

- the package configuration file finds the libraries the module links, so that
  a project using the installed module needs nothing more than find_package()

## [0.2.0] - 2025-12-12

### Added

- [huge] PrimalProximalHeur Lagrangian-based math-heuristic

- put_State() and get_State() methods

- Configuration for get\_[var/dual]\_solution() of the InnerSolver can now be set

### Changed

- [big] managing of intPushCostToOwner parameter of LagBFunction

- adapted to new un\_any\_count thing

### Fixed

- added missing parameter initialization

- flawed handling of inner Configuration

- missing actual setting of int\_InnerS\_W*Cfg in set\_par()

- right solver called in get\_dual\_solution()

- avoided static vectors prone to static initialization fiasco

- a bunch of stupid bugs

## [0.1.3] - 2024-02-28

### Changed

- adapted to new CMake / makefile organisation

### Fixed

- exploiting the new "father of LagBFunction" mechanism to make Modification
  from sub-Bloch to reach their original father (instead of UpdateSolver)

- tentative solution for Modification issues (just ignore them)

## [0.1.2] - 2022-06-28

### Fixed

- locking the Solver inside compute()

- bunch of minor fixes

## [0.1.1] - 2021-05-02

Minor point release to avoid the master branch to become too stale:

### Changed

- significant improvements in handling Configurations

- Lagrangian variables now initialized with dual variables from the FRowConstraint

### Fixed

- fixed a number of issues (get_lb/ub exchanged, computation of solutions)

## [0.1.0] - 2021-05-02

Initial release

### Added

- Initial release.

[Unreleased]: https://gitlab.com/smspp/lagrangiandualsolver/-/compare/0.7.0...develop
[0.7.0]: https://gitlab.com/smspp/lagrangiandualsolver/-/compare/0.6.0...0.7.0
[0.6.0]: https://gitlab.com/smspp/lagrangiandualsolver/-/compare/0.5.1...0.6.0
[0.5.1]: https://gitlab.com/smspp/lagrangiandualsolver/-/compare/0.5.0...0.5.1
[0.5.0]: https://gitlab.com/smspp/lagrangiandualsolver/-/compare/0.4.0...0.5.0
[0.4.0]: https://gitlab.com/smspp/lagrangiandualsolver/-/compare/0.3.0...0.4.0
[0.3.0]: https://gitlab.com/smspp/lagrangiandualsolver/-/compare/0.2.0...0.3.0
[0.2.0]: https://gitlab.com/smspp/lagrangiandualsolver/-/compare/0.1.3...0.2.0
[0.1.3]: https://gitlab.com/smspp/lagrangiandualsolver/-/compare/0.1.2...0.1.3
[0.1.2]: https://gitlab.com/smspp/lagrangiandualsolver/-/compare/0.1.1...0.1.2
[0.1.1]: https://gitlab.com/smspp/lagrangiandualsolver/-/compare/0.1.0...0.1.1
[0.1.0]: https://gitlab.com/smspp/lagrangiandualsolver/-/tags/0.1.0
