# Exact 0/1 Knapsack — 64-Instance Batch Solver

![Knapsack 64](docs/intro.png)

Reusable exact solver for batches of up to 64 0/1 knapsack instances
(N ≤ 36 items each, weights/values up to 10^12), built following the
make.fun brief "Exact 0/1 Knapsack: Fast 64-Instance Solver"
(`u-bryanphan-exact-0-1-knapsack-fast-64-instance-solver-23ac13f5`).
Built locally for reuse; not submitted (the bounty charges a $1.75
entry fee).

## I/O contract

- Entrypoint: `main.py`, Python 3.13, standard library only.
- Reads the single batch file from `$MAKEFUN_INPUT_DIR` (default
  `/input/<id>.in`), writes answers to `$MAKEFUN_OUTPUT_DIR`
  (default `/output/<id>.out`). Standard input/output are not used.
- Input: line 1 is `T` (1–64 instances). Each instance is a line
  `N W` followed by N lines `w v`.
- Output: T lines, each instance's exact maximum total value, in
  input order.

Sample: instances `(4,10): (6,30) (3,14) (4,16) (2,9)` and
`(3,50): (10,60) (20,100) (30,120)` give answers `46` and `220`.

## Method

Adapted from our knapsack-blitz v4 solver (Lagrangian/reduced-cost
fixing + SWAR DP + Pareto MITM), retuned for many small instances with
huge weights/values, where capacity DP is almost never available:

- **Lagrangian / reduced-cost fixing** with a strengthened lower bound
  (greedy variants + 1-1 swap local search): items provably fixed by
  the LP relaxation leave the problem; only the core near the break
  ratio is solved exactly.
- **Meet-in-the-middle over Pareto-pruned halves** for cores up to 30
  items (heavy items alternated between halves), frontier points
  packed as single ints `(weight << S) | value` — sorting/comparing
  ints is much cheaper than tuples (the winner's packed-int MITM).
- **GCD filtering** (also from the winner's title): weights and
  values are divided by their gcds before dispatch (capacity floors,
  answer rescales — this also unlocks the bitset path for
  even-weight subset-sum), the branch-and-bound LP bound is rounded
  down to the suffix-GCD grids of the remaining items, and heavy
  weakly-dominated items (which cannot co-fit with their dominator)
  are filtered out. Specialisations are detected *before* scaling,
  since value scaling would destroy the small-bonus shape.
- **Ingargiola-Korsh style iterative core tightening**: when the
  Lagrangian core is still over 30 items, its own strengthened lower
  bound feeds another reduced-cost-fixing round; each round that
  fixes anything strictly shrinks the core.
- **Branch-and-bound** (ratio order, LP fractional-fill bound) for
  larger cores — e.g. the 36-item weakly-correlated shape — with a
  node budget and exact MITM fallback.
- **Subset-sum specialisation** (`v = w`): bitset DP for small W,
  subset-sum MITM otherwise (one half sorted, the other scanned with
  bisect). Branch-and-bound explodes here.
- **Small-bonus specialisation** (`0 ≤ v − w ≤ 2`, profit-ceiling
  shape): encoded subset MITM, subsets packed as single ints
  `(weight << S) | bonus_sum`, likewise single-half-sort + bisect.
- **SWAR packed-bigint capacity DP** for small-capacity edge cases.

Every path is exact; dispatch only chooses which exact method runs.

## Verification (local, 2026-12-15)

- Public sample: `46`, `220` ✓
- Differential tests: **797 cases, 0 mismatches** — 204 small cases
  vs brute force (all classic families: uncorrelated, weakly/strongly/
  inverse/almost strongly correlated, subset-sum, similar weights,
  profit-ceiling, plus hand-made edges), 9 family batches of 64 vs
  Pareto-MITM reference, and N=32/36 hard cases vs reference.
- End-to-end benchmark vs the v4 solver on identical 64-instance
  batches (same machine, best of 3, process wall time): mixed batch
  ~1.8× faster, subset-sum ~2.1×, profit-ceiling ~1.6×, similar
  weights ~1.6×; roughly even on weakly/inverse/almost-strongly
  correlated. (This VM is CPU-throttled, so absolute times are
  inflated; ratios are the signal.)
- The kit's `grade-local` was not run: the downloaded kit content did
  not pass this environment's execution-risk check, so it was read as
  text only and verification was done with independent generators and
  reference solvers instead.

## Layout

- `main.py` — the solver (single file, stdlib only)
- `LICENSE` — MIT
- `.makefun/owner.json` — make.fun wallet claim file

## Optimisation round (2026-12-15, reuse quality only)

Added the winner's named techniques (GCD filtering,
Ingargiola-Korsh core tightening, packed-int MITM) plus
single-half-sort MITM variants. Re-verified: public examples exact;
700 differential cases, 0 mismatches (330 small vs brute force across
all families, 120 gcd-scaled and 80 dominance-targeted vs brute
force, edges, 156 larger vs the previous solver). Interleaved best-of-3 CPU-time benchmark on synthetic
64-instance family batches plus the public practice batch (same
machine, heavily loaded, so ratios are the signal): total ~1.38×;
mixed 510→402 ms (1.27×), profit-ceiling 1105→771 ms (1.43×),
subset-sum 247→194 ms (1.27×, even-weight variant 1.42×), weakly
correlated 49→36 ms (1.35×), strongly correlated 90→58 ms (1.55×),
inverse 1.54×, almost-strongly 1.43×, similar-weights-near 1.57×,
practice batch 67→51 ms (1.32×), gcd-shaped ~0.99× (scaling gains
offset by dispatch). Two ideas were measured and rejected:
restricting the SWAR dispatch (hurts small-W instances, whose Pareto
frontier explodes — and the bonus specialisation must likewise yield
to SWAR on small W), and small-bonus/count frontier pruning (invalid dominance — the objective includes weight itself).
