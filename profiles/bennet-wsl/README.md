# HiPO stalls in the national-charges runs

This profile's options (`overlay.yaml`) were set for the national-charges runs,
where HiPO sometimes ends "unknown" or at its iteration limit. These are the
findings from reproducing those stalls on 2026-12-07, from the `esp-hipo` branch
at 6e099b3 with the HiGHS fork at 1.16.0, on macOS.

There are two separate causes, and neither is a solver option:

1. **FRA's utilisation-hours floor**, in its running-peak formulation, makes HiPO
   stall in the regime that has the floor. A two-level formulation of the same
   constraint removed the stall in two of three test runs.
2. **The ewin-eaf plant with onshore wind and a grid connection** is hard for every
   interior-point solver, with or without the national charges, and every option
   set tried fails on it, stock HiPO and IPX included.

No HiPO option or regularisation setting made either cause go away reliably. A
second solve with HiPO's defaults and crossover after a stall (the branch's
`fallback_options`) solved every stalled regime here.

## How it was reproduced

Six domestic FRA grid-connected national-charges runs, solar and onshore wind
(bestsite-p95) for each of the h2-dri-eaf, ewin-eaf and moe-eaf routes, with the
options in `overlay.yaml`. Each run solves the four TURPE regimes, 24 LPs in all.
7 ended "unknown", and the fallback then solved each of them:

| Run (FRA, grid, p95) | h0- | turpe h7000- e10000- | turpe h0- e10000- op0.44- | turpe h0- e500000- op0.4-0.44 |
|---|---|---|---|---|
| h2-dri-eaf solar | optimal | **unknown** | optimal | optimal |
| moe-eaf solar | optimal | **unknown** | optimal | optimal |
| ewin-eaf solar | optimal | **unknown** | optimal | optimal |
| h2-dri-eaf wind-onshore | optimal | optimal | optimal | optimal |
| moe-eaf wind-onshore | optimal | optimal | optimal | optimal |
| ewin-eaf wind-onshore | **unknown** | **unknown** | **unknown** | **unknown** |

## Cause 1: the running-peak chain behind FRA's utilisation-hours floor

FRA's discount regimes require utilisation hours h = E / P of at least h_min,
where E is the year's grid import (MWh), P the highest average import over any
24 consecutive hours, and h_min the regime's threshold (7000 h in
`turpe_discount_h7000-`). In the LP this is E >= h_min * P, and bounding a
maximum from above takes extra variables. Three ways of writing it:

| Formulation | Rows and columns | What happened |
|---|---|---|
| E >= h_min * (average of w), once per window | every row holds all 8760 hours of E: 77 million nonzeros | too large to build |
| one variable P >= every window's average | P sits in all ~8737 window rows, a dense column | HiPO stalled on ~40 % of FRA's national-charges runs |
| running peak m(t) >= window average at t, m(t) >= m(t-1), E >= h_min * m(last) | 2 or 25 terms per row, but the m's form a chain 8737 rows long | still stalls |

In the h2-dri-eaf solar h7000 LP, the point is primal and dual feasible by
iteration 26 (pinf 1e-10, dinf 1e-8). From there the relative gap stays at ~1e-4
for 40 iterations, a few complementarity pairs end with x*z about 1e5 times the
average, and the stagnation test stops HiPO; IPX makes no progress from its point
either. Most of those pairs are rows m(t-1) - m(t) <= 0 of the chain, late in the
year: the floor's dual has to be passed back along up to 8737 chained rows to the
window that holds the peak, and HiPO's iterates do not settle along that path.

Option tuning is not the answer: on that LP, small option changes make it solve
or not with no pattern. It solves without the cost scaling, with the older
regularisation (1e-12 / 1e-10), with presolve off and with stock HiPO; it stalls
with either regularisation moved alone, or both moved together with the cost
scaling.

**A two-level peak** helps: split the 8737 window ends into ~94 blocks of ~94, one
variable b(k) >= every window average in block k, one peak P >= every b(k), and
E >= h_min * P. The feasible set is the same, no row holds more than 25 terms, no
column appears in more than ~95 rows, and the longest dependency path is 2 steps
instead of 8737. The three solar runs, rerun with it and the same options:

| Run | h7000 regime, chain | h7000 regime, two-level | Cost of that regime (EUR/yr) |
|---|---|---|---|
| h2-dri-eaf solar | unknown, then fallback | **optimal** | 673,342,541 vs 673,342,533 (fallback) |
| moe-eaf solar | unknown, then fallback | **optimal** | 636,414,833 vs 636,405,821 (fallback) |
| ewin-eaf solar | unknown, then fallback | unknown, then fallback | n/a |

The other regimes were optimal and identical in cost with either formulation,
and the ewin solar run fits cause 2. Three runs is a small test: worth repeating
over a larger batch, DEU and ESP included, before relying on it.

## Cause 2: the ewin-eaf plant with onshore wind and a grid connection

- **All four regimes stall**, including `h0-`, which has no utilisation floor.
- **Every solver setting fails** on regimes 1 and 3: this profile's options, the
  ppaul profiles' options, the older regularisation, no cost scaling, presolve
  off, one corrector, more regularisation and stock HiPO. IPX also ends with no
  progress. Regime 2 solved with every variant except this profile's options.
- **The stopping points are not near the optimum.** Simplex solves regime 1 in
  310 s to 542.56 M EUR/yr; the HiPO and IPX stopping points lie at 545 to
  560 M EUR/yr (1 to 3 % off), with visibly different capacities.
- **The proxy-charges twin of this LP stalls too** under stock HiPO, so the
  national charges are not the cause.
- Making the plant's cheap store dearer (x100, x1000) changed nothing.

During these stalls HiPO crawls with step sizes of ~0.01 at a gap of ~6e-3 for
150 or more iterations. The plant's LP has some structure interior-point methods
cannot finish on, perhaps a near-flat direction among the electrowinning, store
and grid capacities; that needs its own look at the model. Until then, simplex
or the fallback is the safe route for it.

## The progress test in the fork

HiPO's stagnation test counted a fall in pinf, dinf or the gap as progress even
when that measure was already below its tolerance: in the stalled ewin LPs, pinf
falling from 5e-10 to 2e-10 counted again and again, and HiPO crawled for ~200
iterations (~60 s) before stopping. A progress test of 5 % makes this easier to
trigger than 10 %. The fork's release 1.16.1+hipo.1 counts a fall only while the
measure is above the tolerance the termination test uses. Stalls are then
detected sooner; it makes none of these LPs solve.

## Open

- A wider test of the two-level peak over the batch.
- A look at the ewin-eaf wind-onshore grid plant's LP.
- These runs were on macOS (Apple Accelerate); this profile's runs are in WSL
  (OpenBLAS), where path-dependent outcomes can differ, so counts may differ,
  though both causes should reproduce.
