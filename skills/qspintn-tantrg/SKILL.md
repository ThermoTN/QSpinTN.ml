---
name: qspintn-tantrg
description: Use QSpinTN one-site, two-site or RSVD-CBE tanTRG for thermal MPO evolution, memory or disk environments, and controlled sweep benchmarks.
---

# tanTRG

All source paths are relative to the QSpinTN.ml repository root. Read the
[parameter guide](references/parameters.md) for full parameters,
code defaults, recommended starting values, SETTN rank, storage lifetime,
normalization and diagnostics. Read its parameter table before configuring `Para`.

`ManyBodySolver/tanTRG/GettanTRGRslt.m` builds `InitHam`, initializes `SETTN`,
and calls `tanTRGMain`. Follow `Example/Example_SpinChain_2_tanTRG/` for geometry,
interaction map, natural field and logging. Resolve its specific importer;
similarly named importers configure other solvers.

## Choosing the temperature grid

Start SETTN at `tau0 = 2^-15`. The first reported inverse temperature is
`beta0 = 2*tau0 = 2^-14`. By default, double beta at high temperature, then
switch once, on a doubling-grid point, to equal increments in beta through
the lowest temperature. Each full sweep advances `delta_beta = 4*tau`.
The first constant increment must be at least the preceding doubling increment.
Keep that step even for the final sweep. To sample a feature more finely,
choose an earlier switch and a smaller constant step for the entire tail of a
new run. [Grid construction and endpoint selection](references/parameters.md#initialization-rank-and-temperature-schedule)

## Modes and RSVD expansion

Omit `TanTRGUpdateSites` or set it to `"cbe"` to use one-site thermal projector
splitting with RSVD bond expansion on every sweep. Set it to `1` for fixed-rank
one-site evolution or `2` for two-site evolution. In the full driver, select
`"auto"` explicitly to use the `Full2` and `beta_switch` switching rules.

Read the [shared CBE parameter table and worked examples](../references/cbe.md) for
`CBERatio`, `CBEOversampling`, `CBEPowerIterations`, `CBESvdTol`, and
`CBEExpansionCap`. Retained bonds are capped at `MCrit`; temporary expansion can
exceed it unless explicitly capped. For positive `CBERatio`, an underfilled bond
still targets `ceil((1+CBERatio)*MCrit)`, with additions limited by the gap to
that target and available residual directions. `CBEExpansionCap=MCrit` prevents
expansion at saturated bonds; `CBERatio=0` disables all expansion.
CBE-tanTRG truncates with `TSRGStol`, updates
the logarithmic norm, and includes backward bond evolution. CBE discarded
weight measures the SVD loss and can be nonzero, unlike the fixed one-site placeholder.

## Storage and outputs

`TanTRGEnvStorage='memory'` is the default; `'disk'` offloads rolling environments
for all three methods. `TanTRGEnvRoot` defaults to `/tmp/ygao`; set the actual
server scratch location when needed. Each run creates an isolated directory.
`TanTRGKeepEnv=true` retains it; `false` cleans on exit/error. `Rslt.EnvDir` is
reported for disk runs. The MPO, SETTN and local Krylov workspace stay in memory.
Environment files alone do not contain a resumable MPO checkpoint.

The result contains `beta`, `LnZ`, `En`, `M`, `EE`, `TrunErr`, final `rho` and
`TanTRGInfo.Sweeps`. Beta starts at `2*tau0` and advances by `4*tau` each complete
sweep; `GetNowtau` selects the step. The endpoint may exceed `beta_max`.
`LnZ` and `En` are per site; the initial energy now uses the same scale/division
as later points. `EE`/`TrunErr` now align with beta, with initial zero placeholders;
historical files may have trimmed diagnostics and an unscaled first energy.
Each sweep logs per-site `LnZ`, peak MPO bond entropy and discarded weight,
and the smallest normalized singular value retained on any bond (`MinKeptSV`).
See the [sweep output definitions](references/parameters.md#normalization-outputs-and-fixed-input-timing).

Hooks `GettanTRGCorr` and `savetanTRGRslt` are optional. If present, their errors
propagate; check required observables/output explicitly. Environment storage
and full-result saving are separate. To fit heat capacity, check the actual
sampling of `En` on the evolution grid and compare the resulting molar Cm at
the experimental temperatures. `ManyBodySolver/ThDQ_func.m` differentiates a
smoothing spline and reports only interior temperatures. See the
[Cm grid and convergence procedure](references/parameters.md#heat-capacity-grid-and-convergence)
and [unit conventions](../qspintn-units/SKILL.md).

## Fixed-input checks and timing

`TanTRGSweep(rho,H,Para)` performs one bidirectional sweep at `Para.tau`.
It defaults to `"cbe"` and also accepts `1` or `2`. Use normalized right-canonical tensors
(center at site 1), with the overall amplitude in `rho.lgnorm`. Copy the same
input for every method. `TanTRGInfo.Sweeps` and the sweep's second output provide
sweep time (including disk I/O), retained/expanded bonds, truncation and
expansion statistics. Initialization and observables are outside that timer.

Compare small systems with independent ED/matrix exponentials; verify memory
and disk agreement. Then vary retained rank, time step and SETTN precision.
Single-sweep speed ratios do not establish equal accuracy, convergence or
large-system performance. The SVD discarded weight does not include missed
RSVD directions or time-evolution projection error; check smaller time steps
even when that weight is tiny. Derivative heat capacity needs its own convergence
check; finite size and truncation errors are distinct.
