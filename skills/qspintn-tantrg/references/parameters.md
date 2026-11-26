# tanTRG parameters and solver contract

`GettanTRGRslt(Para)` builds the Hamiltonian and SETTN initial thermal MPO, then
calls `tanTRGMain(Para,H,rho,Op)`. Existing model, SETTN and temperature-schedule
parameters remain in use. Examples are in `Example_SpinChain_2_tanTRG` and
`Example_TriARX_1_tanTRG`.

Read this reference from the [tanTRG skill](../SKILL.md) when choosing parameters,
storage or a temperature schedule. Model/geometry/field setup precedes these
controls. Required fields have no solver fallback. Starting values are based on
the chain example and are not a low-temperature convergence guarantee.

## Parameters and recommended starting values

| `Para` field | Code default | Meaning | Recommended start |
| --- | --- | --- | --- |
| `MCrit` | Required | Retained thermal MPO cap for two-site/CBE evolution. Fixed one-site preserves supplied ranks. | `128` for a small local comparison; the chain example uses `200`. Determine production values by convergence. |
| `TanTRGUpdateSites` | `"auto"` | `1`, `2`, `"cbe"`, or legacy automatic switching. | `"cbe"` for RSVD expansion and `2` as a comparison; preserve `"auto"` for the existing workflow. |
| `Full2` | Required in auto mode | `true` keeps auto in two-site mode throughout. | `true` for a two-site baseline; use `false` only for an intended switch. Ignored in explicit modes. |
| `beta_switch` | Required for auto with `Full2=false` | Switch to one-site after a complete sweep exceeds this beta. | Example value `2`; choose from the accuracy of the evolved MPO, not as a universal threshold. |
| `tau0` | Required | SETTN exponent in `rho=exp(-tau0*H)`; initial reported natural-unit inverse temperature is `beta=2*tau0`. | `2^-15` as in the example; check initialization independently. |
| `beta_max` | Required | Stop after the first complete sweep reaching/exceeding this inverse temperature. | Set from the desired lowest natural temperature; the example uses `32`. The last point may overshoot. |
| `tau_step`, `beta_c` | Required | Step list and matching beta thresholds read by `GetNowtau`; one full sweep advances beta by `4*tau`. | Use the example's `GetStepFunc` to build both arrays, then compare a smaller step at common temperatures. See schedule below. |
| `tau` | Required only for direct `TanTRGSweep` | Single-sweep evolution step; `tanTRGMain` replaces it from the schedule. | Use the same positive step for each method in a fixed-input comparison. |
| `TSRGStol` | Required for two-site/CBE evolution | Post-evolution SVD cutoff; CBE compares singular values normalized by their 2-norm. Also used for SETTN's logarithmic-norm change stopping test. | `1e-12`; a tiny cutoff does not bound projection, step or finite-bond errors. |
| `TanTRGEnvStorage` | `'memory'` | `'disk'` offloads rolling sweep environments only. | `'memory'` when RAM permits; `'disk'` when environments dominate memory. |
| `TanTRGEnvRoot` | `/tmp/ygao` | Parent of a unique run cache; ignored in memory mode. | Default locally; set the actual writable server scratch path. |
| `TanTRGKeepEnv` | `true` | Keep disk cache; `false` removes it on return/error. | `false` for disposable runs; `true` for inspecting saved environments. |
| `Ver` | Required by SETTN | Variational MPO product/sum backend; currently only `'Memory'` is implemented. | `'Memory'`, including with disk sweep environments. |
| `SETTN_init_step_max` | Required | Maximum Taylor power included beyond the identity, with possible early stopping. | `4` as in the example; compare initialization order and `tau0`. |
| `VariProd_step_max` | Required | Maximum variational sweeps per SETTN MPO product. | Example budget `10000`; inspect actual convergence rather than equating budget with iterations used. |
| `VariSum_step_max` | Required | Maximum variational sweeps per SETTN MPO sum. | Example budget `10000`; inspect actual convergence. |
| `VariSumTol` | `1e-14` | Absolute change test between the final directional norms in variational summation. | Keep `1e-14` initially; separate this from evolution SVD tolerance. |
| `fileID` | Required | Open log handle used by SETTN and the thermal driver. | `1` for stdout, or a caller-managed file handle. |

The [shared CBE table](../../references/cbe.md#parameters-and-recommended-starting-values)
defines `CBERatio`, `CBEOversampling`, `CBEPowerIterations`, `CBESvdTol` and
`CBEExpansionCap`. CBE-tanTRG uses `CBESvdTol` for residual expansion and
`TSRGStol` for post-evolution truncation; these are separate roles.

### Initialization rank and temperature schedule

In this QSpinTN implementation, `SETTN` copies `Para` and sets its internal cap
to `floor(MCrit/4)` for tanTRG. The outer evolution cap remains `MCrit`; there is
no independent `SETTNMCrit` field in this package. Thus `MCrit=128` gives a SETTN
compression cap of `32`, and `MCrit=200` gives `50`. Choose `MCrit>=4` for this
initialization path. Changing `MCrit` in `GettanTRGRslt` changes both caps, so
record the actual initial MPO ranks. To compare only evolution methods, prepare
one fixed initial MPO and pass copies to `TanTRGSweep`.

The chain importer's local helper can construct a piecewise schedule:

```matlab
Para.tau0 = 2^-15;
Para.beta_max = 32;
[Para.tau_step, Para.beta_c] = GetStepFunc(Para.tau0, [1, 0.25], Para.beta_max);
```

`GetStepFunc` is local to that importer, not a globally callable API. Edit it
there, or supply both arrays directly. This example approximately doubles beta
up to `1`, then uses `tau=0.25`, hence `delta_beta=1`, to beta `32`.
It is **inverse temperature** that increases, so the system cools. For multiple
linear regions, the helper accepts `[B, step1, ..., stepN]` and
`[beta1, ..., betaN]`: after doubling to `B`, region `j` has `delta_beta=4*step_j`.
Compare finer schedules before interpreting Cm;
`TSRGStol=1e-12` does not imply thermodynamic accuracy of `1e-12`.

### Heat capacity grid and convergence

`GettanTRGRslt` returns the measured sweep energies in `En` (natural energy
per site) and their dimensionless inverse temperatures in `beta`.
`GetResult(...,'Cm')` preserves that grid in `betaOri`. In
`ManyBodySolver/ThDQ_func.m`, MATLAB `csaps(log(beta),real(En))` fits a cubic
smoothing spline to the energy data using its default smoothing parameter.
The reported natural heat capacity is `-beta * dEn/d(log beta)`. With energy
unit `ES` in kelvin, `T_K = ES/beta` and `Cm_l = Cm * R` in J/(mol spin K).

The spline uses all sweep energies. `ThDQ_func` evaluates its derivative on a
separate logarithmic grid (five points per octave) starting strictly above
`betaOri(5)` and ending at or below `betaOri(end-4)`, within the tabulated grid.
Use the actual returned `betaCHA` or `T_l` to check coverage of each requested
temperature. A successful evolution to `beta_max` can leave part of the desired
Cm interval outside the reported grid.

For a fixed candidate, geometry, magnetic field, `MCrit` and SETTN settings,
repeat with smaller `tau_step` over the fitted interval and adjust `beta_c`
as needed. Inspect the spacings in `log(betaOri)` where Cm changes rapidly.
A schedule that doubles beta collects one energy per octave in that region,
even though the derivative is reported at five temperatures per octave.
If endpoint coverage fails, check `tau0` and the early steps on the hot side,
or `beta_max` and the final steps on the cold side. Verify against the returned
grid after each change.
Compare Cm in experimental units at identical, covered temperatures, recording
the largest difference and where it occurs. Use absolute differences where Cm
is near zero. If the refinement moves Cm appreciably relative to the required
accuracy, refine the sweep grid again. Compare with ED for a small matching
cluster, then test retained dimension at fixed schedule and geometry.

## Select CBE and disk environments

After importing the model and solver parameters:

```matlab
Para.TanTRGUpdateSites = "cbe"; % 1, 2, "cbe", or "auto"
Para.TanTRGEnvStorage = 'disk';
Para.TanTRGEnvRoot = '/tmp/ygao';
Para.TanTRGKeepEnv = false;
Rslt = GettanTRGRslt(Para);
```

`TanTRGUpdateSites="auto"` is the default and preserves the old scheme: start
with two-site evolution; if `Full2=false`, switch to fixed one-site evolution
after the completed sweep exceeds `beta_switch`. Numeric `1` / `2` and `"cbe"`
force the selected scheme from the initial MPO. CBE uses the
[shared RSVD pre-expansion controls](../../references/cbe.md). Fixed one-site
does not grow the input bonds; CBE and two-site can grow them. The legacy
two-site tensor layout requires `L>=3`.

## Disk environments and full results

`TanTRGEnvStorage` defaults to `'memory'`; `'disk'` writes rolling left/right
environments to a unique `tantrg_<job-or-local>_<token>` directory beneath
`TanTRGEnvRoot` (default `/tmp/ygao`). Set a server-appropriate scratch root.
`TanTRGKeepEnv=true` is the default; `false` removes that run's directory on exit,
including errors. `Rslt.EnvDir` reports it in disk mode. Each MAT stores `block`,
`slot`, `side`; writes replace the previous block only after saving succeeds.
The active few environments are loaded outside the Lanczos iterations. SETTN,
the MPO itself and local work arrays remain in memory. These caches are not a
full thermal MPO checkpoint and cannot independently resume an evolution.

## Normalization, outputs and fixed-input timing

`beta` begins at `2*tau0`; every full forward/backward sweep advances it by
`4*tau`. The schedule selected by `GetNowtau` may overshoot `beta_max`, as before.
`rho` represents `exp(-beta*H/2)` with its Frobenius amplitude in `rho.lgnorm`.
`LnZ=2*rho.lgnorm/L`; `En` is energy per site. All entries, including the initial
point, now use the same Hamiltonian scale and per-site normalization.
`EE` and `TrunErr` now align with `beta`, with zero placeholders at initialization;
the former endpoint trimming has been removed. Raw historical results can have
different diagnostic lengths and an unscaled initial energy.

`Rslt.TanTRGInfo.Sweeps` records mode, beta, elapsed sweep seconds, retained bond,
truncation, entropy, added states, expansion seconds and maximum expanded bond.
`TanTRGSweep(rho,H,Para)` runs exactly one full sweep with `Para.tau` and explicit
mode `1`, `2` or `"cbe"`; an optional fourth environment-store argument reuses
prepared environments. Inputs must have the orthogonality center at site 1,
right isometries at sites 2:L, unit Frobenius norm in the tensors, and the global
amplitude in `lgnorm`. This is also the entry point for fixed-input benchmarks.

Optional `GettanTRGCorr` and `savetanTRGRslt` hooks run when present on the path.
Failures in present hooks now propagate, so requested output failures cannot be
mistaken for success. No hook means no automatic full-result file. Result saving
is separate from environment storage. Heat capacity remains a downstream
derivative of energy; compare small systems with ED and check step, retained
rank and initialization convergence before interpreting thermodynamics.
