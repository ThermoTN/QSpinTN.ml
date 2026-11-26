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
| `TanTRGUpdateSites` | `"cbe"` | `"cbe"` uses one-site RSVD expansion, `1` fixes the MPO ranks, and `2` uses two-site updates. The full driver also accepts `"auto"`. | Use the CBE default. Select `2` for a two-site comparison or `"auto"` to reproduce the legacy switching scheme. |
| `Full2` | Required in auto mode | `true` keeps auto in two-site mode throughout. | `true` for a two-site baseline; use `false` only for an intended switch. Ignored in explicit modes. |
| `beta_switch` | Required for auto with `Full2=false` | Switch to one-site after a complete sweep exceeds this beta. | Example value `2`; choose from the accuracy of the evolved MPO, not as a universal threshold. |
| `tau0` | Required | SETTN exponent in `rho=exp(-tau0*H)`. | Start the default grid at `tau0=2^-15`, giving `beta0=2^-14`. |
| `beta_max` | Required | Stop after the first complete sweep reaching/exceeding this inverse temperature. | Set from the desired lowest natural temperature; the example uses `32`. The last point may overshoot. |
| `tau_step`, `beta_c` | Required | Sweep steps and their upper beta thresholds. Each sweep advances beta by `4*tau`. | Double beta, then use one constant beta increment to the cold endpoint. See the construction below. |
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

The default cooling schedule uses two regions in inverse temperature. Start
at `beta0=2*tau0` and double beta until a chosen doubling point B. The sweep
that arrives at B advances by B/2. From B onward use one constant increment
Δβ ≥ B/2. This makes successive sweep increments nondecreasing across the
switch. The chain example switches at B=1 and uses Δβ=1, giving
`..., 0.25, 0.5, 1, 2, 3, ..., 32`. This crossover is independent of the
`beta_switch` field that selects the tensor update method.

The following MATLAB settings directly construct the schedule consumed by
`GetNowtau`. Each `beta_c` is an exclusive upper bound on the **current** beta.

```matlab
Para.tau0 = 2^-15;
Para.beta_max = 32;
nDouble = 14;                         % choose B = beta0 * 2^nDouble
betaHot = (2*Para.tau0) * 2.^(0:nDouble);
deltaBeta = 1;                        % constant increment from B onward
assert(deltaBeta >= betaHot(end)/2);
Para.beta_c = [betaHot(2:end), Inf];
Para.tau_step = [diff(betaHot), deltaBeta] / 4;
```

Choose B early enough that the constant step resolves the temperature range
of interest. If a desired crossover lies between doubling points, use the
earlier point; inserting a remainder to hit the crossover can shorten a sweep.
For an energy scale `ES` in kelvin, target `beta_max=ES/T_min`. The driver
stops at the first full sweep reaching or passing this target. Keep Δβ fixed
through that sweep. If an exact cold endpoint is needed in the linear region,
choose B and Δβ in advance so `beta_max = B + N*deltaBeta` for a positive
integer N and `deltaBeta >= B/2`. The solver also accepts explicit custom
tables; the two-region rule specifies the default schedule.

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
compare separate runs with finer constant steps throughout the linear region.
For example, change B=1, Δβ=1 to B=0.5, Δβ=0.5 while keeping the same
`tau0`. Inspect the spacings in `log(betaOri)` where Cm changes rapidly.
A schedule that doubles beta collects one energy per octave in that region,
even though the derivative is reported at five temperatures per octave.
If hot-side coverage of the fit is insufficient, inspect the excluded initial
energy points and the spline's output grid. For cold-side coverage, extend
`beta_max` with the same constant step to supply the extra energy points
needed by the derivative. Verify the returned temperature range after each change.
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

With `TanTRGUpdateSites` omitted, every sweep uses CBE, including the first.
Select `"auto"` explicitly to start with two-site evolution. In that mode,
`Full2=true` keeps two-site evolution throughout. With `Full2=false`, the
driver switches to fixed one-site evolution for the sweep after the inverse
temperature first exceeds `beta_switch`. CBE uses the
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

Each completed sweep prints `sites`, `beta`, `En`, `D`, `time`, `LnZ`, `EE`,
`TruncationError` and `MinKeptSV` to `Para.fileID`. The last three aggregate
the bond SVDs from both directions. `EE` is the maximum MPO entanglement
entropy computed from the full normalized squared spectrum (natural logarithm).
`TruncationError` is the maximum fraction of squared singular values discarded
at any split. `MinKeptSV` is the smallest retained singular value across all
splits, with each local spectrum normalized by its full pre-truncation 2-norm.
For sweep `k`, read `LnZ` from `Rslt.LnZ(k+1)` and the other three from
`Rslt.TanTRGInfo.Sweeps(k)` as `Entropy`, `TruncationError` and `MinKeptSV`.
The sweep record also includes the added states, expansion time and largest expanded bond.

`TanTRGSweep(rho,H,Para)` runs one full sweep with `Para.tau`. It defaults to CBE
and accepts explicit modes `1`, `2` and `"cbe"`. Pass a prepared environment
store as the fourth argument to reuse it. Inputs must have the orthogonality center at site 1,
right isometries at sites 2:L, unit Frobenius norm in the tensors, and the global
amplitude in `lgnorm`. This is also the entry point for fixed-input benchmarks.

Optional `GettanTRGCorr` and `savetanTRGRslt` hooks run when present on the path.
Failures in present hooks now propagate, so requested output failures cannot be
mistaken for success. No hook means no automatic full-result file. Result saving
is separate from environment storage. Heat capacity remains a downstream
derivative of energy; compare small systems with ED and check step, retained
rank and initialization convergence before interpreting thermodynamics.
