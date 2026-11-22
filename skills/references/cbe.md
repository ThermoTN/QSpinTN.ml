# RSVD-CBE parameters and expansion strategy

Select `DMRGUpdateSites="cbe"` or `TanTRGUpdateSites="cbe"`. These are single-site
sweeps with **pre-expansion**, followed by SVD truncation to `MCrit`. The numeric
implementation follows the projected-residual construction in
`tanTRG_Spin/BondExpansionfunc/PreBE_RSVD.m`; it does not depend on QSpace.

This is the shared parameter reference for the [DMRG skill](../qspintn-dmrg/SKILL.md)
and [tanTRG skill](../qspintn-tantrg/SKILL.md). Defaults below are implemented in
[GetCBEOptions.m](../../ManyBodySolver/TensorFunction/GetCBEOptions.m);
recommendations are starting points to check on the intended model, not measured
optima or convergence guarantees.

## Parameters and recommended starting values

| `Para` field | Code default | Meaning / accepted values | Recommended start |
| --- | --- | --- | --- |
| `MCrit` | Required by the solver | Retained bond cap `D_max`; also the reference dimension for the CBE target. | Use the method's converged cap; `128` is a small local comparison setting, not a production accuracy claim. |
| `CBERatio` | `0.1` | Finite nonnegative ratio `delta`; target `ceil((1+delta)*MCrit)`. Exactly `0` disables expansion even below `MCrit`. | Start at `0.1`; compare `0.05` and `0.2` if expansion cost or accuracy warrants tuning, using the same input and local controls. |
| `CBEOversampling` | `8` | Nonnegative integer: extra Gaussian sample columns, bounded by the available complements. These are not extra retained bond directions. | `8`; compare `16` if sketch/seed sensitivity matters. |
| `CBEPowerIterations` | `1` | Nonnegative integer: RSVD power iterations with QR stabilization. Extra iterations add contractions. | `1`; compare `2` for sketch accuracy, or `0` for a measured speed/accuracy tradeoff. |
| `CBESvdTol` | `1e-12` | Finite value in `[0,1)`: cutoff relative to the largest residual singular value. A roundoff floor also applies. CBE-DMRG reuses it for post-solve SVD, relative there to the spectrum's 2-norm. | `1e-12`; keep fixed in method comparisons. It is not a total solver error target. |
| `CBEExpansionCap` | Absent or `[]` | Optional integer temporary cap, at least `MCrit`; it can only lower the ratio-based target. | `[]` for normal CBE; set to `MCrit` only when the working bond must obey that strict cap. Saturated bonds then cannot expand. |

After the method's importer, a baseline CBE configuration is:

```matlab
Para.CBERatio = 0.1;
Para.CBEOversampling = 8;
Para.CBEPowerIterations = 1;
Para.CBESvdTol = 1e-12;
Para.CBEExpansionCap = [];
% Select one method:
% Para.DMRGUpdateSites = "cbe";
% Para.TanTRGUpdateSites = "cbe";
```

## Expansion when the current bond is below D_max

Let `D` be the current bond, `D_max=MCrit`, and `delta=CBERatio`. For `delta>0`,
the temporary target is

```matlab
D_target = ceil((1 + delta) * D_max);
if ~isempty(CBEExpansionCap)
    D_target = min(D_target, CBEExpansionCap);
end
```

The requested addition is `D_target-D`, including the gap `D_max-D` when the
bond is not full. Thus a small initial MPS/MPO aims at the same target as a full
bond; expansion is not limited to adding `delta*D_max` or `delta*D` directions.
The implementation in [CBEExpandBond.m](../../ManyBodySolver/TensorFunction/CBEExpandBond.m)
limits this request before the RSVD:

```matlab
k = min([D_target-D, D_left*d_eff_left-D, D_right*d_eff_right-D]);
```

If `k<=0`, it adds nothing. Otherwise, at most `k` residual directions surviving
the singular-value/roundoff cutoff are appended. The grouped physical dimension
is `d` for a DMRG MPS and `d^2` for a vectorized tanTRG MPO. Small boundary
spaces or a negligible projected residual can prevent reaching the target.
The RSVD sketch has up to `k+CBEOversampling` columns, also bounded by both
complements; sketch size does not set the final bond dimension.

For `MCrit=128`, `CBERatio=0.1`, and no extra cap:

| Current D | Temporary target | Requested addition before space/rank limits |
| --- | --- | --- |
| `64` | `ceil(1.1*128)=141` | `77` |
| `128` | `141` | `13` |

With `CBEExpansionCap=128`, those additions become at most `64` and `0`.
With `CBERatio=0`, both are `0` even if a larger cap is provided. For a benchmark
whose **temporary as well as retained** bond must stay at most 128, set both
`MCrit=128` and `CBEExpansionCap=128`, and report that saturated bonds cannot expand.

## Algorithm and truncation

For the two-site action, factor the component outside both kept spaces as
`F = (I-U*U') * X * Y * (I-B'*B)`. `U` spans the center's left grouping and `B`
is the right-canonical neighboring tensor. RSVD samples `F' * Omega`, applies
optional power iterations, and takes an SVD of the reduced `F*Q`. The large
two-site matrix `F` is never assembled. Reproject and orthonormalize the selected
right directions, append them to `B`, and zero-pad the center, preserving the
state before the local solve. Reverse the construction for a leftward move.

Full physical spaces and negligible residuals need no expansion. Complex tensors use complex
Gaussian sketches. `rng` controls reproducibility; the solver does not reset it.

The retained bond after every update is at most `MCrit`; temporary expanded
bonds can exceed it unless `CBEExpansionCap=MCrit` is set. With that cap, bonds
already at `MCrit` cannot expand. CBE-tanTRG uses `TSRGStol` for its post-evolution
SVD, and includes the retained norm and backward bond evolution in `rho.lgnorm`.
Unlike fixed-rank one-site sweeps, CBE can have a nonzero truncation error.
The reported discarded weight measures the final SVD, not the residual
directions missed by RSVD or the time-evolution projection error. A tiny
discarded weight alone does not establish thermal time-step accuracy.
`AddedStates` sums added directions across local updates; it is not a maximum
bond dimension. Use `MaxExpandedBond` for the maximum temporary dimension and
inspect final tensor ranks (or tanTRG's `MaxBond`) for retained dimensions.

## Fixed-input comparisons

For speed comparisons, copy the same normalized right-canonical MPS/MPO for
every method, set the same retained cap and local solve/evolution controls,
and time a complete forward/backward sweep. Report input/output/temporary bond
dimensions, truncation and numerical change alongside time. Initialization,
measurements and saving a full result are separate costs; disk sweep timing
includes environment I/O. One sweep is a timing sample, not a convergence or
accuracy-equivalence claim.
