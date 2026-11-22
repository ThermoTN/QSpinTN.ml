---
name: qspintn-automata-mpo
description: Construct finite QSpinTN matrix product operators from ordered local operator strings with AutomataInit_MPO, including explicit Jordan–Wigner signs for fermionic hopping, observables and spinful Hubbard Hamiltonians.
---

# Constructing an MPO from operator strings

Use the direct MATLAB constructor for a finite sum of products on an ordered chain of L ≥ 2 sites with uniform local dimension d. A higher-dimensional lattice can use the same constructor once its physical bonds have been mapped to a site order. Choose that order and basis before building either a Hamiltonian or an observable. [Physical lattice to site order](../qspintn-model-building/references/mapping.md)

## From a product to an automaton path

Give one record per product. `site` contains strictly increasing one-based indices, `operator` holds the corresponding numeric d-by-d matrices, and `J` is the scalar coefficient. The automaton starts a path at the first operator, carries it across the intervening bonds, and ends it at the last operator with its coefficient. Unlisted sites carry identities. A one-site record adds a local operator directly. Repeated records add. For ordinary local matrices on the same site, multiply them in the written order before emitting the record.

For example, build `0.7 Sz(1) Sz(3) - 0.2 Sx(2)` from the repository root:

```matlab
addpath(fullfile('ManyBodySolver','TensorFunction'));
[Sx,~,Sz] = SpinOp(2);
Intr(1) = struct('site',[1 3], 'operator',{{Sz,Sz}}, 'J',0.7);
Intr(2) = struct('site',2,     'operator',{{Sx}},    'J',-0.2);
Hmpo = AutomataInit_MPO(Intr,struct('d',2),3);
Hdense = exp(Hmpo.lgnorm) * MPO2H(Hmpo.A);  % small systems only
```

Each product crossing a cut uses a virtual channel in this constructor. The raw bond dimension can therefore depend on the site order. In the dense matrix the first site's local index varies fastest. Use physical Fock-space operators and observables for electronic models. The named spin-model entry point `AutomataInit(Para)` and the spin Zeeman term in `AutomataInit1Site` have different interfaces. [Direct constructor](../../ManyBodySolver/TensorFunction/AutomataInit_MPO.m) · [Dense contraction](../../ManyBodySolver/TensorFunction/MPO2H.m)

## Fermions and Jordan–Wigner strings

Fix a global order of all fermion modes. With one physical site per tensor, let F be the site's particle-number parity and f be a local annihilator that already carries signs from earlier modes on the same site. Write the global annihilator as `c_i = F_1 ... F_(i-1) f_i`, and use the adjoint for creation. For a general fermion product, expand its factors in their **original order**, multiply matrices at each site in that order, then emit the resulting tensor factors by ascending site. Sorting the bare fermion operators first can change the sign.

For a spinful Hubbard site choose the basis `[empty, up, down, up-down]` with `|up-down> = c_up† c_down† |empty>` and mode order `1↑, 1↓, 2↑, 2↓, ...`. In MATLAB the only nonzero entries of the annihilators are:

```matlab
up = zeros(4);    up(1,2) = 1;    up(3,4) = 1;
down = zeros(4);  down(1,3) = 1;  down(2,4) = -1;
F = diag([1,-1,-1,1]);
doubleOccupancy = diag([0,0,0,1]);
```

For hopping amplitudes \(t_{ij}\) on a list of directed bonds \(B\), the spinful Hubbard Hamiltonian is

\[
H=-\sum_{(i,j)\in B,\,\sigma}
\big(t_{ij}c^\dagger_{i\sigma}c_{j\sigma}
+t_{ij}^{*}c^\dagger_{j\sigma}c_{i\sigma}\big)
+U\sum_i n_{i\uparrow}n_{i\downarrow}.
\]

For i < j, write these records with f equal to `up` or `down`.

| Physical term | Sites | Matrices in ascending site order | Coefficient |
| --- | --- | --- | --- |
| Creation at i, annihilation at j | i through j | `f' * F`, then F on every interior site, then `f` | −t |
| Its Hermitian conjugate | i through j | `F * f`, then F on every interior site, then `f'` | −conj(t) |
| Double occupation at i | i | `doubleOccupancy` | U |

Include both spin species on every hopping bond and the U term once per physical site. Adjacent sites have no interior factors but still need the endpoint parity. A longer bond or a ring-closing bond uses the entire interval in the chosen linear order, including every interior F. For a directed input `(j,i)` with complex hopping, conjugate t when rewriting it as `(i,j)`. Add a physical bond once when generating its adjoint automatically. The same JW rule applies to correlators such as `c_i† c_j`. [Hubbard MPO example](../../Example/Example_Hubbard/BuildHubbardMPO.m) · [Spinful JW conventions](https://itensor.org/docs.cgi?page=tutorials%2Ffermions)

## Checking the signs

Compare the full MPO matrix with an independent action on occupation-bit states. Site 1 up is bit 0 and site 1 down is bit 1. For a hop, annihilate the source first and create at the destination second. At each step count occupied lower modes in the current state and multiply by (−1) to that power. Count double occupations directly on the diagonal. Include states with both spins present, a hop over an occupied intermediate site and a complex hopping if orientation is relevant. Hermiticity and spectra alone can miss a basis-sign error.
