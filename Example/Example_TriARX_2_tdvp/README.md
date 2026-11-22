# Example\: Triangular lattice ground-state dynamics
We offer here an example of ground-state spin dynamcis of triangular lattice quantum magnet.

## Hamiltonian ##
$$H=\sum_{\langle i,j \rangle} S_i^\alpha J_{i,j}^{\alpha \beta} S_j^\beta + \sum_{\langle \langle i,j \rangle \rangle } J_{2,xy} (S_i^x S_j^x + S_i^y S_j^y) + J_{2,z}S_i^z S_j^z - \sum_{i=1} (h_x S_i^x + h_y S_i^y + h_z S_i^z),$$
where $\langle i,j \rangle$ labels the nearest neighbor (NN) site, $\langle \langle i,j \rangle \rangle$ labels the next-nearest neighbor (NNN) site, and \
$$
J^{\alpha\beta} = 
\begin{pmatrix}
J_{xy}+2 J_{\rm PD} \cos\varphi
&-2J_{\rm PD} \sin\varphi
&-J_{\Gamma} \sin\varphi \\
-2J_{\rm PD} \sin\varphi
&J_{xy}-2J_{\rm PD} \cos\varphi
& J_{\Gamma} \cos\varphi\\
-J_{\Gamma} \sin\varphi
& J_{\Gamma} \cos\varphi
& J_z
\end{pmatrix}, \nonumber
$$

with $\varphi=\\{0,\frac{2\pi}{3},-\frac{2\pi}{3}\\}$ for three different types of NN bonds.

In **PlotSiteLocation.m**, we provide the lattice geometry, with the red, green, and blue dashed line corresponding to $\varphi=\\{0,\frac{2\pi}{3},-\frac{2\pi}{3}\\}$ respectively.


**Note: We have omitted the parameters that were mentioned earlier.**

Please see [triangular-lattice tanTRG](../Example_TriARX_1_tanTRG/README.md) and [spin-chain TDVP](../Example_SpinChain_4_tdvp/README.md).


## DMRG preparation

`ImportMBSolverPara.m` enables `saveMPS=true` for the existing `MPS/` save.
Read the [DMRG skill](../../skills/qspintn-dmrg/SKILL.md) and its
[parameter guide](../../skills/qspintn-dmrg/references/parameters.md) for modes,
convergence, environment storage and recommended starting values. Check
`Rslt.DMRGInfo.Converged` and the new state's accuracy before TDVP.

## Start from a previous MPS file

From this example directory, use the bundled MPS after calling the importer.

```matlab
Para.DMRGInitialMPSFile = 'MPS/Model=TLARX-J1xy=1-J1z=1-JPD=0.5-JGamma=0-J2xy=0-J2z=0-h=[0 0 0.1]-L=12-Lx=4-Ly=3-BCX=OBC-BCY=PBC-D=100.mat';
Rslt = GetDMRGRslt(Para);
```

No manual `load` or extraction of the state is needed. The file must contain
`Rslt.T` (save the previous result with `saveMPS=true`) or a standalone `T`.
An empty filename selects random initialization. Current model/field parameters
are used to rebuild the Hamiltonian and environments; the old energy and sweep
history are not reused. Match the old state's lattice size, local dimension,
basis and site ordering. The new `MCrit` must cover every input bond. Two-site, CBE or
auto mode can increase the ranks up to the new cap; one-site mode cannot expand
the supplied ranks. The loader/solver checks the tensors, restores right
canonical form and normalizes before solving.

Inspect `Rslt.DMRGInfo.InitialStateUsed`, `InitialMPSFile` and `InitialEnergy` to
confirm the source and its energy under the new Hamiltonian. A new solve still
needs its own convergence checks.

For filename warm starts, `RunQSpinLib_DMRG.m` saves the new MPS with a
`-warmstart-<timestamp>` suffix and preserves the input file. Point the TDVP
loader at that newly saved filename. Cold-start filenames are unchanged.

## RSVD-CBE DMRG

After the importer, set `Para.DMRGUpdateSites="cbe"`. Parameter meanings,
recommended values and expansion below a full bond are maintained in the
[shared CBE guide](../../skills/references/cbe.md). Read the
[DMRG parameter guide](../../skills/qspintn-dmrg/references/parameters.md)
for warm starts and diagnostics.

## RSVD-CBE tanTRG and disk environments

After the tanTRG importer, set `Para.TanTRGUpdateSites="cbe"` to use CBE, or
`Para.TanTRGEnvStorage='disk'` to offload environments. Choose a writable scratch
root for the machine. Parameter meanings, defaults and starting values live in
the [tanTRG parameter guide](../../skills/qspintn-tantrg/references/parameters.md)
and [shared CBE guide](../../skills/references/cbe.md). Environment storage and
full-result saving are separate; the guide explains the supported output.
