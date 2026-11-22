# Example\: Spin Chain ground state dynamics
We offer here an example of ground-state spin dynamics. \
Run **RunQSpinLib_DMRG.m** firstly to obtain the groud-state MPS. \
Run **RunQSpinLib_tdvp.m** secondly to calculate the ground-state spin dynamics.

## Hamiltonian ##
$$H=\sum_{i=1}^{L-1} J_{xy} (S_i^x S_{i+1}^x + S_i^y S_{i+1}^y) + J_z S_i^z S_{i+1}^z - \sum_{i=1}^L (h_x S_i^x + h_y S_i^y + h_z S_i^z)$$

### Algorithm ###
We firstly obtain the matrix product state (MPS) of the ground state. And then consider the real-time correlation function 
$\langle e^{iHt}A^\dagger e^{-iHt} A \rangle$, where $e^{-iHt} A|\psi \rangle$ is obtained by using the time-dependent varitional principle (tdvp).

## Results ##
### Results for ground state ###
* Ground-state energy $E_0$ ```Rslt.E0```
* Ground-state per-site magnetization $M$ ```Rslt.M```
* Ground-state MPS ```Rslt.T```
* Hamiltonian MPO ```Rslt.H```

### Results for real-time evolution ###
* Real time $t$ ```Rslt.time_list```
* Correlation function ```Rslt.Obs```
* Entanglement entropy ```Rslt.EE```

## Script and parameter settings ##
**Note: We have omitted the parameters that were mentioned earlier.**

### RunQSpinLib_DMRG.m ###

* Set the many-body solver as DMRG and start calculation.
```matlab
save(['MPS/', FileName], 'Para', 'Rslt')
```

### ImportMBSolverPara.m ###
* Save ground-state MPS and Hamiltonian MPO.
```matlab
Para.saveMPS = true;
```

### RunQSpinLib_tdvp.m ###
* Load ground-state MPS and Hamiltonian MPO.
```matlab
load MPS/'Model=XXZtest-Jxy=1-Jz=1-h=[0 0 0.1]-L=10-BC=OBC-D=100.mat'
```
* Set quench operator $A$.
```matlab
Para.DY.k = pi;
Para.DY.QulocOp = [-0.5, 0; 0, 0.5];
```
For the present case, we take $A=\frac{1}{\sqrt{L}} \sum_{n=1}^{L} e^{ikn} S_n^z$ with $k=\pi$.

* Set tdvp parameters.

Time step $\tau=0.2$ (2$\times$Para.tau) 
``` matlab 
Para.tau = 0.1;
```
Maximum evolutionary time
```matlab
Para.tmax = 10;
```
* Obtain the interaction map of $A$.
```matlab
Para = InitKSpaceIntr(Para);
```

* Perform real-time evolution.
```matlab
GettdvpRslt(Para, Rslt.T, Rslt.H )
```

### InitKSpaceIntr.m ###
Generate the interaction map of the quench operator $A$.
```matlab
for it = 1:Para.L
    Intr(it).site = [it];
    Intr(it).operator = {Para.DY.QulocOp};
    Intr(it).J = exp(1i * Para.DY.k * it)/sqrt(Para.L);
end
```
For each iteration, we add an operator ``` exp(1i * Para.DY.k * it)/sqrt(Para.L) * Para.DY.QulocOp``` on site ```it```. 


## DMRG preparation

`ImportMBSolverPara.m` enables `saveMPS=true` for the existing `MPS/` save.
Read the [DMRG skill](../../skills/qspintn-dmrg/SKILL.md) and its
[parameter guide](../../skills/qspintn-dmrg/references/parameters.md) for modes,
convergence, environment storage and recommended starting values. Check
`Rslt.DMRGInfo.Converged` and the new state's accuracy before TDVP.

## Start from a previous MPS file

From this example directory, use the bundled MPS after calling the importer.

```matlab
Para.DMRGInitialMPSFile = 'MPS/Model=XXZtest-Jxy=1-Jz=1-h=[0 0 0.1]-L=10-BC=OBC-D=100.mat';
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
