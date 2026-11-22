# Example\: Spin Chain tanTRG
We offer here an example of tangent space tensor renormalization group (tanTRG). \
**Note: Please read the article "Li, et al. Phys. Rev. Lett. 130, 226502" before run the script.**\
Please run **RunQSpinLib_tanTRG.m** to start. \
We have already provided the result in
```matlab
Rslt/Model=XXZtest-Jxy=1-Jz=1-h=[0 0 0.1]-L=12-BC=OBC-D=200.mat
```
To save time, you can directly run **Benchmark.m**.


## Hamiltonian ##
$$H=\sum_{i=1}^{L-1} J_{xy} (S_i^x S_{i+1}^x + S_i^y S_{i+1}^y) + J_z S_i^z S_{i+1}^z - \sum_{i=1}^L (h_x S_i^x + h_y S_i^y + h_z S_i^z)$$

## Algorithm ##
We start from the density matrix at high temperature $\rho(\tau_0) = e^{-\tau_0 H}$ with $\beta=2\tau_0$ and $T=1/(2\tau_0)$ and $\tau_0 << 1$.
To construct the matrix product operator (MPO) of $\rho(\tau_0)$, we use the series-expansion thermal tensor network (SETTN) algorithm following as \
$\rho(\tau_0) = \sum_{n=0}^{n_{\rm max}} \frac{(-\tau_0)^n}{n!}H^n$.\
With this initinal state, we carry out imaginary-time evolution by using the time-dependent varitional principle to obtain the MPO of $\rho(\beta/2)$.

## Results ##
* Inverse temperature $\beta \equiv \frac{1}{T}$ ```Rslt.beta```
* Per-site $\frac{1}{L}log(\mathcal{Z})$ with $\mathcal{Z} \equiv {\rm Tr}[e^{-\beta H}]$ ```Rslt.LnZ```
* Per-site energy $e = \frac{1}{L \mathcal{Z}} {\rm Tr}[e^{-\beta H} H]$ ```Rslt.En```
* Magnetization $M = -\frac{\partial f}{\partial h}$ with $h = \sqrt{h_x^2 + h_y^2 + h_z^2}$ ```Rslt.M```
* Truncation error of tanTRG ```Rslt.TrunErr```
* Entanglement entropy of MPO ```Rslt.EE```
  
## Script and parameter settings ##
**Note: We have omitted the parameters that were mentioned earlier.**

### RunQSpinLib_tanTRG.m ###
* Add additional information to the filenames of the saved results. (Optional)
```matlab
% Para.saveInfo
```

* Set the many-body solver as tanTRG and start calculation.
```matlab
Para.ThDQ = 'Cm';
Para.ManyBodySolver = 'tanTRG';
Para.fileID = 1;
Para = ImportMBSolverPara(Para);

Rslt = GettanTRGRslt(Para);
```
Note: Please do not modify ```Para.ThDQ```.

### ImportMBSolverPara.m

The importer contains this example's executable settings. Read the
[tanTRG skill](../../skills/qspintn-tantrg/SKILL.md) and its
[parameter and schedule guide](../../skills/qspintn-tantrg/references/parameters.md)
for defaults, recommended starts, SETTN rank, SVD cutoffs and beta-step semantics.
Adjust the local `GetStepFunc` call there to change this example's schedule.

### GettanTRGCorr.m ###
Calculate the corretion function with the MPO. (Optional)

## RSVD-CBE tanTRG and disk environments

After the tanTRG importer, set `Para.TanTRGUpdateSites="cbe"` to use CBE, or
`Para.TanTRGEnvStorage='disk'` to offload environments. Choose a writable scratch
root for the machine. Parameter meanings, defaults and starting values live in
the [tanTRG parameter guide](../../skills/qspintn-tantrg/references/parameters.md)
and [shared CBE guide](../../skills/references/cbe.md). Environment storage and
full-result saving are separate; the guide explains the supported output.
