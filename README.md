# QSpinTN.ml (v0.0)
## Introduction ##
QSpinTN.ml is a package for the many-body simulations of the spin system (both ground state and finite-temperature) and an advanced tool for thermal data analysis of magnetic quantum materials.

## Quantum Many-Body Sovlers ##
* Exact diagonalization (ED, as a high-*T* solver);
* Density matrix renormalization group (DMRG, as a ground state solver for quasi-1D and 2D magnets);
* Linearized tensor renormalization group (iLTRG, as a low-*T* solver for 1D spin chain materials, etc);
* Exponential tensor renormalization group (XTRG, as a low-*T* solver for quasi-1D and 2D magnets, etc).
* Tangent space tensor renormalization group (tanTRG, as a low-*T* solver for quasi-1D and 2D magnets, etc).

## Try Your First QSpinTN.ml Program ##
Here we provide some examples in **Example/**. Feel free to give it a try!

## Agent Method Guidance ##

The `dev` branch introduces [versioned method skills](skills/README.md) for external research agents and users preparing calculations. The skills document the entry points, inputs, outputs, physical assumptions, dependencies, and known limitations of the accompanying QSpinTN revision. The original skill extraction did not change numerical solvers; subsequent numerical updates are documented with their interfaces below.

| Guidance | Contents |
| --- | --- |
| [Method selection](skills/qspintn-method-selection/SKILL.md) | Choosing a many-body method and checking its applicability |
| [Bayesian optimization](skills/qspintn-bayesian-optimization/SKILL.md) | Choosing acquisition functions, exploration/refinement settings, log10-loss proposals and compatible continuation |
| [Model building](skills/qspintn-model-building/SKILL.md) | Constructing interactions, checking conventions and validating new finite Hamiltonians |
| [Automata MPO construction](skills/qspintn-automata-mpo/SKILL.md) | Turning local operator strings into a finite MPO, including fermionic Jordan–Wigner strings and the Hubbard model |
| [ED](skills/qspintn-ed/SKILL.md) | Finite-system thermal calculations and small-system benchmarks |
| [iLTRG](skills/qspintn-iltrg/SKILL.md) | Infinite-chain thermal calculations and current interface limitations |
| [XTRG](skills/qspintn-xtrg/SKILL.md) / [tanTRG](skills/qspintn-tantrg/SKILL.md) | Thermal tensor-network inputs, outputs, and convergence checks |
| [DMRG](skills/qspintn-dmrg/SKILL.md) | One/two-site, RSVD-CBE and hybrid ground states, memory/disk environments, MPS preparation |
| [Dynamics](skills/qspintn-dynamics/SKILL.md) | Ground-state real-time TDVP correlations and saving hooks |
| [Units](skills/qspintn-units/SKILL.md) | Cm, χ and M–H conversions; SI/CGS, μB/spin versus μB/mol, field units and molar/mass normalization |

Start with method selection and units, then read the relevant solver skill; use model building when introducing new interactions and Bayesian optimization when planning or revising a fit. Agents can discover the skills through [skills/manifest.json](skills/manifest.json), which also identifies the [machine-readable thermal-unit contract](skills/contracts/thermal_units.json). The physical thermal susceptibility described by this contract is finite-field M/H in **cm³/mol (SI)** per mole of magnetic spins; its numerical value is divided by **4π** to obtain CGS cm³/mol. Direct natural-unit solver outputs require their own conversion.

The Bayesian optimization guide distinguishes stronger exploration from refinement, explains how `ExplorationRatio` and acquisition functions affect that choice, and offers log10 total loss plus refinement for promising or stalled fits. It provides alternatives for an agent to assess, not a guarantee of better fits or permission to change a reviewed objective. Native MATLAB continuation and a consumer's implemented history/checkpoint rules are documented separately.

The units skill also explains heat-capacity J/mJ conversion and magnetization curves in μB/spin, literal μB/mol, emu/mol and A·m²/mol, with field conversion between T and Oe and worked normalization examples. It distinguishes package output definitions from a consumer's defaults for experimental data. This documentation does not alter the thermal-unit contract or introduce a high-level M–H fitting interface.

[autoQMagen](https://github.com/YuanGao-qs/autoQMagen) uses this interface to combine QSpinTN method knowledge with its own fitting and execution rules, and saves the selected skills with each research run. Publishing a skill does not itself add an executable solver adapter to a downstream agent. Consumers remain responsible for supported tools, resource limits, data handling, and numerical validation.

When an algorithm interface or physical convention changes, update its skill and any affected contract in the same revision. Consumers should record the package commit and content hashes; see the [interface and maintenance guide](skills/README.md). This skill extraction and documentation were developed with GPT assistance.

Parameter meanings, defaults and recommended starting values are maintained in
[`skills/`](skills/README.md#documentation-layout-and-parameter-lookup), with
method-specific references and a single [shared CBE guide](skills/references/cbe.md).
Solver README files serve as navigation; runnable settings remain in the examples.

## Reusable iLTRG forward calculation ##

The [iLTRG numerical API](skills/qspintn-iltrg/SKILL.md) accepts explicit AB/BA
spin interactions and optional uniform next-nearest-neighbor `terms_nnn` for
spin-1/2 J1–J2 chains, including real anisotropic and directed DM terms. The
range-two path groups two physical spins while retaining per-physical-spin
normalization and the same physical temperature convention. It returns thermal arrays, physical-unit outputs, diagnostics
and resumable tensor states. `iLTRGForward` and the natural-unit interfaces share
one evolution/observable implementation. Numerical methods, conversion constants
and physical tests belong to QSpinTN; consuming agents such as autoQMagen own
process scheduling, CPU allocation, workspaces and reports. The API contract is
[versioned separately](ManyBodySolver/iLTRG/interface.json) from the unchanged
native thermal-unit contract. The new CGS susceptibility output is explicitly
named `Chi_emu_per_mol_Oe`; it is not a relabeling of native SI-cm³/mol values.
Nearest-neighbor calls remain available through the same `forward.v1` API.
The new package capability does not automatically expand a consumer's fitting
adapter; in particular, autoQMagen needs a separate range-two integration.

## Maintainer ##
* Yuan Gao, Beihang University\
  e-mail: yuangao@buaa.edu.cn
* Wei Li, ITP-CAS\
  e-mail: w.li@itp.ac.cn

## Join us ##
Please [join our Slack community](https://join.slack.com/t/qspintnml/shared_invite/zt-39u4w04ip-nJ5uzRFE5LxgqY9RIsgSOw) and say hello. 

## Acknowledgement ##
* Sizhuo Yu, CentraleSupélec
* Bin-Bin Chen, Beihang University
* Qiaoyi Li, ITP-CAS
* Dai-Wei Qu, UCAS
* Han Li, Beijing Jiaotong University
* Enze Lv, ITP-CAS
## Reference ##

```bib
@article{QMagen2021,
   title = {Learning the Effective Spin {H}amiltonian of a Quantum Magnet},
   author = {Sizhuo Yu and Yuan Gao and Bin-Bin Chen and Wei Li},
   publisher = {Chin. Phys. Lett.},
   year = {2021},
   journal = {Chin. Phys. Lett.},
   volume = {38}, 
   number = {9},
   eid = {097502},
   pages = {097502},
   url = {http://cpl.iphy.ac.cn/EN/abstract/article_115992.shtml},
   doi = {10.1088/0256-307X/38/9/097502}
}   
```
```bib
@article{LTRG2011,
  title = {Linearized Tensor Renormalization Group Algorithm for the Calculation of Thermodynamic Properties of Quantum Lattice Models},
  author = {Li, W. and Ran, S.-J. and Gong, S.-S. and Zhao, Y. and Xi, B. and Ye, F. and Su, G.},
  journal = {Phys. Rev. Lett.},
  volume = {106},
  issue = {12},
  pages = {127202},
  numpages = {4},
  year = {2011},
  month = {Mar},
  publisher = {American Physical Society},
  doi = {10.1103/PhysRevLett.106.127202},
  url = {https://link.aps.org/doi/10.1103/PhysRevLett.106.127202}
}
```
```bib
@article{BilayerLTRG2017,
	Author = {Dong, Y.-L. and Chen, L. and Liu, Y.-J. and Li, W.},
	Doi = {10.1103/PhysRevB.95.144428},
	Issue = {14},
	Journal = {Phys. Rev. B},
	Month = {Apr},
	Numpages = {10},
	Pages = {144428},
	Publisher = {American Physical Society},
	Title = {Bilayer linearized tensor renormalization group approach for thermal tensor networks},
	Url = {https://link.aps.org/doi/10.1103/PhysRevB.95.144428},
	Volume = {95},
	Year = {2017},
	Bdsk-Url-1 = {https://link.aps.org/doi/10.1103/PhysRevB.95.144428},
	Bdsk-Url-2 = {http://dx.doi.org/10.1103/PhysRevB.95.144428}
}
```
```bib
@article{SETTN2017,
	Author = {Chen, B.-B. and Liu, Y.-J. and Chen, Z. and Li, W.},
	Doi = {10.1103/PhysRevB.95.161104},
	Issue = {16},
	Journal = {Phys. Rev. B},
	Month = {Apr},
	Numpages = {5},
	Pages = {161104(R)},
	Publisher = {American Physical Society},
	Title = {Series-expansion thermal tensor network approach for quantum lattice models},
	Url = {https://link.aps.org/doi/10.1103/PhysRevB.95.161104},
	Volume = {95},
	Year = {2017},
	Bdsk-Url-1 = {https://link.aps.org/doi/10.1103/PhysRevB.95.161104},
	Bdsk-Url-2 = {http://dx.doi.org/10.1103/PhysRevB.95.161104}
}
```
```bib
@Article{XTRG2018,
  title = {Exponential Thermal Tensor Network Approach for Quantum Lattice Models},
  author = {Chen, B.-B. and Chen, L. and Chen, Z. and Li, W. and Weichselbaum, A.},
  journal = {Phys. Rev. X},
  volume = {8},
  issue = {3},
  pages = {031082},
  numpages = {29},
  year = {2018},
  publisher = {American Physical Society},
  doi = {10.1103/PhysRevX.8.031082},
  url = {https://link.aps.org/doi/10.1103/PhysRevX.8.031082}
}
```
```bib
@article{XTRG2019,
  title = {Thermal tensor renormalization group simulations of square-lattice quantum spin models},
  author = {Li, H. and Chen, B.-B. and Chen, Z. and von Delft, J. and Weichselbaum, A. and Li, W.},
  journal = {Phys. Rev. B},
  volume = {100},
  issue = {4},
  pages = {045110},
  numpages = {17},
  year = {2019},
  publisher = {American Physical Society},
  doi = {10.1103/PhysRevB.100.045110},
  url = {https://link.aps.org/doi/10.1103/PhysRevB.100.045110}
}
```
```bib
@article{tanTRG2023,
  title = {Tangent Space Approach for Thermal Tensor Network Simulations of the 2D {H}ubbard Model},
  author = {Li, Qiaoyi and Gao, Yuan and He, Yuan-Yao and Qi, Yang and Chen, Bin-Bin and Li, Wei},
  journal = {Phys. Rev. Lett.},
  volume = {130},
  issue = {22},
  pages = {226502},
  numpages = {8},
  year = {2023},
  month = {Jun},
  publisher = {American Physical Society},
  doi = {10.1103/PhysRevLett.130.226502},
  url = {https://link.aps.org/doi/10.1103/PhysRevLett.130.226502}
}
```
```bib
@article{TDVP2011,
  title = {Time-Dependent Variational Principle for Quantum Lattices},
  author = {Haegeman, Jutho and Cirac, J. Ignacio and Osborne, Tobias J. and Pi\ifmmode \check{z}\else \v{z}\fi{}orn, Iztok and Verschelde, Henri and Verstraete, Frank},
  journal = {Phys. Rev. Lett.},
  volume = {107},
  issue = {7},
  pages = {070601},
  numpages = {5},
  year = {2011},
  month = {Aug},
  publisher = {American Physical Society},
  doi = {10.1103/PhysRevLett.107.070601},
  url = {https://link.aps.org/doi/10.1103/PhysRevLett.107.070601}
}
```
```bib
@article{TDVP2016,
  title = {Unifying Time Evolution and Optimization with Matrix Product States},
  author = {Haegeman, Jutho and Lubich, Christian and Oseledets, Ivan and Vandereycken, Bart and Verstraete, Frank},
  journal = {Phys. Rev. B},
  volume = {94},
  issue = {16},
  pages = {165116},
  numpages = {10},
  year = {2016},
  month = {Oct},
  publisher = {American Physical Society},
  doi = {10.1103/PhysRevB.94.165116},
  url = {https://link.aps.org/doi/10.1103/PhysRevB.94.165116}
}
```
```bib
@article{DMRG1992,
  title = {Density matrix formulation for quantum renormalization groups},
  author = {White, Steven R.},
  journal = {Phys. Rev. Lett.},
  volume = {69},
  issue = {19},
  pages = {2863--2866},
  numpages = {0},
  year = {1992},
  month = {Nov},
  publisher = {American Physical Society},
  doi = {10.1103/PhysRevLett.69.2863},
  url = {https://link.aps.org/doi/10.1103/PhysRevLett.69.2863}
}
```

### RSVD-CBE and thermal environment storage

[DMRG](skills/qspintn-dmrg/SKILL.md) accepts `DMRGUpdateSites="cbe"`;
[tanTRG](skills/qspintn-tantrg/SKILL.md) defaults to `TanTRGUpdateSites="cbe"` and supports
`TanTRGEnvStorage='disk'` (also for fixed one/two-site modes). Updated example
importers expose the [RSVD controls](skills/references/cbe.md).
`MCrit` caps retained states; `CBEExpansionCap` optionally caps temporary expansion.
