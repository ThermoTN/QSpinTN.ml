# Examples #
Here we provide some examples to demonstrate **QSpinTN.ml**.

For beginners, please study the examples in the following order.

## Examples of 1D spin chain ##
**Basic function of QSpinLib**
* Example_SpinChain_1_ED
* Example_SpinChain_2_tanTRG
* Example_SpinChain_3_DMRG
* Example_SpinChain_4_tdvp
* Example_SpinChain_5_XTRG (optional)
* Example_SpinChain_6_iLTRG (optional)
* Example_XYChain (Application on 1D XY model with $L=50$) 
* Example_HeisenbergChain (Ground state spin dynamical structure for 1D Heisenberg Chain) 

## Examples of triangular lattice spin model ##
* Example_TriARX_1_tanTRG
* Example_TriARX_2_tdvp

## Constructing two-dimensional Hamiltonians

Run any script below in MATLAB. Each leaves the model parameters in `Para` and its zero-field Hamiltonian MPO in `Hmpo`. The hexagon and square plaquette also return a small dense matrix in the script workspace.

| Model | Construction script |
| --- | --- |
| Honeycomb Kitaev–Heisenberg with independent bond couplings | [BuildKitaevHei.m](Example_2D_ModelBuilding/BuildKitaevHei.m) |
| Shastry–Sutherland on a 4×4 torus, including its periodic dimer list | [BuildShastrySutherland.m](Example_2D_ModelBuilding/BuildShastrySutherland.m) |
| Heisenberg exchange and bond-dependent DM vectors on a directed square | [BuildSquareDM.m](Example_2D_ModelBuilding/BuildSquareDM.m) |

## Spinful Hubbard model

From `Example/Example_Hubbard`, run `Hmpo = BuildHubbardMPO();` for a four-site open chain. To close the ring, use `Hmpo = BuildHubbardMPO(4,[1 2; 2 3; 3 4; 4 1],1,4);`. The arguments are the site count, directed bonds, hopping t and on-site repulsion U. Each site has four occupation states. [MATLAB example](Example_Hubbard/BuildHubbardMPO.m) · [Automata MPO skill](../skills/qspintn-automata-mpo/SKILL.md)

## Example of 1D spin chain with Dzyaloshinskii-Moriya Interaction (optional) ##
**Learning how to construch the Hamiltonian**
* Example_DMChain_1

## Maintainer ##
Yuan Gao, BUAA \
e-mail: yuangao@buaa.edu.cn

Please feel free to contract me if you have any comment/question on these examples.
