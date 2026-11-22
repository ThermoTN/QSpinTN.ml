# tanTRG

`GettanTRGRslt(Para)` builds the Hamiltonian and SETTN initial thermal MPO,
then calls `tanTRGMain(Para,H,rho,Op)` for imaginary-time evolution.

- [tanTRG skill](../../skills/qspintn-tantrg/SKILL.md): workflow and applicability.
- [Parameters and solver contract](../../skills/qspintn-tantrg/references/parameters.md): meanings, defaults, starting values, schedule, initialization, storage and outputs.
- [Shared CBE guide](../../skills/references/cbe.md): RSVD controls and expansion dimensions.
- [Spin-chain example](../../Example/Example_SpinChain_2_tanTRG/README.md) and [triangular-lattice example](../../Example/Example_TriARX_1_tanTRG/README.md): model setup and runnable entry points.

Parameter documentation is maintained in `skills/`. `TanTRGSweep.m` is the
single-bidirectional-sweep entry point for fixed-input comparisons.
