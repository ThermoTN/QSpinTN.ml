# DMRG

`GetDMRGRslt(Para)` builds the MPO and solves for a ground-state MPS with
one-site, two-site, RSVD-CBE or automatic two-site-to-one-site sweeps.

- [DMRG skill](../../skills/qspintn-dmrg/SKILL.md): workflow and applicability.
- [Parameters and solver contract](../../skills/qspintn-dmrg/references/parameters.md): meanings, defaults, starting values, MPS input, convergence, storage and outputs.
- [Shared CBE guide](../../skills/references/cbe.md): RSVD controls and expansion dimensions.
- [Spin-chain example](../../Example/Example_SpinChain_3_DMRG/README.md): model setup and runnable entry point.

Parameter documentation is maintained in `skills/`; this directory contains the
numerical implementation. Start with `GetDMRGRslt.m` and `DMRGMain.m`.
