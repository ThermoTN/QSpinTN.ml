# iLTRG forward interface

`[result,state] = iLTRGForward(request,options)` computes infinite-chain
spin-1/2 thermodynamics for nearest and uniform next-nearest interactions.

- [iLTRG skill](../../skills/qspintn-iltrg/SKILL.md): model applicability, units, fitting and convergence guidance.
- [Parameters and API guide](../../skills/qspintn-iltrg/references/parameters.md): fields, defaults, starting values, MATLAB examples, results and checkpoint options.
- [interface.json](interface.json): machine-readable numerical API declaration.

Parameter documentation is maintained in `skills/`; the executable API and its
schema remain in this directory. Add this directory to MATLAB's path and call
`iLTRGForward.m`; its explicit numerical profile restores the caller's path.
