# CPU application equation adapter

Only `dgCompressibleEquations.H/.C` remains here. It binds the application's
mathematical definitions to the shared workflow in
`src/DGCore/compressible/solver/`.

Edit the existing `../stateResiduals/assemble*EqnResiduals.H` files to change
NSF equations, or `../solveAuxiliaryEqn.H` to change auxiliary assembly. These
files have not been relocated or rewritten. The adapter supplies
`updateGradients()` and `assembleResiduals()`; default BC/primitive hooks come
from `dgCompressibleEquationHooks` and can be specialized by another solver.

Manager ownership, stage ordering, CFL, synchronization, reporting,
convergence and output policy belong to DGCore. Host field creation and the
`-dgPostProcess` path keep the existing `createDGFields.H` setup.
