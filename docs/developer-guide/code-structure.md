# Code structure

This page gives a high-level map of the DGFoam source code. It is intended for new users and developers who want to understand where the main DG data structures, numerical operators, physical models, and solvers are located.

DGFoam follows an OpenFOAM-like layout. The main source code is stored under `src/`, while executable solvers and utilities are stored under `applications/`.

```text
DGFoam/
├── applications/
│   ├── solvers/
│   │   └── compressible/
│   │       └── DGCompressibleFoam/
│   └── utilities/
├── src/
│   ├── mesh/
│   ├── DGCoreFields/
│   ├── math/
│   ├── DGMethod/
│   └── thermophysicalModels/
├── etc/
├── docs/
└── thirdPartySources/
```

## 1. Main design idea

The code is organized around five layers:

1. **Mesh and geometry layer**: builds DG geometric cells, faces, reference cells, reference faces, basis data, and connectivity from the OpenFOAM `fvMesh`.
2. **Field layer**: stores DG degrees of freedom and Gauss-point values for scalar, vector, and tensor fields.
3. **Math layer**: provides basis functions, reference-coordinate transforms, Jacobians, DG algebra, and integration tools.
4. **DG method layer**: implements PDE terms, numerical fluxes, boundary fields, limiters, artificial diffusion, mass projection, and time discretization.
5. **Solver layer**: combines all lower-level modules to solve a specific equation system, for example the compressible Navier-Stokes-Fourier equations.

The typical data flow is:

```text
fvMesh
  ↓
dgGeomMesh
  ↓
dgField / dofField / GaussField
  ↓
Boundary update + auxiliary projection
  ↓
Convective, diffusive, source, and artificial-diffusion terms
  ↓
dgResidual
  ↓
dgTimeDiscretization
  ↓
Updated conservative fields
```

## 2. Applications

The `applications/` directory contains executable programs.

```text
applications/
├── solvers/
│   └── compressible/
│       └── DGCompressibleFoam/
└── utilities/
```

### `DGCompressibleFoam`

`DGCompressibleFoam` is the main compressible DG solver. It is a density-based solver for the compressible Navier-Stokes-Fourier equations. The conservative variables are:

\[
\rho, \quad \rho\mathbf{U}, \quad E
\]

The solver structure is split into a main `.C` file and several included `.H` files. This follows a common OpenFOAM style, where the main solver loop stays readable and setup/update steps are separated into small files.

Important files include:

```text
DGCompressibleFoam/
├── DGCompressibleFoam.C
├── createDGMesh.H
├── createDGFields.H
├── createPrimaryFields.H
├── createConservativeFields.H
├── readSolverSettings.H
├── calculateDeltaT.H
├── prepareStageFields.H
├── solveAuxiliaryEqn.H
├── advanceStage.H
├── resetState.H
├── synchConservative.H
├── synchPrimary.H
├── updateBC.H
├── stateResiduals/
└── derivedFunctionObjects/
```

The main execution pattern is:

1. Create the OpenFOAM time database and `fvMesh`.
2. Create `dgGeomMesh` on top of `fvMesh`.
3. Create conservative DG fields, primitive fields, and thermophysical models.
4. Read numerical settings from `dgSchemes`.
5. Select flux solvers and time-discretization schemes.
6. For each time step:
   - calculate the explicit time step,
   - loop over explicit stages,
   - prepare stage fields,
   - update boundary states,
   - solve auxiliary gradient equations for viscous terms,
   - assemble residuals,
   - advance conservative variables,
   - write fields.

## 3. Mesh

The `mesh/` library builds the DG geometric layer from an OpenFOAM mesh.

```text
src/mesh/
├── dgGeomMesh/
├── dgGeomCell/
├── dgGeomFace/
├── meshTools/
├── Make/
└── lnInclude/
```

### `dgGeomMesh`

`dgGeomMesh` is the central DG mesh wrapper. It stores DG geometric cells and faces constructed from the OpenFOAM `fvMesh`. It also manages shared reference-cell and reference-face data.

Main responsibilities:

- store a reference to the underlying `fvMesh`,
- read and store the DG polynomial order,
- create and store `dgGeomCell` objects,
- create and store `dgGeomFace` objects,
- manage reference cells for different cell types,
- manage reference face data,
- cache basis fields per cell,
- store boundary face indices,
- provide connectivity required by DG volume and surface integration,
- handle processor-patch face connectivity for parallel runs.

Important concept:

```text
OpenFOAM fvMesh
  ↓
dgGeomMesh
  ├── dgGeomCell list
  ├── dgGeomFace list
  ├── dgRefCell objects
  ├── dgRefFace object
  └── cached dgBasisField list
```

### `dgGeomCell`

`dgGeomCell` stores cell-level DG geometry. It connects one OpenFOAM cell to its DG reference-cell data and face data.

Typical responsibilities:

- identify the cell type,
- store cell ID,
- access owner-cell vertices and faces,
- map reference Gauss points to physical space,
- provide Jacobian-related geometric data,
- provide basis and integration-related geometry for cell-local operations.

### `dgGeomFace`

`dgGeomFace` stores face-level DG geometry. It connects an OpenFOAM face to the reference-face data and supports owner/neighbor-side face integration.

Typical responsibilities:

- store face ID,
- store reference-face mapping data,
- handle face Gauss points,
- handle face orientation and point ordering,
- support owner/neighbor Gauss-point connectivity,
- support internal and boundary face operations.

### `meshTools`

`meshTools` contains helper tools used by the DG mesh layer. These tools should stay small and focused. Geometry algorithms that are reused by several mesh classes should be placed here instead of being duplicated inside `dgGeomCell` or `dgGeomFace`.

## 4. DG Core Fields

`DGCoreFields` contains the main DG field containers.

```text
src/DGCoreFields/
├── fields/
│   ├── GaussFields/
│   ├── cellDof/
│   ├── dgBasisField/
│   ├── dgField/
│   └── dofField/
├── Make/
└── lnInclude/
```

## 5. Field hierarchy

The field layer separates three different ideas:

```text
dofField
  stores modal degrees of freedom

GaussField
  stores values reconstructed at cell and face Gauss points

dgField
  owns or references a full DG field over the whole mesh
```

### `dofField`

`dofField<Type>` stores the degrees of freedom of one DG variable across all cells.

This is used for primary unknowns such as conservative variables. For a polynomial order `p`, each cell has several local DoFs. The exact number depends on the cell type and basis definition.

Typical responsibilities:

- store cell-local DoF values,
- read and write DoF data,
- support fields with mixed cell types,
- support variable number of DoFs per cell,
- provide access to each cell's `cellDof`.

### `cellDof`

`cellDof<Type>` stores the DoFs for one cell.

Typical responsibilities:

- store the local DoF list,
- provide indexed access to each local mode,
- act as the cell-local storage unit used by `dofField`,
- provide data needed to reconstruct values at Gauss points.

### `GaussFields`

`GaussFields` store reconstructed values at quadrature points. This is the main data format used inside numerical operators.

The main idea is:

```text
DoFs
  ↓ reconstruction using basis functions
cell Gauss values + face Gauss values
  ↓ pointwise algebra and integration
DG residual
```

Typical field types include:

- `cellGaussField<Type>`: values at volume Gauss points,
- `faceGaussField<Type>`: values at face Gauss points,
- `boundaryGaussField<Type>`: values associated with boundary faces,
- `GaussField<Type>`: combined cell and face Gauss representation.

### `dgBasisField`

`dgBasisField` stores basis functions and basis gradients evaluated at Gauss points for one cell.

Typical responsibilities:

- store basis values at volume and face Gauss points,
- store basis gradients,
- provide data for interpolation from DoFs to Gauss values,
- provide data for volume and surface integration,
- avoid recalculating basis data repeatedly during time stepping.

### `dgField`

`dgField<Type>` is the main DG field container over the whole mesh.

It stores:

- the `dgGeomMesh` on which the field is defined,
- optional DoF storage through `dofField<Type>`,
- per-cell `GaussField<Type>` values,
- processor-boundary synchronization support for parallel runs,
- OpenFOAM I/O support through `regIOobject`.

A `dgField` can be used in two modes:

| Mode | Meaning | Example |
|---|---|---|
| With DoFs | The field is a primary or stored DG unknown. | `rho`, `rhoU`, `E` |
| Without DoFs | The field is an auxiliary Gauss-point field. | derived fluxes, gradients, temporary thermo fields |

This design allows the solver to keep conservative variables as modal DG fields while using Gauss-point fields for compact pointwise algebra.

## 6. Math

The `math/` library contains numerical tools used by the mesh, field, and DG method layers.

```text
src/math/
├── basisFunctions/
├── Jacobian/
├── dgCellDofMath/
├── dgExpr/
├── dgGaussFieldMath/
├── dgIntegralMath/
├── refCoordinateTransforms/
├── dgMath.H
└── lnInclude/
```

### `basisFunctions`

This module defines basis functions for supported cell and face types.

Typical responsibilities:

- evaluate modal basis functions,
- evaluate basis derivatives,
- support different reference element types,
- provide reusable basis evaluation routines for `dgBasisField` and geometry classes.

### `refCoordinateTransforms`

This module handles transformations between reference coordinates. It is especially useful for non-hex elements where the basis may be defined through transformations from simpler reference domains.

Typical responsibilities:

- convert between reference-cell coordinate systems,
- support prism, pyramid, tetrahedral, quadrilateral, and triangular mappings,
- keep reference-coordinate logic separated from the solver.

### `Jacobian`

The `Jacobian` module computes geometric transformation data between reference and physical cells.

Typical responsibilities:

- compute Jacobian matrices,
- compute determinant of Jacobian,
- support gradient transformation from reference space to physical space,
- provide geometric factors required by volume integration.

### `dgIntegralMath`

`dgIntegralMath` contains integration helper functions for DG residual assembly.

Typical operations:

- volume integration,
- surface integration,
- source-term integration,
- weighted summation over Gauss points.

This module is used directly by `dgResidual`, where volume, surface, and source contributions are combined into the final cell-local residual.

### `dgGaussFieldMath`

`dgGaussFieldMath` implements algebra on Gauss fields.

Typical responsibilities:

- pointwise addition, subtraction, multiplication, and division,
- tensor operations,
- operations between scalar, vector, and tensor Gauss fields,
- compact expression style for DG flux and source construction.

### `dgExpr`

`dgExpr` supports expression-style operations on DG and Gauss fields. This helps solver code look closer to mathematical notation.

For example, instead of writing long explicit loops over cells and Gauss points, the solver can build fluxes and thermodynamic quantities using field expressions.

### `dgCellDofMath`

`dgCellDofMath` provides math operations at the DoF level.

Typical responsibilities:

- operations on cell-local DoF data,
- conversion between DoF storage and reconstructed values,
- support for updates performed by time discretization.

### `dgMath.H`

`dgMath.H` acts as a convenience include for common DG math tools. Solver files can include this header when they need access to the standard DG math layer.

## 7. DG Method

`DGMethod` contains the numerical-method layer. This is where DG operators, flux solvers, limiters, boundary-condition processors, mass projection, artificial diffusion, and time integration are implemented.

```text
src/DGMethod/
├── artificialDiffusion/
│   └── dgArtificialDiffusionNonSmooth/
├── dgBoundaryFields/
├── dgFluxSolvers/
├── dgLimiters/
├── dgMassProjection/
│   └── dgMassProjection/
├── dgPDETerms/
├── dgTimeDiscretization/
├── Make/
└── lnInclude/
```

## 8. PDE term system

The PDE term system is located in:

```text
src/DGMethod/dgPDETerms/
├── auxEqnResidual/
├── dgConvectiveTerm/
├── dgDiffusiveTerm/
├── dgGradProjectionTerm/
├── dgPDETerm/
├── dgResidual/
└── dgSourceTerm/
```

### `dgPDETerm`

`dgPDETerm` is the base abstraction for a term in a DG equation.

A PDE term may provide:

- a cell flux field,
- a face numerical flux field,
- a source field,
- metadata needed by the residual assembler.

The purpose is to let different terms be assembled through one common residual mechanism.

### `dgConvectiveTerm`

`dgConvectiveTerm` handles the convective part of the equation.

Typical responsibilities:

- build physical convective fluxes at cell Gauss points,
- call the selected numerical flux solver at face Gauss points,
- store volume and face flux data,
- expose the flux data to `dgResidual`.

### `dgDiffusiveTerm`

`dgDiffusiveTerm` handles the diffusive part of the equation.

Typical responsibilities:

- build viscous stress fluxes,
- build Fourier heat-conduction fluxes,
- use projected gradients from auxiliary equations,
- store cell and face diffusive fluxes,
- expose flux data to `dgResidual`.

### `dgSourceTerm`

`dgSourceTerm` stores volume source terms.

Typical responsibilities:

- store source values at cell Gauss points,
- expose source data to `dgResidual`,
- keep source integration separate from divergence-flux integration.

### `dgGradProjectionTerm` and `auxEqnResidual`

These modules support auxiliary gradient equations used by LDG-type formulations.

Typical responsibilities:

- project gradients of conservative or primitive variables,
- build auxiliary residuals,
- provide gradient fields needed by diffusive terms,
- support viscous and thermal flux construction.

### `dgResidual`

`dgResidual` assembles the cell-local residual from registered PDE terms.

For flux terms, the residual contribution has the form:

\[
R_i^F = \int_K \nabla \phi_i \cdot F\,dV
      - \int_{\partial K} \phi_i F_n^*\,dS
\]

For source terms:

\[
R_i^S = \int_K \phi_i S\,dV
\]

The final residual is:

\[
R_i = R_i^F + R_i^S
\]

Important design detail:

`dgResidual` stores non-owning pointers to PDE terms. Therefore, all PDE terms passed to `dgResidual::addTerm()` must remain alive until `calcResidual()` finishes.

## 9. Flux solvers

Flux solvers are located in:

```text
src/DGMethod/dgFluxSolvers/
├── convectiveFluxSolver/
├── diffusiveFluxSolver/
└── dgFluxSolver/
```

### `dgFluxSolver`

This is the common flux-solver layer. It provides the interface and manager logic used to select numerical fluxes from dictionaries.

### `convectiveFluxSolver`

This module contains numerical fluxes for convective terms.

Typical examples may include Riemann-type fluxes such as central, Lax-Friedrichs, HLL-type, or other compressible-flow fluxes, depending on the implemented classes in the current branch.

### `diffusiveFluxSolver`

This module contains numerical fluxes for diffusive terms.

In the current solver design, diffusive fluxes are connected to auxiliary gradient projection and central diffusive operators.

## 10. Boundary fields

Boundary-condition logic is located in:

```text
src/DGMethod/dgBoundaryFields/
├── dgBoundaryHelper/
├── dgCompressibleBoundaryFields/
├── dgGeneralBoundaryFields/
└── dgProcessorBoundaryFields/
```

### `dgGeneralBoundaryFields`

This module contains general DG boundary-field infrastructure.

Typical responsibilities:

- provide base classes for boundary-condition processors,
- read boundary settings from dictionaries,
- update plus-side face values on boundary faces,
- provide runtime selection for boundary types.

### `dgCompressibleBoundaryFields`

This module contains boundary conditions for compressible-flow fields.

Typical responsibilities:

- update boundary states for `rho`, `U`, `p`, `T`, `rhoU`, and `E`,
- provide compressible-specific inlet, outlet, wall, or far-field logic,
- connect primitive and conservative boundary states.

### `dgProcessorBoundaryFields`

This module handles processor-patch synchronization for parallel runs.

Typical responsibilities:

- exchange neighbour DoFs across processor boundaries,
- update processor face plus-side data,
- provide a consistent interface state to DG operators in parallel simulations.

### `dgBoundaryHelper`

This module contains helper functions used by boundary-condition implementations.

Boundary-condition classes should use this module for repeated utility operations instead of duplicating code.

## 11. Limiters

Limiter-related code is located in:

```text
src/DGMethod/dgLimiters/
├── basic/
├── dgLimiter/
├── dgLimiterManager/
└── troubleCellDetectors/
```

### `dgLimiter`

This is the base limiter layer. It defines the common interface for limiter implementations.

### `dgLimiterManager`

This module selects and applies limiters based on dictionary settings.

### `troubleCellDetectors`

Troubled-cell detectors identify cells where high-order modes may need limiting or stabilization.

Typical responsibilities:

- inspect local solution behavior,
- detect non-smooth regions,
- mark cells for limiting,
- support shock-capturing workflows.

### `basic`

This directory contains basic limiter implementations or shared limiter utilities.

## 12. Artificial diffusion

Artificial diffusion is located in:

```text
src/DGMethod/artificialDiffusion/
└── dgArtificialDiffusionNonSmooth/
```

This module is used to add stabilization in non-smooth regions, such as shocks or strong discontinuities.

Typical responsibilities:

- detect non-smooth solution regions,
- compute artificial-diffusion coefficients,
- build artificial diffusive fluxes or residual contributions,
- help stabilize high-order DG simulations.

## 13. Mass projection

Mass projection is located in:

```text
src/DGMethod/dgMassProjection/
└── dgMassProjection/
```

This module solves projection operations involving the DG mass matrix.

Typical responsibilities:

- project Gauss-point quantities back to DoFs,
- solve local mass-matrix systems,
- support auxiliary equations,
- support gradient projection used by viscous terms.

## 14. Time discretization

Time discretization is located in:

```text
src/DGMethod/dgTimeDiscretization/
├── dgTimeDiscretization/
├── dgTimeScheme/
└── dgTimeSchemes/
```

### `dgTimeDiscretization`

This is the stage manager used by solvers.

Typical responsibilities:

- manage explicit stage loops,
- register conservative fields,
- store residuals,
- advance fields using the selected time scheme,
- reset stage data at the end of each physical time step,
- print residual information.

### `dgTimeScheme`

This is the base class for time-integration schemes.

### `dgTimeSchemes`

This directory contains concrete time schemes such as Euler or Runge-Kutta variants, depending on the implemented classes in the current branch.

## 15. Thermophysical Models

The `thermophysicalModels/` library contains thermodynamic, equation-of-state, transport, and conservative-variable models.

```text
src/thermophysicalModels/
├── basic/
├── energyModels/
│   └── sensibleInternalEnergy/
├── equationOfState/
├── thermoConservativeType/
│   └── rhoBasedConservative/
├── thermoModels/
│   └── constantCp/
├── transportModels/
├── Make/
└── lnInclude/
```

### `basic`

This directory contains base thermophysical classes and shared infrastructure.

### `equationOfState`

This module contains equation-of-state models.

Typical responsibilities:

- compute pressure, density, or temperature relations,
- provide gas-model information to the solver,
- connect primitive and conservative states.

### `thermoModels/constantCp`

This module contains the constant-\(C_p\) thermodynamic model.

Typical responsibilities:

- compute internal energy,
- compute sensible enthalpy or related quantities,
- provide temperature-dependent or constant-property thermodynamic closure.

### `energyModels/sensibleInternalEnergy`

This module defines the energy variable interpretation based on sensible internal energy.

### `transportModels`

This module contains transport-property models.

Typical responsibilities:

- compute viscosity,
- compute thermal conductivity,
- provide transport coefficients used by viscous stress and heat flux.

### `thermoConservativeType/rhoBasedConservative`

This module defines how conservative variables are converted to primitive and thermodynamic variables.

For the density-based compressible solver, this is the bridge between:

```text
conservative state: rho, rhoU, E
  ↓
primitive state: rho, U, p, T
  ↓
thermo/transport properties: e, h, mu, kappa, etc.
```

## 16. Build system

DGFoam follows the OpenFOAM `wmake` style.

Important files:

```text
Allwmake
Allwclean
src/Allwmake
src/Allwclean
applications/Allwmake
applications/Allwclean
src/*/Make/files
src/*/Make/options
applications/solvers/*/*/Make/files
applications/solvers/*/*/Make/options
```

The top-level build process is:

```bash
./Allwmake
```

The top-level clean process is:

```bash
./Allwclean
```

Each library or solver has its own `Make/files` and `Make/options` files. These define:

- source files to compile,
- target library or executable name,
- include paths,
- linked OpenFOAM and DGFoam libraries.

## 17. Recommended reading order for developers

A new developer should not start from every file at once. A practical reading order is:

### Step 1: Read the solver loop

Start with:

```text
applications/solvers/compressible/DGCompressibleFoam/DGCompressibleFoam.C
```

Focus on the high-level execution order:

```text
create mesh → create DG fields → read schemes → time loop → stage loop → residual → update
```

### Step 2: Read the mesh layer

Then read:

```text
src/mesh/dgGeomMesh/
src/mesh/dgGeomCell/
src/mesh/dgGeomFace/
```

Focus on how `fvMesh` is converted into DG geometry.

### Step 3: Read field storage

Then read:

```text
src/DGCoreFields/fields/dgField/
src/DGCoreFields/fields/dofField/
src/DGCoreFields/fields/cellDof/
src/DGCoreFields/fields/GaussFields/
src/DGCoreFields/fields/dgBasisField/
```

Focus on the relation between DoFs and Gauss-point values.

### Step 4: Read basis and integration tools

Then read:

```text
src/math/basisFunctions/
src/math/dgIntegralMath/
src/math/dgGaussFieldMath/
src/math/refCoordinateTransforms/
src/math/Jacobian/
```

Focus on how basis functions, gradients, and integrals are evaluated.

### Step 5: Read PDE terms and residual assembly

Then read:

```text
src/DGMethod/dgPDETerms/dgPDETerm/
src/DGMethod/dgPDETerms/dgConvectiveTerm/
src/DGMethod/dgPDETerms/dgDiffusiveTerm/
src/DGMethod/dgPDETerms/dgSourceTerm/
src/DGMethod/dgPDETerms/dgResidual/
```

Focus on how each term provides flux or source data to `dgResidual`.

### Step 6: Read flux solvers and boundary fields

Then read:

```text
src/DGMethod/dgFluxSolvers/
src/DGMethod/dgBoundaryFields/
```

Focus on how face states are constructed and how numerical fluxes are selected.

### Step 7: Read time integration

Finally read:

```text
src/DGMethod/dgTimeDiscretization/
```

Focus on how residuals are used to update conservative DoFs.

## 18. Summary

DGFoam is structured as a layered DG solver framework:

```text
OpenFOAM mesh and runtime
  ↓
DG geometry and basis cache
  ↓
DoF and Gauss-point field storage
  ↓
Math and integration tools
  ↓
PDE terms, flux solvers, boundary fields, limiters
  ↓
Time-discretization manager
  ↓
Application solver
```

For most developers, the most important files to understand first are:

```text
applications/solvers/compressible/DGCompressibleFoam/DGCompressibleFoam.C
src/mesh/dgGeomMesh/
src/DGCoreFields/fields/dgField/
src/DGCoreFields/fields/GaussFields/
src/math/dgIntegralMath/
src/DGMethod/dgPDETerms/dgResidual/
src/DGMethod/dgPDETerms/dgConvectiveTerm/
src/DGMethod/dgPDETerms/dgDiffusiveTerm/
src/DGMethod/dgTimeDiscretization/
```

These files show the core solver path from mesh, fields, basis functions, fluxes, residual assembly, and time advancement.
