# Code Structure

DGFoam extends OpenFOAM with DG geometry, modal fields, quadrature operators,
and compressible-flow equations. CPU implementations live in `src/`; CUDA
implementations and CPU/GPU bridges live in `gSrc/`. Executable applications
select the equations and connect them to the shared numerical workflow.

## 1. Repository map

```text
DGFoam/
├── src/
│   ├── DGCore/
│   │   ├── DGFoam/idRegistry/
│   │   ├── generalHeaders/
│   │   └── compressible/
│   │       ├── solver/
│   │       ├── generalheaders/
│   │       ├── NSFEqns/
│   │       └── artificialDiffusion/
│   ├── DGCoreFields/
│   ├── DGMethod/
│   ├── math/
│   ├── mesh/
│   └── thermophysicalModels/
├── gSrc/
│   ├── DGCore/
│   ├── DGMethod/
│   ├── gpuConfig/
│   ├── gpuInterface/
│   └── thermophysicalModels/
├── applications/
│   ├── solvers/compressible/
│   └── utilities/
├── etc/
├── tutorials/
├── testCUDA/
├── docs/
├── cmake/
├── CMakeLists.txt
├── AllwmakeCPU
├── AllmakeGPU
└── AllmakeAll
```

Directory names are case-sensitive: `generalHeaders` and the compressible
`generalheaders` directory have different spellings.

## 2. Applications and shared solver workflow

The base applications are `DGCompressibleFoam` and `gDGCompressibleFoam`.
They advance density `rho`, momentum `rhoU`, and total energy per volume `E`.
Their main files create fields/models and connect three responsibilities:

| Responsibility | CPU | GPU |
|---|---|---|
| Numerical infrastructure and state | `dgCompressibleSystem` | `gpuCompressibleInterface` |
| Stage updates and CFL | `dgCompressibleStage` | `gpuCompressibleStage` |
| Time loop, reporting, convergence and output | `dgCompressibleRunControl` | `gpuCompressibleRunControl` |
| Application equations | `solver/dgCompressibleEquations` | `solver/gpuCompressibleEquations` |

Shared classes are in `src/DGCore/compressible/solver/` and
`gSrc/DGCore/compressible/solver/`. They do not depend on a concrete application
equation adapter. The CPU stage templates call concrete equation hooks without
virtual dispatch in cell loops.

Equation definitions remain in the applications:

| Application | Mathematical definitions |
|---|---|
| `DGCompressibleFoam` | `solveAuxiliaryEqn.H`, `stateResiduals/assemble*EqnResiduals.H` |
| `gDGCompressibleFoam` | `AuxiliaryEqns/solveAuxiliaryEquations.cu`, `NSFEqns/assemble*.cu` |

The scalar extensions `DGCompressibleScalarTransportFoam` and
`gDGCompressibleScalarTransportFoam` add `rhos = rho*s`. They currently retain
an include-based main workflow with their additional primitive/gradient
updates. Their field registration and equation ordering must be preserved;
they have not automatically migrated to the base solvers' wrapper classes.

See [Solver Structure](solver-structure.md),
[the GPU solver guide](../developer-guide-gpu/gDGCompressibleFoam-explanation.md),
and [Add a New Solver](add-new-solver.md).

## 3. CPU modules

| Directory | Responsibility |
|---|---|
| `src/mesh/` | Wrap `fvMesh` with reference cells/faces, quadrature, geometry, orientation and DG connectivity |
| `src/DGCoreFields/fields/` | `cellDof`, `dofField`, `dgField`, `GaussField`, cell/face Gauss storage and basis fields |
| `src/math/` | Basis functions, mappings, DG expressions, field algebra and integral helpers |
| `src/DGMethod/dgPDETerms/` | Convective, diffusive, source and auxiliary residual operators |
| `src/DGMethod/dgFluxSolvers/` | Numerical interface fluxes and their runtime selection |
| `src/DGMethod/dgBoundaryFields/` | Physical boundary models and processor-boundary communication |
| `src/DGMethod/dgTimeDiscretization/` | Explicit schemes, local time stepping, residual monitoring and performance reports |
| `src/DGMethod/dgMassProjection/` | Local inverse-mass projection for auxiliary gradients |
| `src/DGMethod/artificialDiffusion/` | NonSmooth and Physical shock-capturing models |
| `src/DGMethod/dgLimiters/` | Limiters and troubled-cell detectors |
| `src/thermophysicalModels/` | Conservative reconstruction, EOS, caloric, transport and energy models |
| `src/DGCore/DGFoam/idRegistry/` | Shared model-family identities, CPU registration and compiled GPU capability tables |
| `src/DGCore/compressible/` | State contexts, reusable setup/state helpers and shared CPU solver workflow |

`DGCore` is not a single standalone solver library. For example, the executable
lists the shared system/run-control `.C` files in its own `Make/files`.
`src/math/` supplies include utilities rather than a separate `libDGMath` target.

## 4. Fields and compact cell storage

The conservative DoFs are the authoritative time-dependent state. Gauss values
are evaluations used by fluxes, boundaries and material models. Primitive
fields and gradients are derived data, not independent RK unknowns.

`dgField` supports DoF-backed fields, Gauss-only fields, and DoF-backed fields
without persistent Gauss storage in most cells. The current NSF setup keeps
`SRho` Gauss values, while `SRhoU` and `SE` are reconstructed when consumed.
CPU processor-adjacent cells retain communication storage. Use
`field.gaussField(cellI)` with a live temporary handle when storage is optional.

Basis derivatives are also compact: CPU `dgBasisField` transforms shared
reference derivatives using inverse-transpose Jacobians at volume points.
GPU mesh views expose shared `refGradBasis` and per-point `invJT`, rather than
a full physical-gradient table for every cell and basis function.

See [Field Classes](field-classes.md) and [Mesh Classes](mesh-classes.md).

## 5. GPU layers

| Directory | Responsibility |
|---|---|
| `gSrc/gpuInterface/` | Own flattened device buffers, upload/download data, validate configuration and expose non-owning views |
| `gSrc/gpuInterface/common/` | Device mesh, field and configuration descriptors |
| `gSrc/gpuInterface/policy/` | Cell-centric, face-centric and hybrid execution policies |
| `gSrc/DGCore/fields/` | Pointwise scalar/vector/tensor field views and packs |
| `gSrc/DGCore/expressions/` | Lazy device expressions |
| `gSrc/DGCore/basisFncMath/` | Interpolate modal DoFs at volume and surface Gauss points |
| `gSrc/DGCore/integration/` | Device quadrature and residual integration helpers |
| `gSrc/DGCore/compressible/solver/` | Shared GPU state ownership, stage and run control |
| `gSrc/DGMethod/` | CUDA numerical flux, boundary, limiter, PDE, mass-projection and time-integration operations |
| `gSrc/thermophysicalModels/` | Device model policies and complete conservative reconstruction procedures |

Host fields and CPU models remain alive for OpenFOAM registry, dictionary and
output use. Device views and field packs hold pointers into interface-owned
allocations; they must be constructed after upload and remain valid while
kernels/time drivers use them.

The current GPU thermo update interpolates conservative DoFs before building
`U`, `T`, `p` and transport fields. Its gradient update interpolates `SRhoU`
and `SE` directly from DoFs; these two GPU fields do not retain Gauss buffers.

## 6. CPU/GPU model registration

CPU runtime selection and GPU dispatch share model manifests. A model identity
is `(familyId, modelId)`. The host validates capabilities and packs coefficients;
the device consumes IDs and trivially-copyable parameters. Device kernels do
not hold CPU model pointers or OpenFOAM containers.

For thermophysical models, start with
`src/thermophysicalModels/modelIds/thermoModelManifest.H` and
[the CPU/GPU model guide](../cpu-gpu-communication/add-thermophysical-model-family-and-model.md).
Boundary and flux families have their own manifests under the corresponding
`src/DGMethod` modules.

## 7. Build, cases and utilities

CPU builds use `AllwmakeCPU` and `wmake`; GPU builds use `AllmakeGPU` and CMake/CUDA.
`AllmakeAll all` builds the CPU prerequisites first and then the GPU targets.
Outputs are in `platforms/$WM_OPTIONS/{lib,bin}`. See [Build System](build-system.md).

Cases follow OpenFOAM's time/`constant`/`system` layout with DG dictionaries.
`prepareDGDecomposedMesh` writes canonical DG cell-frame metadata after
`decomposePar`. `generateDGInitialFields` creates conservative DG initial data;
`dgToVTKLagrange` exports high-order results. See
[Running Cases](../user-guide/running-cases.md).

## 8. Choosing where to edit

| Change | Start here |
|---|---|
| Physical flux or source | Application equation files |
| Base CPU stage ordering | `src/DGCore/compressible/solver/dgCompressibleStageI.H` |
| Base GPU state upload/download | `gSrc/DGCore/compressible/solver/gpuCompressibleInterface.C`, `gpuCompressibleState.C` |
| Output/convergence behavior | Shared CPU/GPU run-control classes |
| New boundary model | CPU/GPU `DGMethod/dgBoundaryFields` and shared manifest |
| New material model | CPU thermo family, manifest, GPU policy and packing |
| Field storage | CPU `dgField`, GPU field interface and device views |
| Geometry layout | CPU mesh classes and `gSrc/gpuInterface/meshInterface/` |

When a CPU class has a GPU interface, keep its interface and transfers consistent
with changes that affect device consumers.
