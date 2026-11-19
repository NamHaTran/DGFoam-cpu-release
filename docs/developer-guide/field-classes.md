# Field classes

This page explains the field system used in DGFoam. It is written as a developer note, so the goal is not only to describe what each class does, but also to show where data is stored, how data moves between DoF space and Gauss-point space, and which files should be modified when extending the solver.

The field classes are mainly located in:

```text
src/DGCoreFields/fields/
├── cellDof/
├── dofField/
├── dgField/
├── dgBasisField/
└── GaussFields/
    ├── cellGaussField/
    ├── faceGaussField/
    ├── boundaryGaussField/
    └── GaussField/
```

The public include links are generated in:

```text
src/DGCoreFields/lnInclude/
```

For example, `lnInclude/dofField.H` points to `fields/dofField/dofField.H`, and `lnInclude/cellGaussField.H` points to `fields/GaussFields/cellGaussField/cellGaussField.H`.

---

## 1. Big picture

DGFoam separates field data into three levels:

```text
cellDof<Type>
    ↓ stored for every cell by

dofField<Type>
    ↓ evaluated into

cellGaussField<Type> and faceGaussField<Type>
    ↓ grouped per cell by

GaussField<Type>
    ↓ owned and managed by

dgField<Type>
```

The main idea is:

- `cellDof<Type>` stores polynomial coefficients for one cell.
- `dofField<Type>` stores all `cellDof<Type>` objects over the mesh and also connects them to OpenFOAM `volField` I/O.
- `cellGaussField<Type>` stores values at volume Gauss points inside one cell.
- `faceGaussField<Type>` stores values at face Gauss points on all faces of one cell.
- `GaussField<Type>` combines the cell-interior Gauss field and face Gauss field for one cell.
- `dgField<Type>` is the full-field object used by solvers and numerical operators.

In a DG solver, the DoFs are the primary unknowns. Gauss-point fields are derived working data used to compute volume integrals, surface fluxes, gradients, limiters, and source terms.

---

## 2. `cellDof<Type>`

### Location

```text
src/DGCoreFields/fields/cellDof/
├── cellDof.H
└── cellDofI.H
```

### Responsibility

`cellDof<Type>` is a lightweight container for the degrees of freedom of one DG cell.

It stores:

```cpp
label cellID_;
label nDof_;
List<Type> dof_;
```

Meaning:

- `cellID_`: mesh cell index.
- `nDof_`: number of local basis functions / DoFs in this cell.
- `dof_`: coefficient values ordered by local basis index.

This class does **not** know anything about geometry, Gauss points, basis functions, face orientation, boundary conditions, or time integration. It is only a small data container.

### How to think about it

For a scalar field `rho`, one cell may have:

```text
rho(cell 10) = [rho_0, rho_1, rho_2, rho_3, ...]
```

These values are stored in one `cellDof<scalar>`.

For a vector field `U`, one cell may have:

```text
U(cell 10) = [U_0, U_1, U_2, U_3, ...]
```

where each `U_i` is a `vector`. These values are stored in one `cellDof<vector>`.

### Important access functions

Typical access pattern:

```cpp
cellDof<Type>& cd = field.dof()[cellID];
Type& a = cd[dofI];
```

or:

```cpp
List<Type>& values = cd.dof();
```

### Developer notes

When modifying `cellDof<Type>`:

- Keep it lightweight.
- Avoid adding mesh references or geometric data.
- Avoid adding virtual functions.
- Avoid owning OpenFOAM fields here.
- Keep the memory layout simple because this class is a candidate for future GPU transfer.

If you need geometry-dependent operations, put them in `cellGaussField`, `faceGaussField`, `dgBasisField`, or DG operators, not in `cellDof`.

---

## 3. `dofField<Type>`

### Location

```text
src/DGCoreFields/fields/dofField/
├── dofField.H
└── dofFieldI.H
```

### Responsibility

`dofField<Type>` stores the DoFs for the whole mesh.

It also bridges DG DoF storage with OpenFOAM volume-field I/O.

The important members are:

```cpp
const dgGeomMesh& dgMesh_;
List<cellDof<Type>> cellDofs_;
label nCells_;
List<autoPtr<GeometricField<Type, fvPatchField, volMesh>>> foamFields_;
List<label> dofPerCell_;
label maxDoF_;
```

Meaning:

- `dgMesh_`: DG geometric mesh used to know the local DoF layout of each cell.
- `cellDofs_`: actual DG DoF storage for all cells.
- `nCells_`: number of mesh cells.
- `foamFields_`: OpenFOAM `volField` adapters, one field per DoF index.
- `dofPerCell_`: number of DoFs in each cell.
- `maxDoF_`: maximum DoF count among all cells.

### Why `foamFields_` exists

OpenFOAM naturally writes fields as cell-centered `volScalarField`, `volVectorField`, etc. DG stores multiple DoFs per cell. To write DG data in a form that OpenFOAM can handle, DGFoam creates one OpenFOAM volume field per DoF index.

For a scalar field `rho` with maximum 4 DoFs, the disk representation can be understood as:

```text
rho_0
rho_1
rho_2
rho_3
```

Each file is an OpenFOAM volume field. Together, these files reconstruct the DG polynomial state.

### Main constructors

`dofField` supports two main construction modes:

```cpp
dofField
(
    const word& name,
    const fileName& instance,
    IOobject::readOption rOpt,
    IOobject::writeOption wOpt,
    const dgGeomMesh& mesh
);
```

This constructor reads available field files and reconstructs the DG DoF storage.

```cpp
dofField(const dgGeomMesh& mesh);
```

This constructor creates zero-initialized DoF storage.

### Synchronization

The important synchronization direction is:

```text
cellDofs_ → foamFields_
```

This is needed before writing fields to disk.

Important function:

```cpp
void updateCellDof(const label cellID);
```

This updates the OpenFOAM field adapters from one cell's DG DoFs. It is useful in hot paths where only one cell was updated.

Another important internal function is:

```cpp
void updateBoundaryField(const label dofI);
```

This refreshes boundary values of one DoF-index volume field before writing. Without this, the internal field may be updated, but the OpenFOAM `boundaryField` section can become stale.

### Developer notes

When changing DoF reading/writing:

1. Check how `maxDoF_` is computed.
2. Check how missing DoF files are handled.
3. Check how `dofPerCell_` handles mixed cell types or different polynomial orders.
4. Check whether boundary values in `foamFields_` are synchronized before writing.

Be careful with cases where different cells have different DoF counts. A global `maxDoF_` means some cells may not physically own all DoF indices. The code must avoid reading or writing invalid local DoFs.

---

## 4. `cellGaussField<Type>`

### Location

```text
src/DGCoreFields/fields/GaussFields/cellGaussField/
├── cellGaussField.H
├── cellGaussFieldI.H
├── cellGaussFieldScalarI.H
└── cellGaussFieldVectorI.H
```

### Responsibility

`cellGaussField<Type>` stores field values at volume Gauss points inside one DG cell.

It does not own DoF storage or geometry. Instead, it holds non-owning pointers to:

```cpp
const dgGeomMesh* dgMesh_;
const dgGeomCell* cell_;
const cellDof<Type>* dof_;
```

and stores the evaluated values:

```cpp
List<Type> values_;
```

The key metadata are:

```cpp
label cellID_;
label nGauss_;
label nDof_;
```

### Conceptual data layout

For one cell:

```text
cellGaussField<Type>
├── value at Gauss point 0
├── value at Gauss point 1
├── value at Gauss point 2
└── ...
```

The values are computed from the cell DoFs and basis functions:

```text
u(x_g) = Σ u_i φ_i(x_g)
```

where:

- `u_i` is the DoF value.
- `φ_i` is the basis function.
- `x_g` is a cell Gauss point.

### Why this class uses non-owning pointers

`cellGaussField` is a working view of existing data:

- geometry is owned by `dgGeomMesh` / `dgGeomCell`;
- DoFs are owned by `dofField` / `cellDof`;
- `cellGaussField` only evaluates and stores Gauss-point values.

This avoids duplicating heavy data. It also keeps interpolation logic close to the Gauss-point storage.

### Developer notes

When modifying interpolation from DoFs to cell Gauss points:

- Check `interpolateFromDof()` or related inline implementations.
- Confirm that the loop order is consistent:

```text
for each Gauss point
    value = 0
    for each local DoF
        value += dof[dofI] * basis[dofI][gaussI]
```

- Confirm that `nDof_` matches the geometric cell's basis count.
- Confirm that `nGauss_` matches the reference cell / geometric cell integration rule.

Avoid using OpenFOAM `volField` here. This class should stay DG-local and Gauss-point-oriented.

---

## 5. `faceGaussField<Type>`

### Location

```text
src/DGCoreFields/fields/GaussFields/faceGaussField/
├── faceGaussField.H
├── faceGaussFieldI.H
├── faceGaussFieldScalarI.H
└── faceGaussFieldVectorI.H
```

### Responsibility

`faceGaussField<Type>` stores field values at Gauss points on all faces of one DG cell.

For each face Gauss point, it stores three states:

```cpp
List<Type> plusValues_;
List<Type> minusValues_;
List<Type> midValues_;
```

Meaning:

- `minusValues_`: value from the current cell side.
- `plusValues_`: value from the neighbour cell side or boundary ghost state.
- `midValues_`: middle state used by weak face formulations or boundary processing.

It also stores face geometry data:

```cpp
List<vector> n_;
List<scalar> faceAreas_;
List<label> gaussOffset_;
```

and connectivity/context data:

```cpp
const dgGeomMesh* mesh_;
label cellID_;
const dgGeomCell* cell_;
const labelList* facesID_;
List<dgGeomFace*> faces_;
List<const cellDof<Type>*> cellsDof_;
```

### Minus side and plus side

In DG, each internal face has two traces:

```text
owner cell side      neighbour cell side
      u-        |        u+
```

For one cell's local `faceGaussField`:

- `minus` usually means the current cell's trace.
- `plus` means the opposite trace.

For a boundary face:

- `minus` is still the interior value.
- `plus` is generated by the boundary condition.

This is why boundary fields operate mainly by modifying the ghost / plus state.

### Internal faces

For internal faces, `plusValues_` can be computed from the neighbour cell DoFs. The class stores pointers to cell DoF containers through:

```cpp
List<const cellDof<Type>*> cellsDof_;
```

This design avoids copying neighbour data for normal internal faces.

### Processor faces

For processor patches, the neighbour cell is on another MPI rank. In that case, a normal local pointer is not available.

The class therefore has:

```cpp
List<cellDof<Type>> bufferedNbrDof_;
List<bool> bufferedNbrDofValid_;
```

The received neighbour DoFs are copied into `bufferedNbrDof_`. The validity flags protect against accidentally accessing processor-neighbour data before synchronization.

Important logic:

- If the face is a physical boundary, it has no neighbour DoF.
- If the face is a processor face, the buffer must be initialized before accessing neighbour DoFs.
- If synchronization is missing, the code should stop with a clear fatal error rather than silently using invalid data.

### Boundary extraction and assignment

Boundary-condition classes should not need to know the full cell-local face storage layout. For this reason, `faceGaussField` provides extraction/assignment functions:

```cpp
boundaryGaussField<Type> extractBCGhostState() const;
void assignBCGhostState(const boundaryGaussField<Type>& bgf);

boundaryGaussField<Type> extractMidValue() const;
void assignMidValue(const boundaryGaussField<Type>& bgf);
```

These functions flatten boundary-face data using:

```text
local face order → Gauss-point order
```

This allows boundary managers to process a compact boundary-only field and then write the result back into `plusValues_` or `midValues_`.

### Developer notes

When modifying face interpolation or boundary handling:

1. Check whether the face is internal, physical boundary, or processor boundary.
2. Confirm the meaning of `minusValues_`, `plusValues_`, and `midValues_`.
3. Confirm the face normal direction. The stored normals are outward with respect to the owner/current cell context.
4. Confirm that `gaussOffset_` is used consistently when flattening all face Gauss points.
5. For processor patches, call the processor synchronization logic before using neighbour DoFs.

Most DG flux bugs appear here, especially from:

- swapped owner/neighbour values;
- wrong face normal sign;
- unsynchronized processor ghost values;
- wrong local face index;
- inconsistent boundary flattening order.

---

## 6. `boundaryGaussField<Type>`

### Location

```text
src/DGCoreFields/fields/GaussFields/boundaryGaussField/
```

### Responsibility

`boundaryGaussField<Type>` is a compact field container for boundary Gauss-point values.

It is used as an interface between `faceGaussField<Type>` and DG boundary-condition classes.

Typical usage pattern:

```text
faceGaussField
    ↓ extract boundary values
boundaryGaussField
    ↓ boundary condition modifies values
boundaryGaussField
    ↓ assign back
faceGaussField
```

This design keeps boundary-condition code simpler because it does not need to loop over all cell faces and filter boundary faces manually.

### Developer notes

When adding a new boundary condition:

- Use the boundary extraction functions from `faceGaussField`.
- Modify the compact `boundaryGaussField`.
- Assign it back through the matching assignment function.
- Keep the ordering consistent with `extractBCGhostState()` and `assignBCGhostState()`.

Do not invent a separate boundary ordering unless there is a strong reason. Different boundary orderings are a common source of hard-to-find bugs.

---

## 7. `GaussField<Type>`

### Location

```text
src/DGCoreFields/fields/GaussFields/GaussField/
```

### Responsibility

`GaussField<Type>` groups the Gauss-point representation of one DG cell.

Conceptually, it contains:

```text
GaussField<Type>
├── cellGaussField<Type>
└── faceGaussField<Type>
```

The volume part is used for cell integrals. The face part is used for surface integrals and numerical fluxes.

### How it fits in `dgField`

A full `dgField<Type>` stores:

```cpp
List<GaussField<Type>> gaussFields_;
```

So each mesh cell has its own `GaussField<Type>`.

### Developer notes

When adding new operations on Gauss-point values, decide whether the operation belongs to:

- `cellGaussField` only: pure volume operation;
- `faceGaussField` only: face/flux/boundary operation;
- `GaussField`: operation needs both volume and face data;
- `dgField`: operation is full-field level and may need all cells.

---

## 8. `dgField<Type>`

### Location

```text
src/DGCoreFields/fields/dgField/
├── dgField.H
├── dgField.C
└── dgFieldI.H
```

### Responsibility

`dgField<Type>` is the main field class used by solvers and DG operators.

It represents a DG field over the full mesh.

Important members:

```cpp
const dgGeomMesh& mesh_;
bool hasDof_;
autoPtr<dofField<Type>> dofPtr_;
List<GaussField<Type>> gaussFields_;
autoPtr<dgProcessorBoundaryManager<Type>> procSyncPtr_;
```

Meaning:

- `mesh_`: DG geometric mesh.
- `hasDof_`: whether this field owns DoF storage.
- `dofPtr_`: owned DoF field for primary unknowns.
- `gaussFields_`: per-cell Gauss-point values.
- `procSyncPtr_`: lazy processor-boundary synchronization manager.

### Authoritative and derived representations

A field may own DoFs, persistent Gauss storage, or both. In the current NSF
solvers, `rho`, `rhoU`, and `E` are the time-advanced unknowns. `U`, `T`, `p`,
transport fields and primitive gradients are derived Gauss fields; they are
not independently advanced DoF unknowns.

The auxiliary conservative gradients `SRho`, `SRhoU`, and `SE` own DoFs, but
are recomputed algebraically. The CPU NSF setup creates `SRhoU` and `SE` with
`allocateGauss=false`. Processor-adjacent cells still retain Gauss communication
storage. Other cells interpolate these gradients on demand:

```cpp
auto tGradient = stateFields.conservativeGrad.rhoU().gaussField(cellI);
const auto& gradient = tGradient();
```

Keep `tGradient` alive while expressions reference `gradient`. Use
`hasGaussStorage(cellI)` when deciding whether direct `gaussFields()[cellI]`
access is valid. `gaussField(cellI)` returns stored data or an interpolated
temporary; it is the general accessor when storage is optional.

On the GPU, interfaces for `SRhoU` and `SE` similarly omit Gauss buffers.
Thermophysical gradient kernels interpolate those DoFs directly. `SRho` keeps
Gauss storage for boundary/scalar consumers.

### I/O role

`dgField<Type>` derives from `regIOobject`, so it can integrate with OpenFOAM object registry and I/O behavior.

For visualization or post-processing, `dgField` can own a registered
OpenFOAM volume field named `<field>_Mean`. Its dimensions are metadata for
this spatial mean, separate from DG arithmetic and modal backing fields.
For example, `U_Mean` is a `volVectorField` usable by standard function objects.
The suffix does not denote time averaging.

Volume values use quadrature; physical patch values use DG middle traces.
`syncMeanField()` refreshes an adapter and evaluates coupled patches. Call it
collectively outside cell loops in matching rank order. The common
`syncMeanFields.H` visits registered field types/names consistently. Ordinary
DG writes refresh means locally without inserting per-object MPI collectives.
CPU output preparation refreshes boundary traces and means; GPU output downloads
current state when writes or host function objects need it.

### Typical update flow

When a solver updates DoFs:

```text
1. modify dofField / cellDof values
2. interpolate DoFs to cell Gauss points
3. interpolate DoFs to face Gauss points
4. synchronize processor boundary data if needed
5. update boundary ghost states
6. compute volume terms and face fluxes
```

At the class level:

```text
dgField<Type>
├── dofPtr_        primary polynomial coefficients
└── gaussFields_   evaluated values for DG integration
```

### Developer notes

When modifying `dgField<Type>`:

- Keep ownership clear: `dgField` owns `dofField` only when `hasDof_` is true.
- Avoid accessing `dof()` when `hasDof_` is false.
- Keep Gauss fields synchronized after DoF updates.
- Be careful with processor boundary synchronization before computing face fluxes.
- Keep I/O conversion separate from numerical kernels.

---

## 9. `dgBasisField`

### Location

```text
src/DGCoreFields/fields/dgBasisField/
├── dgBasisField.H
├── dgBasisField.C
└── dgBasisFieldI.H
```

### Responsibility

`dgBasisField` stores scalar basis values and compact geometry for one cell.
Physical basis derivatives are transformed on demand from shared `dgRefCell`
reference derivatives. It retains one inverse-transpose Jacobian per interior
Gauss point, rather than a vector Gauss field for every basis function.

Important accessors are:

| Method | Role |
|---|---|
| `getBasis(dof)` | Return cached scalar basis values |
| `volumeGradient(dof, gp)` | Transform shared reference derivatives at one volume point |
| `getDBasis(dof)` | Return a derivative Gauss field by value for compatibility |
| `computeDBasisField()` | Populate the inverse-transpose Jacobian cache |

The current `getDBasis()` volume data is reconstructed; face derivative fields
are not retained by the mesh. Residual assembly should use `volumeGradient()`
for volume contractions and scalar basis values for the surface integral.
Avoid describing the former full `dBasis_` table as persistent storage.

On GPU, `dgDeviceCellMeshView` exposes `refGradBasisOffsets`, `refGradBasis`
and `invJT`. Integration helpers perform the corresponding transform when
contracting a flux with a physical basis gradient.

When changing basis functions, polynomial order or topology, check the shared
reference derivatives, scalar basis tables, Jacobians and CPU/GPU transforms.
Use polynomial fields with known gradients to verify the mapping.

---

## 10. Field data flow in a solver

A typical explicit DG time step uses the field classes like this:

```text
Initial field files
    ↓ read by

dofField<Type>
    ↓ stored as

cellDof<Type> for each cell
    ↓ interpolated to

cellGaussField<Type>
faceGaussField<Type>
    ↓ used by

DG volume terms
DG numerical fluxes
DG boundary conditions
    ↓ residual updates

cellDof<Type>
    ↓ write / post-process through

dofField<Type> and dgField<Type>
```

For a compressible solver, the main conservative variables may be stored as DG fields. Thermodynamic or transport quantities may be computed as auxiliary Gauss fields depending on the implementation.

---

## 11. Boundary-condition data flow

Boundary processing is centered around the face Gauss field.

```text
faceGaussField<Type>
    ↓ extractBCGhostState()

boundaryGaussField<Type>
    ↓ dgBoundaryField / boundary manager updates ghost state

boundaryGaussField<Type>
    ↓ assignBCGhostState()

faceGaussField<Type>
```

For wall, inlet, outlet, or processor boundaries, this design keeps the boundary operation focused on the ghost state rather than the full cell field.

Important distinction:

```text
physical boundary:
    plus value is created by boundary condition

internal face:
    plus value comes from neighbour cell

processor face:
    plus value comes from synchronized neighbour data
```

---

## 12. Processor-boundary synchronization

Processor boundaries require special care because neighbour DoFs are not locally available.

The relevant mechanism is split between:

```text
dgField<Type>
faceGaussField<Type>
dgProcessorBoundaryManager<Type>
```

At the field-storage level, `faceGaussField<Type>` provides local buffers:

```cpp
List<cellDof<Type>> bufferedNbrDof_;
List<bool> bufferedNbrDofValid_;
```

At the full-field level, `dgField<Type>` owns or lazily creates a processor-boundary manager:

```cpp
autoPtr<dgProcessorBoundaryManager<Type>> procSyncPtr_;
```

The expected logic is:

```text
1. collect owner-side DoFs on processor faces
2. exchange data with neighbour rank
3. store received neighbour DoFs in faceGaussField buffers
4. mark buffers as valid
5. interpolate / access plus-side state safely
```

Common error:

```text
Using neighbourCellDof() on a processor face before synchronization.
```

This should trigger a fatal error instead of silently using invalid memory or zero values.

---

## 13. How to add a new field type

For most new physical variables, you do not need a new class. Use the existing template system.

Example types:

```cpp
dgField<scalar>
dgField<vector>
dgField<tensor>
```

To add a new scalar auxiliary field:

1. Create a `dgField<scalar>` with `hasDof = false` if it is derived only at Gauss points.
2. Fill its `gaussFields_` values from existing fields.
3. Register it in the field context if it must be accessed by PDE terms or boundary conditions.

To add a new primary unknown:

1. Create a `dgField<Type>` with `hasDof = true`.
2. Ensure initial DoF files are readable or properly initialized.
3. Interpolate DoFs to Gauss fields before using it in operators.
4. Add write support if needed.

---

## 14. How to add a new operation on fields

Before adding code, decide the correct abstraction level.

### Operation on one cell's DoFs

Use:

```text
cellDof<Type>
```

Example:

```text
scale all local DoF coefficients
```

### Operation on all cells' DoFs

Use:

```text
dofField<Type>
```

Example:

```text
initialize all DoFs from OpenFOAM fields
write all DoF files
```

### Operation at cell volume Gauss points

Use:

```text
cellGaussField<Type>
```

Example:

```text
compute equation of state at volume Gauss points
```

### Operation at face Gauss points

Use:

```text
faceGaussField<Type>
```

Example:

```text
compute inviscid numerical flux
update wall ghost state
```

### Operation on the full DG field

Use:

```text
dgField<Type>
```

Example:

```text
synchronize processor boundaries
write field
rebuild all Gauss fields after DoF update
```

---

## 15. Common bugs and where to check

### Bug: written field looks old or inconsistent

Check:

```text
dofField<Type>::updateCellDof()
dofField<Type>::updateBoundaryField()
dofField<Type>::write()
```

Likely reason:

```text
cellDofs_ was updated, but foamFields_ was not synchronized before writing.
```

### Bug: flux sign is wrong on some faces

Check:

```text
faceGaussField<Type>
dgGeomFace
dgGeomCell face position / orientation
```

Likely reason:

```text
normal direction or owner/neighbour trace is inconsistent.
```

### Bug: boundary condition works in serial but fails in parallel

Check:

```text
faceGaussField<Type>::bufferedNbrDof_
faceGaussField<Type>::bufferedNbrDofValid_
dgProcessorBoundaryManager<Type>
```

Likely reason:

```text
processor neighbour DoFs were not synchronized before accessing plus values.
```

### Bug: p=0 works, p=1 or higher fails

Check:

```text
dofPerCell_
maxDoF_
dgBasisField
cellGaussField interpolation
faceGaussField interpolation
```

Likely reason:

```text
DoF count, basis ordering, or Gauss-point interpolation order is inconsistent.
```

### Bug: mixed cell type case crashes

Check:

```text
dgGeomMesh
dgGeomCell
dofField<Type>::dofPerCell_
dgBasisField
GaussField allocation
```

Likely reason:

```text
one code path assumes a fixed number of DoFs or fixed number of Gauss points for all cells.
```

---

## 16. Recommended debugging workflow

For field-related bugs, debug in this order:

1. Print `cellDof` values for one selected cell.
2. Print basis values at cell Gauss points.
3. Print `cellGaussField` values after interpolation.
4. Print face local IDs and global face IDs.
5. Print minus/plus values on each face.
6. Print face normals and face areas.
7. If parallel, print processor buffer validity.
8. Only after these checks, debug the PDE term or flux formula.

This order is useful because most DG errors come from data movement and orientation, not from the final flux formula itself.

---

## 17. GPU-oriented design notes

The current CPU structure is already partly suitable for future GPU work because the main numerical data are stored in simple lists:

```text
List<Type>
List<cellDof<Type>>
List<GaussField<Type>>
```

However, direct GPU transfer will still require a deeper refactor.

Important future changes:

- Replace nested `List`/object-heavy storage with flatter arrays.
- Separate host I/O objects from device numerical data.
- Avoid pointer-heavy access inside hot loops.
- Convert per-cell polymorphic or indirect logic into compact index-based kernels.
- Keep OpenFOAM `GeometricField` usage on the CPU side as an I/O adapter only.

Recommended long-term split:

```text
CPU/OpenFOAM side:
    IOobject, regIOobject, volField adapters, dictionaries

DG data side:
    flat DoF arrays, flat Gauss arrays, connectivity arrays

GPU side:
    kernels for interpolation, residual, flux, boundary update
```

The present class design is still useful as the high-level CPU API. For GPU acceleration, the hot-path data inside `cellDof`, `cellGaussField`, `faceGaussField`, and `dgBasisField` should eventually be mirrored or transformed into flat backend storage.

---

## 18. Suggested reading order for developers

Read the field classes in this order:

```text
1. cellDof.H
2. dofField.H / dofFieldI.H
3. cellGaussField.H / cellGaussFieldI.H
4. faceGaussField.H / faceGaussFieldI.H
5. boundaryGaussField.H
6. GaussField.H
7. dgField.H / dgField.C / dgFieldI.H
8. dgBasisField.H / dgBasisField.C
9. DGMethod boundary and PDE term classes
```

This order follows the actual data flow:

```text
DoFs → Gauss values → boundary/face states → full DG field → numerical operators
```

---

## 19. Summary table

| Class | Scope | Owns data? | Main role |
|---|---:|---:|---|
| `cellDof<Type>` | one cell | yes | Store local DG coefficients |
| `dofField<Type>` | all cells | yes | Store all DoFs and manage OpenFOAM DoF-field I/O |
| `cellGaussField<Type>` | one cell | yes for Gauss values, no for geometry/DoFs | Store volume Gauss-point values |
| `faceGaussField<Type>` | one cell faces | yes for face states, no for geometry/DoFs | Store minus/plus/mid face states |
| `boundaryGaussField<Type>` | boundary subset | yes | Compact boundary Gauss-point data |
| `GaussField<Type>` | one cell | yes | Group cell and face Gauss fields |
| `dgField<Type>` | full mesh | yes | Main solver-level DG field |
| `dgBasisField` | one cell | yes | Cache scalar basis values and compact derivative geometry |

