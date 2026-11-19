# Mesh Classes

This page explains the mesh-related classes used in DGFoam. It is written for developers who want to read, modify, or extend the DGFoam source code.

The mesh module is located in:

```text
src/mesh
```

The main purpose of this module is to convert the original OpenFOAM `fvMesh` data into DG-specific geometric data. In a finite-volume solver, most operators work directly with OpenFOAM cell and face fields. In DGFoam, the solver also needs reference-cell data, reference-face data, Gauss points, basis functions, Jacobians, face orientation, and owner-neighbour connectivity at Gauss points. These data are prepared by the mesh classes.

## Current storage and parallel geometry

Reference basis derivatives are shared by cell type/reference-cell data.
CPU `dgBasisField` retains inverse-transpose Jacobians at interior Gauss points
and transforms physical derivatives on demand through `volumeGradient()`.
The GPU mesh interface flattens shared reference derivatives into `refGradBasis`
and cell-local inverse-transpose Jacobians into `invJT`; kernels no longer
need a full per-cell/per-DoF physical-gradient table.

For parallel DG cases, run `prepareDGDecomposedMesh` after `decomposePar` on
the undecomposed case. Its canonical vertex/frame metadata keeps modal bases
consistent across decompositions and restarts. See
[Running Cases](../user-guide/running-cases.md).

Mapping precision helpers are in `src/mesh/meshTools/mapping/`, including
`dgMappingTolerance.H`. Regression sources in `testCUDA/mappingPrecision/`
exercise physical/reference round trips, distorted/scaled cells and singular
mapping rejection using the active `Foam::scalar` precision.

## 1. Main idea

DGFoam does not replace OpenFOAM's mesh. Instead, it wraps `fvMesh` with additional DG geometry.

The basic structure is:

```text
fvMesh
  |
  |-- dgGeomMesh
        |
        |-- dgGeomCell objects
        |-- dgGeomFace objects
        |-- shared dgRefCell objects
        |-- shared dgRefFace object
        |-- cached dgBasisField objects
```

`fvMesh` is still the source of the original mesh information, such as:

- cell centres,
- cell volumes,
- face centres,
- face areas,
- face owner list,
- face neighbour list,
- boundary patches,
- processor patches.

DGFoam adds DG-specific information, such as:

- cell type: hex, prism, tet, pyramid,
- face type: quad or triangle,
- polynomial order,
- Gauss points,
- basis functions,
- basis-function derivatives,
- cell Jacobians,
- face Jacobians,
- owner-side and neighbour-side face Gauss points,
- owner-side and neighbour-side basis data on faces.

## 2. Directory layout

The important mesh source directories are:

```text
src/mesh
├── dgGeomMesh
│   ├── dgGeomMesh.H
│   └── dgGeomMesh.C
├── dgGeomCell
│   ├── dgCellType.H
│   ├── dgGeomCell.H
│   ├── dgGeomCell.C
│   ├── dgRefCell.H
│   └── dgRefCell.C
├── dgGeomFace
│   ├── dgFaceType.H
│   ├── dgFacePosition.H
│   ├── dgGeomFace.H
│   ├── dgGeomFace.C
│   ├── dgRefFace.H
│   └── dgRefFace.C
├── meshTools
│   └── ...
└── Make
    ├── files
    └── options
```

The recommended reading order is:

1. `dgGeomMesh.H` and `dgGeomMesh.C`
2. `dgGeomCell.H` and `dgGeomCell.C`
3. `dgGeomFace.H` and `dgGeomFace.C`
4. `dgRefCell.H` and `dgRefCell.C`
5. `dgRefFace.H` and `dgRefFace.C`
6. `dgCellType.H`, `dgFaceType.H`, and `dgFacePosition.H`
7. helper functions in `meshTools`

`dgGeomMesh` should be read first because it shows the construction order of all mesh objects.

## 3. Class overview

| Class | Role |
|---|---|
| `dgGeomMesh` | Central DG mesh container. Owns all DG cells, faces, reference-cell objects, reference-face object, and cached basis fields. |
| `dgGeomCell` | DG geometric representation of one physical cell. Stores cell topology, cell type, points, face labels, neighbour labels, cell size, and volume Gauss Jacobians. |
| `dgGeomFace` | DG geometric representation of one physical face. Stores face type, owner/neighbour information, face position, Gauss-point connectivity, face Jacobians, and face basis data. |
| `dgRefCell` | Reference-cell data for a given cell type and polynomial order. Stores reference Gauss points, weights, basis values, basis derivatives, and mass matrix data. |
| `dgRefFace` | Reference-face data for the face quadrature. Stores 2D reference Gauss points, weights, and helper functions to compute face-side basis data. |
| `dgCellType` | Enum-like description of supported cell topologies: tet, hex, prism, pyramid, etc. |
| `dgFaceType` | Enum-like description of supported face topologies: triangle or quadrilateral. |
| `dgFacePosition` | Enum-like description of where a face is located in the reference cell. |

## 4. `dgGeomMesh`: central mesh owner

Source files:

```text
src/mesh/dgGeomMesh/dgGeomMesh.H
src/mesh/dgGeomMesh/dgGeomMesh.C
```

`dgGeomMesh` is the top-level DG geometry container. It receives an existing OpenFOAM `fvMesh` and builds all DG-specific geometry objects from it.

In the header, the class is described as a wrapper around `fvMesh`. Its responsibilities are to create and store `dgGeomFace` and `dgGeomCell`, manage shared `dgRefFace` and `dgRefCell` data, and provide connectivity required for DG volume and surface integration.

### 4.1 Important data members

Conceptually, the most important members are:

```cpp
const fvMesh& mesh_;
label pOrder_;

std::shared_ptr<dgRefFace> refFace_;

std::shared_ptr<dgRefCell> refCellTet_;
std::shared_ptr<dgRefCell> refCellHex_;
std::shared_ptr<dgRefCell> refCellPrism_;
std::shared_ptr<dgRefCell> refCellPyramid_;

List<dgGeomFace*> faces_;
List<dgGeomCell*> cells_;
List<dgBasisField*> basisFields_;

labelList boundaryFaces_;
```

Meaning:

- `mesh_` is a reference to the original OpenFOAM mesh.
- `pOrder_` is the DG polynomial order.
- `refFace_` is shared by all faces.
- `refCellTet_`, `refCellHex_`, `refCellPrism_`, and `refCellPyramid_` are shared by cells of the same topology.
- `faces_` stores all DG face objects.
- `cells_` stores all DG cell objects.
- `basisFields_` stores precomputed cell basis and gradient-basis data.
- `boundaryFaces_` stores global face IDs of boundary faces.

### 4.2 Why reference data are shared

Reference data depend only on:

- polynomial order,
- cell type or face type,
- reference element definition.

They do not depend on the physical cell position. Therefore, it is wasteful to compute and store the same reference data inside every cell.

For example, all hexahedral cells with the same `pOrder` can share one `dgRefCell` object for hex reference data.

This design reduces memory usage and avoids inconsistent reference data between cells.

### 4.3 Construction sequence

The constructor of `dgGeomMesh` performs the most important setup. The logical sequence is:

```text
1. Read pOrder from system/dgSchemes.
2. Create one shared dgRefFace.
3. Allocate all dgGeomFace objects.
4. Loop over all mesh cells.
5. Detect cell type from the number of cell points.
6. Create or reuse the matching dgRefCell.
7. Create the dgGeomCell.
8. Let the cell update face owner/neighbour information.
9. After all cells are created, compute face Gauss connectivity.
10. Compute basis and derivatives on faces.
11. Compute Lame parameters on faces.
12. Collect boundary faces.
13. Assign processor-patch face connectivity in parallel runs.
14. Optionally cache dgBasisField for each cell.
```

A simplified version is:

```cpp
pOrder_ = readPOrder(mesh);
refFace_ = std::make_shared<dgRefFace>(pOrder_);

forAll(mesh faces)
{
    faces_[faceI] = new dgGeomFace(faceI, mesh_, refFace_);
}

forAll(mesh cells)
{
    refCell = selectRefCellFromNumberOfPoints(cellI);
    cells_[cellI] = new dgGeomCell(cellI, mesh_, refCell);
    cells_[cellI]->updateFaceInfo(faces_);
}

forAll(faces_)
{
    faces_[faceI]->findGaussConnectivity();
    faces_[faceI]->computeBasisAndDerivatives();
    faces_[faceI]->computeLameParameters();
}
```

### 4.4 Why faces are created before cells

Faces are created before cells because each cell later updates the face information.

The important call is:

```cpp
cells_[cellI]->updateFaceInfo(faces_);
```

This means each cell checks its own local faces and writes owner/neighbour-side information into the existing global `dgGeomFace` objects.

This is important because a physical internal face must be represented by one shared `dgGeomFace`, not by two duplicated face objects. The owner cell and neighbour cell both refer to the same global face ID from `fvMesh`.

### 4.5 Cell-type detection

At the moment, cell type is detected from the number of cell points:

| Number of points | Cell type |
|---:|---|
| 4 | tetrahedron |
| 5 | pyramid |
| 6 | prism |
| 8 | hexahedron |

This is simple and works for the standard OpenFOAM cell shapes used by DGFoam. If support for general polyhedra is added later, this part must be redesigned.

### 4.6 Boundary-face handling

`dgGeomMesh::getBoundaryFaces()` loops through the OpenFOAM boundary patches and stores the global face IDs of boundary faces.

Important points:

- `emptyPolyPatch` is skipped.
- Each patch provides `start()` and `size()`.
- Global face ID is computed as `start + localFaceID`.

This is useful for boundary-condition classes because they need a list of boundary faces and their patch IDs.

### 4.7 Parallel-processing support

`assignFaceConnectivityToProcPatches()` handles processor-patch faces when running in parallel.

For normal internal faces, both owner and neighbour cells are available in the same local mesh. For processor faces, the neighbour cell belongs to another processor. Therefore, face Gauss-point connectivity cannot be treated in exactly the same way as a normal internal face.

Developer note: when changing face Gauss-point storage or face connectivity, check both normal internal faces and processor-patch faces. A change that works in serial can still fail in parallel if processor-patch data are not updated consistently.

## 5. `dgGeomCell`: physical DG cell

Source files:

```text
src/mesh/dgGeomCell/dgGeomCell.H
src/mesh/dgGeomCell/dgGeomCell.C
```

`dgGeomCell` represents one physical mesh cell in the DG method. It stores the cell topology and geometry needed for volume integration and for linking the cell to its faces.

The header describes the class as a geometric representation of a single DG cell. It stores topological and geometric information for DG discretization, including connectivity, vertex coordinates, and access to reference-cell data.

### 5.1 Important data members

Conceptually, the important members are:

```cpp
label cellID_;
const fvMesh& mesh_;
dgCellType type_;

std::shared_ptr<dgRefCell> refCell_;
std::shared_ptr<dgRefFace> refFace_;

labelList faceLabels_;
labelList neighborCellLabels_;

pointField cellPoints_;
List<label> cellPointLabels_;

scalar cellSize_;
List<scalar> J3D_;
```

Meaning:

- `cellID_` is the cell index in `fvMesh`.
- `mesh_` is the original OpenFOAM mesh.
- `type_` is the DG cell type.
- `refCell_` points to shared reference data for this cell type.
- `faceLabels_` stores global face IDs of this cell.
- `neighborCellLabels_` stores neighbour cell IDs for each local face.
- `cellPoints_` stores physical vertex coordinates.
- `cellSize_` is a characteristic length scale.
- `J3D_` stores volume Jacobian values at internal Gauss points.

### 5.2 Constructor logic

The constructor does the following:

```text
1. Read the OpenFOAM cell shape.
2. Extract cell points in the standard OpenFOAM order.
3. Detect cell type from number of points.
4. Get global face labels from OpenFOAM cell shape.
5. Compute characteristic cell size.
6. Compute volume Jacobian determinant at each cell Gauss point.
```

A simplified version is:

```cpp
const cellShape& shape = mesh_.cellShapes()[cellID_];
cellPoints_ = shape.points(mesh_.points());

const label nPoints = cellPoints_.size();

if (nPoints == 4)      type_ = dgCellType::TET;
else if (nPoints == 8) type_ = dgCellType::HEX;
else if (nPoints == 6) type_ = dgCellType::PRISM;
else if (nPoints == 5) type_ = dgCellType::PYRAMID;
else FatalError;

faceLabels_ = shape.meshFaces(mesh_.faces(), mesh_.cells()[cellID_]);
```

### 5.3 `cellSize_`

The current code computes an inradius-like cell size:

```text
h = 3 V / sum(|Sf|)
```

where:

- `V` is cell volume,
- `|Sf|` is the area of each face.

This is used as a local cell length scale. It can be useful for CFL calculation, stabilization, or penalty terms.

Developer note: if you later add anisotropic stabilization or high-order curved cells, this scalar `cellSize_` may not be enough. You may need directional length scales per face or per reference direction.

### 5.4 `J3D_`: cell volume Jacobian

`J3D_` stores the determinant of the mapping Jacobian at cell Gauss points.

The code calls:

```cpp
Foam::geometricJacobian::calcJacobianDetAtInteriorGaussPt
(
    type_,
    gaussPts[gp],
    cellPoints_
)
```

and stores the magnitude in `J3D_[gp]`.

This value is later used in volume integration, for example in the cell mass matrix:

```cpp
M(i, j) += basis[gp][i] * basis[gp][j] * weight[gp] * J3D_[gp];
```

### 5.5 Access to reference-cell data

`dgGeomCell` does not own basis functions directly. It accesses them through `refCell_`.

Important accessors include:

```cpp
gaussPoints()
weights()
basis()
dBasis_dEta1()
dBasis_dEta2()
dBasis_dEta3()
nDof()
nGauss()
```

This means volume operators can ask a physical cell for basis data without caring whether the data are stored directly in the cell or shared through `dgRefCell`.

### 5.6 `updateFaceInfo()`

`updateFaceInfo()` is one of the most important functions in the mesh module.

Its job is to connect this cell to its faces and to write owner/neighbour information into the global `dgGeomFace` objects.

The function does the following:

```text
1. Resize the local neighbour-cell list.
2. Loop over local faces of the cell.
3. Convert local face ID to a reference face position.
4. Get the global dgGeomFace pointer from faces_[faceI].
5. Check whether this cell is the OpenFOAM owner of the face.
6. If owner: set owner ID, owner position, owner cell type.
7. If boundary face: set neighbour ID to -1 and neighbour position to NONE.
8. If internal owner face: store OpenFOAM neighbour cell ID.
9. If this cell is neighbour: set neighbour ID, neighbour position, neighbour cell type.
```

This function is where the relation between OpenFOAM face ownership and DG reference-face orientation is established.

### 5.7 Face position mapping

A local face ID alone is not enough for DG basis evaluation. DGFoam also needs to know where this face is located in the reference element.

For example, a hex face may correspond to:

```text
ETA1_MIN, ETA1_MAX, ETA2_MIN, ETA2_MAX, ETA3_MIN, ETA3_MAX
```

The current code uses conversion functions such as:

```cpp
convertIdToPositionOnHex(localID)
convertIdToPositionOnPrism(localID)
convertIdToPositionOnTet(localID)
convertIdToPositionOnPyramid(localID)
```

and then maps them into `dgFacePosition`.

Developer note: if the basis on a face looks correct for the owner cell but wrong for the neighbour cell, this face-position mapping is one of the first places to check.

## 6. `dgGeomFace`: physical DG face

Source files:

```text
src/mesh/dgGeomFace/dgGeomFace.H
src/mesh/dgGeomFace/dgGeomFace.C
```

`dgGeomFace` represents one physical mesh face. It is used for DG surface integrals and numerical flux calculation.

The class stores both geometric and topological data:

- face area,
- face normal,
- face centre,
- face type,
- owner cell ID,
- neighbour cell ID,
- owner-side face position,
- neighbour-side face position,
- owner-side reference Gauss points,
- neighbour-side reference Gauss points,
- face physical Gauss points,
- face Jacobian values,
- basis data on both sides.

### 6.1 Important data members

Conceptually, the important members are:

```cpp
label faceID_;
dgFaceType type_;
const fvMesh& mesh_;
std::shared_ptr<dgRefFace> refFace_;

label nGauss_;
List<vector> globalPoints_;

label ownerId_;
label neighborId_;

dgFacePosition ownerPos_;
dgFacePosition neighborPos_;

dgCellType ownerCellType_;
dgCellType neighborCellType_;

List<vector2D> flattenedPoints_;
List<vector> physGaussPoints_;
List<vector> gaussPointsOwner_;
List<vector> gaussPointsNeighbor_;

basisData ownerBasisData_;
basisData neighborBasisData_;

List<scalar> J2D_;

label patchID_;
bool isBoundary_;
bool isProcessorPatch_;
```

### 6.2 Owner side and neighbour side

For an internal face, DG needs data from both sides:

```text
owner cell side      face      neighbour cell side
      U^-        ----------          U^+
```

DGFoam stores:

- `ownerId_`,
- `neighborId_`,
- `ownerPos_`,
- `neighborPos_`,
- `ownerCellType_`,
- `neighborCellType_`,
- `gaussPointsOwner_`,
- `gaussPointsNeighbor_`,
- `ownerBasisData_`,
- `neighborBasisData_`.

For boundary faces, `neighborId_` is normally `-1`, and the neighbour-side physical state is produced by a boundary-condition class instead of an actual neighbour cell.

### 6.3 Face type

The physical face can be:

- triangular,
- quadrilateral.

This is represented by `dgFaceType`.

The face type affects:

- the reference face quadrature,
- how the physical face is flattened to 2D,
- how face Gauss points are mapped,
- how the face Jacobian is computed.

### 6.4 Flattened face points

`flattenedPoints_` stores 2D coordinates of the face vertices after flattening the physical 3D face into a local 2D plane.

This is useful because face quadrature is naturally defined on a 2D reference face, while the physical mesh face exists in 3D.

The function:

```cpp
flattenFace(...)
```

converts physical 3D face points into local 2D face coordinates.

The function:

```cpp
processFlatAndSortedPoints()
```

prepares the ordered flattened points used later for Gauss-point mapping and basis evaluation.

Developer note: if face Gauss points appear mirrored, rotated, or inconsistent between owner and neighbour cells, check the flattening and point-ordering logic.

### 6.5 `findGaussConnectivity()`

This function is called after all cells have updated face information.

Its role is to connect face Gauss points between:

- physical face coordinates,
- owner-cell reference coordinates,
- neighbour-cell reference coordinates.

This is why the constructor of `dgGeomMesh` calls it after `updateFaceInfo()` for all cells.

Correct order is important:

```text
create faces
create cells
update face owner/neighbour information
find face Gauss connectivity
compute face basis data
```

If `computeBasisAndDerivatives()` is called before `findGaussConnectivity()`, the face basis data may be computed at invalid or incomplete Gauss-point locations.

### 6.6 Face basis data

`dgGeomFace` stores two `basisData` objects:

```cpp
ownerBasisData_
neighborBasisData_
```

These contain basis values and derivatives evaluated at face Gauss points, but from the reference coordinates of each adjacent cell.

This is necessary because the same physical face can have different reference coordinates in the owner and neighbour cells.

For example:

```text
owner reference face:     eta3 = +1
neighbour reference face: eta1 = -1
```

The physical face is the same, but the reference location inside each cell is different.

### 6.7 `J2D_`: face Jacobian

`J2D_` stores the surface Jacobian at face Gauss points.

It is used in surface integration:

```text
integral_over_face flux * basis dS
```

At quadrature level, this becomes approximately:

```text
sum_over_gp flux_gp * basis_gp * weight_gp * J2D_gp
```

Developer note: if surface flux magnitude is wrong but the volume terms look correct, check `J2D_`, face normal direction, and face Gauss-point mapping.

### 6.8 Boundary information

`dgGeomFace` stores:

```cpp
patchID_
isBoundary_
isProcessorPatch_
```

These are needed because boundary conditions and processor communication need to treat different face types differently.

Typical cases:

| Face kind | Meaning |
|---|---|
| internal face | owner and neighbour cells are local real cells |
| physical boundary face | owner cell is real, neighbour state comes from boundary condition |
| processor face | owner cell is local, neighbour cell is on another processor |
| empty patch | normally ignored for 2D-style OpenFOAM cases |

## 7. `dgRefCell`: reference-cell data

Source files:

```text
src/mesh/dgGeomCell/dgRefCell.H
src/mesh/dgGeomCell/dgRefCell.C
```

`dgRefCell` stores reference-space data for one cell topology and one polynomial order.

It stores:

```cpp
label pOrder_;
dgCellType type_;
label nGauss_;
label nDof_;

List<vector> gaussP_;
List<scalar> wGauss_;

List<List<scalar>> basis_;
List<List<scalar>> dBasis_dEta1_;
List<List<scalar>> dBasis_dEta2_;
List<List<scalar>> dBasis_dEta3_;

mutable SquareMatrix<scalar> massMatrix_;
mutable bool massMatrixBuilt_;
List<scalar> massMatrixDiag_;
```

### 7.1 What depends on `dgRefCell`

Volume integration depends on `dgRefCell` because volume terms need:

- cell Gauss points,
- cell Gauss weights,
- basis values at Gauss points,
- basis derivatives at Gauss points,
- mass matrix or mass matrix diagonal.

Physical geometry such as volume Jacobian is not stored in `dgRefCell`. It is stored in `dgGeomCell` because it depends on the actual physical cell.

### 7.2 Generation functions

Important functions:

```cpp
generateCellGaussPointsAndWeights();
computeBasisAndDerivatives();
constructMassMatrixDiagonal();
constructMassMatrix() const;
```

The intended workflow is:

```text
1. Construct dgRefCell with pOrder and cell type.
2. Generate reference Gauss points and weights.
3. Evaluate basis functions and derivatives at those Gauss points.
4. Build mass matrix data when needed.
```

### 7.3 Lazy mass matrix

The full mass matrix is marked as mutable and has a flag:

```cpp
mutable SquareMatrix<scalar> massMatrix_;
mutable bool massMatrixBuilt_;
```

This means the mass matrix can be built on first request, even inside a `const` accessor.

This is a useful optimization because not every solver path needs the full matrix. Some operations only need the diagonal.

Developer note: lazy building is convenient on CPU, but it is not ideal for GPU transfer later. For GPU-oriented refactoring, it is usually better to build all required reference data explicitly during setup and then transfer plain arrays to the device.

## 8. `dgRefFace`: reference-face data

Source files:

```text
src/mesh/dgGeomFace/dgRefFace.H
src/mesh/dgGeomFace/dgRefFace.C
```

`dgRefFace` stores reference-face quadrature data and provides helper functions to compute basis data on faces.

Important members include:

```cpp
label pOrder_;
label nGauss_;
List<scalar> wGauss_;
List<vector2D> gaussP_2D_;
```

Important functions include:

```cpp
generateFaceGaussPointsAndWeights();
computeBasisAndDerivatives(...);
calcDuffyJacobian(...);
```

### 8.1 Why face reference data are separate from cell reference data

Cell quadrature and face quadrature are different:

- cell quadrature is 3D,
- face quadrature is 2D.

Even when a face belongs to a 3D cell, the surface integral is performed on a 2D surface.

Therefore, DGFoam keeps reference-face data in `dgRefFace` and reference-cell data in `dgRefCell`.

### 8.2 `computeBasisAndDerivatives()` on faces

The face version of `computeBasisAndDerivatives()` receives:

```cpp
const List<vector>& etaPt
const dgCellType cellType
```

Here, `etaPt` is not a generic 2D point. It is the list of face Gauss points expressed in the reference coordinates of a 3D cell.

This is why `dgGeomFace` must first determine `gaussPointsOwner_` and `gaussPointsNeighbor_`. Only after that can it ask `dgRefFace` to compute basis values for the owner and neighbour side.

## 9. Enums: cell type, face type, face position

### 9.1 `dgCellType`

`dgCellType` tells the code what reference element should be used.

Typical values are:

```text
HEX
PRISM
TET
PYRAMID
NONE
```

It controls:

- reference-cell quadrature,
- basis-function formula,
- Jacobian calculation,
- local face-position mapping.

### 9.2 `dgFaceType`

`dgFaceType` tells the code whether the physical face is triangular or quadrilateral.

Typical values are:

```text
TRI
QUAD
NONE
```

It controls:

- reference-face quadrature,
- flattened face handling,
- face Gauss-point mapping.

### 9.3 `dgFacePosition`

`dgFacePosition` tells the code which side of the reference cell a face belongs to.

For example, a face may correspond to:

```text
eta1 = -1
eta1 = +1
eta2 = -1
eta2 = +1
eta3 = -1
eta3 = +1
```

For prism, tet, and pyramid cells, the exact positions are more complex because the reference domains are not simple cubes. Therefore, DGFoam uses explicit mapping functions for each cell type.

Developer note: `dgFacePosition` is a sensitive part of the code. If it is wrong, numerical fluxes may use basis values from the wrong reference side.

## 10. Data flow during solver setup

A typical solver creates `dgGeomMesh` after reading or creating the OpenFOAM mesh.

The setup flow is:

```text
createTime
createMesh
createFields
create dgGeomMesh
create DG fields
run time loop
```

Inside `dgGeomMesh`, the mesh data are prepared once. Then other modules, such as DG fields, flux classes, and weak-form operators, reuse this prepared data.

The important dependency direction is:

```text
DG operators / fields
        |
        v
dgGeomMesh
        |
        +-- dgGeomCell
        |       +-- dgRefCell
        |
        +-- dgGeomFace
                +-- dgRefFace
```

The mesh module should not depend on solver equations such as Euler, Navier-Stokes, or energy equations. It should only prepare geometry and basis-related data.

## 11. Where to modify code for common tasks

### 11.1 Add a new cell type

Files to inspect:

```text
src/mesh/dgGeomCell/dgCellType.H
src/mesh/dgGeomCell/dgRefCell.C
src/mesh/dgGeomCell/dgGeomCell.C
src/mesh/dgGeomMesh/dgGeomMesh.C
src/math/basisFunctions
src/math/Jacobian
```

You need to add or update:

```text
1. New enum value in dgCellType.
2. Cell-type detection in dgGeomMesh and dgGeomCell.
3. Reference Gauss rule in dgRefCell.
4. Basis functions and derivatives.
5. Physical Jacobian calculation.
6. Face-position mapping.
7. Face basis evaluation for this cell type.
```

Do not only add the enum. The code must know how to integrate over the new reference cell and how to map each face.

### 11.2 Change polynomial order handling

Files to inspect:

```text
src/mesh/dgGeomMesh/dgGeomMesh.C
src/mesh/dgGeomCell/dgRefCell.C
src/mesh/dgGeomFace/dgRefFace.C
src/math/basisFunctions
```

Main points:

- `pOrder` is read from `system/dgSchemes`.
- `dgRefCell` uses `pOrder` to determine `nDof`, Gauss points, and basis data.
- `dgRefFace` uses `pOrder` to determine face Gauss rules.
- If `nDof` changes, field storage and restart files must also be consistent.

### 11.3 Change face orientation or face Gauss connectivity

Files to inspect:

```text
src/mesh/dgGeomFace/dgGeomFace.C
src/mesh/dgGeomFace/dgFacePosition.H
src/mesh/meshTools
src/mesh/dgGeomCell/dgGeomCell.C
```

Check these items carefully:

```text
1. local face ID from OpenFOAM cell shape,
2. conversion from local face ID to dgFacePosition,
3. owner-side reference Gauss points,
4. neighbour-side reference Gauss points,
5. physical face Gauss points,
6. J2D values,
7. face normal direction.
```

Useful debug output:

```cpp
face.printDebugInfo();
cell.printDebugInfo();
```

### 11.4 Change boundary-face treatment

Files to inspect:

```text
src/mesh/dgGeomMesh/dgGeomMesh.C
src/mesh/dgGeomFace/dgGeomFace.H
src/DGMethod/dgBoundaryFields
```

Mesh-level boundary data only identify boundary faces and patches. The actual boundary value should be handled in boundary-field classes, not inside the mesh class.

Keep this separation:

```text
mesh classes: identify boundary topology and geometry
boundary classes: compute boundary states or boundary flux data
```

### 11.5 Maintain the existing GPU bridge

CPU geometry retains OpenFOAM containers and shared reference objects.
`gSrc/gpuInterface/meshInterface/dgMeshGpuInterface.H` already converts them to
flat buffers and non-owning device views. Its implementation is split across
construction, buffer management, building, validation and view creation files.

`dgDeviceCellMeshView` and the corresponding face/whole-mesh views expose
types, offsets, connectivity, scalar basis tables, quadrature, mass diagonals
and compact derivative geometry. Keep those interfaces consistent whenever
CPU geometry changes. Per-type reference tables are shared; cell-local geometry
is selected through offsets. The GPU upload currently rejects processor patches.

When changing orientation or quadrature, check both CPU face addressing and
flattened owner/neighbour surface tables. See
[GPU Data Layout](gpu-data-layout-optimization.md).

---

## 12. Common bugs and where to look

### 12.1 Wrong flux sign on internal faces

Check:

```text
- face normal direction,
- owner/neighbour IDs,
- owner/neighbour face positions,
- mapping between owner and neighbour Gauss points.
```

Start from:

```text
dgGeomCell::updateFaceInfo()
dgGeomFace::findGaussConnectivity()
```

### 12.2 Correct cell solution but wrong surface flux

Check:

```text
- J2D_,
- face Gauss weights,
- ownerBasisData_,
- neighborBasisData_,
- physical face Gauss points.
```

### 12.3 Correct serial result but wrong parallel result

Check:

```text
- processor patches,
- assignFaceConnectivityToProcPatches(),
- neighbour-side data for processor faces,
- written/read processor face Gauss data.
```

### 12.4 Wrong mass matrix

Check:

```text
- dgRefCell basis values,
- dgRefCell weights,
- dgGeomCell J3D_,
- cell type,
- physical cell point ordering.
```

### 12.5 Crash for a new mesh

Check:

```text
- unsupported cell type,
- number of cell points,
- negative or zero face area,
- missing pOrder in system/dgSchemes,
- unsupported boundary patch type.
```

## 13. Practical debugging workflow

When debugging mesh-related problems, use this order:

```text
1. Print one cell with dgGeomCell::printDebugInfo().
2. Check cell type, points, volume, cell size, J3D.
3. Print its face labels and neighbour cell labels.
4. Print one face with dgGeomFace::printDebugInfo().
5. Check owner ID, neighbour ID, owner position, neighbour position.
6. Check physical face Gauss points.
7. Check owner and neighbour reference Gauss points.
8. Check J2D.
9. Check owner and neighbour basis data.
10. Compare serial and parallel for processor faces if needed.
```

A useful first test is a simple single-cell or two-cell mesh. For example:

```text
one hex cell
two hex cells sharing one internal face
one prism cell
one tet cell
one pyramid cell
```

This makes it easier to see wrong face ordering or wrong reference positions.

## 14. Design rules for future development

When modifying mesh classes, keep these rules:

1. `fvMesh` remains the source of physical mesh topology.
2. `dgGeomMesh` owns and connects DG mesh objects.
3. `dgGeomCell` handles physical-cell geometry and access to reference-cell data.
4. `dgGeomFace` handles physical-face geometry and owner/neighbour face data.
5. `dgRefCell` stores reference 3D cell data only.
6. `dgRefFace` stores reference 2D face data only.
7. Solver physics should not be added to mesh classes.
8. Boundary-condition values should not be computed inside mesh classes.
9. Parallel processor faces must be checked whenever face connectivity changes.
10. Data that depend only on type and polynomial order should be shared, not duplicated per cell.

## 15. Source references

Main files:

- [`src/mesh/dgGeomMesh/dgGeomMesh.H`](https://github.com/NamHaTran/DGFoam/blob/dgfoam_v1.01/src/mesh/dgGeomMesh/dgGeomMesh.H)
- [`src/mesh/dgGeomMesh/dgGeomMesh.C`](https://github.com/NamHaTran/DGFoam/blob/dgfoam_v1.01/src/mesh/dgGeomMesh/dgGeomMesh.C)
- [`src/mesh/dgGeomCell/dgGeomCell.H`](https://github.com/NamHaTran/DGFoam/blob/dgfoam_v1.01/src/mesh/dgGeomCell/dgGeomCell.H)
- [`src/mesh/dgGeomCell/dgGeomCell.C`](https://github.com/NamHaTran/DGFoam/blob/dgfoam_v1.01/src/mesh/dgGeomCell/dgGeomCell.C)
- [`src/mesh/dgGeomCell/dgRefCell.H`](https://github.com/NamHaTran/DGFoam/blob/dgfoam_v1.01/src/mesh/dgGeomCell/dgRefCell.H)
- [`src/mesh/dgGeomCell/dgRefCell.C`](https://github.com/NamHaTran/DGFoam/blob/dgfoam_v1.01/src/mesh/dgGeomCell/dgRefCell.C)
- [`src/mesh/dgGeomFace/dgGeomFace.H`](https://github.com/NamHaTran/DGFoam/blob/dgfoam_v1.01/src/mesh/dgGeomFace/dgGeomFace.H)
- [`src/mesh/dgGeomFace/dgGeomFace.C`](https://github.com/NamHaTran/DGFoam/blob/dgfoam_v1.01/src/mesh/dgGeomFace/dgGeomFace.C)
- [`src/mesh/dgGeomFace/dgRefFace.H`](https://github.com/NamHaTran/DGFoam/blob/dgfoam_v1.01/src/mesh/dgGeomFace/dgRefFace.H)
- [`src/mesh/dgGeomFace/dgRefFace.C`](https://github.com/NamHaTran/DGFoam/blob/dgfoam_v1.01/src/mesh/dgGeomFace/dgRefFace.C)
