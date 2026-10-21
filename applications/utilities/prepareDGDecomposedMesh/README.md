# Canonical DG cell frames

Run `prepareDGDecomposedMesh` in serial on the undecomposed case after
`decomposePar` and before starting a parallel DG solver:

```sh
decomposePar
prepareDGDecomposedMesh
mpirun -np 4 DGCompressibleFoam -parallel
```

For every processor, the utility writes these files in `constant/polyMesh`:

- `dgCellVertexLabels`: one list per local cell, containing local point IDs in
  the undecomposed cell's model order. This ordering is independent of p-order.
- `dgFacePhysicGauss` and `dgFaceJacobian`: common physical quadrature ordering
  and surface Jacobians for processor faces. Regenerate these after changing
  p-order.

Geometry metadata is always written with round-trip precision for `scalar`
(17 significant digits in a double-precision build), independently of
`controlDict/writePrecision`. Regenerate metadata written by older versions
with a low output precision before comparing serial and parallel solutions.
Changing `writePrecision` alone does not restore digits in existing files.

Regenerate all three files after changing the mesh or its decomposition. The
current utility supports the individual `processorN` directory layout.

`dgGeomMesh` reads the vertex ordering before building any cell geometry.
`dgGeomCell` uses one canonical shape for both its vertices and its model-face
ordering. Cell maps, face positions, Jacobians, basis values and derivatives
therefore refer to the same frame as the corresponding undecomposed cell.
The GPU mesh interface already copies these ordered points, faces and basis
data from the CPU mesh; the point-ID metadata is only needed on the host.

A processor mesh without valid cell metadata fails explicitly. Vertex counts,
membership, uniqueness, face connectivity, face orientation and cell Gauss
Jacobians are checked when constructing DG cells.

## Modal fields and restart

New parallel results store each `*_dofN` in the corresponding undecomposed
cell's basis. Standard `reconstructPar` can therefore gather those coefficients
without a modal transformation. The reconstructed fields can be used by
`dgToVTKLagrange` or decomposed again with another processor count, provided
the undecomposed mesh and its cell frames are unchanged.

Existing parallel results produced with processor-local cell frames are not
converted by this utility. Do not restart those results with the new geometry
or interpret them as canonical coefficients. Regenerating mesh metadata does
not establish which basis an existing field uses; that cannot be inferred from
the `*_dofN` files alone. Start from initial fields expressed in the original
undecomposed basis. No legacy-results conversion utility is included.

## Validation after building

Use a copy of a case and perform the following checks:

1. Map each entry of `dgCellVertexLabels` through `pointProcAddressing`. It must
   equal the original cell's ordered shape vertices, using `cellProcAddressing`
   to identify that cell. Check the ordered faces through `faceProcAddressing`
   as well, accounting for its sign and one-based addressing.
2. For a known polynomial, compare the reconstructed value and physical
   gradient at identical physical points before and after decomposition.
   Include nonzero higher modes and cells touching processor boundaries.
3. Reconstruct the decomposed modal fields and compare their internal values
   with the originals. Repeat with a different processor count and p-order.
4. Compare reconstructed VTK values with values exported from the processor
   meshes at the same physical locations.
5. On a disposable copy, remove the metadata or introduce invalid vertex
   counts, repeated vertices, foreign vertices or reversed face orientation.
   Mesh construction must reject the invalid input.

These checks concern geometry and field representation. A serial/parallel
time-integration comparison additionally depends on consistent stage traces;
this change does not alter the time-integration algorithm.
