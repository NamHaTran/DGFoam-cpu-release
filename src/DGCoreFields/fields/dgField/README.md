# OpenFOAM mean adapters

DG DoFs, Gauss values, and computational backing fields retain their existing
representation. `dgField` stores dimensions solely for its mean volume fields;
DG arithmetic never uses this metadata. Omitting dimensions retains `dimless`.

```cpp
dgField<vector> U(io, dgMesh, dimVelocity, false, true);
```

This creates `U_Mean` with velocity dimensions, available to function objects
in memory and on disk. Temporary volume-mean exports use the same metadata.
DoF backing fields are not relabelled. `meanDimensions()` returns the stored
metadata; the GPU interface exposes it on the host without transferring it to
kernels. Existing constructors taking boolean flags remain supported.

The common CPU/GPU NSF setup supplies dimensions for `rho_Mean`, `rhoU_Mean`,
`E_Mean` (energy per volume), `p_Mean`, `T_Mean`, and `U_Mean`. Passive scalar
setup treats `s` as dimensionless and `rhos` as density.

A field constructed with `declareMeanField=true` owns a registered volume field
named `<DG name>_Mean`. For example, `U` is a `dgField<vector>` and `U_Mean` is
a `volVectorField`. Use the latter name in standard OpenFOAM function objects.
The suffix denotes a spatial cell average, not a time average.

Cell values use volume quadrature. Physical boundary values use surface
quadrature of DG middle traces. Constraint patch types are supplied by the
OpenFOAM volume-field constructor. Local mean updates assign each processor
face the mean of its local owner cell. DG field writes refresh these values,
so processor boundary values in the output equal the local owner-cell means.
Coupled evaluation for function objects can subsequently exchange adjacent
cell averages through the OpenFOAM patch-field interfaces.

`updateMeanFieldCellIfPresent()` and `updateMeanField()` refresh values locally.
`syncMeanField()` refreshes an existing adapter and evaluates only its coupled
patches. Call it collectively, outside cell loops, in the same order on all
ranks. `dgField<Type>::syncMeanFields(mesh)` visits registered fields of that
type in sorted name order; `syncMeanFields.H` dispatches all supported types.
Do not introduce MPI communication into per-object writes, whose order need
not match across ranks.

The CPU compressible solvers refresh physical boundary traces and mean
adapters during initialization (also for `-dgPostProcess`) and after the stage
loop, before output and the next `Time::run()` function-object execution.
The GPU solvers refresh device boundary traces and download current fields
for output and on every step when `controlDict` contains `functions`, including
the initial state. DoF-backed fields reconstruct volume Gauss values from the
downloaded DoFs, since cached device Gauss values can belong to a stage input.

Example in `system/controlDict`:

```foam
functions
{
    meanExtrema
    {
        type            fieldMinMax;
        libs            (fieldFunctionObjects);
        fields          (rho_Mean U_Mean p_Mean T_Mean);
        executeControl  timeStep;
        executeInterval 1;
        writeControl    writeTime;
    }
}
```

Only fields created with a persistent mean adapter are available this way.
The mean adapters retain `NO_WRITE`; DG field output or an explicit function
object write exports them. OpenFOAM derivatives of these adapters remain FVM
derivatives of cell averages.
