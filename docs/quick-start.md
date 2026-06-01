# Quick start: forwardStep

This guide shows how to copy the `forwardStep` tutorial case into a separate run directory and execute it with the `Allrun` script.

## 1. Problem description

The `forwardStep` tutorial simulates compressible air flow through a channel with a sudden forward-facing step. The incoming flow enters from the left, passes over the step, and exits through the outlet on the right.

![Forward step boundary-condition schematic](images/quick-start/forwardStep_BCDescription.png)

The figure is a schematic of the geometry and boundary placement. The numerical values used by the current case are read from the case dictionaries.

The case uses `DGCompressibleFoam` with a density-based conservative thermodynamic model, an ideal-gas equation of state, constant `Cp`, and Sutherland transport. The main boundary-condition setup is:

| Patch | Boundary condition | Purpose |
|---|---|---|
| `inlet` | `compressible::fixedValue` | Prescribes the incoming pressure, temperature, and velocity |
| `outlet` | `compressible::RiemannInvariantBC` | Allows the supersonic/compressible flow to leave the domain |
| `top`, `bottom` | `compressible::symmetry` | Represents symmetry boundaries of the channel |
| `obstacle` | `compressible::slipWall` | Represents the forward-step wall |
| `symmetryZ0`, `symmetryZ05` | `compressible::symmetry` | Keeps the thin 3D mesh equivalent to a 2D setup |

The air model in `constant/thermophysicalProperties` uses:

| Property | Value |
|---|---|
| Molecular weight | `28.97 kg/kmol` |
| `Cp` | `1004.5 J/(kg K)` |
| Sutherland coefficient `As` | `1.458e-06 kg/(m s K^0.5)` |
| Sutherland temperature `S` | `110.4 K` |
| Prandtl number `Pr` | `0.72` |

The initial and inlet state is defined in `constant/boundaryConditions`:

```foam
p  101325;
T  300;
U  (1041.572496421631 0 0);
```

## 2. Prepare the environment

Open a terminal and source the OpenFOAM/DGFoam environment before running the case. For example:

```sh
source /opt/openfoam*/etc/bashrc
```

If your DGFoam installation uses a different setup path, source the same environment file that you normally use to build and run DGFoam.

Check that the solver and required utilities are available in your `PATH`:

```sh
which DGCompressibleFoam
which generateDGInitialFields
which prepareDGDecomposedMesh
```

## 3. Copy the tutorial case to a run directory

It is recommended to avoid running the case directly inside the DGFoam source tree. Copy it to `$FOAM_RUN` or another working directory:

```sh
mkdir -p "$FOAM_RUN"
cp -r $DGFOAM_TUTORIALS/DGCompressibleFoam/forwardStep "$FOAM_RUN/"
cd "$FOAM_RUN/forwardStep"
```

If `$FOAM_RUN` is not defined, use any working directory. For example:

```sh
mkdir -p ~/OpenFOAM/run
cp -r $DGFOAM_TUTORIALS/DGCompressibleFoam/forwardStep ~/OpenFOAM/run/
cd ~/OpenFOAM/run/forwardStep
```

## 4. Run the case with Allrun

From inside the case directory, run:

```sh
./Allrun
```

The `Allrun` script performs the following steps automatically:

1. Generates the mesh with `blockMesh`
2. Creates the initial DG fields with `generateDGInitialFields`
3. Decomposes the domain with `decomposePar -force`
4. Prepares the decomposed DG mesh with `prepareDGDecomposedMesh`
5. Runs `DGCompressibleFoam` in parallel with 4 processes
6. Reconstructs the results with `reconstructPar`
7. Removes the `processor*` directories

All logs are written to the `log/` directory.

## 5. Check the results and post-process

Inspect the log files to check whether the case completed successfully or failed:

```sh
ls log
tail -n 50 log/log.DGCompressibleFoam
```

To view the results in ParaView, open the case with:

```sh
paraFoam
```

After the case is loaded, select the OpenFOAM case object in the Pipeline Browser and click **Apply**. In some ParaView versions, the mesh and fields may appear as scattered points or may not be rendered correctly. If this happens, apply the **Cell Data to Point Data** filter to the case object.

![ParaView display before applying Cell Data to Point Data](images/quick-start/forwadStep_visualError.png)

After applying the filter, select the `CellDatatoPointData` object in the Pipeline Browser. The reconstructed field should now be displayed as a continuous result over the forward-step geometry.

![ParaView display after applying Cell Data to Point Data](images/quick-start/forwardStep_cellDataToPointData.png)

The reconstructed time directories contain both DG degree-of-freedom fields and cell-averaged fields. A typical result directory looks like this:

![Forward step result fields](images/quick-start/forwardStep_resultsFolder.png)

The main output fields are:

| Field name | Meaning |
|---|---|
| `rho_dof<i>`, `rhoU_dof<i>`, `E_dof<i>` | DG solution values for the `i`-th degree of freedom |
| `rho`, `rhoU`, `E` | Cell-averaged density, momentum, and total energy |
| `p`, `T`, `U` | Cell-averaged pressure, temperature, and velocity reconstructed from the conservative fields |
| `theta1`, `theta2` | Positivity-preserving limiter coefficients |
| `limitedCell` | Limiter marker: `1` means the cell is not limited, `0` means the cell is limited |

## 6. Clean the case

To remove generated results and logs:

```sh
./Allclean
```

Then run the case again if needed:

```sh
./Allrun
```

## Notes

- `Allrun` runs the solver in parallel with `mpirun -n 4`, so MPI must be available and the machine should be able to launch at least 4 processes.
- To change the number of processes, edit the `mpirun -n 4 DGCompressibleFoam -parallel` line in `Allrun` and update `numberOfSubdomains` in `system/decomposeParDict` to match.
- Run the tutorial from a copied case directory to avoid modifying the original files in the repository.
