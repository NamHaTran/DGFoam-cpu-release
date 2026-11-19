# Running Cases

This page explains the usual steps for running a DGFoam case. The parallel examples use CPU `DGCompressibleFoam`. CPU scalar transport follows the same mesh/decomposition workflow with its additional field setup. GPU solvers use an undecomposed case; the current GPU mesh interface rejects processor boundaries.

Most tutorial cases provide an `Allrun` script. For the `forwardStep` tutorial, the script is:

```sh
mkdir log
blockMesh > log/log.blockMesh 2>&1 || exit 1
generateDGInitialFields > log/log.generateDGInitialFields 2>&1 || exit 1
decomposePar -force > log/log.decomposePar 2>&1 || exit 1
prepareDGDecomposedMesh > log/log.prepareDGDecomposedMesh 2>&1 || exit 1
mpirun -n 4 DGCompressibleFoam -parallel > log/log.DGCompressibleFoam 2>&1 || exit 1
reconstructPar > log/log.reconstructPar 2>&1 || exit 1
rm -rf processor*
```

Run the script from inside the case directory:

```sh
./Allrun
```

All command output is redirected into files under `log/`. If any command fails, `|| exit 1` stops the script immediately instead of continuing with invalid intermediate files.

---

## 1. Before Running

Source the OpenFOAM and DGFoam environment that was used to build the code:

```sh
source /path/to/OpenFOAM/etc/bashrc
source /path/to/DGFoam/etc/bashrc
```

Then check that the solver and DGFoam utilities are available:

```sh
which DGCompressibleFoam
which generateDGInitialFields
which prepareDGDecomposedMesh
```

For a parallel run, also check that MPI is available:

```sh
which mpirun
```

The case should contain the usual OpenFOAM directories:

```text
0/
constant/
system/
```

For the parallel workflow shown above, `system/decomposeParDict` must exist and its `numberOfSubdomains` entry must match the number passed to `mpirun -n`.

---

## 2. Step-by-Step Parallel Run

### 2.1 Create the log directory

```sh
mkdir log
```

This creates a directory for command logs. The tutorial script uses `mkdir log`, which fails if `log/` already exists. When rerunning a case, remove the old log directory first or use `mkdir -p log` in a custom script.

### 2.2 Generate the mesh

```sh
blockMesh > log/log.blockMesh 2>&1 || exit 1
```

`blockMesh` reads:

```text
system/blockMeshDict
```

and writes the mesh to:

```text
constant/polyMesh/
```

Check `log/log.blockMesh` if the mesh is not generated. Common problems are invalid vertex numbering, inconsistent block definitions, or patch names that do not match the boundary-condition dictionaries.

### 2.3 Generate initial DG fields

```sh
generateDGInitialFields > log/log.generateDGInitialFields 2>&1 || exit 1
```

`generateDGInitialFields` creates the initial conservative DG fields in the `0/` directory. For `DGCompressibleFoam`, these are typically:

```text
0/rho_dof0
0/rhoU_dof0
0/E_dof0
```

The utility uses the primitive initial state and boundary setup from:

```text
constant/boundaryConditions
```

Run this step after the mesh exists, because field files need the mesh patches and cell layout.

### 2.4 Decompose the OpenFOAM mesh and fields

```sh
decomposePar -force > log/log.decomposePar 2>&1 || exit 1
```

`decomposePar` reads:

```text
system/decomposeParDict
```

and creates processor directories:

```text
processor0/
processor1/
processor2/
processor3/
```

The `-force` option overwrites existing processor directories. The number of processor directories follows `numberOfSubdomains`.

### 2.5 Prepare the decomposed DG mesh

```sh
prepareDGDecomposedMesh > log/log.prepareDGDecomposedMesh 2>&1 || exit 1
```

`prepareDGDecomposedMesh` is a DGFoam utility that must be run after `decomposePar` and before a parallel DG solve. It prepares the decomposed processor meshes for the DG geometry layer, including processor-side DG connectivity and ordering required by the solver.

If this step fails, check that `decomposePar` completed successfully and that all expected `processor*/` directories exist.

### 2.6 Run the solver in parallel

```sh
mpirun -n 4 DGCompressibleFoam -parallel > log/log.DGCompressibleFoam 2>&1 || exit 1
```

This starts `DGCompressibleFoam` on 4 MPI ranks. The `-parallel` option tells OpenFOAM and DGFoam to read from the decomposed `processor*/` directories instead of the undecomposed case.

The number after `-n` must match `numberOfSubdomains` in `system/decomposeParDict`. For example, if `decomposeParDict` contains:

```text
numberOfSubdomains 8;
```

then run:

```sh
mpirun -n 8 DGCompressibleFoam -parallel
```

The main solver log is:

```text
log/log.DGCompressibleFoam
```

Use this file to check time-step progress, limiter messages, Courant numbers, runtime-selection errors, and floating-point failures.

### 2.7 Reconstruct the parallel result

```sh
reconstructPar > log/log.reconstructPar 2>&1 || exit 1
```

`reconstructPar` gathers fields from `processor*/` directories and writes reconstructed time directories in the main case directory. This is useful for visualization and post-processing tools that expect a single undecomposed case.

Run this after the solver completes. If reconstruction fails, check that all processor directories contain the same written time directories.

### 2.8 Remove processor directories

```sh
rm -rf processor*
```

This removes the decomposed processor directories after reconstruction. It keeps the case directory smaller and leaves the reconstructed result in the main time directories.

Do not remove `processor*/` before `reconstructPar` if you need reconstructed results. Do not remove them if you plan to continue the same parallel run without decomposing again.

---

## 3. Serial Run

For small tests, a serial run is simpler:

```sh
mkdir -p log
blockMesh > log/log.blockMesh 2>&1 || exit 1
generateDGInitialFields > log/log.generateDGInitialFields 2>&1 || exit 1
DGCompressibleFoam > log/log.DGCompressibleFoam 2>&1 || exit 1
```

The serial workflow does not use:

```text
decomposePar
prepareDGDecomposedMesh
mpirun
reconstructPar
```

Use serial runs for very small debugging cases, checking dictionary syntax, or testing a new boundary condition on a minimal mesh.

---

## 4. Rerunning a Case

When rerunning from scratch, remove generated output first:

```sh
rm -rf log processor* constant/polyMesh postProcessing
foamListTimes -rm
```

Then rerun the script. `foamListTimes -rm` removes generated time directories while keeping the initial `0/` directory. If `foamListTimes` is not available, remove generated time directories manually and be careful not to delete `0/`.

If you want to continue from the latest written time, keep the time directories and check:

```text
system/controlDict
```

Typical restart entries are:

```text
startFrom latestTime;
```

For a parallel restart, decompose the latest fields again if `processor*/` directories were removed.

---

## 5. Checking Logs

After a run, inspect the logs:

```sh
ls log
tail -n 50 log/log.blockMesh
tail -n 50 log/log.generateDGInitialFields
tail -n 100 log/log.DGCompressibleFoam
```

Useful checks:

| Log file | What to check |
|---|---|
| `log/log.blockMesh` | Mesh generation, patch names, block quality |
| `log/log.generateDGInitialFields` | Initial field creation and boundary-condition consistency |
| `log/log.decomposePar` | Number of processor domains and decomposition errors |
| `log/log.prepareDGDecomposedMesh` | DG processor-mesh preparation |
| `log/log.DGCompressibleFoam` | Time loop, CFL, limiter output, runtime errors |
| `log/log.reconstructPar` | Reconstructed time directories and missing processor data |

If a script stops, open the last log file written. The failing command is usually the command whose log ends with an error.

---

## 6. Common Problems

| Symptom | Likely cause |
|---|---|
| `mkdir: cannot create directory 'log'` | `log/` already exists; remove it or use `mkdir -p log` |
| `generateDGInitialFields` fails | Missing or inconsistent `constant/boundaryConditions`, missing mesh, or patch-name mismatch |
| `prepareDGDecomposedMesh` fails | `decomposePar` was not run successfully, or processor directories are incomplete |
| Solver reports wrong number of processors | `mpirun -n` does not match `numberOfSubdomains` |
| Solver cannot find fields | Initial DG fields were not generated or were not decomposed |
| `reconstructPar` fails | Processor directories were removed too early or processor time directories are inconsistent |

## GPU runs

Prepare an undecomposed mesh and initial conservative fields, provide
`system/gpuConfig`, and run `gDGCompressibleFoam` directly:

```sh
mkdir -p log
blockMesh > log/log.blockMesh 2>&1 || exit 1
generateDGInitialFields > log/log.generateDGInitialFields 2>&1 || exit 1
gDGCompressibleFoam > log/log.gDGCompressibleFoam 2>&1 || exit 1
```

The required policy dictionary contains a positive work count, for example:

```foam
policySettings
{
    gaussPointsPerThread 1;
}
```

Do not apply the CPU `decomposePar`/MPI sequence to the current GPU solver.
The base CPU/GPU pair shares residual-based convergence and performance-report
controls; see [Solver Settings](solver-settings.md). A converged run forces a
final write even when the scheduled output time has not been reached.
