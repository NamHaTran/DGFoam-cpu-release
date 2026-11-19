# Build System

DGFoam uses OpenFOAM `wmake` for the CPU stack and CMake/CUDA for the main GPU
build. Both use the active OpenFOAM libraries and DGFoam output directories.
There is no root `Allwmake` or root `Allwclean` script in the current tree.

## 1. Environment

Load OpenFOAM before DGFoam:

```bash
source /path/to/OpenFOAM/etc/bashrc
source /path/to/DGFoam/etc/bashrc
cd "$DG_ROOT"
```

`etc/bashrc` requires `WM_PROJECT_DIR` and `WM_OPTIONS`. It sets
`DG_LIBBIN=$DG_ROOT/platforms/$WM_OPTIONS/lib` and
`DG_APPBIN=$DG_ROOT/platforms/$WM_OPTIONS/bin`, and puts the active directories
first in the library/executable search paths. See
[Environment Variables](environment-variables.md).

## 2. Root entry points

| Script | Action |
|---|---|
| `AllwmakeCPU` | Build CPU libraries, utilities and CPU solvers with wmake |
| `AllmakeGPU` | Configure CMake and build selected GPU targets |
| `AllmakeAll cpu` | CPU build |
| `AllmakeAll all` or `AllmakeAll cpu+gpu` | CPU prerequisites, then GPU build |
| `AllmakeAll gpu` | GPU build using existing CPU libraries |
| `AllwcleanCPU` | Clean CPU library and application build products |
| `AllcleanGPU clean` | Clean configured GPU targets and remove GPU outputs |
| `AllcleanGPU purge` | Also remove the selected CMake build directory |
| `AllcleanAll` | Combined cleanup; inspect its options before use |

Examples, from the repository root:

```bash
BUILD_JOBS=8 ./AllwmakeCPU
BUILD_JOBS=8 ./AllmakeAll all
```

`BUILD_JOBS` avoids the interactive job-count prompt. Without it, scripts use
an interactive choice or a default derived from `WM_NCOMPPROCS`/`nproc`.
GPU compilation must be performed outside the sandbox when working through
an agent under the project rules.

## 3. CPU library order

`AllwmakeCPU` invokes `src/Allwmake`, then
`DG_BUILD_GPU_SOLVERS=0 applications/Allwmake`.

`src/Allwmake` first refreshes `lnInclude` links and then builds:

| Order | Source | Library |
|---|---|---|
| 1 | `src/DGCore/DGFoam/idRegistry/` | `libDGFoamIdRegistry` |
| 2 | `src/DGCoreFields/` | `libDGCoreFields` |
| 3 | `src/mesh/` | `libDGMesh` |
| 4 | `src/thermophysicalModels/` | `libDGFluidThermophysicalModels` |
| 5 | `src/DGMethod/` | `libDGMethod` |

The ID registry must exist before libraries that register model families.
DGCoreFields precedes DGMesh because mesh code uses field symbols.
`src/math/` provides linked headers; it is not a separate `libDGMath` target.

Each CPU library uses `Make/files` for compiled sources/output and
`Make/options` for include paths/link dependencies. Use `$(DG_SRC)` and
`$(DG_LIBBIN)` rather than machine-specific paths.

## 4. CPU application hierarchy

```text
applications/Allwmake
├── utilities/Allwmake
└── solvers/Allwmake
    └── compressible/Allwmake
        ├── DGCompressibleFoam/Allwmake
        └── DGCompressibleScalarTransportFoam/Allwmake
```

The compressible dispatcher also has an optional `DG_BUILD_GPU_SOLVERS`
wmake branch. The root CPU script explicitly disables it; the root GPU build
uses CMake instead.

`DGCompressibleFoam/Allwmake` builds `derivedFunctionObjects/` before the
solver. Its `Make/files` lists:

```make
DGCompressibleFoam.C
../../../../src/DGCore/compressible/solver/dgCompressibleSystem.C
../../../../src/DGCore/compressible/solver/dgCompressibleRunControl.C
solver/dgCompressibleEquations.C

EXE = $(DG_APPBIN)/DGCompressibleFoam
```

Thus the shared solver workflow is compiled into the executable. It is not
an application-specific source hidden inside `libDGMethod`. Stage templates
are included from the shared solver headers.

For a local CPU rebuild after prerequisites exist:

```bash
cd "$DG_ROOT/applications/solvers/compressible/DGCompressibleFoam"
./Allwmake
```

Local `Allwmake`/`Allwclean` scripts remain valid even though the root scripts
have different names.

## 5. GPU prerequisites and targets

The root `CMakeLists.txt` requires CMake 3.24 and enables C++ and CUDA.
`cmake/DGFoamGpuCommon.cmake` finds CUDA, imports the existing OpenFOAM and
CPU DGFoam libraries, validates include paths, and supplies target options.
Build the CPU stack first when these libraries or `lnInclude` directories
are absent.

The GPU subdirectories define targets including:

| Target | Role |
|---|---|
| `DGGPUCore` | Core device support |
| `DGGPUThermophysicalModels` | CUDA thermophysical reconstruction and model dispatch |
| `DGGPUFluxSolvers` | CUDA numerical flux implementations |
| `DGGPUBoundaryFields` | CUDA physical boundary models |
| `DGGPUInterface` | Mesh/field/configuration bridges, time integration and limiters |
| `gDGCompressibleFoam` | Base GPU NSF executable |
| `gDGCompressibleScalarTransportFoam` | GPU NSF plus passive scalar executable |

The base executable compiles shared sources from
`gSrc/DGCore/compressible/solver/`, its equation adapter sources from
`solver/`, and its mathematical `.cu` sources from `NSFEqns/` and
`AuxiliaryEqns/`. The scalar target retains its explicit include workflow.

## 6. GPU build controls

```bash
BUILD_JOBS=8 ./AllmakeGPU
```

By default this builds both GPU solver executables and their dependencies.
The script configures with `--fresh` unless `CMAKE_FRESH=0` is set.

| Variable | Meaning/default in `AllmakeGPU` |
|---|---|
| `BUILD_DIR` | CMake build directory; defaults to `$DG_ROOT/build` |
| `GPU_TARGETS` | Space-separated targets; defaults to both GPU solvers |
| `GPU_TARGET` | Single-target fallback when `GPU_TARGETS` is unset |
| `DG_CUDA_ARCHITECTURES` | CUDA architecture list; script defaults to `all-major` |
| `CMAKE_ARGS` | Extra CMake configuration arguments |
| `CMAKE_FRESH` | `1` refreshes configuration; `0` reuses the cache |
| `DG_GPU_PROFILING` | Enables the script's dedicated profiling configuration |

For example:

```bash
BUILD_JOBS=8 GPU_TARGETS=gDGCompressibleFoam \
    DG_CUDA_ARCHITECTURES=120 ./AllmakeGPU
```

Choose an architecture supported by the installed toolkit and GPU. Direct
CMake configuration has its own cache defaults; the root script supplies its
architecture default explicitly. `OPENFOAM_VERSION_NUM` and
`WM_LABEL_SIZE_VALUE` are CMake cache settings; the current common configuration
also defines `WM_DP`. Check these against the OpenFOAM installation when
changing ABI or precision. Do not assume sourcing a different precision
implicitly changes every CMake definition.

## 7. Build modes and cleanup

Output directories follow `WM_OPTIONS`. Source the selected OpenFOAM mode,
then DGFoam again before building/running. `etc/bashrc` removes old DGFoam
platform paths from `PATH` and `LD_LIBRARY_PATH` before adding the active mode.

Profiling scripts are in `etc/`; `AllmakeGPU` requires the profiling environment
when `DG_GPU_PROFILING=1` and then uses `build/$WM_OPTIONS` to separate caches.

CPU cleanup uses `AllwcleanCPU`. GPU cleanup reads the selected build cache
and removes the corresponding GPU libraries and solver executables.
`AllcleanGPU purge` also removes `BUILD_DIR`; keep any files needed for analysis
outside that directory before selecting purge.

## 8. Adding build inputs

For a CPU model, add its `.C` to the owning library's `Make/files` and update
include/link dependencies as required. For a CPU solver, register its local
script in `applications/solvers/compressible/Allwmake` and the matching cleanup
script. See [Add a New Solver](add-new-solver.md).

For GPU code, list compiled `.cu`/`.C` sources and include/link dependencies
in the owning `CMakeLists.txt`. Register a new application in the parent
CMake file as well. Model manifests generate identities/dispatch but do not
replace build-system source registration.

## 9. Troubleshooting

| Symptom | Check |
|---|---|
| `wmake` missing | Source OpenFOAM first |
| Missing DGFoam header | Refresh the appropriate `lnInclude`; check target include paths |
| Missing imported CPU library during CMake configure | Build CPU prerequisites in the same active environment |
| Undefined registration/model symbols | Source list, ID-registry link dependency and manifest registration |
| Runtime shared-library failure | `DG_LIBBIN`, active `WM_OPTIONS` and `LD_LIBRARY_PATH` |
| GPU compile uses old options | Selected `BUILD_DIR`, cache definitions and `CMAKE_FRESH` |
| Base solver edits have no effect | Edit the active shared workflow or equation adapter, rather than a retained legacy include |
