# Environment Variables

`etc/bashrc` derives DGFoam paths from its own location and the active OpenFOAM
build. Load OpenFOAM first:

```bash
source /path/to/OpenFOAM/etc/bashrc
source /path/to/DGFoam/etc/bashrc
```

It requires `WM_PROJECT_DIR` and `WM_OPTIONS`; missing values stop setup.

## 1. DGFoam paths

| Variable | Value | Use |
|---|---|---|
| `DG_ROOT` | Detected repository root | Source/build entry points |
| `DG_SRC` | `$DG_ROOT/src` | CPU source and wmake include paths |
| `DG_APP` | `$DG_ROOT/applications` | Solvers and utilities |
| `DGFOAM_TUTORIALS` | `$DG_ROOT/tutorials` | Tutorial cases |
| `DG_THIRD_PARTY` | `$DG_ROOT/thirdPartySources` | Bundled dependencies |
| `DG_LIBBIN` | `$DG_ROOT/platforms/$WM_OPTIONS/lib` | DGFoam shared-library output |
| `DG_APPBIN` | `$DG_ROOT/platforms/$WM_OPTIONS/bin` | Executable output |

GPU source is under `$DG_ROOT/gSrc`; `etc/bashrc` does not define a separate
`DG_GSRC` variable.

## 2. OpenFOAM build environment

| Variable | Role |
|---|---|
| `WM_PROJECT_DIR` | OpenFOAM installation |
| `WM_OPTIONS` | Active platform/ABI/build-mode directory name |
| `WM_COMPILE_OPTION` | OpenFOAM compilation mode |
| `WM_NCOMPPROCS` | Fallback parallel build job count |
| `FOAM_SRC` | OpenFOAM source include roots used by CMake |
| `FOAM_LIBBIN` | OpenFOAM library directory |
| `FOAM_MPI` | Pstream library subdirectory selected by GPU CMake configuration |

Use the same OpenFOAM ABI, label width and precision when building CPU/GPU
components. `cmake/DGFoamGpuCommon.cmake` has explicit definitions/cache settings
for the GPU targets, including `WM_DP`, `WM_LABEL_SIZE_VALUE` and
`OPENFOAM_VERSION_NUM`; inspect them when changing the OpenFOAM build.

## 3. Search paths and changing build mode

`etc/bashrc` uses OpenFOAM's `foamCleanPath` to remove previous DGFoam
`platforms/` entries, then prepends the active `DG_APPBIN` to `PATH` and
`DG_LIBBIN` to `LD_LIBRARY_PATH`. This prevents an old DGFoam build mode from
being selected ahead of the current one.

After switching the OpenFOAM environment or mode, source DGFoam again. Build
products remain separated by `WM_OPTIONS`; CMake cache selection also matters
for GPU builds. Profiling setup scripts are provided in `etc/`.

## 4. Build controls

| Variable | Meaning |
|---|---|
| `BUILD_JOBS` | Parallel job count for root CPU/GPU scripts |
| `DG_BUILD_GPU_SOLVERS` | Optional wmake GPU branch in the compressible application dispatcher; root CPU script sets it to `0` |
| `BUILD_DIR` | GPU CMake build directory, default `$DG_ROOT/build` |
| `GPU_TARGETS` / `GPU_TARGET` | GPU executable/target selection |
| `DG_CUDA_ARCHITECTURES` | Architecture argument supplied by `AllmakeGPU`; default `all-major` |
| `CMAKE_ARGS` | Extra configuration arguments passed by `AllmakeGPU` |
| `CMAKE_FRESH` | Default `1`; set `0` to reuse configuration |
| `DG_GPU_PROFILING` | Enable the root GPU script's profiling setup; requires the profiling environment |

These build controls are read by scripts; they are not all exported by
`etc/bashrc`. See [Build System](build-system.md) for defaults and commands.

## 5. Check the active environment

```bash
echo "$DG_ROOT"
echo "$WM_OPTIONS"
echo "$DG_LIBBIN"
echo "$DG_APPBIN"
command -v wmake
command -v DGCompressibleFoam
command -v gDGCompressibleFoam
```

A solver is found only after its corresponding build exists. Missing shared
libraries usually indicate mismatched build mode, missing CPU prerequisites
or an incorrect `LD_LIBRARY_PATH`.

Use `BUILD_JOBS=8 ./AllwmakeCPU` for a full CPU build from the root, or
`BUILD_JOBS=8 ./AllmakeAll all` for CPU then GPU. Local module/application
`Allwmake` scripts still exist; there is no root `Allwmake` script.
