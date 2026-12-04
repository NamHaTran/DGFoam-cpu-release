# CPU build system

Source OpenFOAM, then source `etc/bashrc` from this repository.

```bash
BUILD_JOBS=8 ./AllwmakeCPU
./AllwcleanCPU
```

`AllwmakeCPU` builds the libraries in `src/`, then the utilities and solvers in
`applications/`. The CPU solvers are `DGCompressibleFoam` and
`DGCompressibleScalarTransportFoam`. Builds use OpenFOAM `wmake` and the active
OpenFOAM precision, label size and compile mode. Outputs are placed under
`platforms/$WM_OPTIONS/`.
