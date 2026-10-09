# DG performance report

Add this block to `system/controlDict` for `DGCompressibleFoam` or
`gDGCompressibleFoam`:

```foam
performanceReport
{
    enabled     true;
    warmupSteps 10;
    nSteps      100;
    nEq         5;
    file        performance.dat;
}
```

The block is optional and disabled by default. `warmupSteps` defaults to 0;
`nSteps` defaults to 100. The solver measures up to `nSteps` complete steps,
appends one data row in the case root on the master rank, and reports a shorter
window if the run ends after measurement has begun. Set `endTime` to allow the
warmup and requested measured steps. During warmup and measurement, the solver
suppresses per-step logging and field writes. Normal output resumes after the
report is written.

`nDofs` is the sum of **spatial** DG DOFs over all cells and ranks. For a
compressible 3D run, `nEq` defaults to 5; it affects `nUnknowns` only. The
performance index follows the FLEXI convention:

```text
PID_s = wallTime_s * nProcs / (nDofs * nSteps * nRKStages)
```

`wallTime_s` uses the maximum elapsed rank time between MPI barriers. It
includes integration, communication, and time-step calculation, but excludes
mesh setup and field output. On GPU runs, `deviceTime_s` is the maximum across
ranks of the sum of CUDA event durations transferred to the host after each
measured step. It is diagnostic only; PID always uses `wallTime_s`.
