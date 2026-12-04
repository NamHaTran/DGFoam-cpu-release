# DG residual monitoring

CPU and GPU solvers sample the assembled spatial residual once per outer
iteration, at stage zero before the conservative fields are updated. For each
scalar or vector component, the monitor uses

```text
raw = sqrt(globalSum_over_cells_and_DOF(R[i]^2 / massDiag[i]) / globalVolume)
normalized = raw / reference
```

The mass matrix is assumed diagonal. The residual is not multiplied by the
physical or local pseudo time step. All vector components have independent
references. CPU and GPU use the same host monitor and global MPI reductions.

The reference is the maximum raw residual over the first five samples and is
then fixed. During warmup the current running reference is used and output is
labelled accordingly. A component that stays zero has normalized residual zero;
its first nonzero sample initializes its reference, even after warmup. Residuals
are never clipped: an increase above the startup reference is displayed above 1.

## Solution control

Add this block to `system/dgSolution`:

```foam
solutionControl
{
    tolerances
    {
        rho     1e-5;
        rhoU    (1e-6 1e-8 1e-5);
        E       1e-5;
    }
}
```

Vector tolerances must contain three values in `(x y z)` order. Here `rhoUx`,
`rhoUy` and `rhoUz` use `1e-6`, `1e-8` and `1e-5`, respectively. Scalar input
for a vector field is not supported. Scalar fields retain scalar tolerances.
Additional conservative fields can be selected by their registered field names.
Only selected fields participate in the stopping condition; other fields are
reported as `monitor only`. An absent dictionary, absent tolerance block, or no
matching tolerance leaves the solver in monitoring-only mode. Selected
tolerances must be finite and strictly positive.

After warmup, all selected components must remain at or below tolerance for
20 consecutive samples. A failed sample resets the counter. Invalid residuals,
nonpositive mass entries or volumes, and non-finite reductions are errors, not
convergence. This criterion measures steady residual convergence, not spatial
accuracy or convergence of a physically unsteady flow.

The solvers stop before updating the state that passed the criterion. GPU
fields are downloaded first. `runTime.writeAndEnd()` controls the final write
and termination, including when the normal write interval has not been reached.
The outer loop returns through `runTime.run()` for runtime end processing.
The simulation time printed in the residual history is the current outer-loop
runtime label; stage-zero residuals evaluate the input state of that iteration.

## History and restart

The master rank writes to
`postProcessing/dgResiduals/<first-sample-time>/residuals.dat`. Each row contains
the current simulation time, time-step size, cumulative solver CPU time in
seconds, one normalized residual per conservative component (matching the log),
the warmup flag, and the consecutive convergence count.

Raw residual values are reported alongside the normalized values on the terminal
for both CPU and GPU solvers. A separate master-only history is written to
`postProcessing/dgResiduals/<first-sample-time>/residuals_raw` using 16-digit stream
precision. Its columns match the normalized history, but the conservative
component columns contain raw mass-weighted RMS residuals. Each row is flushed
after the sample. Raw and normalized histories share the same directory.
Both histories follow the solver's existing history-output enable/quiet setting.

Normalization references and the sample count are registered as
`<time>/uniform/dgResidualMonitorState` and written with the solution by runtime.
A restart with the same component list restores these references, including an
unfinished warmup. CPU and GPU use the same component ordering and state format.

The consecutive convergence count and effective component tolerances are also
saved. Restart continues the saved count when the selected components and their
tolerances match. A changed selection or tolerance resets only the count, while
retaining the normalization references. Older state files without a saved count
start counting from zero. The first new sample is checked normally: a failing
sample resets the count, and a passing sample advances it toward 20.
