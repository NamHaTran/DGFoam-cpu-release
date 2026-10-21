# Shared CPU compressible solver workflow

The main solver selects its fields, models and equation adapter. DGCore owns
numerical infrastructure and workflow; mathematical equation definitions stay
in the application, for example `DGCompressibleFoam/stateResiduals/` and
`DGCompressibleFoam/solveAuxiliaryEqn.H`.

- `dgCompressibleSystem` owns numerical managers and references the existing
  mesh/time, host field contexts, thermo, boundary manager and gravity. The
  caller retains their registry lifetime and construction order.
- `dgCompressibleStage` controls synchronization, residual clearing, all-cell
  DoF/Gauss/history passes, limiting, state reconstruction, CFL/LTS and mean
  adapters. It contains no application include or concrete equation class.
- `dgCompressibleRunControl` handles time-loop entry, PID/reporting, residual
  monitoring, convergence, final writes, quiet mode and normal output.
- `dgCompressibleEquationHooks` supplies the original core conservative BC,
  thermo reconstruction and thermo synchronization operations. It is an
  optional base for an application-defined equation adapter.

## User equation adapter

The application supplies `updateGradients()` and `assembleResiduals()` using
its existing equation files. Its adapter may inherit the default state hooks
or define `updateBoundary(cellI)`, `updatePrimitive(cellI)` and
`finishPrimitiveUpdate()` itself for extra transported variables. Stage
methods are templates: calls resolve to the concrete adapter with no virtual
call in cell/Gauss loops. Public system accessors return references to the
same state and managers; they do not copy field values.

`updateGradients()` can also run during CFL estimation when Physical diffusion
needs fresh gradients. It must therefore work before entry into the stage
loop, as in the original solver.

The main numerical loop is:

```cpp
while (control.loop())
{
    while (control.nextStage())
    {
        stage.prepare(equations);
        equations.updateGradients();
        equations.assembleResiduals();
        if (control.updateResiduals()) break;
        stage.advance(equations);
    }
    control.finishStep(stage, equations);
}
control.finalize();
```

The existing executable targets compile `dgCompressibleSystem.C` and
`dgCompressibleRunControl.C` from this shared directory. Other CPU solvers
can list these same sources, add this include directory and supply their own
adapter. Existing scalar-transport executables keep their previous workflow;
this change does not silently replace their additional state corrections.
