// Artificial-diffusion model shared by compressible solvers.
// It must be created before dgFluxSolverManager so muAV is registered before
// artificial-diffusion flux models inspect the object registry.
dgArtificialDiffusionNonSmooth artificialDiffusionNonSmooth
(
    dgMesh,
    stateFields.conservative.rho(),
    stateFields.primitive.U(),
    stateFields.thermophysical.a()
);
