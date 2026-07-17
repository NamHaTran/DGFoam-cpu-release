// Refresh artificial viscosity once before assembling the current stage.
const bool artificialDiffusion = artificialDiffusionNonSmooth.enabled();
const dgField<scalar>& muAV =
    artificialDiffusion
  ? artificialDiffusionNonSmooth.updateMuAV()
  : artificialDiffusionNonSmooth.muAV();
