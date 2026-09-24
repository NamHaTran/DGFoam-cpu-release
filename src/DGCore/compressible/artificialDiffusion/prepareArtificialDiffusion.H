// Refresh artificial viscosity once before assembling the current stage.
const bool artificialDiff = artificialDiffNonSmooth.enabled();
const dgField<scalar>& muAV =
    artificialDiff
  ? artificialDiffNonSmooth.updateMuAV()
  : artificialDiffNonSmooth.muAV();
