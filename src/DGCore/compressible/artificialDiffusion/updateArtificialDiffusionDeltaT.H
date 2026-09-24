// Refresh artificial viscosity before evaluating its diffusive time-step
// restriction.
const bool artificialDiff = artificialDiffNonSmooth.enabled();

if (artificialDiff)
{
    artificialDiffNonSmooth.updateMuAV();
}
