// Refresh artificial viscosity before evaluating its diffusive time-step
// restriction.
const bool artificialDiffusion = artificialDiffusionNonSmooth.enabled();

if (artificialDiffusion)
{
    artificialDiffusionNonSmooth.updateMuAV();
}
