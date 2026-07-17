if (artificialDiffusion)
{
    dtCell = min
    (
        dtCell,
        artificialDiffusionNonSmooth.diffusiveDeltaT(cellI)
    );
}
