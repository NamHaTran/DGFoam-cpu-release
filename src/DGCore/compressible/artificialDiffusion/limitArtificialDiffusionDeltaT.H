if (artificialDiff)
{
    dtCell = min
    (
        dtCell,
        artificialDiffNonSmooth.diffusiveDeltaT(cellI)
    );
}

if (physicalDiffusion.enabled())
{
    dtCell = min
    (
        dtCell,
        physicalDiffusion.diffusiveDeltaT(cellI, stateFields.conservative.rho())
    );
}
