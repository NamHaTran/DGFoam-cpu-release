if (artificialDiff)
{
    dtCell = min
    (
        dtCell,
        artificialDiffNonSmooth.diffusiveDeltaT(cellI)
    );
}
