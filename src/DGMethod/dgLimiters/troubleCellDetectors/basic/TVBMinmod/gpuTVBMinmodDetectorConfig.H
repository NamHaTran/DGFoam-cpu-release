#ifndef Foam_gpuTVBMinmodDetectorConfig_H
#define Foam_gpuTVBMinmodDetectorConfig_H

#include "scalar.H"
#include "label.H"
#include "gpuTroubleCellDetectorConfigWriteContext.H"

namespace Foam
{

struct dgDeviceTVBMinmodDetectorParams
{
    scalar M;
    scalar tolerance;
    bool includeBoundaryFaces;
};

/** Serialize TVB-minmod detector parameters through the manifest hook. */
inline void writeGpuTroubleCellDetectorConfig
(
    idRegistry::modelTag<gpuTroubleCellDetector::TVBMinmod>,
    const gpuTroubleCellDetectorConfigWriteContext& context,
    dgDeviceTVBMinmodDetectorParams& params
)
{
    const dictionary& dict = context.dict;
    params.M = dict.lookupOrDefault<scalar>("M", 1.0);
    params.tolerance = dict.lookupOrDefault<scalar>("tolerance", 1.0e-10);
    params.includeBoundaryFaces =
        dict.lookupOrDefault<bool>("includeBoundaryFaces", true);
}

} // End namespace Foam

#endif
