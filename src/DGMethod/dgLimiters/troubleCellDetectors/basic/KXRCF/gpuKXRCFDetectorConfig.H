#ifndef Foam_gpuKXRCFDetectorConfig_H
#define Foam_gpuKXRCFDetectorConfig_H

#include "scalar.H"
#include "label.H"
#include "gpuTroubleCellDetectorConfigWriteContext.H"

namespace Foam
{

struct dgDeviceKXRCFDetectorParams
{
    label directionFieldSlot;
    bool LPRMode;
    bool includeBoundaryFaces;
    scalar threshold;
};

/** Serialize KXRCF detector parameters through the manifest hook. */
inline void writeGpuTroubleCellDetectorConfig
(
    idRegistry::modelTag<gpuTroubleCellDetector::KXRCF>,
    const gpuTroubleCellDetectorConfigWriteContext& context,
    dgDeviceKXRCFDetectorParams& params
)
{
    const dictionary& dict = context.dict;
    const word directionField =
        dict.lookupOrDefault<word>("directionField", "rhoU");

    params.directionFieldSlot =
        context.conservativeFieldSlot(directionField, true);
    params.LPRMode = dict.lookupOrDefault<bool>("LPRMode", false);
    params.includeBoundaryFaces =
        dict.lookupOrDefault<bool>("includeBoundaryFaces", true);
    params.threshold = dict.lookupOrDefault<scalar>("threshold", 1.0);
}

} // End namespace Foam

#endif
