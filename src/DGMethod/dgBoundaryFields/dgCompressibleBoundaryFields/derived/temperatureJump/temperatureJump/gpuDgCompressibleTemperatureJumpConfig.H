#ifndef Foam_gpuDgCompressibleTemperatureJumpConfig_H
#define Foam_gpuDgCompressibleTemperatureJumpConfig_H

#include "label.H"
#include "derivedBoundaryModelIds.H"
#include "derivedBoundaryTemperatureJumpIds.H"
#include "gpuDgCompressibleSmoluchowskiTemperatureJumpConfig.H"

namespace Foam
{

struct dgDeviceCompressibleTemperatureJumpConfig
{
    label modelGroupId;
    label modelId;

    union
    {
        dgDeviceCompressibleSmoluchowskiTemperatureJumpParams smoluchowski;
    } params;
};

} // End namespace Foam

#endif
