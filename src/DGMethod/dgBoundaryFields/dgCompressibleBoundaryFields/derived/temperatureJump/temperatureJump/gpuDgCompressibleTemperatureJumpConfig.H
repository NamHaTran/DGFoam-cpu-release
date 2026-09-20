#ifndef Foam_gpuDgCompressibleTemperatureJumpConfig_H
#define Foam_gpuDgCompressibleTemperatureJumpConfig_H

#include "label.H"
#include "gpuDgCompressibleSmoluchowskiTemperatureJumpConfig.H"

namespace Foam
{

struct dgDeviceCompressibleTemperatureJumpConfig
{
    label modelFamilyId;
    label modelId;

    union
    {
        dgDeviceCompressibleSmoluchowskiTemperatureJumpParams smoluchowski;
    } params;
};

} // End namespace Foam

#endif
