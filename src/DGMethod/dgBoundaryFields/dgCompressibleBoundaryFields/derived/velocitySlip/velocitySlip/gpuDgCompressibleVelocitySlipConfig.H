#ifndef Foam_gpuDgCompressibleVelocitySlipConfig_H
#define Foam_gpuDgCompressibleVelocitySlipConfig_H

#include "label.H"
#include "derivedBoundaryModelIds.H"
#include "derivedBoundaryVelocitySlipIds.H"
#include "gpuDgCompressibleMaxwellVelocitySlipConfig.H"

namespace Foam
{

struct dgDeviceCompressibleVelocitySlipConfig
{
    label modelGroupId;
    label modelId;

    union
    {
        dgDeviceCompressibleMaxwellVelocitySlipParams maxwell;
    } params;
};

} // End namespace Foam

#endif
