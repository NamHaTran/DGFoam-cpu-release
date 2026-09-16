#ifndef Foam_gpuDgCompressibleUSlipTJumpBoundaryFieldConfig_H
#define Foam_gpuDgCompressibleUSlipTJumpBoundaryFieldConfig_H
#include "label.H"
#include "scalar.H"
#include "gpuDgCompressibleTemperatureJumpConfig.H"
#include "gpuDgCompressibleVelocitySlipConfig.H"
namespace Foam
{
    struct dgDeviceCompressibleUSlipTJumpBoundaryFieldParams
    {
        scalar TValue;
        scalar rampTime;
        label weakEnforcement;
        scalar tangentialAngleTolDeg;
        scalar tangentialMinSpeed;
        scalar Uwall[3];
        label enableUSlip;
        label enableTJump;
        dgDeviceCompressibleVelocitySlipConfig USlip;
        dgDeviceCompressibleTemperatureJumpConfig TJump;
    };
}
#endif
