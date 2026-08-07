#ifndef Foam_gpuDgCompressibleAdiabaticWallBoundaryFieldConfig_H
#define Foam_gpuDgCompressibleAdiabaticWallBoundaryFieldConfig_H
#include "label.H"
#include "scalar.H"
#include "gpuDgCompressibleVelocitySlipConfig.H"
namespace Foam
{
    struct dgDeviceCompressibleAdiabaticWallBoundaryFieldParams
    {
        label weakEnforcement;
        scalar tangentialAngleTolDeg;
        scalar tangentialMinSpeed;
        scalar Uwall[3];
        label enableUSlip;
        dgDeviceCompressibleVelocitySlipConfig USlip;
    };
}
#endif
