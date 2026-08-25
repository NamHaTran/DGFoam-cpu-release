#ifndef Foam_gpuDgCompressibleMaxwellVelocitySlipConfig_H
#define Foam_gpuDgCompressibleMaxwellVelocitySlipConfig_H

#include "scalar.H"

namespace Foam
{

struct dgDeviceCompressibleMaxwellVelocitySlipParams
{
    scalar accommodationCoeff_;
    bool thermalCreep_;
    bool curvature_;
};

} // End namespace Foam

#endif
