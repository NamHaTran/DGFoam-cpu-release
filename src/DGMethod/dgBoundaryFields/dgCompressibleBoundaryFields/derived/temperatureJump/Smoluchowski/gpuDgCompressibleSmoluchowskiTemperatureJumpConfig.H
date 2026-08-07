#ifndef Foam_gpuDgCompressibleSmoluchowskiTemperatureJumpConfig_H
#define Foam_gpuDgCompressibleSmoluchowskiTemperatureJumpConfig_H

#include "scalar.H"

namespace Foam
{

struct dgDeviceCompressibleSmoluchowskiTemperatureJumpParams
{
    scalar accommodationCoeff_;
    scalar gamma_;
    bool useThermoGamma_;
};

} // End namespace Foam

#endif
