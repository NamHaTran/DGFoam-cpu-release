#ifndef Foam_gpuDgCompressibleSlipWallBoundaryFieldConfig_H
#define Foam_gpuDgCompressibleSlipWallBoundaryFieldConfig_H
#include "label.H"
#include "scalar.H"
namespace Foam { struct dgDeviceCompressibleSlipWallBoundaryFieldParams { label weakEnforcement; scalar tangentialAngleTolDeg; scalar tangentialMinSpeed; }; }
#endif
