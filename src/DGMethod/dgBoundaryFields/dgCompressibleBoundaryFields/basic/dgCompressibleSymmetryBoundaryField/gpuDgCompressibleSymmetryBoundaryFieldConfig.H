#ifndef Foam_gpuDgCompressibleSymmetryBoundaryFieldConfig_H
#define Foam_gpuDgCompressibleSymmetryBoundaryFieldConfig_H
#include "label.H"
#include "scalar.H"
namespace Foam { struct dgDeviceCompressibleSymmetryBoundaryFieldParams { label weakEnforcement; scalar tangentialAngleTolDeg; scalar tangentialMinSpeed; }; }
#endif
