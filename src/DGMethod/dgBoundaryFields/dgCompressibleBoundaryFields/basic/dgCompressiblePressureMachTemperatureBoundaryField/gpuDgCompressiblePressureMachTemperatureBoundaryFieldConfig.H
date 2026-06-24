#ifndef Foam_gpuDgCompressiblePressureMachTemperatureBoundaryFieldConfig_H
#define Foam_gpuDgCompressiblePressureMachTemperatureBoundaryFieldConfig_H
#include "scalar.H"
namespace Foam { struct dgDeviceCompressiblePressureMachTemperatureBoundaryFieldParams { scalar pValue; scalar TValue; scalar MachValue[3]; }; }
#endif
