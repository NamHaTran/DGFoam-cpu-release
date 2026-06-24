#ifndef Foam_gpuDgCompressibleIsothermoWallBoundaryFieldConfig_H
#define Foam_gpuDgCompressibleIsothermoWallBoundaryFieldConfig_H
#include "label.H"
#include "scalar.H"
namespace Foam { struct dgDeviceCompressibleIsothermoWallBoundaryFieldParams 
    { 
        scalar TValue; 
        scalar rampTime; 
        label weakEnforcement; 
        scalar tangentialAngleTolDeg; 
        scalar tangentialMinSpeed; 
        scalar Uwall[3]; 
    }; 
}
#endif
