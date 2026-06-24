#ifndef Foam_gpuPowerVHSConfig_H
#define Foam_gpuPowerVHSConfig_H
#include "scalar.H"
namespace Foam
{
struct dgDevicePowerVHSParams
{ scalar molMass; scalar dRef; scalar TRef; scalar omega; scalar Pr; scalar kB; scalar NA; scalar muRef; };
}
#endif
