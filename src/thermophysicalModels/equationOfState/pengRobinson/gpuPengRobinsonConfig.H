#ifndef Foam_gpuPengRobinsonConfig_H
#define Foam_gpuPengRobinsonConfig_H
#include "scalar.H"
namespace Foam
{
struct dgDevicePengRobinsonParams
{
    scalar R; scalar Tc; scalar Pc; scalar omega; scalar fw;
    scalar aCoeff; scalar bCoeff; scalar cpIdeal; scalar cvIdeal; scalar gammaIdeal;
};
}
#endif
