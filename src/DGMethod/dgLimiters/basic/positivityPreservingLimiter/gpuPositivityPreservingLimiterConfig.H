#ifndef Foam_gpuPositivityPreservingLimiterConfig_H
#define Foam_gpuPositivityPreservingLimiterConfig_H

#include "label.H"
#include "scalar.H"

namespace Foam
{

struct dgDevicePositivityPreservingLimiterParams
{
    scalar rhoMin;
    scalar rhoMax;
    scalar magUMax;
    scalar Tmin;
    scalar Tmax;
    scalar tolerance;
    scalar specificInternalEnergyMin;
    label densityFieldSlot;
    label momentumFieldSlot;
    label energyFieldSlot;
};

} // End namespace Foam

#endif
