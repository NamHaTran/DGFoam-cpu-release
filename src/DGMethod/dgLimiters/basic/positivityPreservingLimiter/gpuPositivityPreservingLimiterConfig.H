#ifndef Foam_gpuPositivityPreservingLimiterConfig_H
#define Foam_gpuPositivityPreservingLimiterConfig_H

#include "label.H"
#include "scalar.H"
#include "error.H"
#include "gpuLimiterConfigWriteContext.H"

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

/** Serialize positivity-preserving limiter parameters through the manifest. */
inline void writeGpuLimiterConfig
(
    idRegistry::modelTag<gpuLimiter::PositivityPreservingLimiter>,
    const gpuLimiterConfigWriteContext& context,
    dgDevicePositivityPreservingLimiterParams& params
)
{
    const dictionary& dict = context.dict;

    params.rhoMin = dict.lookupOrDefault<scalar>("rhoMin", 1.0e-8);
    params.rhoMax = dict.lookupOrDefault<scalar>("rhoMax", GREAT);
    params.magUMax = dict.lookupOrDefault<scalar>("magUMax", GREAT);
    params.Tmin = dict.lookupOrDefault<scalar>("Tmin", 1.0e-8);
    params.Tmax = dict.lookupOrDefault<scalar>("Tmax", GREAT);
    params.tolerance = dict.lookupOrDefault<scalar>("tolerance", 1.0e-8);
    params.specificInternalEnergyMin =
        context.positivitySpecificInternalEnergyMin();
    params.densityFieldSlot = context.fieldSlotByName(dict.get<word>("density"));
    params.momentumFieldSlot = context.fieldSlotByName(dict.get<word>("momentum"));
    params.energyFieldSlot = context.fieldSlotByName(dict.get<word>("energy"));

    if (context.nLimitedFields > 3)
    {
        FatalErrorInFunction
            << "GPU positivityPreservingLimiter currently supports only "
            << "density/momentum/energy limiter targets."
            << exit(FatalError);
    }
}

} // End namespace Foam

#endif
