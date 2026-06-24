/*---------------------------------------------------------------------------*\
  GPU thermophysical configuration aggregate.
\*---------------------------------------------------------------------------*/

#ifndef Foam_gpuThermoConfig_H
#define Foam_gpuThermoConfig_H

#include "../basic/energy/gpuEnergyConfig.H"
#include "../basic/eqnOfState/gpuEqnOfStateConfig.H"
#include "../basic/thermoLaw/gpuThermoLawConfig.H"
#include "../basic/transportLaw/gpuTransportConfig.H"
#include "../basic/thermoConservative/gpuThermoConservativeConfig.H"

#include <type_traits>

namespace Foam
{

/** Complete POD thermophysical configuration copied to the device. */
struct dgDeviceThermoConfig
{
    dgDeviceThermoConservativeConfig conservative;
    dgDeviceEqnOfStateConfig eqnOfState;
    dgDeviceThermoLawConfig thermo;
    dgDeviceTransportConfig transport;
    dgDeviceEnergyConfig energy;
};

static_assert
(
    std::is_trivially_copyable<dgDeviceThermoConfig>::value,
    "dgDeviceThermoConfig must remain directly copyable to device memory"
);

} // End namespace Foam

#endif
