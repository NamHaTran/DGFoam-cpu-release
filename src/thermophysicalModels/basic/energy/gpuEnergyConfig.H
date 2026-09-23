#ifndef Foam_gpuEnergyConfig_H
#define Foam_gpuEnergyConfig_H

#include "deviceParameterStorage.H"
#include "gpuSensibleInternalEnergyConfig.H"
#include "thermoModelManifest.H"

#include <cstddef>
#include <type_traits>

namespace Foam
{
namespace thermoRegistry
{
namespace detail
{

DGF_DECLARE_DEVICE_PARAMETER_LAYOUT
(
    energy,
    DGF_THERMO_ENERGY_MODELS
);

} // End namespace detail
} // End namespace thermoRegistry

/** Device IDs and manifest-sized payload for one energy model. */
struct dgDeviceEnergyConfig
:
    idRegistry::deviceModelConfig
    <
        thermoRegistry::detail::energyParameterBytes,
        thermoRegistry::detail::energyParameterAlignment
    >
{};

static_assert
(
    std::is_trivially_copyable<dgDeviceEnergyConfig>::value,
    "Energy configuration must be directly copyable to CUDA"
);

} // End namespace Foam

#endif

// ************************************************************************* //
