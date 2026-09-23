#ifndef Foam_gpuThermoConservativeConfig_H
#define Foam_gpuThermoConservativeConfig_H

#include "deviceParameterStorage.H"
#include "gpuRhoBasedConservativeConfig.H"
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
    conservativeThermo,
    DGF_THERMO_CONSERVATIVE_MODELS
);

} // End namespace detail
} // End namespace thermoRegistry

/** Device IDs and manifest-sized payload for one conservative thermo model. */
struct dgDeviceThermoConservativeConfig
:
    idRegistry::deviceModelConfig
    <
        thermoRegistry::detail::conservativeThermoParameterBytes,
        thermoRegistry::detail::conservativeThermoParameterAlignment
    >
{};

static_assert
(
    std::is_trivially_copyable<dgDeviceThermoConservativeConfig>::value,
    "Conservative thermo configuration must be directly copyable to CUDA"
);

} // End namespace Foam

#endif

// ************************************************************************* //
