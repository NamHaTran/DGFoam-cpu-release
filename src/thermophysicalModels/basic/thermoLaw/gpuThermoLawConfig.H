#ifndef Foam_gpuThermoLawConfig_H
#define Foam_gpuThermoLawConfig_H

#include "deviceParameterStorage.H"
#include "gpuConstantCpConfig.H"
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
    thermoLaw,
    DGF_THERMO_LAW_MODELS
);

} // End namespace detail
} // End namespace thermoRegistry

/** Device IDs and manifest-sized payload for one thermodynamic-law model. */
struct dgDeviceThermoLawConfig
:
    idRegistry::deviceModelConfig
    <
        thermoRegistry::detail::thermoLawParameterBytes,
        thermoRegistry::detail::thermoLawParameterAlignment
    >
{};

static_assert
(
    std::is_trivially_copyable<dgDeviceThermoLawConfig>::value,
    "Thermodynamic-law configuration must be directly copyable to CUDA"
);

} // End namespace Foam

#endif

// ************************************************************************* //
