#ifndef Foam_gpuTransportConfig_H
#define Foam_gpuTransportConfig_H

#include "deviceParameterStorage.H"
#include "gpuConstantTransportConfig.H"
#include "gpuPowerVHSConfig.H"
#include "gpuSutherlandConfig.H"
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
    transport,
    DGF_THERMO_TRANSPORT_MODELS
);

} // End namespace detail
} // End namespace thermoRegistry

/** Device IDs and manifest-sized payload for one transport model. */
struct dgDeviceTransportConfig
:
    idRegistry::deviceModelConfig
    <
        thermoRegistry::detail::transportParameterBytes,
        thermoRegistry::detail::transportParameterAlignment
    >
{};

static_assert
(
    std::is_trivially_copyable<dgDeviceTransportConfig>::value,
    "Transport configuration must be directly copyable to CUDA"
);

} // End namespace Foam

#endif

// ************************************************************************* //
