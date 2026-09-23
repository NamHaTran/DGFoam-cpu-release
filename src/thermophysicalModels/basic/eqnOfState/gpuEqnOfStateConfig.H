#ifndef Foam_gpuEqnOfStateConfig_H
#define Foam_gpuEqnOfStateConfig_H

#include "deviceParameterStorage.H"
#include "gpuIdealGasConfig.H"
#include "gpuPengRobinsonConfig.H"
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
    equationOfState,
    DGF_THERMO_EQUATION_OF_STATE_MODELS
);

} // End namespace detail
} // End namespace thermoRegistry

/** Device IDs and manifest-sized payload for one equation-of-state model. */
struct dgDeviceEqnOfStateConfig
:
    idRegistry::deviceModelConfig
    <
        thermoRegistry::detail::equationOfStateParameterBytes,
        thermoRegistry::detail::equationOfStateParameterAlignment
    >
{};

static_assert
(
    std::is_trivially_copyable<dgDeviceEqnOfStateConfig>::value,
    "Equation-of-state configuration must be directly copyable to CUDA"
);

} // End namespace Foam

#endif

// ************************************************************************* //
