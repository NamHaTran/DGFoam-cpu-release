/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.

    DGFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    DGFoam is distributed in the hope that it will be useful, but WITHOUT
    ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
    FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License
    for more details.

    You should have received a copy of the GNU General Public License
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

File
    deviceParameterStorage.H

Description
    Manifest-sized aligned storage for trivially-copyable device parameters.

\*---------------------------------------------------------------------------*/

#ifndef Foam_idRegistry_deviceParameterStorage_H
#define Foam_idRegistry_deviceParameterStorage_H

#include "modelIdTypes.H"

#include <cstddef>
#include <type_traits>

namespace Foam
{
namespace idRegistry
{

/** Return the largest value in a compile-time array. */
template<std::size_t Size>
constexpr std::size_t maxValue(const std::size_t (&values)[Size])
{
    std::size_t result = 0;

    for (std::size_t i = 0; i < Size; ++i)
    {
        result = values[i] > result ? values[i] : result;
    }

    return result;
}


/** Return a device parameter size after validating its copy semantics. */
template<class Params>
constexpr std::size_t deviceParameterSize()
{
    static_assert
    (
        std::is_trivially_copyable<Params>::value,
        "Device model parameters must be trivially copyable"
    );

    return sizeof(Params);
}


/** Return the required alignment of a valid device parameter type. */
template<class Params>
constexpr std::size_t deviceParameterAlignment()
{
    static_assert
    (
        std::is_trivially_copyable<Params>::value,
        "Device model parameters must be trivially copyable"
    );

    return alignof(Params);
}


/*---------------------------------------------------------------------------*\
                   Manifest parameter-layout generation
\*---------------------------------------------------------------------------*/

#define DGF_ID_DEVICE_PARAMETER_CAT_IMPL(a, b) a##b
#define DGF_ID_DEVICE_PARAMETER_CAT(a, b) \
    DGF_ID_DEVICE_PARAMETER_CAT_IMPL(a, b)

#define DGF_ID_DEVICE_PARAMETER_SIZE_CPU_ONLY(Params)
#define DGF_ID_DEVICE_PARAMETER_SIZE_GPU_REQUIRED(Params)                   \
    ::Foam::idRegistry::deviceParameterSize<Params>(),
#define DGF_ID_DEVICE_PARAMETER_SIZE_ENTRY(Family, Cpu, Gpu, Id, Capability, Params, ...) \
    DGF_ID_DEVICE_PARAMETER_CAT                                             \
    (                                                                       \
        DGF_ID_DEVICE_PARAMETER_SIZE_,                                      \
        Capability                                                          \
    )(Params)

#define DGF_ID_DEVICE_PARAMETER_ALIGNMENT_CPU_ONLY(Params)
#define DGF_ID_DEVICE_PARAMETER_ALIGNMENT_GPU_REQUIRED(Params)              \
    ::Foam::idRegistry::deviceParameterAlignment<Params>(),
#define DGF_ID_DEVICE_PARAMETER_ALIGNMENT_ENTRY(Family, Cpu, Gpu, Id, Capability, Params, ...) \
    DGF_ID_DEVICE_PARAMETER_CAT                                             \
    (                                                                       \
        DGF_ID_DEVICE_PARAMETER_ALIGNMENT_,                                 \
        Capability                                                          \
    )(Params)

/**
 * Declare manifest-sized parameter byte/alignment constants at call scope.
 * Name generates NameParameterSizes, NameParameterAlignments,
 * NameParameterBytes, and NameParameterAlignment.
 */
#define DGF_DECLARE_DEVICE_PARAMETER_LAYOUT(Name, Manifest)                  \
    constexpr std::size_t                                                   \
        DGF_ID_DEVICE_PARAMETER_CAT(Name, ParameterSizes)[] =                \
    {                                                                       \
        1,                                                                  \
        Manifest(DGF_ID_DEVICE_PARAMETER_SIZE_ENTRY)                        \
    };                                                                      \
                                                                            \
    constexpr std::size_t                                                   \
        DGF_ID_DEVICE_PARAMETER_CAT(Name, ParameterAlignments)[] =           \
    {                                                                       \
        1,                                                                  \
        Manifest(DGF_ID_DEVICE_PARAMETER_ALIGNMENT_ENTRY)                   \
    };                                                                      \
                                                                            \
    constexpr std::size_t                                                   \
        DGF_ID_DEVICE_PARAMETER_CAT(Name, ParameterBytes) =                  \
        ::Foam::idRegistry::maxValue                                        \
        (                                                                   \
            DGF_ID_DEVICE_PARAMETER_CAT(Name, ParameterSizes)               \
        );                                                                  \
                                                                            \
    constexpr std::size_t                                                   \
        DGF_ID_DEVICE_PARAMETER_CAT(Name, ParameterAlignment) =              \
        ::Foam::idRegistry::maxValue                                        \
        (                                                                   \
            DGF_ID_DEVICE_PARAMETER_CAT(Name, ParameterAlignments)          \
        )


/** Own aligned bytes without type-punning through the storage object. */
template<std::size_t Size, std::size_t Alignment>
struct alignas(Alignment) deviceParameterStorage
{
    /** Raw fixed-capacity parameter bytes copied directly to the device. */
    unsigned char data[Size];

    /** Copy one trivially-copyable parameter value into this storage. */
    template<class Params>
    DGF_ID_HOST_DEVICE void set(const Params& value)
    {
        static_assert
        (
            std::is_trivially_copyable<Params>::value,
            "Device model parameters must be trivially copyable"
        );
        static_assert(sizeof(Params) <= Size, "Device parameter storage too small");
        static_assert
        (
            alignof(Params) <= Alignment,
            "Device parameter storage alignment is insufficient"
        );

        const unsigned char* source =
            reinterpret_cast<const unsigned char*>(&value);

        for (std::size_t i = 0; i < sizeof(Params); ++i)
        {
            data[i] = source[i];
        }
    }

    /** Reconstruct one parameter value from its character representation. */
    template<class Params>
    DGF_ID_HOST_DEVICE Params get() const
    {
        static_assert
        (
            std::is_trivially_copyable<Params>::value,
            "Device model parameters must be trivially copyable"
        );
        static_assert(sizeof(Params) <= Size, "Device parameter storage too small");
        static_assert
        (
            alignof(Params) <= Alignment,
            "Device parameter storage alignment is insufficient"
        );

        Params value{};
        unsigned char* target = reinterpret_cast<unsigned char*>(&value);

        for (std::size_t i = 0; i < sizeof(Params); ++i)
        {
            target[i] = data[i];
        }

        return value;
    }
};


/** CUDA-copyable family/model IDs plus one generic parameter payload. */
template<std::size_t Size, std::size_t Alignment>
struct deviceModelConfig
{
    /** Stable family identifier used to validate dispatch. */
    label modelFamilyId;

    /** Stable model identifier used to select a concrete implementation. */
    label modelId;

    /** Manifest-sized bytes holding the selected model parameters. */
    deviceParameterStorage<Size, Alignment> parameterStorage;

    /** Store one registered, trivially-copyable parameter value. */
    template<class Params>
    DGF_ID_HOST_DEVICE void setParams(const Params& value)
    {
        parameterStorage.template set<Params>(value);
    }

    /** Return the selected model parameter value without type-punning. */
    template<class Params>
    DGF_ID_HOST_DEVICE Params params() const
    {
        return parameterStorage.template get<Params>();
    }
};

} // End namespace idRegistry
} // End namespace Foam

#endif

// ************************************************************************* //
