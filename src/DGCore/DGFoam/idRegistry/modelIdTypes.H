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
    modelIdTypes.H

Description
    Common host/device types and compile-time traits for model-ID families.

\*---------------------------------------------------------------------------*/

#ifndef Foam_idRegistry_modelIdTypes_H
#define Foam_idRegistry_modelIdTypes_H

#include "label.H"
#include "word.H"

#if defined(__CUDACC__)
    #define DGF_ID_HOST_DEVICE __host__ __device__
    #define DGF_ID_DEVICE_INLINE __device__ __forceinline__
#else
    #define DGF_ID_HOST_DEVICE
    #define DGF_ID_DEVICE_INLINE inline
#endif

namespace Foam
{
namespace idRegistry
{

/*---------------------------------------------------------------------------*\
                         ID registry declarations
\*---------------------------------------------------------------------------*/

/**
 * \enum modelCapability
 * \brief State whether a registered CPU model requires a GPU implementation.
 */
enum class modelCapability : unsigned char
{
    cpuOnly,
    gpuRequired
};


/**
 * \struct modelFamilyEntry
 * \brief Host-side description of one independently numbered model family.
 */
struct modelFamilyEntry
{
    word familyName;
    label familyId;
    bool gpuEnabled;
};


/**
 * \struct cpuModelIdEntry
 * \brief Host-side registration data for one concrete CPU model.
 */
struct cpuModelIdEntry
{
    word typeName;
    label modelId;
    modelCapability capability;
};


/**
 * \struct gpuModelIdEntry
 * \brief Host-side registration data for one compiled GPU model.
 */
struct gpuModelIdEntry
{
    word implementationName;
    label modelId;
};


/**
 * \struct deviceModelIdEntry
 * \brief CUDA-copyable description of one supported concrete model ID.
 */
struct deviceModelIdEntry
{
    label modelId;
};


/**
 * \struct deviceModelIdTableView
 * \brief Non-owning device view of the supported IDs for one model family.
 */
struct deviceModelIdTableView
{
    label familyId;
    label size;
    const deviceModelIdEntry* entries;

    /** Return true when \p id is present in the uploaded family table. */
    DGF_ID_HOST_DEVICE bool contains(const label id) const
    {
        if (id <= 0 || !entries)
        {
            return false;
        }

        for (label i = 0; i < size; ++i)
        {
            if (entries[i].modelId == id)
            {
                return true;
            }
        }

        return false;
    }
};


/**
 * \struct familyTraits
 * \brief Compile-time family metadata specialized by declaration macros.
 */
template<class Family>
struct familyTraits;


/**
 * \struct gpuFamilyTraits
 * \brief GPU capability and upload policy for a model family.
 */
template<class Family>
struct gpuFamilyTraits
{
    static constexpr bool enabled = false;
    using policy = void;
};


/**
 * \struct modelTraits
 * \brief CPU-model metadata generated from a shared family manifest.
 */
template<class Family, class Model>
struct modelTraits;


/**
 * \struct gpuModelTraits
 * \brief GPU-model metadata generated from a shared family manifest.
 */
template<class Family, class GpuModel>
struct gpuModelTraits;


/** Manifest metadata associated with one concrete CPU model type. */
template<class CpuModel>
struct cpuRegistrationTraits;


/** Manifest metadata associated with one concrete GPU model type. */
template<class GpuModel>
struct gpuRegistrationTraits;


/** Type tag used to associate host serializers with GPU model types. */
template<class GpuModel>
struct modelTag {};


/** Return the stable numeric identifier assigned to a model family. */
template<class Family>
constexpr label familyId()
{
    return familyTraits<Family>::familyId;
}


/** Return the stable numeric identifier assigned to a concrete CPU model. */
template<class Family, class Model>
constexpr label modelId()
{
    return modelTraits<Family, Model>::modelId;
}


/** Return the stable numeric identifier assigned to a concrete GPU model. */
template<class Family, class GpuModel>
constexpr label gpuModelId()
{
    return gpuModelTraits<Family, GpuModel>::modelId;
}


/** Build a host/device table view for a family-owned contiguous buffer. */
template<class Family>
DGF_ID_HOST_DEVICE deviceModelIdTableView makeDeviceModelIdTableView
(
    const deviceModelIdEntry* entries,
    const label size
)
{
    deviceModelIdTableView view;
    view.familyId = familyTraits<Family>::familyId;
    view.size = size;
    view.entries = entries;
    return view;
}

} // End namespace idRegistry
} // End namespace Foam

#endif

// ************************************************************************* //
