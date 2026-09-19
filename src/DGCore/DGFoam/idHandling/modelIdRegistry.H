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

Class
    Foam::idHandling::modelIdRegistry

Description
    Registries for runtime CPU models and compiled GPU models.

SourceFiles
    modelIdRegistry.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_idHandling_modelIdRegistry_H
#define Foam_idHandling_modelIdRegistry_H

#include "modelIdTypes.H"
#include "DynamicList.H"
#include "List.H"
#include "error.H"

namespace Foam
{
namespace idHandling
{

/*---------------------------------------------------------------------------*\
                     Class modelFamilyRegistry Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::idHandling::modelFamilyRegistry
 * \brief Process-wide registry of model-family identifiers.
 *
 * \details
 * Family registration is performed by static registrar objects, matching the
 * construction pattern used by OpenFOAM runtime-selection tables. Family ID
 * zero is reserved and duplicate names or numeric IDs are fatal errors.
 */
class modelFamilyRegistry
{
public:

    /** Register a model family and validate its process-wide identity. */
    static void add
    (
        const word& familyName,
        const label familyId,
        const bool gpuEnabled
    );

    /** Return a copy of all registered family descriptors. */
    static List<modelFamilyEntry> entries();
};


/*---------------------------------------------------------------------------*\
                      Class modelIdDatabase Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::idHandling::modelIdDatabase
 * \brief Process-wide storage shared safely across runtime-loaded libraries.
 *
 * \details
 * The non-template implementation resides in libDGFoamIdHandling. Template
 * family facades delegate to this database so CPU and GPU registrations made
 * by different shared libraries always meet in the same storage.
 */
class modelIdDatabase
{
public:

    /** Create a family record or validate an identical existing record. */
    static void ensureFamily
    (
        const word& familyName,
        const label familyId,
        const bool gpuEnabled
    );

    /** Register one concrete CPU model. */
    static void addCpuModel
    (
        const word& familyName,
        const label familyId,
        const bool gpuEnabled,
        const cpuModelIdEntry& entry
    );

    /** Register one compiled GPU implementation. */
    static void addGpuModel
    (
        const word& familyName,
        const label familyId,
        const bool gpuEnabled,
        const gpuModelIdEntry& entry
    );

    /** Return the concrete CPU model ID registered for \p typeName. */
    static label modelIdForType
    (
        const word& familyName,
        const label familyId,
        const word& typeName
    );

    /** Return true when \p modelId is registered by a concrete CPU model. */
    static bool isConcreteModelId
    (
        const word& familyName,
        const label familyId,
        const label modelId
    );

    /** Cross-check CPU/GPU registrations and close the family to additions. */
    static void finalizeGpu
    (
        const word& familyName,
        const label familyId
    );

    /** Return the compiled GPU IDs in CUDA-copyable form. */
    static List<deviceModelIdEntry> deviceTable
    (
        const word& familyName,
        const label familyId
    );

    /** Return true when the selected family has been finalized. */
    static bool finalized
    (
        const word& familyName,
        const label familyId
    );

    /** Return a copy of all family descriptors. */
    static List<modelFamilyEntry> familyEntries();
};


/*---------------------------------------------------------------------------*\
                       Class modelIdRegistry Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::idHandling::modelIdRegistry
 * \brief Runtime registrations for one independently numbered model family.
 *
 * \tparam Family Compile-time tag whose familyTraits specialization supplies
 *     a stable positive family ID.
 *
 * \details
 * Concrete model IDs are declared once by a shared manifest and registered
 * from concrete CPU translation units. GPU implementations are registered by
 * expanding the same manifest in one GPU registry translation unit. Calling
 * finalizeGpu() validates both views before a CUDA-copyable table is exposed.
 */
template<class Family>
class modelIdRegistry
{
    /** Ensure storage exists independently of static initialization order. */
    static void ensureFamily()
    {
        modelIdDatabase::ensureFamily
        (
            familyTraits<Family>::name(),
            familyTraits<Family>::familyId,
            gpuFamilyTraits<Family>::enabled
        );
    }

public:

    /** Register one concrete runtime-selected CPU model. */
    static void addCpuModel
    (
        const word& typeName,
        const label modelId,
        const modelCapability capability
    )
    {
        ensureFamily();
        modelIdDatabase::addCpuModel
        (
            familyTraits<Family>::name(),
            familyTraits<Family>::familyId,
            gpuFamilyTraits<Family>::enabled,
            cpuModelIdEntry{typeName, modelId, capability}
        );
    }

    /** Register one GPU implementation emitted by the shared manifest. */
    static void addGpuModel
    (
        const word& implementationName,
        const label modelId
    )
    {
        static_assert
        (
            gpuFamilyTraits<Family>::enabled,
            "GPU model registered for a family that is not GPU-enabled"
        );

        ensureFamily();
        modelIdDatabase::addGpuModel
        (
            familyTraits<Family>::name(),
            familyTraits<Family>::familyId,
            gpuFamilyTraits<Family>::enabled,
            gpuModelIdEntry{implementationName, modelId}
        );
    }

    /** Return the registered ID for a runtime-selected CPU type. */
    static label modelIdForType(const word& typeName)
    {
        ensureFamily();
        return modelIdDatabase::modelIdForType
        (
            familyTraits<Family>::name(),
            familyTraits<Family>::familyId,
            typeName
        );
    }

    /** Return true when \p id identifies a registered concrete CPU model. */
    static bool isConcreteModelId(const label id)
    {
        ensureFamily();
        return modelIdDatabase::isConcreteModelId
        (
            familyTraits<Family>::name(),
            familyTraits<Family>::familyId,
            id
        );
    }

    /** Validate one runtime-selected object's type and reported model ID. */
    static void validateModel
    (
        const word& typeName,
        const label reportedModelId
    )
    {
        const label registeredId = modelIdForType(typeName);

        if (registeredId != reportedModelId)
        {
            FatalErrorInFunction
                << "Runtime type " << typeName << " in family "
                << familyTraits<Family>::name() << " reports model ID "
                << reportedModelId << " but its registered ID is "
                << registeredId << exit(FatalError);
        }
    }

    /**
     * \brief Finalize and cross-check CPU/GPU registrations for this family.
     *
     * \details
     * Finalization must occur after all runtime libraries have been loaded and
     * before any model table is uploaded to a device. Registration after this
     * call is rejected.
     */
    static void finalizeGpu()
    {
        static_assert
        (
            gpuFamilyTraits<Family>::enabled,
            "Cannot finalize a model family that is not GPU-enabled"
        );

        ensureFamily();
        modelIdDatabase::finalizeGpu
        (
            familyTraits<Family>::name(),
            familyTraits<Family>::familyId
        );
    }

    /** Return a CUDA-copyable table of compiled GPU model IDs. */
    static List<deviceModelIdEntry> deviceTable()
    {
        finalizeGpu();
        return modelIdDatabase::deviceTable
        (
            familyTraits<Family>::name(),
            familyTraits<Family>::familyId
        );
    }

    /** Return true after CPU/GPU registration has been finalized. */
    static bool finalized()
    {
        ensureFamily();
        return modelIdDatabase::finalized
        (
            familyTraits<Family>::name(),
            familyTraits<Family>::familyId
        );
    }
};


/*---------------------------------------------------------------------------*\
                    Static registration helper declarations
\*---------------------------------------------------------------------------*/

/** Register one family during library initialization. */
template<class Family>
struct modelFamilyRegistrar
{
    modelFamilyRegistrar()
    {
        modelFamilyRegistry::add
        (
            familyTraits<Family>::name(),
            familyTraits<Family>::familyId,
            gpuFamilyTraits<Family>::enabled
        );
    }
};


/** Register one concrete CPU model during library initialization. */
template<class Family, class Model, class ManifestModel = Model>
struct modelIdRegistrar
{
    modelIdRegistrar()
    {
        static_assert
        (
            modelTraits<Family, ManifestModel>::modelId > 0,
            "Concrete model IDs must be positive"
        );

        modelIdRegistry<Family>::addCpuModel
        (
            Model::typeName,
            modelTraits<Family, ManifestModel>::modelId,
            modelTraits<Family, ManifestModel>::capability
        );
    }
};


/** Validate the family and concrete ID reported by a selected model object. */
template<class Family, class Model>
void validateModelObject(const Model& model)
{
    if (model.modelFamilyId() != familyTraits<Family>::familyId)
    {
        FatalErrorInFunction
            << "Runtime type " << model.type() << " reports family ID "
            << model.modelFamilyId() << " but family "
            << familyTraits<Family>::name() << " uses ID "
            << familyTraits<Family>::familyId << exit(FatalError);
    }

    modelIdRegistry<Family>::validateModel
    (
        model.type(),
        model.modelId()
    );
}


/**
 * \brief Finalize a GPU-enabled family and upload its table through a policy.
 *
 * \details
 * The policy must provide
 * \code
 * static void upload(label familyId, const List<deviceModelIdEntry>& table);
 * \endcode
 */
template<class Family>
void finalizeAndUploadModelFamily()
{
    static_assert
    (
        gpuFamilyTraits<Family>::enabled,
        "Cannot upload a model family that is not GPU-enabled"
    );

    const List<deviceModelIdEntry> table
    (
        modelIdRegistry<Family>::deviceTable()
    );

    gpuFamilyTraits<Family>::policy::upload
    (
        familyTraits<Family>::familyId,
        table
    );
}


/** Finalize a family and pass its table to an explicit uploader callable. */
template<class Family, class Uploader>
void finalizeAndUploadModelFamily(Uploader&& uploader)
{
    static_assert
    (
        gpuFamilyTraits<Family>::enabled,
        "Cannot upload a model family that is not GPU-enabled"
    );

    const List<deviceModelIdEntry> table
    (
        modelIdRegistry<Family>::deviceTable()
    );

    uploader(familyTraits<Family>::familyId, table);
}

} // End namespace idHandling
} // End namespace Foam

#endif

// ************************************************************************* //
