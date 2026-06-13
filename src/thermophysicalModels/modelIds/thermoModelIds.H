/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\/     A nd           | www.openfoam.com
     \/                   |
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
    along with DGFoam.  If not, see <http://www.gnu.org/licenses/>.

Namespace
    Foam::thermoModelIds

Description
    Stable integer identifiers for CPU-selected thermophysical models used
    by GPU dispatch.

SourceFiles
    thermoModelIds.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_thermoModelIds_H
#define Foam_thermoModelIds_H

#include "label.H"

/*---------------------------------------------------------------------------*\
                     Thermophysical model ID registries
\*---------------------------------------------------------------------------*/

/**
 * \brief Concrete energy-model identifiers
 *
 * Add a new energy model as \c Model(className, uniquePositiveId).
 */
#define FOAM_ENERGY_MODEL_IDS(Model) \
    Model(sensibleInternalEnergy, 1)

/**
 * \brief Concrete equation-of-state identifiers
 *
 * Add a new equation of state as \c Model(className, uniquePositiveId).
 */
#define FOAM_EQN_OF_STATE_MODEL_IDS(Model) \
    Model(idealGas, 1)                     \
    Model(pengRobinson, 2)

/**
 * \brief Concrete thermodynamic-law identifiers
 *
 * Add a new thermodynamic law as \c Model(className, uniquePositiveId).
 */
#define FOAM_THERMO_MODEL_IDS(Model) \
    Model(constantCp, 1)

/**
 * \brief Concrete transport-model identifiers
 *
 * Add a new transport model as \c Model(className, uniquePositiveId).
 */
#define FOAM_TRANSPORT_MODEL_IDS(Model) \
    Model(Sutherland, 1)                 \
    Model(powerVHS, 2)

/**
 * \brief Concrete conservative-thermo wrapper identifiers
 *
 * Add a new conservative wrapper as \c Model(className, uniquePositiveId).
 */
#define FOAM_THERMO_CONSERVATIVE_TYPE_IDS(Model) \
    Model(rhoBasedConservative, 1)

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Namespace thermoModelIds
\*---------------------------------------------------------------------------*/

/**
 * \namespace Foam::thermoModelIds
 * \brief Registry of stable thermophysical model IDs for GPU dispatch
 *
 * \details
 * Each thermophysical wrapper reserves ID \c 0 for its base class. Concrete
 * models must use a unique positive ID within their own model category.
 * IDs may be reused between different categories.
 *
 * The base wrappers return ID \c 0 by default. If a new concrete model omits
 * its \c modelId() override, its runtime-selection factory rejects the model
 * immediately because ID \c 0 is not a concrete-model ID.
 *
 * Duplicate IDs are detected at compile time. Every registry list is expanded
 * into a switch containing the reserved base ID and all concrete IDs. Adding
 * a duplicate value, including \c 0, produces a duplicate-case compiler error.
 *
 * \par Adding a new model ID
 * For a new model named \c polynomialCp derived from \c thermoLaw:
 *
 * \code
 * #define FOAM_THERMO_MODEL_IDS(Model) \
 *     Model(constantCp, 1)             \
 *     Model(polynomialCp, 2)
 * \endcode
 *
 * Then override \c modelId() in \c polynomialCp:
 *
 * \code
 * inline label modelId() const override
 * {
 *     return thermoModelIds::toLabel
 *     (
 *         thermoModelIds::thermoModel::polynomialCp
 *     );
 * }
 * \endcode
 *
 * Rebuild \c libDGFluidThermophysicalModels after editing the registry.
 * A duplicated ID fails during compilation. Omitting the override, or
 * returning an ID absent from the registry, fails when runtime selection
 * constructs the model.
 *
 * \ingroup grpDGThermo
 */
namespace thermoModelIds
{

#define FOAM_DECLARE_MODEL_ID(Name, Id) Name = Id,

/** Energy-model IDs; \c energyBase is reserved for class energy */
enum class energyModel : label
{
    energyBase = 0,
    FOAM_ENERGY_MODEL_IDS(FOAM_DECLARE_MODEL_ID)
};

/** Equation-of-state IDs; \c eqnOfStateBase is reserved for class eqnOfState */
enum class eqnOfStateModel : label
{
    eqnOfStateBase = 0,
    FOAM_EQN_OF_STATE_MODEL_IDS(FOAM_DECLARE_MODEL_ID)
};

/** Thermodynamic-law IDs; \c thermoLawBase is reserved for class thermoLaw */
enum class thermoModel : label
{
    thermoLawBase = 0,
    FOAM_THERMO_MODEL_IDS(FOAM_DECLARE_MODEL_ID)
};

/** Transport-model IDs; \c transportLawBase is reserved for transportLaw */
enum class transportModel : label
{
    transportLawBase = 0,
    FOAM_TRANSPORT_MODEL_IDS(FOAM_DECLARE_MODEL_ID)
};

/** Conservative-wrapper IDs; base ID is reserved for dgThermoConservative */
enum class thermoConservativeType : label
{
    dgThermoConservativeBase = 0,
    FOAM_THERMO_CONSERVATIVE_TYPE_IDS(FOAM_DECLARE_MODEL_ID)
};

#undef FOAM_DECLARE_MODEL_ID

/**
 * \brief Convert a strongly typed model ID to an OpenFOAM label
 * \param id Strongly typed model identifier
 * \return Integer model identifier
 */
template<class ModelId>
constexpr label toLabel(const ModelId id)
{
    return static_cast<label>(id);
}

namespace detail
{

#define FOAM_MODEL_ID_CASE(Name, Id) case Id: break;

// These functions deliberately contain case 0 to make assigning the reserved
// base ID, or any other duplicate ID, a compile-time error.
inline void checkEnergyModelIds(const label id)
{
    switch (id)
    {
        case 0: break;
        FOAM_ENERGY_MODEL_IDS(FOAM_MODEL_ID_CASE)
        default: break;
    }
}

inline void checkEqnOfStateModelIds(const label id)
{
    switch (id)
    {
        case 0: break;
        FOAM_EQN_OF_STATE_MODEL_IDS(FOAM_MODEL_ID_CASE)
        default: break;
    }
}

inline void checkThermoModelIds(const label id)
{
    switch (id)
    {
        case 0: break;
        FOAM_THERMO_MODEL_IDS(FOAM_MODEL_ID_CASE)
        default: break;
    }
}

inline void checkTransportModelIds(const label id)
{
    switch (id)
    {
        case 0: break;
        FOAM_TRANSPORT_MODEL_IDS(FOAM_MODEL_ID_CASE)
        default: break;
    }
}

inline void checkThermoConservativeTypeIds(const label id)
{
    switch (id)
    {
        case 0: break;
        FOAM_THERMO_CONSERVATIVE_TYPE_IDS(FOAM_MODEL_ID_CASE)
        default: break;
    }
}

#undef FOAM_MODEL_ID_CASE

} // End namespace detail

#define FOAM_CONCRETE_MODEL_ID_CASE(Name, Id) case Id: return true;

/** Return true if ID identifies a registered concrete energy model */
inline bool isConcreteEnergyModelId(const label id)
{
    switch (id)
    {
        FOAM_ENERGY_MODEL_IDS(FOAM_CONCRETE_MODEL_ID_CASE)
        default: return false;
    }
}

/** Return true if ID identifies a registered concrete equation of state */
inline bool isConcreteEqnOfStateModelId(const label id)
{
    switch (id)
    {
        FOAM_EQN_OF_STATE_MODEL_IDS(FOAM_CONCRETE_MODEL_ID_CASE)
        default: return false;
    }
}

/** Return true if ID identifies a registered concrete thermodynamic law */
inline bool isConcreteThermoModelId(const label id)
{
    switch (id)
    {
        FOAM_THERMO_MODEL_IDS(FOAM_CONCRETE_MODEL_ID_CASE)
        default: return false;
    }
}

/** Return true if ID identifies a registered concrete transport model */
inline bool isConcreteTransportModelId(const label id)
{
    switch (id)
    {
        FOAM_TRANSPORT_MODEL_IDS(FOAM_CONCRETE_MODEL_ID_CASE)
        default: return false;
    }
}

/** Return true if ID identifies a registered concrete conservative wrapper */
inline bool isConcreteThermoConservativeTypeId(const label id)
{
    switch (id)
    {
        FOAM_THERMO_CONSERVATIVE_TYPE_IDS(FOAM_CONCRETE_MODEL_ID_CASE)
        default: return false;
    }
}

#undef FOAM_CONCRETE_MODEL_ID_CASE

} // End namespace thermoModelIds
} // End namespace Foam

#endif

// ************************************************************************* //
