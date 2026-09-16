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
    Foam::boundaryConditionIds

Description
    Stable integer identifiers for DG boundary-field groups and concrete
    boundary conditions used by GPU dispatch.

SourceFiles
    boundaryConditionIds.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_boundaryConditionIds_H
#define Foam_boundaryConditionIds_H

#include "label.H"

/*---------------------------------------------------------------------------*\
                       Boundary-condition ID registries
\*---------------------------------------------------------------------------*/

/**
 * \brief Boundary-field group identifiers currently supported on the GPU
 *
 * The dgGeneral boundary-field group is intentionally left for later work.
 */
#define FOAM_BOUNDARY_FIELD_IDS(Model) \
    Model(dgCompressibleBoundaryField, 1)

/**
 * \brief Concrete conditions derived from dgCompressibleBoundaryField
 *
 * Add a new compressible condition as
 * \c Model(className, uniquePositiveId).
 */
#define FOAM_COMPRESSIBLE_BOUNDARY_CONDITION_IDS(Model)              \
    Model(dgCompressibleFixedValueBoundaryField, 1)                  \
    Model(dgCompressibleZeroGradientBoundaryField, 2)                \
    Model(dgCompressibleSymmetryBoundaryField, 3)                    \
    Model(dgCompressibleSlipWallBoundaryField, 4)                    \
    Model(dgCompressibleAdiabaticWallBoundaryField, 5)               \
    Model(dgCompressibleIsothermoWallBoundaryField, 6)               \
    Model(dgCompressiblePressureOutflowBoundaryField, 7)             \
    Model(dgCompressiblePressureMachTemperatureBoundaryField, 8)     \
    Model(dgCompressibleRiemannInvariantBoundaryField, 9)            \
    Model(dgCompressibleMachInletKnudsenOutletCouplingBoundaryField, 10) \
    Model(dgCompressibleUSlipTJumpBoundaryField, 11)

namespace Foam
{

/*---------------------------------------------------------------------------*\
                     Namespace boundaryConditionIds
\*---------------------------------------------------------------------------*/

/**
 * \namespace Foam::boundaryConditionIds
 * \brief Registry of stable DG boundary-condition IDs for GPU dispatch
 *
 * \details
 * Boundary identification uses two levels:
 *
 * \li \c boundaryFieldId identifies the boundary-field group.
 * \li A group-specific condition ID identifies the concrete patch condition.
 *
 * ID \c 0 means no GPU-supported group or the reserved base condition. A
 * concrete compressible condition must override \c boundaryConditionId() and
 * return a unique positive ID from this registry.
 *
 * Duplicate IDs are detected at compile time by generated switch statements.
 * A concrete model that forgets its override, or returns an unregistered ID,
 * is rejected by the dgCompressibleBoundaryField runtime-selection factory.
 *
 * \par Adding a new compressible boundary condition
 * For a new class named \c dgCompressibleFarFieldBoundaryField:
 *
 * \code
 * #define FOAM_COMPRESSIBLE_BOUNDARY_CONDITION_IDS(Model) \
 *     ...                                                  \
 *     Model(dgCompressibleFarFieldBoundaryField, 11)
 * \endcode
 *
 * Then add this override to the concrete class:
 *
 * \code
 * inline label boundaryConditionId() const override
 * {
 *     return boundaryConditionIds::toLabel
 *     (
 *         boundaryConditionIds::compressibleBoundaryCondition::
 *             dgCompressibleFarFieldBoundaryField
 *     );
 * }
 * \endcode
 *
 * Rebuild \c libDGMethod after changing the registry.
 *
 * \ingroup grpDGMethod
 */
namespace boundaryConditionIds
{

#define FOAM_DECLARE_BOUNDARY_ID(Name, Id) Name = Id,

/** IDs for GPU-supported boundary-field groups */
enum class boundaryField : label
{
    none = 0,
    FOAM_BOUNDARY_FIELD_IDS(FOAM_DECLARE_BOUNDARY_ID)
};

/** IDs for concrete compressible DG boundary conditions */
enum class compressibleBoundaryCondition : label
{
    dgCompressibleBoundaryFieldBase = 0,
    FOAM_COMPRESSIBLE_BOUNDARY_CONDITION_IDS(FOAM_DECLARE_BOUNDARY_ID)
};

#undef FOAM_DECLARE_BOUNDARY_ID

/** Convert a strongly typed boundary ID to an OpenFOAM label */
template<class BoundaryId>
constexpr label toLabel(const BoundaryId id)
{
    return static_cast<label>(id);
}

namespace detail
{

#define FOAM_BOUNDARY_ID_CASE(Name, Id) case Id: break;

inline void checkBoundaryFieldIds(const label id)
{
    switch (id)
    {
        case 0: break;
        FOAM_BOUNDARY_FIELD_IDS(FOAM_BOUNDARY_ID_CASE)
        default: break;
    }
}

inline void checkCompressibleBoundaryConditionIds(const label id)
{
    switch (id)
    {
        case 0: break;
        FOAM_COMPRESSIBLE_BOUNDARY_CONDITION_IDS(FOAM_BOUNDARY_ID_CASE)
        default: break;
    }
}

#undef FOAM_BOUNDARY_ID_CASE

} // End namespace detail

#define FOAM_CONCRETE_BOUNDARY_ID_CASE(Name, Id) case Id: return true;

/** Return true if ID identifies a GPU-supported boundary-field group */
inline bool isConcreteBoundaryFieldId(const label id)
{
    switch (id)
    {
        FOAM_BOUNDARY_FIELD_IDS(FOAM_CONCRETE_BOUNDARY_ID_CASE)
        default: return false;
    }
}

/** Return true if ID identifies a registered compressible condition */
inline bool isConcreteCompressibleBoundaryConditionId(const label id)
{
    switch (id)
    {
        FOAM_COMPRESSIBLE_BOUNDARY_CONDITION_IDS
        (
            FOAM_CONCRETE_BOUNDARY_ID_CASE
        )
        default: return false;
    }
}

#undef FOAM_CONCRETE_BOUNDARY_ID_CASE

} // End namespace boundaryConditionIds
} // End namespace Foam

#endif

// ************************************************************************* //
