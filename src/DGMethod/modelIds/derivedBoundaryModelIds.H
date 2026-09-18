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
    Foam::derivedBoundaryModelIds

Description
    Stable IDs for derived boundary-model families used by CPU and GPU.

\*---------------------------------------------------------------------------*/

#ifndef Foam_derivedBoundaryModelIds_H
#define Foam_derivedBoundaryModelIds_H

#include "label.H"

/** \brief Derived boundary-model families with GPU configurations. */
#define FOAM_DG_DERIVED_BOUNDARY_MODEL_GROUP_IDS(Model) \
    Model(temperatureJump, 1)                          \
    Model(velocitySlip, 2)

namespace Foam
{
namespace derivedBoundaryModelIds
{

#define FOAM_DECLARE_DERIVED_BOUNDARY_MODEL_GROUP_ID(Name, Id) Name = Id,

/** \brief Identify the base-class family of a derived boundary model. */
enum class modelGroup : label
{
    none = 0,
    FOAM_DG_DERIVED_BOUNDARY_MODEL_GROUP_IDS
    (
        FOAM_DECLARE_DERIVED_BOUNDARY_MODEL_GROUP_ID
    )
};

#undef FOAM_DECLARE_DERIVED_BOUNDARY_MODEL_GROUP_ID

/** \brief Convert a model-group ID to an OpenFOAM label. */
constexpr label toLabel(const modelGroup id)
{
    return static_cast<label>(id);
}

#define FOAM_DERIVED_BOUNDARY_MODEL_GROUP_ID_CASE(Name, Id) \
    case Id: return true;

/** \brief Check whether an ID names a registered model family. */
inline bool isConcreteModelGroupId(const label id)
{
    switch (id)
    {
        FOAM_DG_DERIVED_BOUNDARY_MODEL_GROUP_IDS
        (
            FOAM_DERIVED_BOUNDARY_MODEL_GROUP_ID_CASE
        )
        default: return false;
    }
}

#undef FOAM_DERIVED_BOUNDARY_MODEL_GROUP_ID_CASE

} // End namespace derivedBoundaryModelIds
} // End namespace Foam

#endif

// ************************************************************************* //
