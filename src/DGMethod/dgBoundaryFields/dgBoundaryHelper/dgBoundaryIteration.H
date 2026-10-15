/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2025 Ha Nam Tran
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
    dgBoundaryIteration.H

Description
    Shared traversal of physical boundary Gauss points.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgBoundaryIteration_H
#define Foam_dgBoundaryIteration_H

#include "dgBoundaryPoint.H"

namespace Foam
{
namespace dgBoundaryHelper
{

/**
 * \brief Visit Gauss points with an assigned physical boundary condition.
 * \param face Face field supplying geometry and addressing.
 * \param cellID Owner cell index.
 * \param patchToCondition Patch-to-condition lookup table.
 * \param visit Callback accepting a BoundaryPoint and condition index.
 */
template<class FaceField, class PatchMap, class Visitor>
inline void forEachBoundaryPoint
(
    const FaceField& face,
    const label cellID,
    const PatchMap& patchToCondition,
    const Visitor& visit
)
{
    for (label faceI = 0; faceI < face.nFaces(); ++faceI)
    {
        if (!face.isBoundary(faceI))
        {
            continue;
        }
        const label conditionI = patchToCondition[face.getOwnerPatchID(faceI)];
        if (conditionI < 0)
        {
            continue;
        }
        const vector n = face.faces()[faceI]->normal();
        for (label g = 0; g < face.nGaussPerFace(); ++g)
        {
            visit(BoundaryPoint{cellID, faceI, g, n}, conditionI);
        }
    }
}

} // End namespace dgBoundaryHelper
} // End namespace Foam

#endif

// ************************************************************************* //
