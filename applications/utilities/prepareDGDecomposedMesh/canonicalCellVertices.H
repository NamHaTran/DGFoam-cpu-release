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

Description
    Address undecomposed cell vertices in processor-local point numbering.

\*---------------------------------------------------------------------------*/

#ifndef Foam_canonicalCellVertices_H
#define Foam_canonicalCellVertices_H

#include "polyMesh.H"
#include "cellShape.H"
#include "HashSet.H"
#include "labelList.H"

namespace Foam
{

/**
 * \brief Preserve global cell model order in processor-local point labels.
 *
 * \param mesh Undecomposed mesh defining the modal reference frames.
 * \param cellAddressing Local-to-global cell addressing from decomposePar.
 * \param pointAddressing Local-to-global point addressing from decomposePar.
 * \return One ordered local vertex list per processor cell.
 *
 * \details
 * The mapping is purely topological and independent of polynomial order.
 * Missing points, duplicate addressing and invalid global indices are fatal.
 */
inline labelListList canonicalCellVertices
(
    const polyMesh& mesh,
    const labelUList& cellAddressing,
    const labelUList& pointAddressing
)
{
    labelList globalToLocalPoint(mesh.nPoints(), -1);

    forAll(pointAddressing, localPointI)
    {
        const label globalPointI = pointAddressing[localPointI];

        if
        (
            globalPointI < 0 || globalPointI >= mesh.nPoints()
         || globalToLocalPoint[globalPointI] != -1
        )
        {
            FatalErrorInFunction
                << "Invalid or duplicate pointProcAddressing entry "
                << globalPointI << " at local point " << localPointI << nl
                << "Run decomposePar again for this mesh."
                << exit(FatalError);
        }

        globalToLocalPoint[globalPointI] = localPointI;
    }

    labelListList result(cellAddressing.size());
    labelHashSet globalCells;

    forAll(cellAddressing, localCellI)
    {
        const label globalCellI = cellAddressing[localCellI];

        if
        (
            globalCellI < 0 || globalCellI >= mesh.nCells()
         || !globalCells.insert(globalCellI)
        )
        {
            FatalErrorInFunction
                << "Invalid or duplicate cellProcAddressing entry "
                << globalCellI << " at local cell " << localCellI << nl
                << "Run decomposePar again for this mesh."
                << exit(FatalError);
        }

        const cellShape& shape = mesh.cellShapes()[globalCellI];
        labelList& vertices = result[localCellI];
        vertices.setSize(shape.size());

        forAll(shape, vertexI)
        {
            const label localPointI = globalToLocalPoint[shape[vertexI]];

            if (localPointI < 0)
            {
                FatalErrorInFunction
                    << "Global vertex " << shape[vertexI] << " of cell "
                    << globalCellI << " is absent from pointProcAddressing."
                    << nl << "Run decomposePar again for this mesh."
                    << exit(FatalError);
            }

            vertices[vertexI] = localPointI;
        }
    }

    return result;
}

} // End namespace Foam

#endif

// ************************************************************************* //
