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
    dgBoundaryPoint.H

Description
    Addressing and geometry of one boundary Gauss point.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgBoundaryPoint_H
#define Foam_dgBoundaryPoint_H

#include "label.H"
#include "vector.H"

namespace Foam
{
namespace dgBoundaryHelper
{

/** \brief Owner-cell addressing and unit normal at one boundary Gauss point. */
struct BoundaryPoint
{
    /** \brief Owner cell index. */
    label cellID;
    /** \brief Face index local to the owner cell. */
    label faceLocalID;
    /** \brief Gauss-point index local to the face. */
    label localGauss;
    /** \brief Outward unit normal. */
    vector n;
};

} // End namespace dgBoundaryHelper
} // End namespace Foam

#endif

// ************************************************************************* //
