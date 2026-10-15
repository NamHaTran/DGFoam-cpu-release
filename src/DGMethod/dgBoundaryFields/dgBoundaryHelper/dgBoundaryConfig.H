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
    dgBoundaryConfig.H

Description
    Host helpers for packing boundary configuration values.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgBoundaryConfig_H
#define Foam_dgBoundaryConfig_H

#include "scalar.H"
#include "vector.H"

namespace Foam
{
namespace dgBoundaryHelper
{

/** \brief Pack an OpenFOAM vector into a device parameter's three components. */
inline void packVector(scalar (&target)[3], const vector& value)
{
    target[0] = value.x();
    target[1] = value.y();
    target[2] = value.z();
}

} // End namespace dgBoundaryHelper
} // End namespace Foam

#endif

// ************************************************************************* //
