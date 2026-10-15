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
    compressible/dgCompressibleBoundaryGradient.H

Description
    Reference views of primitive-variable boundary gradients.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleBoundaryGradient_H
#define Foam_dgCompressibleBoundaryGradient_H

#include "vector.H"

namespace Foam
{
namespace dgBoundaryHelper
{

/** \brief Interior primitive gradients, read at the current evaluation step. */
template<class GradUType>
struct PrimitiveGradientInput
{
    /** \brief Interior density gradient. */
    const vector& rho;
    /** \brief Interior velocity gradient in the solver's tensor representation. */
    const GradUType& U;
    /** \brief Interior temperature gradient. */
    const vector& T;
    /** \brief Interior pressure gradient. */
    const vector& p;
};

/** \brief Writable primitive gradient references for one boundary trace. */
template<class GradUType>
struct PrimitiveGradientOutput
{
    /** \brief Density gradient on the selected output trace. */
    vector& rho;
    /** \brief Velocity gradient on the selected output trace. */
    GradUType& U;
    /** \brief Temperature gradient on the selected output trace. */
    vector& T;
    /** \brief Pressure gradient on the selected output trace. */
    vector& p;
};

} // End namespace dgBoundaryHelper
} // End namespace Foam

#endif

// ************************************************************************* //
