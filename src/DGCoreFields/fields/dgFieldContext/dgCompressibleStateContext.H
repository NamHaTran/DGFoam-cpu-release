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
    along with DGFoam.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::dgCompressibleStateContext

Description
    dgCompressibleStateContext aggregates conservative, primitive, gradient,
    and thermophysical DG field contexts for compressible algorithms.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleStateContext_H
#define Foam_dgCompressibleStateContext_H

#include "dgConsFieldCtxt.H"
#include "dgConsGradFieldCtext.H"
#include "dgPrimFieldCtext.H"
#include "dgPrimGradFieldCtext.H"
#include "dgThermoFieldCtext.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
             Struct dgCompressibleStateContext Declaration
\*---------------------------------------------------------------------------*/

/**
 * \struct Foam::dgCompressibleStateContext
 * \brief Aggregate view of the CPU-side compressible DG state contexts
 *
 * \details
 * dgCompressibleStateContext bundles the conservative, primitive, gradient,
 * and thermophysical field contexts needed by higher-level algorithms. All
 * references are non-owning and must outlive the aggregate.
 */
struct dgCompressibleStateContext
{
    /** Conservative state context */
    dgConsFieldCtxt& conservative;

    /** Conservative-gradient state context */
    dgConsGradFieldCtext& conservativeGrad;

    /** Primitive state context */
    dgPrimFieldCtext& primitive;

    /** Primitive-gradient state context */
    dgPrimGradFieldCtext& primitiveGrad;

    /** Thermophysical state context */
    const dgThermoFieldCtext& thermophysical;

    /** Return mutable access to conservative host fields. */
    dgConsFieldCtxt& accessHostConservativeFields()
    {
        return conservative;
    }

    /** Return mutable access to conservative-gradient host fields. */
    dgConsGradFieldCtext& accessHostConservativeGradFields()
    {
        return conservativeGrad;
    }

    /** Return mutable access to primitive host fields. */
    dgPrimFieldCtext& accessHostPrimitiveFields()
    {
        return primitive;
    }

    /** Return mutable access to primitive-gradient host fields. */
    dgPrimGradFieldCtext& accessHostPrimitiveGradFields()
    {
        return primitiveGrad;
    }

    /** Return read-only access to thermophysical host fields. */
    const dgThermoFieldCtext& accessHostThermophysicalFields() const
    {
        return thermophysical;
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
