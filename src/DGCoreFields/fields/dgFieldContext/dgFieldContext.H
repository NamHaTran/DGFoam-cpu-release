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
    Foam::dgFieldContextEntry
    Foam::dgAdditionalFieldRegistry
    Foam::dgConsFieldCtxt
    Foam::dgConsGradFieldCtext
    Foam::dgPrimFieldCtext
    Foam::dgPrimGradFieldCtext
    Foam::dgThermoFieldCtext
    Foam::dgCompressibleStateContext

Description
    dgFieldContext collects the CPU-side DG field context building blocks in
    one umbrella include.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgFieldContext_H
#define Foam_dgFieldContext_H

#include "dgFieldContextEntry.H"
#include "dgAdditionalFieldRegistry.H"
#include "dgConsFieldCtxt.H"
#include "dgConsGradFieldCtext.H"
#include "dgPrimFieldCtext.H"
#include "dgPrimGradFieldCtext.H"
#include "dgThermoFieldCtext.H"
#include "dgCompressibleStateContext.H"

#endif

// ************************************************************************* //
