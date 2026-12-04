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
    along with OpenFOAM.  If not, see <http://www.gnu.org/licenses/>.

Class
    Foam::dgFunctionObjects::compressibleDGSampleSets

Description
    Write conservative DG samples and thermo-derived primitive samples.

SourceFiles
    compressibleDGSampleSets.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgFunctionObjects_compressibleDGSampleSets_H
#define Foam_dgFunctionObjects_compressibleDGSampleSets_H

#include "DGSampleSets.H"

namespace Foam
{

class dgThermoConservative;

namespace dgFunctionObjects
{

/*---------------------------------------------------------------------------*\
                 Class compressibleDGSampleSets Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgFunctionObjects::compressibleDGSampleSets
 * \brief Sample conservative and primitive compressible DG states.
 *
 * \details The inherited fields entry selects DoF-backed fields for the
 * ordinary sampled-set output. Independently, rho, rhoU and E are evaluated
 * from their DoFs at the same valid locations. The corresponding p, T and U
 * values are written together to a separate primitiveFields file using the
 * same set format and coordinates. On internal faces, conservative traces are
 * averaged before primitive reconstruction.
 *
 * Optional rho, rhoU, E and thermo entries override the registered object
 * names. With multiple sets, each primitiveFields file gains the set name as
 * a suffix to keep the files distinct.
 */
class compressibleDGSampleSets : public DGSampleSets
{
    /** Registered density DG field name. */
    word rhoName_;

    /** Registered momentum DG field name. */
    word rhoUName_;

    /** Registered total-energy DG field name. */
    word EName_;

    /** Registered compressible thermo object name. */
    word thermoName_;

public:

    /** Runtime selection name. */
    TypeName("DGFoam::compressible::sampleSets");

    /** Construct from the ordinary sampled-set dictionary. */
    compressibleDGSampleSets
    (
        const word& name,
        const Time& runTime,
        const dictionary& dict
    );

    /** Release the function object. */
    virtual ~compressibleDGSampleSets() = default;

    /** Update optional registered-object names. */
    virtual bool read(const dictionary& dict);

    /** Write DoF-backed fields and a separate primitiveFields file. */
    virtual bool write();
};

} // End namespace dgFunctionObjects
} // End namespace Foam

#endif
