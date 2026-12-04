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

\*---------------------------------------------------------------------------*/

#include "compressibleDGSampleSets.H"
#include "dgThermoConservative.H"
#include "addToRunTimeSelectionTable.H"
#include "Pstream.H"

namespace Foam
{
namespace dgFunctionObjects
{

defineTypeNameAndDebug(compressibleDGSampleSets, 0);
addToRunTimeSelectionTable
(
    functionObject,
    compressibleDGSampleSets,
    dictionary
);


compressibleDGSampleSets::compressibleDGSampleSets
(
    const word& name,
    const Time& runTime,
    const dictionary& dict
)
:
    DGSampleSets(name, runTime, dict),
    rhoName_(dict.getOrDefault<word>("rho", "rho")),
    rhoUName_(dict.getOrDefault<word>("rhoU", "rhoU")),
    EName_(dict.getOrDefault<word>("E", "E")),
    thermoName_
    (
        dict.getOrDefault<word>("thermo", "dgThermoConservative")
    )
{}


bool compressibleDGSampleSets::read(const dictionary& dict)
{
    DGSampleSets::read(dict);
    rhoName_ = dict.getOrDefault<word>("rho", "rho");
    rhoUName_ = dict.getOrDefault<word>("rhoU", "rhoU");
    EName_ = dict.getOrDefault<word>("E", "E");
    thermoName_ =
        dict.getOrDefault<word>("thermo", "dgThermoConservative");
    return true;
}


bool compressibleDGSampleSets::write()
{
    DGSampleSets::write();

    const dgField<scalar>& rho =
        mesh_.lookupObject<dgField<scalar>>(rhoName_);
    const dgField<vector>& rhoU =
        mesh_.lookupObject<dgField<vector>>(rhoUName_);
    const dgField<scalar>& E =
        mesh_.lookupObject<dgField<scalar>>(EName_);
    const dgThermoConservative& thermo =
        mesh_.lookupObject<dgThermoConservative>(thermoName_);

    if (!rho.hasDof() || !rhoU.hasDof() || !E.hasDof())
    {
        FatalErrorInFunction
            << "rho, rhoU and E must all own DG DoFs"
            << exit(FatalError);
    }
    if (!thermo.heIsInternalEnergy())
    {
        FatalErrorInFunction
            << type() << " requires conservative E to store internal energy; "
            << "thermo reports " << thermo.heName()
            << exit(FatalError);
    }

    for (label setI = 0; setI < nSampleSets(); ++setI)
    {
        const List<Sample>& setSamples = samples(setI);
        Field<scalar> pValues(setSamples.size());
        Field<scalar> TValues(setSamples.size());
        Field<vector> UValues(setSamples.size());

        forAll(setSamples, pointI)
        {
            const Sample& sample = setSamples[pointI];
            const scalar rhoValue = sampleValue(rho, sample);
            const vector rhoUValue = sampleValue(rhoU, sample);
            const scalar EValue = sampleValue(E, sample);
            const scalar rhoSafe = max(rhoValue, SMALL);
            const vector UValue = rhoUValue/rhoSafe;
            const scalar eValue =
                EValue/rhoSafe - 0.5*magSqr(UValue);

            UValues[pointI] = UValue;
            TValues[pointI] = thermo.calcTemperatureFromRhoHe
            (
                sample.firstCell, rhoSafe, eValue
            );
            pValues[pointI] = thermo.calcPressureFromRhoHe
            (
                sample.firstCell, rhoSafe, eValue
            );
        }

        autoPtr<coordSetWriter> writer;
        if (Pstream::master() && !outputCoordinates(setI).empty())
        {
            writer = newSetWriter(setI);
            writer->setCoordinates(outputCoordinates(setI));
            writer->nFields(3);

            const word fileName
            (
                nSampleSets() == 1
              ? word("primitiveFields")
              : word("primitiveFields_" + sampleSetName(setI))
            );
            writer->useTimeDir(true);
            writer->open(outputPath()/fileName);
            writer->beginTime(mesh_.time());
        }

        writeValuesTo("p", setI, pValues, writer.get());
        writeValuesTo("T", setI, TValues, writer.get());
        writeValuesTo("U", setI, UValues, writer.get());

        if (writer.valid())
        {
            writer->endTime();
        }
    }

    return true;
}

} // End namespace dgFunctionObjects
} // End namespace Foam
