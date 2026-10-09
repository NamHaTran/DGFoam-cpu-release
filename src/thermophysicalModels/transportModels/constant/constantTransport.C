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

#include "constantTransport.H"
#include "gpuConstantTransportConfig.H"
#include "gpuTransportConfig.H"
#include "IOstreams.H"

namespace Foam
{

// * * * * * * * * * * * * * Static Data Members * * * * * * * * * * * * * * //

defineTypeNameAndDebug(constantTransport, 0);
DGF_REGISTER_MODEL
(
    transportLaw,
    constantTransport,
    dictionary
);


// * * * * * * * * * * * * * * * * Constructors  * * * * * * * * * * * * * * //

constantTransport::constantTransport
(
    const word& name,
    const dictionary& dict,
    const dgGeomMesh& mesh,
    const thermoLaw& thermo
)
:
    transportLaw(name, dict, mesh, thermo),
    mu_(Zero),
    Pr0_(Zero)
{
    read();
}


// * * * * * * * * * * * * * * Member Functions  * * * * * * * * * * * * * * //

void constantTransport::packGpuConfig(dgDeviceTransportConfig& config) const
{
    config = {};
    config.modelFamilyId = modelFamilyId();
    config.modelId = modelId();

    dgDeviceConstantTransportParams params{};
    params.mu = mu_;
    params.Pr = Pr0_;
    config.setParams(params);
}


scalar constantTransport::calcMu(const scalar) const
{
    return mu_;
}


scalar constantTransport::calcKappa(const scalar T) const
{
    return mu_*thermo_.calcCp(T)/Pr0_;
}


scalar constantTransport::calcPr(const scalar) const
{
    return Pr0_;
}


void constantTransport::read()
{
    if (!coeff_.found("transport"))
    {
        FatalIOErrorInFunction(coeff_)
            << "constant transport model requires a 'transport' "
            << "sub-dictionary containing entries 'mu' and 'Pr'."
            << nl << exit(FatalIOError);
    }

    const dictionary& transportDict = coeff_.subDict("transport");

    if (!transportDict.found("mu"))
    {
        FatalIOErrorInFunction(transportDict)
            << "Missing required entry 'mu' in constant transport dictionary."
            << nl << exit(FatalIOError);
    }
    mu_ = readScalar(transportDict.lookup("mu"));

    if (!transportDict.found("Pr"))
    {
        FatalIOErrorInFunction(transportDict)
            << "Missing required entry 'Pr' in constant transport dictionary."
            << nl << exit(FatalIOError);
    }
    Pr0_ = readScalar(transportDict.lookup("Pr"));

    if (mu_ < 0)
    {
        FatalIOErrorInFunction(transportDict)
            << "Invalid constant 'mu'. Must be >= 0."
            << nl << exit(FatalIOError);
    }

    if (Pr0_ <= 0)
    {
        FatalIOErrorInFunction(transportDict)
            << "Invalid Prandtl number. Must be > 0."
            << nl << exit(FatalIOError);
    }
}

} // End namespace Foam

// ************************************************************************* //
