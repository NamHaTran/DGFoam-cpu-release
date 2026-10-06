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

\*---------------------------------------------------------------------------*/

#include "dgCompressibleFixedProfileBoundaryField.H"
#include "dgThermoConservative.H"

namespace Foam
{

defineTypeNameAndDebug(dgCompressibleFixedProfileBoundaryField, 0);
DGF_REGISTER_MODEL
(
    dgCompressibleBoundaryField,
    dgCompressibleFixedProfileBoundaryField,
    dictionary
);


dgCompressibleFixedProfileBoundaryField::
dgCompressibleFixedProfileBoundaryField
(
    const fvPatch& patch,
    const dgGeomMesh& dgMesh,
    const dgThermoConservative& thermo,
    const dictionary& dict
)
:
    dgCompressibleBoundaryField(patch, dgMesh, thermo, dict),
    hasP_(false),
    hasT_(false),
    hasU_(false),
    pProf_(),
    TProf_(),
    UProf_(),
    dir_(dict.get<vector>("direction")),
    origin_(dict.get<scalar>("origin")),
    pBC_(patch.size(), Zero),
    TBC_(patch.size(), Zero),
    UBC_(patch.size(), Zero)
{
    const scalar magDir = mag(dir_);

    if (magDir < SMALL)
    {
        FatalIOErrorInFunction(dict)
            << "Profile direction magnitude must be greater than zero on "
            << "patch " << patch_.name() << exit(FatalIOError);
    }

    dir_ /= magDir;
    initProfiles(dict);
}


void dgCompressibleFixedProfileBoundaryField::initProfiles
(
    const dictionary& dict
)
{
    if (!dict.found("fields"))
    {
        FatalIOErrorInFunction(dict)
            << "Missing required entry 'fields' on patch " << patch_.name()
            << exit(FatalIOError);
    }

    const wordList flds = dict.get<wordList>("fields");

    if (flds.empty())
    {
        FatalIOErrorInFunction(dict)
            << "Entry 'fields' must contain at least one of p, T, or U on "
            << "patch " << patch_.name() << exit(FatalIOError);
    }

    forAll(flds, fieldI)
    {
        const word& fld = flds[fieldI];

        if (fld == "p")
        {
            if (hasP_)
            {
                FatalIOErrorInFunction(dict)
                    << "Duplicate field 'p' on patch " << patch_.name()
                    << exit(FatalIOError);
            }
            hasP_ = true;
        }
        else if (fld == "T")
        {
            if (hasT_)
            {
                FatalIOErrorInFunction(dict)
                    << "Duplicate field 'T' on patch " << patch_.name()
                    << exit(FatalIOError);
            }
            hasT_ = true;
        }
        else if (fld == "U")
        {
            if (hasU_)
            {
                FatalIOErrorInFunction(dict)
                    << "Duplicate field 'U' on patch " << patch_.name()
                    << exit(FatalIOError);
            }
            hasU_ = true;
        }
        else
        {
            FatalIOErrorInFunction(dict)
                << "Unsupported primitive field '" << fld << "' on patch "
                << patch_.name() << nl
                << "Valid fields are: p, T, U" << exit(FatalIOError);
        }
    }

    const objectRegistry* obr = &dgMesh_.getFvMesh();
    const scalarField s((dir_ & patch_.Cf()) - origin_);

    if (hasP_)
    {
        pProf_ = Function1<scalar>::New("pProfile", dict, obr);
        pBC_ = pProf_->value(s);

        forAll(pBC_, faceI)
        {
            if (pBC_[faceI] <= 0)
            {
                FatalIOErrorInFunction(dict)
                    << "pProfile returned non-positive pressure "
                    << pBC_[faceI] << " at patch face " << faceI
                    << " on patch " << patch_.name() << exit(FatalIOError);
            }
        }
    }

    if (hasT_)
    {
        TProf_ = Function1<scalar>::New("TProfile", dict, obr);
        TBC_ = TProf_->value(s);

        forAll(TBC_, faceI)
        {
            if (TBC_[faceI] <= 0)
            {
                FatalIOErrorInFunction(dict)
                    << "TProfile returned non-positive temperature "
                    << TBC_[faceI] << " at patch face " << faceI
                    << " on patch " << patch_.name() << exit(FatalIOError);
            }
        }
    }

    if (hasU_)
    {
        UProf_ = Function1<vector>::New("UProfile", dict, obr);
        UBC_ = UProf_->value(s);
    }
}


#include "fixedProfileUpdateConservativeFieldStatesI.H"


void dgCompressibleFixedProfileBoundaryField::checkPatchType() const
{
    if
    (
        patch_.type() != "patch"
     && patch_.type() != "wall"
    )
    {
        FatalErrorInFunction
            << "Boundary condition " << this->type() << " can only "
            << "be applied to patch types:\n"
            << "    patch\n"
            << "    wall\n"
            << "but patch " << patch_.name()
            << " is of type " << patch_.type() << nl
            << exit(FatalError);
    }
}

} // End namespace Foam

// ************************************************************************* //
