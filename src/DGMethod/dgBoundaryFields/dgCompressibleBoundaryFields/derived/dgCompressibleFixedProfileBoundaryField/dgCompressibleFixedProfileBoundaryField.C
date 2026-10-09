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
#include <cmath>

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
    pBC_(patch.size()),
    TBC_(patch.size()),
    UBC_(patch.size())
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
    if (hasP_) pProf_ = Function1<scalar>::New("pProfile", dict, obr);
    if (hasT_) TProf_ = Function1<scalar>::New("TProfile", dict, obr);
    if (hasU_) UProf_ = Function1<vector>::New("UProfile", dict, obr);

    // Cache stationary spatial profiles in the same Gauss order as the traces.
    label nPatchFaces = 0;
    forAll(dgMesh_.faces(), faceI)
    {
        const dgGeomFace& face = *dgMesh_.faces()[faceI];
        if
        (
            !face.isBoundary() || face.isProcessorPatch()
         || face.patchID() != patch_.index()
        )
        {
            continue;
        }

        const label patchFaceI = dgMesh_.getLocalFaceID(faceI, patch_.index());
        const List<vector>& points = face.physicGaussPoints();
        if
        (
            patchFaceI < 0 || patchFaceI >= patch_.size()
         || points.size() != face.nGauss() || points.empty()
         || !pBC_[patchFaceI].empty()
        )
        {
            FatalErrorInFunction
                << "Invalid face/Gauss-point mapping for fixedProfile on patch "
                << patch_.name() << ", DG face " << faceI
                << exit(FatalError);
        }

        scalarField s(points.size());
        forAll(points, gp)
        {
            s[gp] = (dir_ & points[gp]) - origin_;
        }

        pBC_[patchFaceI].setSize(points.size(), Zero);
        TBC_[patchFaceI].setSize(points.size(), Zero);
        UBC_[patchFaceI].setSize(points.size(), vector::zero);
        if (hasP_) pBC_[patchFaceI] = pProf_->value(s);
        if (hasT_) TBC_[patchFaceI] = TProf_->value(s);
        if (hasU_) UBC_[patchFaceI] = UProf_->value(s);

        forAll(points, gp)
        {
            const scalar p = pBC_[patchFaceI][gp];
            const scalar T = TBC_[patchFaceI][gp];
            const vector& U = UBC_[patchFaceI][gp];
            if
            (
                (hasP_ && (!std::isfinite(p) || p <= 0))
             || (hasT_ && (!std::isfinite(T) || T <= 0))
             || (hasU_ &&
                (!std::isfinite(U.x()) || !std::isfinite(U.y())
                 || !std::isfinite(U.z())))
            )
            {
                FatalIOErrorInFunction(dict)
                    << "Invalid profile value on patch " << patch_.name()
                    << ", patch face " << patchFaceI << ", Gauss point " << gp
                    << ": p=" << p << ", T=" << T << ", U=" << U
                    << exit(FatalIOError);
            }
        }
        ++nPatchFaces;
    }

    if (nPatchFaces != patch_.size())
    {
        FatalErrorInFunction
            << "Expected " << patch_.size() << " faces on patch "
            << patch_.name() << ", found " << nPatchFaces
            << exit(FatalError);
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
