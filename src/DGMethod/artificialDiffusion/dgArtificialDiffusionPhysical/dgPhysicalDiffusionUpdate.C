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

File
    dgPhysicalDiffusionUpdate.C

Description
    Evaluate physical viscosity and synchronize cell-constant face traces.

\*---------------------------------------------------------------------------*/

#include "dgArtificialDiffusionPhysical.H"
#include "PstreamReduceOps.H"
#include "error.H"
#include <cmath>

namespace Foam
{

void dgArtificialDiffusionPhysical::update
(
    const dgField<scalar>& rho,
    const dgField<vector>& U,
    const dgField<scalar>& a,
    const dgField<tensor>& gradU
)
{
    if (!enabled_) return;
    List<scalar> values(3*mesh_.nCells(), scalar(0));
    for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
    {
        auto sample = [&](scalar density, const vector& u, scalar sound, const tensor& g)
        {
            const auto result = physicalDiffusionAtPoint
            (
                coeffs_, hOverP_[cellI], density, sound, u.x(), u.y(), u.z(),
                g.xx(), g.xy(), g.xz(), g.yx(), g.yy(), g.yz(),
                g.zx(), g.zy(), g.zz()
            );
            if (!result.valid)
            {
                FatalErrorInFunction << "Invalid Physical sensor state in cell "
                    << cellI << abort(FatalError);
            }
            values[3*cellI] = max(values[3*cellI], result.mu);
            values[3*cellI+1] = max(values[3*cellI+1], result.sensor);
            values[3*cellI+2] = max(values[3*cellI+2], result.ducros);
        };
        const auto& r = rho.gaussFields()[cellI];
        const auto& u = U.gaussFields()[cellI];
        const auto& sound = a.gaussFields()[cellI];
        const auto& g = gradU.gaussFields()[cellI];
        forAll(r.cellField(), gp)
        {
            sample(r.cellField()[gp], u.cellField()[gp], sound.cellField()[gp], g.cellField()[gp]);
        }
        const auto& rf = r.faceField();
        for (label f = 0; f < rf.nFaces(); ++f)
        for (label gp = 0; gp < rf.nGaussPerFace(); ++gp)
        {
            sample
            (
                rf.minusValueOnFace(f,gp), u.faceField().minusValueOnFace(f,gp),
                sound.faceField().minusValueOnFace(f,gp), g.faceField().minusValueOnFace(f,gp)
            );
        }
    }
    setCellResults(values);
}

void dgArtificialDiffusionPhysical::setCellResults(const List<scalar>& values)
{
    if (!enabled_) return;
    if (values.size() != 3*mesh_.nCells())
    {
        FatalErrorInFunction << "Incorrect Physical result count" << abort(FatalError);
    }
    scalar muMax = 0;
    for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
    {
        for (label j = 0; j < 3; ++j)
        {
            if (!std::isfinite(values[3*cellI+j]) || values[3*cellI+j] < 0)
            {
                FatalErrorInFunction << "Invalid Physical result in cell "
                    << cellI << abort(FatalError);
            }
        }
        viscosity_().primitiveFieldRef()[cellI] = values[3*cellI];
        muMax = max(muMax, values[3*cellI]);
        sensor_().primitiveFieldRef()[cellI] = values[3*cellI+1];
        ducros_().primitiveFieldRef()[cellI] = values[3*cellI+2];
    }
    // Output patches carry the interior cell coefficient, as do physical traces.
    auto& patches = viscosity_().boundaryFieldRef();
    const auto& boundary = mesh_.getFvMesh().boundary();
    forAll(patches, patchI)
    {
        const auto& cells = boundary[patchI].faceCells();
        forAll(cells, faceI)
        {
            patches[patchI][faceI] = values[3*cells[faceI]];
        }
    }
    if (muAV_.valid())
    {
        // Assign constants directly; there is no polynomial reconstruction.
        for (label cellI = 0; cellI < mesh_.nCells(); ++cellI)
        {
            const scalar mu = values[3*cellI];
            auto& field = muAV_().gaussFields()[cellI];
            field.cellField() = mu;
            auto& face = field.faceField();
            for (label f = 0; f < face.nFaces(); ++f)
            {
                const dgGeomFace& geometry = *face.faces()[f];
                const label neighbour = geometry.isBoundary() ? -1
                  : (geometry.ownerId() == cellI
                    ? geometry.neighborId() : geometry.ownerId());
                const scalar plus = neighbour >= 0 ? values[3*neighbour] : mu;
                for (label gp = 0; gp < face.nGaussPerFace(); ++gp)
                {
                    face.minusValueOnFace(f,gp) = mu;
                    face.plusValueOnFace(f,gp) = plus;
                    if (geometry.isBoundary()) face.midValueOnFace(f,gp) = mu;
                }
            }
        }
        muAV_().synch();
    }
    if (report_)
    {
        reduce(muMax, maxOp<scalar>());
        Info<< "Physical artificial dynamic viscosity: max=" << muMax << nl;
    }
}

} // End namespace Foam

// ************************************************************************* //
