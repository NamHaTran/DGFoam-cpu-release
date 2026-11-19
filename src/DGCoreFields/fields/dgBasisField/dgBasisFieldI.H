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

Class
    Foam::dgBasisField

Description
    Inline implementations for Foam::dgBasisField.

SourceFiles
    dgBasisFieldI.H

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgBasisFieldI_H
#define Foam_dgBasisFieldI_H

#include <cmath>

namespace Foam
{

// * * * * * * * * Compute scalar basis  * * * * * * * //

inline void dgBasisField::computeBasisField()
{
    const dgGeomCell& cell = *mesh_.cells()[cellID_];
    const List<List<scalar>>& basisCell = cell.basis();

    const label nFaces = faceLabels_.size();
    basis_.setSize(nDof_);

    for (label dof = 0; dof < nDof_; ++dof)
    {
        // Create GaussField for basis[dof]
        GaussField<scalar> phi(cellID_, &mesh_);

        // ---- CELL GAUSS POINTS ---- //
        for (label g = 0; g < cell.nGauss(); ++g)
        {
            phi.cellValueAt(g) = basisCell[g][dof];
        }

        // ---- FACE GAUSS POINTS ---- //
        for (label lf = 0; lf < nFaces; ++lf)
        {
            const label faceID = faceLabels_[lf];
            const dgGeomFace& face = *mesh_.faces()[faceID];
            const bool isBoundary = (faceID >= mesh_.nInternalFaces());
            const bool ownerSide = (mesh_.faceOwner()[faceID] == cellID_);

            // OWNER SIDE CASES
            if (ownerSide)
            {
                const auto& minusB = face.ownerBasis();
                const auto& plusB =
                    isBoundary ? minusB : face.neighborBasis();

                const label nG = face.gaussPointsOwner().size();

                for (label g = 0; g < nG; ++g)
                {
                    phi.faceMinusValueAt(lf, g) = minusB[g][dof];
                    phi.facePlusValueAt(lf, g)  = plusB[g][dof];
                }
            }
            else // NEIGHBOR SIDE CASES
            {
                const auto& minusB  = face.neighborBasis();
                const auto& plusB   = face.ownerBasis();
                const label nG = face.gaussPointsNeighbor().size();

                for (label g = 0; g < nG; ++g)
                {
                    phi.faceMinusValueAt(lf, g) = minusB[g][dof];
                    phi.facePlusValueAt(lf, g)  = plusB[g][dof];
                }
            }
        }

        basis_[dof] = phi;
    }
}


// * * * * * * * Compute derivative basis * * * * * * * //

inline void dgBasisField::computeDBasisField()
{
    const dgGeomCell& cell = *mesh_.cells()[cellID_];
    invJT_.setSize(cell.nGauss());
    forAll(invJT_, gp)
    {
        invJT_[gp] = T(inv
        (
            geometricJacobian::calcJacobianTensorAtInteriorGaussPt
            (
                cell.type(), cell.gaussPoints()[gp], cell.points()
            )
        ));
    }
}

inline vector dgBasisField::volumeGradient(const label dof, const label gp) const
{
    const auto& cell = *mesh_.cells()[cellID_];
    const scalar r = cell.dBasis_dEta1()[gp][dof];
    const scalar s = cell.dBasis_dEta2()[gp][dof];
    const scalar t = cell.dBasis_dEta3()[gp][dof];
    const tensor& J = invJT_[gp];
    return vector
    (
        std::fma(J.xx(), r, std::fma(J.xy(), s, J.xz()*t)),
        std::fma(J.yx(), r, std::fma(J.yy(), s, J.yz()*t)),
        std::fma(J.zx(), r, std::fma(J.zy(), s, J.zz()*t))
    );
}

inline GaussField<vector> dgBasisField::getDBasis(const label dof) const
{
    const auto& cell = *mesh_.cells()[cellID_];
    const label nFaces = faceLabels_.size();
    GaussField<vector> dPhi(cellID_, &mesh_);
    for (label gp = 0; gp < cell.nGauss(); ++gp)
    {
        dPhi.cellValueAt(gp) = volumeGradient(dof, gp);
    }
    // ---- FACE GAUSS POINTS ---- //
    for (label lf = 0; lf < nFaces; ++lf)
    {
        const label faceID = faceLabels_[lf];
        const dgGeomFace& face = *mesh_.faces()[faceID];
        const bool isBoundary = (faceID >= mesh_.nInternalFaces());
        const bool ownerSide = (mesh_.faceOwner()[faceID] == cellID_);

        auto loadVec = [&](const List<List<scalar>>& B1,
                           const List<List<scalar>>& B2,
                           const List<List<scalar>>& B3,
                           label g)
        {
            return vector(B1[g][dof], B2[g][dof], B3[g][dof]);
        };

        if (ownerSide)
        {
            const auto& m1 = face.owner_dBasis_dEta1();
            const auto& m2 = face.owner_dBasis_dEta2();
            const auto& m3 = face.owner_dBasis_dEta3();

            const auto& p1 =
                isBoundary ? m1 : face.neighbor_dBasis_dEta1();
            const auto& p2 =
                isBoundary ? m2 : face.neighbor_dBasis_dEta2();
            const auto& p3 =
                isBoundary ? m3 : face.neighbor_dBasis_dEta3();

            const label nG = face.gaussPointsOwner().size();

            for (label g = 0; g < nG; ++g)
            {
                dPhi.faceMinusValueAt(lf, g) = loadVec(m1, m2, m3, g);
                dPhi.facePlusValueAt(lf, g)  = loadVec(p1, p2, p3, g);
            }
        }
        else
        {
            const auto& m1 = face.neighbor_dBasis_dEta1();
            const auto& m2 = face.neighbor_dBasis_dEta2();
            const auto& m3 = face.neighbor_dBasis_dEta3();

            const auto& p1 = face.owner_dBasis_dEta1();
            const auto& p2 = face.owner_dBasis_dEta2();
            const auto& p3 = face.owner_dBasis_dEta3();

            const label nG = face.gaussPointsNeighbor().size();

            for (label g = 0; g < nG; ++g)
            {
                dPhi.faceMinusValueAt(lf, g) = loadVec(m1, m2, m3, g);
                dPhi.facePlusValueAt(lf, g)  = loadVec(p1, p2, p3, g);
            }
        }
    }

    return dPhi;
}


// Access functions

inline const GaussField<scalar>&
dgBasisField::getBasis(const label dof) const
{
    return basis_[dof];
}

} // End namespace Foam

#endif

// ************************************************************************* //
