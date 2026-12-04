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
    Foam::reducedDimensionCorrection

Description
    Projection of selected modal fields onto a configured 1D or 2D subspace.

SourceFiles
    reducedDimensionCorrection.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_reducedDimensionCorrection_H
#define Foam_reducedDimensionCorrection_H

#include "dgLimiter.H"

namespace Foam
{

/**
 * \class Foam::reducedDimensionCorrection
 * \brief Clear selected Cartesian directions of vector and tensor DoFs.
 *
 * \details The conservative phase uses fields. Optional auxiliary correction
 * uses gradFields after mass projection. Neither phase touches limitedCells.
 * Tensor projection clears each selected row and column. No energy adjustment
 * is made.
 */
class reducedDimensionCorrection : public dgLimiter
{
    /** Bit mask of Cartesian directions removed from each selected DoF. */
    label omittedMask_;

    /** Read the optional auxiliary phase and validate selected field types. */
    void readControls();

    /** Project all cell modes, then rebuild and synchronize Gauss values. */
    void projectFields(const List<limitedField>& fields);

    /** Required scalar hook; scalar fields are rejected during configuration. */
    void limitField(dgField<scalar>&, const label) override;

    /** Clear the configured components of every vector mode in one cell. */
    void limitField(dgField<vector>& field, const label cellID) override;

public:
    /** Runtime selection name. */
    TypeName("reducedDimensionCorrection");

    /** Construct the correction without limited-cell reporting or a detector. */
    reducedDimensionCorrection(const dictionary& dict, const dgGeomMesh& mesh);

    /** Re-read field lists, omitted directions and the limitGradient switch. */
    void read(const dictionary& dict) override;

    /** Compatibility entry point for conservative correction. */
    void correct() override;

    /** Project only the configured conservative fields. */
    void limit() override;

    /** Project only gradFields when limitGradient is enabled. */
    void limitAux() override;

    /** Directions removed from selected vector and tensor modes. */
    label omittedMask() const { return omittedMask_; }

};

} // End namespace Foam

#endif

// ************************************************************************* //
