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
    Foam::dgCompressibleFixedProfileBoundaryField

Description
    Compressible DG fixed-profile boundary condition.

SourceFiles
    dgCompressibleFixedProfileBoundaryField.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleFixedProfileBoundaryField_H
#define Foam_dgCompressibleFixedProfileBoundaryField_H

#include "dgCompressibleBoundaryField.H"
#include "Function1.H"
#include "scalarField.H"
#include "vectorField.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
          Class dgCompressibleFixedProfileBoundaryField Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgCompressibleFixedProfileBoundaryField
 * \brief Prescribe selected primitive boundary fields using spatial profiles.
 *
 * \details
 * Each selected primitive field is evaluated at every physical face Gauss point using
 * a \c Function1 and the projected coordinate
 * \f$s_g=\mathbf{d}\cdot\mathbf{x}_g-s_0\f$. Unselected primitive fields retain
 * their interior values. The primitive ghost state is reflected about the
 * resulting boundary state:
 *
 * \f[
 *     q^+ = 2q_{BC} - q^-.
 * \f]
 *
 * If reflected pressure or temperature is non-positive, the corresponding
 * ghost value falls back to its boundary value. Boundary and ghost
 * conservative states are reconstructed independently from their primitive
 * states.
 */
class dgCompressibleFixedProfileBoundaryField
:
    public dgCompressibleBoundaryField
{
private:

    /** \brief Apply the pressure profile. */
    bool hasP_;

    /** \brief Apply the temperature profile. */
    bool hasT_;

    /** \brief Apply the velocity profile. */
    bool hasU_;

    /** \brief Pressure profile. */
    autoPtr<Function1<scalar>> pProf_;

    /** \brief Temperature profile. */
    autoPtr<Function1<scalar>> TProf_;

    /** \brief Velocity profile. */
    autoPtr<Function1<vector>> UProf_;

    /** \brief Normalized profile direction. */
    vector dir_;

    /** \brief Profile-coordinate origin. */
    scalar origin_;

    /** \brief Pressure boundary values indexed by patch face and local Gauss point. */
    List<scalarField> pBC_;

    /** \brief Temperature boundary values indexed by patch face and local Gauss point. */
    List<scalarField> TBC_;

    /** \brief Velocity boundary values indexed by patch face and local Gauss point. */
    List<vectorField> UBC_;

    /** \brief Read, validate, and evaluate the selected profiles. */
    void initProfiles(const dictionary& dict);

public:

    TypeName("compressible::fixedProfile");

    /**
     * \brief Construct from patch, DG mesh, thermo model, and dictionary.
     *
     * \param patch Finite-volume patch.
     * \param dgMesh DG geometric mesh.
     * \param thermo Conservative thermodynamic model.
     * \param dict Boundary-condition dictionary.
     */
    dgCompressibleFixedProfileBoundaryField
    (
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    /** \brief Default destructor. */
    virtual ~dgCompressibleFixedProfileBoundaryField() = default;

    /** \brief Return whether pressure is prescribed. */
    bool hasPressureProfile() const { return hasP_; }

    /** \brief Return whether temperature is prescribed. */
    bool hasTemperatureProfile() const { return hasT_; }

    /** \brief Return whether velocity is prescribed. */
    bool hasVelocityProfile() const { return hasU_; }

    /** \brief Return pressure samples in patch-face/Gauss-point order. */
    const List<scalarField>& pressureProfileValues() const { return pBC_; }

    /** \brief Return temperature samples in patch-face/Gauss-point order. */
    const List<scalarField>& temperatureProfileValues() const { return TBC_; }

    /** \brief Return velocity samples in patch-face/Gauss-point order. */
    const List<vectorField>& velocityProfileValues() const { return UBC_; }

    /**
     * \brief Reconstruct boundary and ghost conservative states.
     *
     * \param cellID Owner cell index.
     * \param faceLocalID Local face index on the owner cell.
     * \param localGauss Local Gauss-point index on the face.
     * \param n Outward unit normal of the owner cell.
     * \param rhoMinus Interior density.
     * \param rhoUMinus Interior momentum.
     * \param EMinus Interior total energy.
     * \param rhoPlus Ghost density.
     * \param rhoUPlus Ghost momentum.
     * \param EPlus Ghost total energy.
     * \param rhoBC Physical boundary density.
     * \param rhoUBC Physical boundary momentum.
     * \param EBC Physical boundary total energy.
     */
    virtual void updateConservativeFieldStates
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const scalar rhoMinus,
        const vector& rhoUMinus,
        const scalar EMinus,
        scalar& rhoPlus,
        vector& rhoUPlus,
        scalar& EPlus,
        scalar& rhoBC,
        vector& rhoUBC,
        scalar& EBC
    ) const override;

    /** \brief Check that the boundary condition uses a supported patch type. */
    virtual void checkPatchType() const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
