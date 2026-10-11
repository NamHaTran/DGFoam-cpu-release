/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     | www.openfoam.com
    \\  /    A nd           |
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

#ifndef Foam_dgCompressibleTemperatureJumpModel_H
#define Foam_dgCompressibleTemperatureJumpModel_H

#include "autoPtr.H"
#include "dgCompressibleBoundaryModelManifest.H"
#include "dictionary.H"
#include "dgCompressibleBoundaryState.H"
#include "dgField.H"
#include "gpuDgCompressibleTemperatureJumpConfig.H"
#include "runTimeSelectionTables.H"
#include "scalar.H"
#include "vector.H"
#include "word.H"

namespace Foam
{

class dgGeomMesh;
class dgThermoConservative;
class fvPatch;

/*---------------------------------------------------------------------------*\
             Class dgCompressibleTemperatureJumpModel Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgCompressibleTemperatureJumpModel
 * \brief Run-time selectable base class for wall temperature-jump models.
 *
 * \details
 * Derived models compute a temperature-jump length and corrected physical
 * temperature gradient at a boundary Gauss point from the local
 * thermodynamic state.
 */
class dgCompressibleTemperatureJumpModel
{
protected:

    /// Boundary patch using this jump model.
    const fvPatch& patch_;

    /// DG geometry mesh.
    const dgGeomMesh& dgMesh_;

    /// Conservative thermodynamic model and transport laws.
    const dgThermoConservative& thermo_;

    /// Cached conservative density field.
    const dgField<scalar>& rho_;

    /// Cached conservative momentum field.
    const dgField<vector>& rhoU_;

    /// Model dictionary retained for diagnostics and derived classes.
    const dictionary dict_;

public:

    /// Run-time type name for the abstract model family.
    TypeName("temperatureJump");

    declareRunTimeSelectionTable
    (
        autoPtr,
        dgCompressibleTemperatureJumpModel,
        dictionary,
        (
            const fvPatch& patch,
            const dgGeomMesh& dgMesh,
            const dgThermoConservative& thermo,
            const dictionary& dict
        ),
        (patch, dgMesh, thermo, dict)
    );

    /// Construct from a boundary patch, DG mesh, thermo model and dictionary.
    dgCompressibleTemperatureJumpModel
    (
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    /// Destructor.
    virtual ~dgCompressibleTemperatureJumpModel() = default;

    /// Return the family ID and registered runtime-model ID.
    DGF_MODEL_ID_INTERFACE(dgCompressibleTemperatureJumpFamily);

    /// Create the named temperature-jump model from the dictionary table.
    static autoPtr<dgCompressibleTemperatureJumpModel> New
    (
        const word& modelName,
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    /**
     * \brief Return the temperature-jump length at a boundary Gauss point.
     *
     * \param state Boundary state used to evaluate local thermophysical
     *     properties.
     * \return Coefficient multiplying the wall-normal temperature gradient.
     */
    virtual scalar jumpLength
    (
        const dgCompressibleBoundaryState& state
    ) const = 0;

    /**
     * \brief Solve the wall-normal temperature gradient from the jump law.
     *
     * \param state Boundary state at one Gauss point.
     * \param Twall Prescribed wall temperature.
     * \param snGradT Wall-normal temperature gradient when valid.
     * \return True when the jump length permits a gradient correction.
     */
    virtual bool calcSnGradT
    (
        const dgCompressibleBoundaryState& state,
        const scalar Twall,
        scalar& snGradT
    ) const = 0;

    /**
     * \brief Calculate the corrected physical temperature gradient.
     *
     * \param state Boundary state with the interior temperature gradient.
     * \param Twall Prescribed wall temperature.
     * \param gradTBC Corrected temperature gradient when valid.
     * \return True when the jump length permits a gradient correction.
     */
    virtual bool calcGradT
    (
        const dgCompressibleBoundaryState& state,
        const scalar Twall,
        vector& gradTBC
    ) const = 0;

    /**
     * \brief Solve the gas temperature at the wall using a finite difference.
     *
     * \details
     * Uses snGradT = normalDeltaCoeff*(TJump - TReference). With centroid
     * data, TReference = Tcentre + gradTMinus dot tangentialDelta and the
     * coefficient is the inverse centroid-to-Gauss-point normal distance.
     * Otherwise TReference is reconstructed from the conservative means.
     * Surface properties and pressure follow jumpLength(state).
     *
     * \param state Boundary state with a positive normalDeltaCoeff.
     * \param Twall Prescribed wall temperature.
     * \return Gas temperature at the boundary, not the temperature difference.
     */
    virtual scalar calcTJump
    (
        const dgCompressibleBoundaryState& state,
        const scalar Twall
    ) const = 0;

    /// Pack the selected model ID and coefficients for GPU-side dispatch.
    virtual void writeGpuConfig
    (
        dgDeviceCompressibleTemperatureJumpConfig& config
    ) const;
};

} // End namespace Foam

#endif

// ************************************************************************* //
