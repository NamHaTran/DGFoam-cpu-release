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
    Foam::dgCompressibleBoundaryField

Description
    Base class for runtime-selectable compressible DG boundary conditions.

\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleBoundaryField_H
#define Foam_dgCompressibleBoundaryField_H

#include "word.H"
#include "dictionary.H"
#include "autoPtr.H"
#include "runTimeSelectionTables.H"
#include "dgGeomMesh.H"
#include "fvPatch.H"
#include "scalar.H"
#include "vector.H"
#include "tensor.H"
#include "symmTensor.H"
#include "sphericalTensor.H"
#include "boundaryConditionIds.H"

namespace Foam
{

class dgThermoConservative;
class dgCompressibleBoundaryManager;
template<class Type> class GaussField;

/*---------------------------------------------------------------------------*\
                 Class dgCompressibleBoundaryField Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgCompressibleBoundaryField
 * \brief Base class for runtime-selectable compressible DG boundary conditions
 *
 * \details
 * Defines the common interface used to compute conservative ghost states
 * \f$(\rho, \rho \mathbf{U}, E)^+\f$ from interior states at boundary-face
 * Gauss points.
 * It also exposes a matching per-Gauss-point interface for prescribed
 * middle-state values stored in faceGaussField::midValues().
 *
 * The class stores patch, DG mesh, and thermodynamic references and provides
 * helper conversions from primitive or pressure-Mach-temperature data to the
 * conservative variables required by the DG solver.
 */
class dgCompressibleBoundaryField
{
public:

    enum approach
    {
        riemann,
        prescribed
    };

protected:

    const fvPatch& patch_;
    const dgGeomMesh& dgMesh_;
    const dgThermoConservative& thermo_;
    const dictionary dict_;
    bool coupling_;
    word couplePatchName_;
    approach approach_;

    void primitiveToConservative
    (
        const scalar p,
        const scalar T,
        const vector& U,
        scalar& rho,
        vector& rhoU,
        scalar& E
    ) const;

    void pressureMachTemperatureToConservative
    (
        const scalar p,
        const scalar T,
        const vector& Mach,
        scalar& rho,
        vector& rhoU,
        scalar& E
    ) const;

    scalar pressureVelocityToConservativeEnergy
    (
        const scalar p,
        const scalar rho,
        const vector& U
    ) const;

    template<class Type>
    inline void assignAdditionalFieldGhostState
    (
        const Type& minus,
        Type& plus,
        Type& mid
    ) const
    {
        plus = minus;
        mid = minus;
    }

    template<class GradUType>
    inline void assignPrimitiveGradient
    (
        const vector& gradRhoMinus,
        const GradUType& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoPlus,
        GradUType& gradUPlus,
        vector& gradTPlus,
        vector& gradPPlus
    ) const
    {
        gradRhoPlus = gradRhoMinus;
        gradUPlus = gradUMinus;
        gradTPlus = gradTMinus;
        gradPPlus = gradPMinus;
    }

public:

    TypeName("compressible::boundaryField");

    declareRunTimeSelectionTable
    (
        autoPtr,
        dgCompressibleBoundaryField,
        dictionary,
        (
            const fvPatch& patch,
            const dgGeomMesh& dgMesh,
            const dgThermoConservative& thermo,
            const dictionary& dict
        ),
        (patch, dgMesh, thermo, dict)
    );

    dgCompressibleBoundaryField
    (
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    virtual ~dgCompressibleBoundaryField() = default;

    /** Return the GPU boundary-field group ID */
    virtual label boundaryFieldId() const
    {
        return boundaryConditionIds::toLabel
        (
            boundaryConditionIds::boundaryField::dgCompressibleBoundaryField
        );
    }

    /** Return the reserved base-condition ID unless overridden */
    virtual label boundaryConditionId() const
    {
        return boundaryConditionIds::toLabel
        (
            boundaryConditionIds::compressibleBoundaryCondition::
                dgCompressibleBoundaryFieldBase
        );
    }

    /** Return the immutable source settings used by the GPU bridge. */
    const dictionary& configDictionary() const
    {
        return dict_;
    }

    /** Return the thermophysical model used by this boundary condition. */
    const dgThermoConservative& thermo() const
    {
        return thermo_;
    }

    inline approach fluxApproach() const
    {
        return approach_;
    }

    static autoPtr<dgCompressibleBoundaryField> New
    (
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    void updateConservativeFieldStates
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
    ) const;

    template<class Type>
    void updateAdditionalFieldStates
    (
        const word& fieldName,
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const Type& minus,
        Type& plus,
        Type& mid
    ) const;

    template<class Type>
    void updateAdditionalFieldBCValue
    (
        const word& fieldName,
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const Type& minus,
        Type& mid
    ) const;

    template<class GradUType>
    void updatePrimitiveGradFieldStates
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const GradUType& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoPlus,
        GradUType& gradUPlus,
        vector& gradTPlus,
        vector& gradPPlus,
        vector& gradRhoBC,
        GradUType& gradUBC,
        vector& gradTBC,
        vector& gradPBC
    ) const;

    template<class Type>
    void updateAdditionalGradFieldGhostState
    (
        const vector& n,
        const Type& minus,
        Type& plus
    ) const;

    template<class Type>
    void updateAdditionalGradFieldBCValue
    (
        const vector& n,
        const Type& minus,
        Type& BCValue
    ) const;

    template<class Type>
    void updateAdditionalGradFieldStates
    (
        const vector& n,
        const Type& minus,
        Type& plus,
        Type& BCValue
    ) const;

    virtual void updateAdditionalGradientGhostState
    (
        const vector&,
        const scalar& minus,
        scalar& plus
    ) const
    {
        plus = minus;
    }

    virtual void updateAdditionalGradientGhostState
    (
        const vector&,
        const vector& minus,
        vector& plus
    ) const
    {
        plus = minus;
    }

    virtual void updateAdditionalGradientGhostState
    (
        const vector&,
        const tensor& minus,
        tensor& plus
    ) const
    {
        plus = minus;
    }

    virtual void updateAdditionalGradientGhostState
    (
        const vector&,
        const symmTensor& minus,
        symmTensor& plus
    ) const
    {
        plus = minus;
    }

    virtual void updateAdditionalGradientGhostState
    (
        const vector&,
        const sphericalTensor& minus,
        sphericalTensor& plus
    ) const
    {
        plus = minus;
    }

    virtual void updateAdditionalGradientBCValue
    (
        const vector&,
        const scalar& minus,
        scalar& BCValue
    ) const
    {
        BCValue = minus;
    }

    virtual void updateAdditionalGradientBCValue
    (
        const vector&,
        const vector& minus,
        vector& BCValue
    ) const
    {
        BCValue = minus;
    }

    virtual void updateAdditionalGradientBCValue
    (
        const vector&,
        const tensor& minus,
        tensor& BCValue
    ) const
    {
        BCValue = minus;
    }

    virtual void updateAdditionalGradientBCValue
    (
        const vector&,
        const symmTensor& minus,
        symmTensor& BCValue
    ) const
    {
        BCValue = minus;
    }

    virtual void updateAdditionalGradientBCValue
    (
        const vector&,
        const sphericalTensor& minus,
        sphericalTensor& BCValue
    ) const
    {
        BCValue = minus;
    }

    template<class GradUType>
    void updatePrimitiveGradFieldGhostState
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const GradUType& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoPlus,
        GradUType& gradUPlus,
        vector& gradTPlus,
        vector& gradPPlus
    ) const;

    template<class GradUType>
    void updatePrimitiveGradFieldBCValue
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const GradUType& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoBC,
        GradUType& gradUBC,
        vector& gradTBC,
        vector& gradPBC
    ) const;

    /**
     * \brief Prepare cached data for one conservative boundary update.
     *
     * \details
     * The base implementation performs no work. Derived conditions may
     * override this method to assemble values shared by their ghost-state and
     * prescribed-boundary updates.
     */
    virtual void prepare
    (
        const label,
        const label,
        const label,
        const vector&,
        const scalar,
        const vector&,
        const scalar
    ) const
    {}

    virtual void updateConservativeGhostState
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
        scalar& EPlus
    ) const
    {
        rhoPlus  = rhoMinus;
        rhoUPlus = rhoUMinus;
        EPlus    = EMinus;
    }

    virtual void updateConservativeBCValue
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const scalar rhoMinus,
        const vector& rhoUMinus,
        const scalar EMinus,
        scalar& rhoBC,
        vector& rhoUBC,
        scalar& EBC
    ) const
    {
        rhoBC  = rhoMinus;
        rhoUBC = rhoUMinus;
        EBC    = EMinus;
    }

    /** Update an additional scalar conservative trace. */
    virtual void updateAdditionalFieldGhostState
    (
        const word&,
        const label,
        const label,
        const label,
        const vector&,
        const scalar& minus,
        scalar& plus,
        scalar& mid
    ) const
    {
        assignAdditionalFieldGhostState(minus, plus, mid);
    }

    /** Update an additional vector conservative trace. */
    virtual void updateAdditionalFieldGhostState
    (
        const word&,
        const label,
        const label,
        const label,
        const vector&,
        const vector& minus,
        vector& plus,
        vector& mid
    ) const
    {
        assignAdditionalFieldGhostState(minus, plus, mid);
    }

    /** Update an additional tensor conservative trace. */
    virtual void updateAdditionalFieldGhostState
    (
        const word&,
        const label,
        const label,
        const label,
        const vector&,
        const tensor& minus,
        tensor& plus,
        tensor& mid
    ) const
    {
        assignAdditionalFieldGhostState(minus, plus, mid);
    }

    /** Update an additional symmetric-tensor conservative trace. */
    virtual void updateAdditionalFieldGhostState
    (
        const word&,
        const label,
        const label,
        const label,
        const vector&,
        const symmTensor& minus,
        symmTensor& plus,
        symmTensor& mid
    ) const
    {
        assignAdditionalFieldGhostState(minus, plus, mid);
    }

    /** Update an additional spherical-tensor conservative trace. */
    virtual void updateAdditionalFieldGhostState
    (
        const word&,
        const label,
        const label,
        const label,
        const vector&,
        const sphericalTensor& minus,
        sphericalTensor& plus,
        sphericalTensor& mid
    ) const
    {
        assignAdditionalFieldGhostState(minus, plus, mid);
    }

    virtual void updatePrimitiveGradientBCValue
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const tensor& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoBC,
        tensor& gradUBC,
        vector& gradTBC,
        vector& gradPBC
    ) const
    {
        assignPrimitiveGradient
        (
            gradRhoMinus,
            gradUMinus,
            gradTMinus,
            gradPMinus,
            gradRhoBC,
            gradUBC,
            gradTBC,
            gradPBC
        );
    }

    virtual void updatePrimitiveGradientGhostState
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const tensor& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoPlus,
        tensor& gradUPlus,
        vector& gradTPlus,
        vector& gradPPlus
    ) const
    {
        assignPrimitiveGradient
        (
            gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
            gradRhoPlus, gradUPlus, gradTPlus, gradPPlus
        );
    }

    virtual void updatePrimitiveGradientGhostState
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const symmTensor& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoPlus,
        symmTensor& gradUPlus,
        vector& gradTPlus,
        vector& gradPPlus
    ) const
    {
        assignPrimitiveGradient
        (
            gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
            gradRhoPlus, gradUPlus, gradTPlus, gradPPlus
        );
    }

    virtual void updatePrimitiveGradientGhostState
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const sphericalTensor& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoPlus,
        sphericalTensor& gradUPlus,
        vector& gradTPlus,
        vector& gradPPlus
    ) const
    {
        assignPrimitiveGradient
        (
            gradRhoMinus, gradUMinus, gradTMinus, gradPMinus,
            gradRhoPlus, gradUPlus, gradTPlus, gradPPlus
        );
    }

    virtual void updatePrimitiveGradientBCValue
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const symmTensor& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoBC,
        symmTensor& gradUBC,
        vector& gradTBC,
        vector& gradPBC
    ) const
    {
        assignPrimitiveGradient
        (
            gradRhoMinus,
            gradUMinus,
            gradTMinus,
            gradPMinus,
            gradRhoBC,
            gradUBC,
            gradTBC,
            gradPBC
        );
    }

    virtual void updatePrimitiveGradientBCValue
    (
        const label cellID,
        const label faceLocalID,
        const label localGauss,
        const vector& n,
        const vector& gradRhoMinus,
        const sphericalTensor& gradUMinus,
        const vector& gradTMinus,
        const vector& gradPMinus,
        vector& gradRhoBC,
        sphericalTensor& gradUBC,
        vector& gradTBC,
        vector& gradPBC
    ) const
    {
        assignPrimitiveGradient
        (
            gradRhoMinus,
            gradUMinus,
            gradTMinus,
            gradPMinus,
            gradRhoBC,
            gradUBC,
            gradTBC,
            gradPBC
        );
    }

    virtual void checkPatchType() const {}

    inline bool coupling() const { return coupling_; }

    inline const word& couplePatchName() const { return couplePatchName_; }

    virtual void resolveCoupling
    (
        const dgCompressibleBoundaryManager& manager
    );
};

} // End namespace Foam

#include "updateConservativeFieldStatesI.H"
#include "updateAdditionalFieldStatesI.H"
#include "updatePrimitiveFieldStatesI.H"

#endif

// ************************************************************************* //
