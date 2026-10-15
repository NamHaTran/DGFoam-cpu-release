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

#include "dgBoundaryPoint.H"
#include "dgBoundaryTrace.H"
#include "dgCompressibleBoundaryGradient.H"
#include "dgCompressibleBoundaryStateTypes.H"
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
#include "dgCompressibleBoundaryModelManifest.H"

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

    /** Compact state types shared by all compressible boundary models. */
    using BoundaryPoint = dgBoundaryHelper::BoundaryPoint;
    using ConservativeState = dgBoundaryHelper::ConservativeState;
    using BoundaryStates = dgBoundaryHelper::BoundaryStates;

    template<class T> using TracePair = dgBoundaryHelper::BoundaryTracePair<T>;
    template<class T> using GradientInput = dgBoundaryHelper::PrimitiveGradientInput<T>;
    template<class T> using GradientOutput = dgBoundaryHelper::PrimitiveGradientOutput<T>;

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

    /** Return a complete conservative state from prescribed primitive data. */
    ConservativeState primitiveToConservative
    (
        const scalar p,
        const scalar T,
        const vector& U
    ) const;

    /** Return a complete conservative state from prescribed primitive data. */
    ConservativeState pressureMachTemperatureToConservative
    (
        const scalar p,
        const scalar T,
        const vector& Mach
    ) const;

    scalar pressureVelocityToConservativeEnergy
    (
        const scalar p,
        const scalar rho,
        const vector& U
    ) const;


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

    /** Return the family ID and registered runtime-model ID. */
    DGF_MODEL_ID_INTERFACE(dgCompressibleBoundaryFamily);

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

    /**
     * \brief Construct independent ghost and physical boundary states.
     * \param point Boundary addressing and outward unit normal.
     * \param minus Interior values read at the current evaluation step.
     * \param states Independent conservative ghost and physical outputs.
     */
    virtual void evaluateState
    (
        const BoundaryPoint& point,
        const ConservativeState& minus,
        BoundaryStates& states
    ) const;

    /** Solver-facing adapter; model authors implement evaluateState(). */
    void updateConservativeFieldStates
    (
        const BoundaryPoint& point,
        const ConservativeState& minus,
        BoundaryStates& states
    ) const
    {
        evaluateState(point, minus, states);
    }

    template<class Type>
    void updateAdditionalFieldStates
    (
        const BoundaryPoint& point,
        const word& fieldName,
        const Type& minus,
        TracePair<Type> traces
    ) const;


    template<class GradUType>
    void updatePrimitiveGradFieldStates
    (
        const BoundaryPoint& point,
        const GradientInput<GradUType>& minus,
        GradientOutput<GradUType> plus,
        GradientOutput<GradUType> mid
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



    /** Update an additional scalar conservative trace. */
    virtual void evaluateAdditional
    (
        const BoundaryPoint&,
        const word&,
        const scalar& minus,
        TracePair<scalar> traces
    ) const
    {
        traces.plus = minus;
        traces.mid = minus;
    }

    /** Update an additional vector conservative trace. */
    virtual void evaluateAdditional
    (
        const BoundaryPoint&,
        const word&,
        const vector& minus,
        TracePair<vector> traces
    ) const
    {
        traces.plus = minus;
        traces.mid = minus;
    }

    /** Update an additional tensor conservative trace. */
    virtual void evaluateAdditional
    (
        const BoundaryPoint&,
        const word&,
        const tensor& minus,
        TracePair<tensor> traces
    ) const
    {
        traces.plus = minus;
        traces.mid = minus;
    }

    /** Update an additional symmetric-tensor conservative trace. */
    virtual void evaluateAdditional
    (
        const BoundaryPoint&,
        const word&,
        const symmTensor& minus,
        TracePair<symmTensor> traces
    ) const
    {
        traces.plus = minus;
        traces.mid = minus;
    }

    /** Update an additional spherical-tensor conservative trace. */
    virtual void evaluateAdditional
    (
        const BoundaryPoint&,
        const word&,
        const sphericalTensor& minus,
        TracePair<sphericalTensor> traces
    ) const
    {
        traces.plus = minus;
        traces.mid = minus;
    }

    virtual void evaluateGradientMid
    (
        const BoundaryPoint&,
        const GradientInput<tensor>& minus,
        GradientOutput<tensor>& mid
    ) const
    {
        mid.rho = minus.rho;
        mid.U = minus.U;
        mid.T = minus.T;
        mid.p = minus.p;
    }

    virtual void evaluateGradientGhost
    (
        const BoundaryPoint&,
        const GradientInput<tensor>& minus,
        GradientOutput<tensor>& plus
    ) const
    {
        plus.rho = minus.rho;
        plus.U = minus.U;
        plus.T = minus.T;
        plus.p = minus.p;
    }

    virtual void evaluateGradientGhost
    (
        const BoundaryPoint&,
        const GradientInput<symmTensor>& minus,
        GradientOutput<symmTensor>& plus
    ) const
    {
        plus.rho = minus.rho;
        plus.U = minus.U;
        plus.T = minus.T;
        plus.p = minus.p;
    }

    virtual void evaluateGradientGhost
    (
        const BoundaryPoint&,
        const GradientInput<sphericalTensor>& minus,
        GradientOutput<sphericalTensor>& plus
    ) const
    {
        plus.rho = minus.rho;
        plus.U = minus.U;
        plus.T = minus.T;
        plus.p = minus.p;
    }

    virtual void evaluateGradientMid
    (
        const BoundaryPoint&,
        const GradientInput<symmTensor>& minus,
        GradientOutput<symmTensor>& mid
    ) const
    {
        mid.rho = minus.rho;
        mid.U = minus.U;
        mid.T = minus.T;
        mid.p = minus.p;
    }

    virtual void evaluateGradientMid
    (
        const BoundaryPoint&,
        const GradientInput<sphericalTensor>& minus,
        GradientOutput<sphericalTensor>& mid
    ) const
    {
        mid.rho = minus.rho;
        mid.U = minus.U;
        mid.T = minus.T;
        mid.p = minus.p;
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
