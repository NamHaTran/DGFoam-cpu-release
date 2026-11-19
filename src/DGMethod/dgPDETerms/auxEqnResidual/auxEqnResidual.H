/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.

    DGFoam is free software: you can redistribute it and/or modify it
    under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

Class
    Foam::auxEqnResidual

Description
    Cell-local residual assembler for LDG auxiliary gradient-projection terms.

\*---------------------------------------------------------------------------*/

#ifndef Foam_auxEqnResidual_H
#define Foam_auxEqnResidual_H

#include "FixedList.H"
#include "DynamicList.H"
#include "List.H"
#include "dgBasisField.H"
#include "dgIntegralMath.H"
#include "error.H"
#include "pTraits.H"
#include "products.H"

#include <type_traits>

namespace Foam
{

/*---------------------------------------------------------------------------*\
                       Class auxEqnResidual Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::auxEqnResidual
 * \brief Assemble auxiliary projection residuals for several state fields.
 *
 * \tparam UType Type of the projected conservative state \f$C\f$.
 *               Supported: \c scalar and \c vector.
 *
 * \details
 * This class mirrors the role of \c dgResidual for the auxiliary LDG block,
 * but each registered state field produces a separate residual.
 * For every term \f$C_m\f$, it assembles
 *
 * \f[
 *     R_{m,i}
 *       =
 *      -\int_K C_m \nabla\phi_i\,dV
 *      +\int_{\partial K}\phi_i C_m^\ast n\,dS .
 * \f]
 *
 * Terms with the same \c UType share the same basis and quadrature loops.
 * For example, \c rho and \c E are both scalar projection terms and can be
 * assembled together, while \c rhoU is a vector projection term and is
 * assembled by a separate \c auxEqnResidual<vector>.
 *
 * \note The class stores non-owning pointers to fields.  Registered fields
 *       must outlive \c calcResidual().
 *
 * \note Storage is fixed at five terms to avoid dynamic allocation in the
 *       cell loop.
 */
template<class UType>
class auxEqnResidual
{
public:

    /** Type of the projected state. */
    using state_type = UType;

    /** Type of the auxiliary residual entry. */
    using residual_type = typename outerProduct<UType, vector>::type;

private:

    static_assert
    (
        std::is_same<UType, scalar>::value
     || std::is_same<UType, vector>::value,
        "auxEqnResidual: invalid UType. Allowed: scalar or vector"
    );

    static_assert
    (
        std::is_same
        <
            residual_type,
            typename outerProduct<vector, UType>::type
        >::value,
        "auxEqnResidual: volume and surface projection result types differ"
    );

    /** Maximum number of auxiliary terms assembled together. */
    static constexpr label maxTerms_ = 5;

    /** Basis functions and derivatives for the owner cell. */
    const dgBasisField& basis_;

    /** Non-owning list of registered cell state fields. */
    FixedList<const cellGaussField<UType>*, maxTerms_> cellFields_;

    /** Non-owning list of registered face state fields. */
    FixedList<const faceGaussField<UType>*, maxTerms_> faceFields_;

    /** Optional owned residuals for callers without an external destination. */
    FixedList<List<residual_type>, maxTerms_> ownedResiduals_;

    /** Non-owning residual destinations, indexed by [term][dof]. */
    FixedList<UList<residual_type>, maxTerms_> R_;

    /** Number of active terms. */
    label nTerms_;

public:

    /** Construct an empty auxiliary residual assembler for one cell. */
    auxEqnResidual(const dgBasisField& basis)
    :
        basis_(basis),
        cellFields_(),
        faceFields_(),
        ownedResiduals_(),
        R_(),
        nTerms_(0)
    {}

    /**
     * \brief Register one state field for central auxiliary projection.
     *
     * The returned residual index is the order in which the field was added.
     */
    label addTerm(const GaussField<UType>& U)
    {
        if (nTerms_ >= maxTerms_)
        {
            FatalErrorInFunction
                << "auxEqnResidual supports at most " << maxTerms_
                << " terms per cell residual" << abort(FatalError);
        }

        const label termI = nTerms_++;

        cellFields_[termI] = &U.cellField();
        faceFields_[termI] = &U.faceField();
        ownedResiduals_[termI].setSize
        (
            basis_.nDof(), pTraits<residual_type>::zero
        );
        R_[termI].shallowCopy(ownedResiduals_[termI]);

        return termI;
    }

    /** Assemble one state directly into caller-owned gradient DoFs. */
    label addTerm(const GaussField<UType>& U, UList<residual_type>& output)
    {
        if (nTerms_ >= maxTerms_ || output.size() != basis_.nDof())
        {
            FatalErrorInFunction
                << "Invalid auxiliary residual destination" << abort(FatalError);
        }
        const label termI = nTerms_++;
        cellFields_[termI] = &U.cellField();
        faceFields_[termI] = &U.faceField();
        R_[termI].shallowCopy(output);
        return termI;
    }

    /** Return the number of active auxiliary terms. */
    label nTerms() const { return nTerms_; }

    /** Return assembled residual values for one registered term. */
    const UList<residual_type>& R(const label termI) const
    {
        return R_[termI];
    }

    /** Return mutable residual values for one registered term. */
    UList<residual_type>& R(const label termI)
    {
        return R_[termI];
    }

    /**
     * \brief Assemble residuals for all registered terms.
     *
     * Volume quadrature uses \c gradProjectionVolumeIntegrals(). Central
     * face states are prepared once and integrated for each basis function,
     * preserving the original multiplication and accumulation order.
     */
    void calcResidual()
    {
        for (label termI = 0; termI < nTerms_; ++termI)
        {
            forAll(R_[termI], dofI)
            {
                R_[termI][dofI] = pTraits<residual_type>::zero;
            }
        }

        // Central states and their normal products do not depend on the
        // basis function. Reuse scratch capacity, recomputing each call.
        static thread_local DynamicList<residual_type> centralFaces;
        const label nGauss = nTerms_ ? faceFields_[0]->nGaussPerFace() : 0;
        const label nFaces = nTerms_ ? faceFields_[0]->nFaces() : 0;
        const label nFacePoints = nFaces*nGauss;
        centralFaces.resize(nTerms_*nFacePoints);
        for (label faceI = 0; faceI < nFaces; ++faceI)
        {
            const auto& first = *faceFields_[0];
            const vector n = first.normals()[faceI];
            const bool useBoundaryMid =
                first.isBoundary(faceI) && !first.isProcessorPatch(faceI);
            for (label termI = 0; termI < nTerms_; ++termI)
            {
                const auto& C = *faceFields_[termI];
                for (label g = 0; g < nGauss; ++g)
                {
                    const UType CStar = useBoundaryMid
                      ? C.midValueOnFace(faceI, g)
                      : scalar(0.5)
                       *(C.minusValueOnFace(faceI, g) + C.plusValueOnFace(faceI, g));
                    centralFaces[termI*nFacePoints + faceI*nGauss + g] = CStar*n;
                }
            }
        }

        FixedList<residual_type, maxTerms_> volTerms;
        FixedList<residual_type, maxTerms_> surfTerms;

        for (label dofI = 0; dofI < basis_.nDof(); ++dofI)
        {
            for (label termI = 0; termI < nTerms_; ++termI)
            {
                volTerms[termI] = pTraits<residual_type>::zero;
            }

            if (dofI != 0)
            {
                const auto& cell = *basis_.dgMesh().cells()[basis_.cellID()];
                for (label gp = 0; gp < cell.nGauss(); ++gp)
                {
                    const scalar Jw = cell.J3D()[gp]*cell.weights()[gp];
                    const vector gradPhi = basis_.volumeGradient(dofI, gp);
                    for (label termI = 0; termI < nTerms_; ++termI)
                    {
                        volTerms[termI] +=
                            Jw*((*cellFields_[termI])[gp]*gradPhi);
                    }
                }
            }

            for (label termI = 0; termI < nTerms_; ++termI)
            {
                surfTerms[termI] = pTraits<residual_type>::zero;
            }
            const auto& phi = basis_.getBasis(dofI).faceField();
            for (label faceI = 0; faceI < nFaces; ++faceI)
            {
                const auto& face = *faceFields_[0]->faces()[faceI];
                const auto& w = face.weights();
                const auto& J2D = face.J2D();
                for (label g = 0; g < nGauss; ++g)
                {
                    const scalar JwPhi =
                        J2D[g]*w[g]*phi.minusValueOnFace(faceI, g);
                    for (label termI = 0; termI < nTerms_; ++termI)
                    {
                        surfTerms[termI] += JwPhi
                           *centralFaces[termI*nFacePoints + faceI*nGauss + g];
                    }
                }
            }

            for (label termI = 0; termI < nTerms_; ++termI)
            {
                R_[termI][dofI] -= volTerms[termI];
                R_[termI][dofI] += surfTerms[termI];
            }
        }
    }
};

} // End namespace Foam

#endif

// ************************************************************************* //
