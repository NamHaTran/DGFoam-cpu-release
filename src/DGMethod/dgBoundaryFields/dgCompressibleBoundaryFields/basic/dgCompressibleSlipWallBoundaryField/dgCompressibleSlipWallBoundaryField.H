/*---------------------------------------------------------------------------*\
  =========                 |
  \\\\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\\\    /   O peration     | www.openfoam.com
    \\\\  /    A nd           |
     \\\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
    Copyright (C) 2024-2026 Ha Nam Tran
-------------------------------------------------------------------------------
License
    This file is part of DGFoam.
\*---------------------------------------------------------------------------*/

#ifndef Foam_dgCompressibleSlipWallBoundaryField_H
#define Foam_dgCompressibleSlipWallBoundaryField_H

#include "dgCompressibleSymmetryBoundaryField.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
              Class dgCompressibleSlipWallBoundaryField Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::dgCompressibleSlipWallBoundaryField
 * \brief Inviscid slip-wall boundary condition for compressible DG states.
 *
 * \details
 * Uses the symmetry boundary condition's ghost-state rules, including
 * optional \c weakEnforce and \c anglTolDeg settings, on physical wall patches.
 */
class dgCompressibleSlipWallBoundaryField
:
    public dgCompressibleSymmetryBoundaryField
{
public:

    TypeName("compressible::slipWall");

    inline label boundaryConditionId() const override
    {
        return boundaryConditionIds::toLabel
        (
            boundaryConditionIds::compressibleBoundaryCondition::
                dgCompressibleSlipWallBoundaryField
        );
    }

    dgCompressibleSlipWallBoundaryField
    (
        const fvPatch& patch,
        const dgGeomMesh& dgMesh,
        const dgThermoConservative& thermo,
        const dictionary& dict
    );

    virtual ~dgCompressibleSlipWallBoundaryField() = default;

    virtual void checkPatchType() const override;
};

} // End namespace Foam

#endif

// ************************************************************************* //
