#pragma once

namespace Foam
{
namespace debugTools
{
inline constexpr label debugCellI = 2093;

template<class ConservativeFields>
inline void writeAuxiliaryBoundaryMidState
(
    const label stageI,
    const dgMesh& dgMesh,
    const ConservativeFields& conservative
)
{
    if (debugCellI < 0 || debugCellI >= dgMesh.cells().size())
    {
        return;
    }

    const dgGeomCell& debugCell = *dgMesh.cells()[debugCellI];
    const auto& rhoFace = conservative.rho().gaussFields()[debugCellI].faceField();
    const auto& rhoUFace = conservative.rhoU().gaussFields()[debugCellI].faceField();
    const auto& EFace = conservative.E().gaussFields()[debugCellI].faceField();

    Info<< nl
        << "CPU auxiliary debug stage " << stageI
        << " cell " << debugCellI
        << " before solveConservativeGradientContext.H" << nl;

    forAll(debugCell.faces(), localFaceI)
    {
        const label faceI = debugCell.faces()[localFaceI];
        const dgGeomFace& face = *dgMesh.faces()[faceI];
        const bool cellIsOwner = face.isOwner(debugCellI);

        Info<< "  Face " << faceI
            << " (local " << localFaceI << ")" << nl
            << "    isBoundary=" << face.isBoundary() << nl
            << "    cell2093IsOwner=" << cellIsOwner << nl;

        if (!face.isBoundary())
        {
            Info<< "    boundaryMidState=not-applicable" << nl;
            continue;
        }

        for (label gpI = 0; gpI < rhoFace.nGaussPerFace(); ++gpI)
        {
            Info<< "    [gp " << gpI << "] mid rho="
                << rhoFace.midValueOnFace(localFaceI, gpI)
                << ", rhoU=" << rhoUFace.midValueOnFace(localFaceI, gpI)
                << ", E=" << EFace.midValueOnFace(localFaceI, gpI)
                << nl;
        }
    }

    Info<< endl;
}


template<class ResidualField>
inline void writeResidualField
(
    const char* name,
    const ResidualField& residual
)
{
    Info<< "  " << name << " residual:";
    forAll(residual, dofI)
    {
        Info<< " [dof " << dofI << "]=" << residual[dofI];
    }
    Info<< nl;
}


template<class MassProjection, class ConservativeGradFields>
inline void writeAuxiliaryResiduals
(
    const label stageI,
    const dgMesh& dgMesh,
    const MassProjection& massProjection,
    const ConservativeGradFields& conservativeGrad
)
{
    if (debugCellI < 0 || debugCellI >= dgMesh.cells().size())
    {
        return;
    }

    const auto& SRho =
        massProjection.vectorResidual
        (
            conservativeGrad.rho().name()
        )[debugCellI];
    const auto& SRhoU =
        massProjection.tensorResidual
        (
            conservativeGrad.rhoU().name()
        )[debugCellI];
    const auto& SE =
        massProjection.vectorResidual
        (
            conservativeGrad.E().name()
        )[debugCellI];

    Info<< nl
        << "CPU auxiliary debug stage " << stageI
        << " cell " << debugCellI
        << " after massProjection.solve(cellI) loop" << nl;

    writeResidualField("SRho", SRho);
    writeResidualField("SRhoU", SRhoU);
    writeResidualField("SE", SE);
    Info<< endl;
}
}
}
