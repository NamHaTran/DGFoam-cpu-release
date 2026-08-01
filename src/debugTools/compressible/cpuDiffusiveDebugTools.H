#pragma once

namespace Foam
{
namespace debugTools
{
inline constexpr label diffusiveDebugCellI = 2093;

template<class Field>
inline void writeDiffusiveFaceField
(
    const char* name,
    const Field& field,
    const label localFaceI,
    const bool cellIsOwner
)
{
    const auto& faceField = field.faceField();

    Info<< "      " << name << ":";
    for (label gpI = 0; gpI < faceField.nGaussPerFace(); ++gpI)
    {
        const auto& ownerValue =
            cellIsOwner
          ? faceField.minusValueOnFace(localFaceI, gpI)
          : faceField.plusValueOnFace(localFaceI, gpI);

        const auto& neighborValue =
            cellIsOwner
          ? faceField.plusValueOnFace(localFaceI, gpI)
          : faceField.minusValueOnFace(localFaceI, gpI);

        Info<< " [gp " << gpI
            << "] owner=" << ownerValue
            << ", neighbor=" << neighborValue;
    }
    Info<< nl;
}


template<class GradPField, class GradTField, class GradUField, class MuField>
inline void writeDiffusiveInputs
(
    const label stageI,
    const label cellI,
    const dgMesh& dgMesh,
    const GradPField& gradPG,
    const GradTField& gradTG,
    const GradUField& gradUG,
    const MuField& muG
)
{
    if (cellI != diffusiveDebugCellI)
    {
        return;
    }

    const dgGeomCell& debugCell = *dgMesh.cells()[cellI];

    Info<< nl
        << "CPU diffusive debug stage " << stageI
        << " cell " << cellI
        << " before momentumDiffTerm.updateFlux()" << nl;

    forAll(debugCell.faces(), localFaceI)
    {
        const label faceI = debugCell.faces()[localFaceI];
        const dgGeomFace& face = *dgMesh.faces()[faceI];
        const bool cellIsOwner = face.isOwner(cellI);

        Info<< "  Face " << faceI
            << " (local " << localFaceI << ")" << nl
            << "    isBoundary=" << face.isBoundary() << nl
            << "    cell2093IsOwner=" << cellIsOwner << nl;

        writeDiffusiveFaceField("gradP", gradPG, localFaceI, cellIsOwner);
        writeDiffusiveFaceField("gradT", gradTG, localFaceI, cellIsOwner);
        writeDiffusiveFaceField("gradU", gradUG, localFaceI, cellIsOwner);
        writeDiffusiveFaceField("mu", muG, localFaceI, cellIsOwner);
    }

    Info<< endl;
}


template<class MomentumDiffTerm, class EnergyDiffTerm>
inline void writeDiffusiveFluxes
(
    const label stageI,
    const label cellI,
    const dgMesh& dgMesh,
    const MomentumDiffTerm& momentumDiffTerm,
    const EnergyDiffTerm& energyDiffTerm
)
{
    if (cellI != diffusiveDebugCellI)
    {
        return;
    }

    const dgGeomCell& debugCell = *dgMesh.cells()[cellI];
    const auto& momentumFluxFaceField = momentumDiffTerm.fluxField().faceField();
    const auto& energyFluxFaceField = energyDiffTerm.fluxField().faceField();

    Info<< nl
        << "CPU diffusive debug stage " << stageI
        << " cell " << cellI
        << " after energyDiffTerm.updateFlux()" << nl;

    forAll(debugCell.faces(), localFaceI)
    {
        const label faceI = debugCell.faces()[localFaceI];
        const dgGeomFace& face = *dgMesh.faces()[faceI];
        const bool cellIsOwner = face.isOwner(cellI);

        Info<< "  Face " << faceI
            << " (local " << localFaceI << ")" << nl
            << "    isBoundary=" << face.isBoundary() << nl
            << "    cell2093IsOwner=" << cellIsOwner << nl;

        for (label gpI = 0; gpI < momentumFluxFaceField.nGaussPerFace(); ++gpI)
        {
            Info<< "    [gp " << gpI << "] "
                << "momentumDiffusiveFlux="
                << momentumFluxFaceField.fluxOnFace(localFaceI, gpI)
                << ", energyDiffusiveFlux="
                << energyFluxFaceField.fluxOnFace(localFaceI, gpI)
                << nl;
        }
    }

    Info<< endl;
}
}
}
