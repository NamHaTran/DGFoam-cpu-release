/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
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

Class
    Foam::constantTransport

Description
    Constant-viscosity transport model for CPU execution.

SourceFiles
    constantTransport.C

\*---------------------------------------------------------------------------*/

#ifndef Foam_constantTransport_H
#define Foam_constantTransport_H

#include "transportLaw.H"

namespace Foam
{

/*---------------------------------------------------------------------------*\
                    Class constantTransport Declaration
\*---------------------------------------------------------------------------*/

/**
 * \class Foam::constantTransport
 * \brief Transport model with temperature-independent dynamic viscosity
 *
 * \details
 * Reads and stores dynamic viscosity and a constant Prandtl number from
 * the transport sub-dictionary:
 *
 * \f[
 *   \mu(T) = \mu_0, \qquad \mathrm{Pr}(T) = \mathrm{Pr}_0
 * \f]
 *
 * Thermal conductivity uses the selected thermodynamic law:
 *
 * \f[
 *   \kappa(T) = \frac{\mu_0 C_p(T)}{\mathrm{Pr}_0}
 * \f]
 *
 * \par Example
 * Select transport constant in dgThermo and set mixture.transport to:
 * \code
 * transport
 * {
 *     mu  1.8e-5; // [kg/(m s)]
 *     Pr  0.72;   // [-]
 * }
 * \endcode
 *
 * \par Limitations
 * This model supports CPU execution only.
 *
 * \ingroup grpDGThermo
 */
class constantTransport
:
    public transportLaw
{
private:

    // Coefficients read from dictionary

        /** Constant dynamic viscosity \f$\mu_0\f$ [kg/(m s)] */
        scalar mu_;

        /** Constant Prandtl number \f$\mathrm{Pr}_0\f$ [-] */
        scalar Pr0_;

public:

    //- Runtime type information
    TypeName("constant");

    using transportLaw::calcMu;
    using transportLaw::calcKappa;
    using transportLaw::calcPr;

    /**
     * \brief Construct from name, dictionary, mesh, and thermo model
     *
     * Reads constant dynamic viscosity and Prandtl number.
     *
     * \param name Model instance name
     * \param dict Mixture coefficient dictionary
     * \param mesh DG geometric mesh
     * \param thermo Thermodynamic law
     */
    constantTransport
    (
        const word& name,
        const dictionary& dict,
        const dgGeomMesh& mesh,
        const thermoLaw& thermo
    );

    /** Virtual destructor */
    virtual ~constantTransport() override = default;

    /** Reject GPU configuration packing for this CPU-only model. */
    virtual void packGpuConfig(dgDeviceTransportConfig& config) const override;


    //====================================================================//
    //                   Transport-law interface
    //====================================================================//

    /**
     * \brief Return the stored dynamic viscosity, independent of temperature
     */
    virtual scalar calcMu(const scalar T) const override;

    /**
     * \brief Compute thermal conductivity as \f$\mu_0 C_p(T)/\mathrm{Pr}_0\f$
     */
    virtual scalar calcKappa(const scalar T) const override;

    /**
     * \brief Return the stored constant Prandtl number
     */
    virtual scalar calcPr(const scalar T) const override;

    /**
     * \brief Read and validate constant transport coefficients
     */
    virtual void read() override;

    /**
     * \brief Identify constant transport model
     */
    virtual bool isConstantTransportLaw() const override { return true; }
};

} // End namespace Foam

#endif

// ************************************************************************* //
