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

File
    physicalDiffusionMath.H

Description
    Shared CPU/GPU dilatation, Ducros, and physical diffusion formulas.

\*---------------------------------------------------------------------------*/

#ifndef Foam_physicalDiffusionMath_H
#define Foam_physicalDiffusionMath_H

#include "scalar.H"
#include <math.h>

#ifdef __CUDACC__
#define DGF_PHYSICAL_HD __host__ __device__ inline
#else
#define DGF_PHYSICAL_HD inline
#endif

namespace Foam
{

/** Coefficients copied unchanged from the host model to CUDA kernels. */
struct physicalDiffusionCoeffs
{
    /** Nonnegative artificial-viscosity scale. */
    scalar mu0 = 0.1;
    /** Artificial Prandtl number used only for added heat conduction. */
    scalar PrAV = 0.72;
    /** Positive dimensionless regularization of the Ducros denominator. */
    scalar ducrosEpsilon = 1e-6;
    /** Explicit diffusion stability coefficient. */
    scalar diffusiveCFL = 0.25;
    /** Constant mass-specific heat capacity at fixed pressure. */
    scalar Cp = 0;
    /** Constant mass-specific heat capacity at fixed volume. */
    scalar Cv = 0;
    /** Apply the vorticity suppression factor when true. */
    bool ducros = true;
};

/** One Gauss-point sensor evaluation; mu is a dynamic viscosity. */
struct physicalDiffusionSample
{
    /** Artificial dynamic viscosity at the sampled point. */
    scalar mu = 0;
    /** Dimensionless positive compression rate. */
    scalar sensor = 0;
    /** Ducros multiplier, or one when filtering is disabled. */
    scalar ducros = 0;
    /** False when the state or the resulting coefficients are invalid. */
    bool valid = false;
};

/** Evaluate compression and Ducros using dimensionless velocity gradients. */
DGF_PHYSICAL_HD physicalDiffusionSample physicalDiffusionAtPoint
(
    const physicalDiffusionCoeffs& c,
    const scalar ell,
    const scalar rho,
    const scalar a,
    const scalar ux, const scalar uy, const scalar uz,
    const scalar gxx, const scalar gxy, const scalar gxz,
    const scalar gyx, const scalar gyy, const scalar gyz,
    const scalar gzx, const scalar gzy, const scalar gzz
)
{
    physicalDiffusionSample out;
    if
    (
        !::isfinite(rho) || rho <= 0 || !::isfinite(a) || a <= 0
     || !::isfinite(ell) || ell <= 0
     || !::isfinite(ux) || !::isfinite(uy) || !::isfinite(uz)
     || !::isfinite(gxx) || !::isfinite(gxy) || !::isfinite(gxz)
     || !::isfinite(gyx) || !::isfinite(gyy) || !::isfinite(gyz)
     || !::isfinite(gzx) || !::isfinite(gzy) || !::isfinite(gzz)
    )
    {
        return out;
    }
    const scalar lambda = a + ::sqrt(ux*ux + uy*uy + uz*uz);
    const scalar theta = gxx + gyy + gzz;
    out.sensor = ell*::fmax(-theta, scalar(0))/a;
    out.ducros = 1;
    if (c.ducros)
    {
        const scalar scale = ell/lambda;
        const scalar d = theta*scale;
        const scalar wx = (gzy - gyz)*scale;
        const scalar wy = (gxz - gzx)*scale;
        const scalar wz = (gyx - gxy)*scale;
        out.ducros = d*d/
            (d*d + wx*wx + wy*wy + wz*wz + c.ducrosEpsilon*c.ducrosEpsilon);
    }
    out.mu = c.mu0*rho*lambda*ell*out.sensor*out.ducros;
    out.valid = ::isfinite(out.mu) && ::isfinite(out.sensor)
        && ::isfinite(out.ducros) && out.mu >= 0;
    return out;
}

/** Return a conservative momentum/thermal diffusivity estimate, or -1 on error. */
DGF_PHYSICAL_HD scalar physicalDiffusivity
(
    const physicalDiffusionCoeffs& c,
    const scalar rho,
    const scalar mu,
    const scalar kappa,
    const scalar muAV
)
{
    if
    (
        !::isfinite(rho) || rho <= 0 || !::isfinite(mu) || mu < 0
     || !::isfinite(kappa) || kappa < 0 || !::isfinite(muAV) || muAV < 0
    )
    {
        return -1;
    }
    const scalar nu = ::fmax
    (
        scalar(4.0/3.0)*(mu + muAV)/rho,
        (kappa + c.Cp*muAV/c.PrAV)/(rho*c.Cv)
    );
    return ::isfinite(nu) ? nu : scalar(-1);
}

} // End namespace Foam

#undef DGF_PHYSICAL_HD
#endif

// ************************************************************************* //
