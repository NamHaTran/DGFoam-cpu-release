/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2026 Ha Nam Tran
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

Description
    Shared dgFoam startup banner and OpenFOAM runtime information.

    Include at file scope and call printDgFoamBanner(args) after setRootCase.H.
    Disable the standard startup banner with argList::noBanner() before
    constructing the argument list.

    GPU applications define DGFOAM_GPU_BANNER before including this header
    and call printDgFoamGpuInfo() after printDgFoamBanner(args).

\*---------------------------------------------------------------------------*/

#ifndef dgFoamBanner_H
#define dgFoamBanner_H

#include "argList.H"
#include "clock.H"
#include "dynamicCode.H"
#include "fileOperation.H"
#include "foamVersion.H"
#include "IOobject.H"
#include "IOstreams.H"
#include "MemoryPool.H"
#include "OSspecific.H"
#include "Pstream.H"
#include "sigFpe.H"

#include <string>

#ifdef DGFOAM_GPU_BANNER
#include <cuda_runtime_api.h>
#endif

namespace Foam
{

/**
 * \brief Print the dgFoam banner and startup information on the master rank.
 *
 * \param args Initialized command-line arguments and case paths.
 *
 * Reads the runtime configuration without changing signal handlers or
 * reinitializing the memory pool.
 */
inline void printDgFoamBanner(const argList& args)
{
    if (!Pstream::master())
    {
        return;
    }

    const std::string versionLine
    (
        std::string("Version: 1.0    |    Based on OpenFOAM ")
      + foamVersion::version
    );
    const std::size_t versionPadding =
        versionLine.size() < 77 ? 77 - versionLine.size() : 0;

    Info<< R"dgFoam(/*---------------------------------------------------------------------------*\
|                                                                             |
|            ██████╗  ██████╗ ███████╗ ██████╗  █████╗ ███╗   ███╗            |
|            ██╔══██╗██╔════╝ ██╔════╝██╔═══██╗██╔══██╗████╗ ████║            |
|            ██║  ██║██║  ███╗█████╗  ██║   ██║███████║██╔████╔██║            |
|            ██║  ██║██║   ██║██╔══╝  ██║   ██║██╔══██║██║╚██╔╝██║            |
|            ██████╔╝╚██████╔╝██║     ╚██████╔╝██║  ██║██║ ╚═╝ ██║            |
|            ╚═════╝  ╚═════╝ ╚═╝      ╚═════╝ ╚═╝  ╚═╝╚═╝     ╚═╝            |
|                                                                             |
 -----------------------------------------------------------------------------
|                 dgFoam: Discontinuous Galerkin CFD Framework                |
|)dgFoam"
        << std::string(versionPadding / 2, ' ').c_str()
        << versionLine.c_str()
        << std::string(versionPadding - versionPadding / 2, ' ').c_str()
        << R"dgFoam(|
|                          Website: www.openfoam.com                          |
\*---------------------------------------------------------------------------*/
)dgFoam";

    Info<< "Build  : ";
    if (!foamVersion::build.empty())
    {
        Info<< foamVersion::build.c_str() << ' ';
    }
    Info<< "OPENFOAM=" << foamVersion::api;
    if (foamVersion::patched())
    {
        Info<< " patch=" << foamVersion::patch.c_str();
    }
    Info<< " version=" << foamVersion::version.c_str() << nl
        << "Arch   : " << foamVersion::buildArch << nl
        << "Exec   : " << args.commandLine().c_str() << nl
        << "Date   : " << clock::date().c_str() << nl
        << "Time   : " << clock::clockTime().c_str() << nl
        << "Host   : " << hostName().c_str() << nl
        << "PID    : " << pid() << nl
        << "I/O    : " << fileHandler().type() << nl
        << "Case   : " << args.globalPath().c_str() << nl
        << "nProcs : " << Pstream::nProcs() << nl;

    Info<< "trapFpe: Floating point exception trapping ";
    if (sigFpe::active())
    {
        Info<< "enabled (FOAM_SIGFPE)." << nl;
    }
    else if (sigFpe::requested())
    {
        Info<< "- not supported on this platform" << nl;
    }
    else
    {
        Info<< "disabled (FOAM_SIGFPE)." << nl;
    }

    if (sigFpe::nanActive())
    {
        Info<< "setNaN : Fill allocated memory with NaN enabled (FOAM_SETNAN)."
            << nl;
    }

    // The public API exposes activity, not build support or the pool type.
    Info<< "memory pool : "
        << (MemoryPool::active() ? "active" : "inactive (disabled or not available)")
        << nl;

    Info<< "fileModificationChecking : "
        << "Monitoring run-time modified files using "
        << IOobject::fileCheckTypesNames[IOobject::fileModificationChecking];
    if
    (
        IOobject::fileModificationChecking == IOobject::timeStamp
     || IOobject::fileModificationChecking == IOobject::timeStampMaster
    )
    {
        if (IOobject::maxFileModificationPolls < 1)
        {
            FatalErrorInFunction
                << "Invalid setting for maxFileModificationPolls "
                << IOobject::maxFileModificationPolls
                << exit(FatalError);
        }
        Info<< " (fileModificationSkew " << IOobject::fileModificationSkew;
        if (IOobject::maxFileModificationPolls > 1)
        {
            Info<< ", maxFileModificationPolls "
                << IOobject::maxFileModificationPolls;
        }
        Info<< ')';
    }
    Info<< nl
        << "allowSystemOperations : "
        << (dynamicCode::allowSystemOperations ? "Allowing" : "Disallowing")
        << " user-supplied system call operations" << nl << nl;
    IOobject::writeDivider(Info) << endl;
}

#ifdef DGFOAM_GPU_BANNER

/**
 * \brief Print CUDA runtime and active GPU information on the master rank.
 *
 * Reports the device currently selected by CUDA without changing it.
 * CUDA query failures terminate startup with the runtime error message.
 */
inline void printDgFoamGpuInfo()
{
    if (!Pstream::master())
    {
        return;
    }

    const auto checkCuda = [](const cudaError_t status, const char* operation)
    {
        if (status != cudaSuccess)
        {
            FatalErrorInFunction
                << operation << " failed: " << cudaGetErrorString(status)
                << exit(FatalError);
        }
    };

    int deviceCount = 0;
    checkCuda(cudaGetDeviceCount(&deviceCount), "cudaGetDeviceCount");
    if (deviceCount == 0)
    {
        FatalErrorInFunction
            << "No CUDA devices available" << exit(FatalError);
    }

    int device = 0;
    checkCuda(cudaGetDevice(&device), "cudaGetDevice");

    cudaDeviceProp properties{};
    checkCuda
    (
        cudaGetDeviceProperties(&properties, device),
        "cudaGetDeviceProperties"
    );

    int runtimeVersion = 0;
    int driverVersion = 0;
    checkCuda(cudaRuntimeGetVersion(&runtimeVersion), "cudaRuntimeGetVersion");
    checkCuda(cudaDriverGetVersion(&driverVersion), "cudaDriverGetVersion");

    Info<< "GPU    : " << properties.name << nl
        << "Device : " << device << nl
        << "nGPUs  : " << deviceCount << nl
        << "CC     : " << properties.major << '.' << properties.minor << nl
        << "SMs    : " << properties.multiProcessorCount << nl
        << "Memory : "
        << double(properties.totalGlobalMem)/(1024.0*1024.0*1024.0)
        << " GiB" << nl
        << "CUDA   : " << runtimeVersion/1000 << '.'
        << (runtimeVersion % 1000)/10 << " (runtime)" << nl
        << "Driver : " << driverVersion/1000 << '.'
        << (driverVersion % 1000)/10 << " (CUDA support)" << nl << nl;

    IOobject::writeDivider(Info) << endl;
}

#endif

} // End namespace Foam

#endif

// ************************************************************************* //
