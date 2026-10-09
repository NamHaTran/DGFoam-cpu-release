/*---------------------------------------------------------------------------*\
  =========                 |
  \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox
   \\    /   O peration     |
    \\  /    A nd           | www.openfoam.com
     \\/     M anipulation  |
-------------------------------------------------------------------------------
    Copyright (C) 2015-2024 OpenCFD Ltd.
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

\*---------------------------------------------------------------------------*/

#include "PIDReport.H"
#include "Pstream.H"
#include "PstreamReduceOps.H"
#include "error.H"
#include "IOstreams.H"
#include <fstream>
#include <iomanip>
#include <string>

namespace Foam
{

PIDReport::PIDReport
(
    const Time& runTime,
    const dgGeomMesh& mesh,
    const word& solver,
    const word& scheme,
    const label nStages,
    const label defaultNEq
)
:
    runTime_(runTime),
    enabled_(false),
    warmupSteps_(0),
    targetSteps_(0),
    nEq_(defaultNEq),
    polynomialOrder_(mesh.pOrder()),
    solver_(solver),
    scheme_(scheme),
    outputFile_("performance.dat"),
    nCells_(0),
    nDofs_(0),
    minLocalDofs_(0),
    maxLocalDofs_(0),
    nStages_(nStages),
    measuredSteps_(0),
    completedSteps_(0),
    measuring_(false),
    reported_(false),
    deviceTime_(0),
    lastCompletedElapsed_(0),
    start_()
{
    if (!runTime.controlDict().found("performanceReport")) return;

    const dictionary& settings =
        runTime.controlDict().subDict("performanceReport");
    enabled_ = settings.getOrDefault<Switch>("enabled", false);
    if (!enabled_) return;

    warmupSteps_ = settings.getOrDefault<label>("warmupSteps", 0);
    targetSteps_ = settings.getOrDefault<label>("nSteps", 100);
    nEq_ = settings.getOrDefault<label>("nEq", defaultNEq);
    outputFile_ = settings.getOrDefault<fileName>
    (
        "file", fileName("performance.dat")
    );

    if
    (
        warmupSteps_ < 0 || targetSteps_ <= 0 || nEq_ <= 0
     || nStages_ <= 0 || outputFile_.empty()
     || outputFile_.find('/') != std::string::npos
    )
    {
        FatalIOErrorInFunction(settings)
            << "Invalid performanceReport settings: require warmupSteps >= 0, "
            << "nSteps > 0, nEq > 0 and a filename in the case root"
            << exit(FatalIOError);
    }

    label localDofs = 0;
    for (label cellI = 0; cellI < mesh.nCells(); ++cellI)
    {
        localDofs += mesh.cells()[cellI]->nDof();
    }
    nCells_ = mesh.nCells();
    nDofs_ = localDofs;
    minLocalDofs_ = localDofs;
    maxLocalDofs_ = localDofs;
    reduce(nCells_, sumOp<label>());
    reduce(nDofs_, sumOp<label>());
    reduce(minLocalDofs_, minOp<label>());
    reduce(maxLocalDofs_, maxOp<label>());
    if (nDofs_ <= 0)
    {
        FatalErrorInFunction << "Cannot benchmark a mesh with no DG DOFs"
            << exit(FatalError);
    }
}


void PIDReport::beginStep()
{
    if (!enabled_ || reported_ || completedSteps_ < warmupSteps_) return;
    if (measuring_) return;

    // The first measured step starts after every rank has finished warmup.
    Pstream::barrier(UPstream::worldComm);
    start_ = std::chrono::steady_clock::now();
    measuring_ = true;
}


void PIDReport::endStep()
{
    if (!enabled_ || reported_) return;
    ++completedSteps_;
    if (!measuring_) return;

    ++measuredSteps_;
    lastCompletedElapsed_ = std::chrono::duration<scalar>
    (
        std::chrono::steady_clock::now() - start_
    ).count();
    if (measuredSteps_ == targetSteps_) finish();
}


void PIDReport::finalize()
{
    if (enabled_ && measuring_ && !reported_ && measuredSteps_ > 0)
    {
        finish();
    }
}


void PIDReport::finish()
{
    // Synchronize at the end, then reduce the last complete step's elapsed
    // time so an unfinished convergence step cannot enter a partial report.
    Pstream::barrier(UPstream::worldComm);
    scalar wallTime = lastCompletedElapsed_;
    reduce(wallTime, maxOp<scalar>());
    reduce(deviceTime_, maxOp<scalar>());
    reported_ = true;

    const scalar dofsPerCore = scalar(nDofs_)/Pstream::nProcs();
    const scalar updates = scalar(nDofs_)*measuredSteps_*nStages_;
    const scalar pid = wallTime*Pstream::nProcs()/updates;
    const scalar throughput = updates/wallTime;

    if (!Pstream::master()) return;

    const fileName path = runTime_.globalPath()/outputFile_;
    std::ifstream existing(path.c_str());
    const bool writeHeader =
        !existing.good() || existing.peek() == std::char_traits<char>::eof();
    existing.close();
    std::ofstream out(path.c_str(), std::ios::app);
    if (!out)
    {
        FatalErrorInFunction << "Cannot open " << path << exit(FatalError);
    }
    out << std::setprecision(12);
    if (writeHeader)
    {
        out << "# DGFoam performance benchmark\n"
            << "# solver " << solver_ << "\n"
            << "# timeScheme " << scheme_ << "\n"
            << "# polynomialOrder " << polynomialOrder_ << "\n"
            << "# nEq " << nEq_ << "\n"
            << "# solver timeScheme polynomialOrder nEq "
            << "nCells nDofs nUnknowns nProcs nSteps nRKStages "
            << "wallTime_s dofsPerCore PID_s minLocalDofs maxLocalDofs "
            << "avgLocalDofs loadImbalance wallTimePerStep_s "
            << "dofUpdatesPerSecond deviceTime_s\n";
    }
    out << solver_ << ' ' << scheme_ << ' ' << polynomialOrder_ << ' '
        << nEq_ << ' ' << nCells_ << ' ' << nDofs_ << ' '
        << static_cast<long long>(nDofs_)*nEq_ << ' '
        << Pstream::nProcs() << ' ' << measuredSteps_ << ' ' << nStages_ << ' '
        << wallTime << ' ' << dofsPerCore << ' ' << pid << ' '
        << minLocalDofs_ << ' ' << maxLocalDofs_ << ' ' << dofsPerCore
        << ' ' << maxLocalDofs_/dofsPerCore << ' '
        << wallTime/measuredSteps_ << ' ' << throughput << ' '
        << deviceTime_ << '\n';

    Info<< "DGFoam performance summary: " << measuredSteps_ << " steps, "
        << nDofs_ << " spatial DOFs, " << Pstream::nProcs() << " ranks, "
        << "wall time " << wallTime << " s, PID " << pid
        << " s; appended to " << path << nl;
}

} // End namespace Foam

// ************************************************************************* //
