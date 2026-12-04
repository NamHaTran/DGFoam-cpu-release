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

\*---------------------------------------------------------------------------*/

#include "dgResidualMonitor.H"
#include "OSspecific.H"
#include "Pstream.H"
#include "error.H"
#include "vector.H"
#include <cmath>

namespace Foam
{

dgResidualMonitor::dgResidualMonitor
(
    Time& runTime,
    const objectRegistry& registry
)
:
    runTime_(runTime),
    tolerances_(),
    state_
    (
        IOobject
        (
            "dgResidualMonitorState", runTime.timeName(), "uniform", registry,
            IOobject::READ_IF_PRESENT, IOobject::AUTO_WRITE
        )
    ),
    names_(), reference_(), absolute_(), normalized_(), controlled_(),
    samples_(0), consecutive_(0), configured_(false), warmup_(true),
    converged_(false), history_(), rawHistory_(), historyEnabled_(true)
{
    IOdictionary solution
    (
        IOobject
        (
            "dgSolution", runTime.system(), registry,
            IOobject::READ_IF_PRESENT, IOobject::NO_WRITE, false
        )
    );
    if (solution.found("solutionControl"))
    {
        const dictionary& control = solution.subDict("solutionControl");
        if (control.found("tolerances"))
        {
            tolerances_ = control.subDict("tolerances");
        }
    }
}


void dgResidualMonitor::update
(
    const wordList& names,
    const wordList& fields,
    const List<scalar>& absolute
)
{
    if (names.size() != fields.size() || names.size() != absolute.size())
    {
        FatalErrorInFunction << "Inconsistent residual component lists"
            << exit(FatalError);
    }

    // Zero marks an unselected component. Compare effective tolerances so
    // dictionary ordering and unrelated entries do not affect restart.
    List<scalar> componentTolerances(names.size(), Zero);
    forAll(fields, i)
    {
        if (tolerances_.found(fields[i]))
        {
            scalar tolerance = 0;
            if (names[i] == fields[i])
            {
                tolerance = tolerances_.get<scalar>(fields[i]);
            }
            else
            {
                const vector fieldTolerances
                (
                    tolerances_.get<vector>(fields[i])
                );
                direction cmpt = 0;
                for (; cmpt < vector::nComponents; ++cmpt)
                {
                    if
                    (
                        names[i]
                     == fields[i] + vector::componentNames[cmpt]
                    )
                    {
                        break;
                    }
                }
                if (cmpt == vector::nComponents)
                {
                    FatalErrorInFunction
                        << "Unknown residual component " << names[i]
                        << " for vector field " << fields[i]
                        << exit(FatalError);
                }
                tolerance = fieldTolerances[cmpt];
            }
            if (!std::isfinite(tolerance) || tolerance <= 0)
            {
                FatalErrorInFunction << "Invalid tolerance for " << names[i]
                    << ": expected a finite positive value"
                    << exit(FatalError);
            }
            componentTolerances[i] = tolerance;
        }
    }

    if (names_.empty())
    {
        names_ = names;
        reference_.setSize(names.size(), Zero);
        normalized_.setSize(names.size(), Zero);
        controlled_.setSize(names.size(), false);
        if (state_.found("components"))
        {
            const wordList savedNames(state_.get<wordList>("components"));
            if (savedNames == names_)
            {
                reference_ = state_.get<List<scalar>>("references");
                samples_ = state_.get<label>("samples");
                if (reference_.size() != names_.size() || samples_ < 0)
                {
                    FatalErrorInFunction << "Invalid residual restart state"
                        << exit(FatalError);
                }
                forAll(reference_, i)
                {
                    if (!std::isfinite(reference_[i]) || reference_[i] < 0)
                    {
                        FatalErrorInFunction << "Invalid residual reference"
                            << exit(FatalError);
                    }
                }
                if
                (
                    state_.found("componentTolerances")
                 && state_.get<List<scalar>>("componentTolerances")
                    == componentTolerances
                )
                {
                    consecutive_ = state_.getOrDefault<label>
                    (
                        "consecutive", 0
                    );
                    if
                    (
                        consecutive_ < 0 || consecutive_ > 20
                     || consecutive_ > max(samples_ - 5, label(0))
                    )
                    {
                        FatalErrorInFunction
                            << "Invalid consecutive count in residual restart state"
                            << exit(FatalError);
                    }
                }
            }
        }
    }
    else if (names_ != names)
    {
        FatalErrorInFunction << "Residual component list changed during run"
            << exit(FatalError);
    }

    if (historyEnabled_ && Pstream::master() && !history_.valid())
    {
        const fileName directory
        (
            runTime_.globalPath()/"postProcessing"/"dgResiduals"
           /runTime_.timeName()
        );
        mkDir(directory);
        history_.reset(new OFstream(directory/"residuals.dat"));
        history_() << "# simulationTime deltaT totalCpuTime_s";
        forAll(names_, i)
        {
            history_() << ' ' << names_[i];
        }
        history_() << " warmup consecutive" << endl;
    }

    if (historyEnabled_ && Pstream::master() && !rawHistory_.valid())
    {
        const fileName directory
        (
            runTime_.globalPath()/"postProcessing"/"dgResiduals"
           /runTime_.timeName()
        );
        mkDir(directory);
        rawHistory_.reset(new OFstream(directory/"residuals_raw"));
        rawHistory_().precision(16);
        rawHistory_() << "# simulationTime deltaT totalCpuTime_s";
        forAll(names_, i)
        {
            rawHistory_() << ' ' << names_[i];
        }
        rawHistory_() << " warmup consecutive" << endl;
    }

    absolute_ = absolute;
    warmup_ = samples_ < 5;
    configured_ = false;
    bool passed = true;
    forAll(names_, i)
    {
        const scalar value = absolute_[i];
        if (!std::isfinite(value) || value < 0)
        {
            FatalErrorInFunction << "Invalid residual for " << names_[i]
                << ": " << value << exit(FatalError);
        }
        if (warmup_ || reference_[i] == 0)
        {
            reference_[i] = max(reference_[i], value);
        }
        normalized_[i] = reference_[i] > 0 ? value/reference_[i] : scalar(0);
        if (!std::isfinite(normalized_[i]))
        {
            FatalErrorInFunction << "Non-finite normalized residual for "
                << names_[i] << exit(FatalError);
        }
        controlled_[i] = componentTolerances[i] > 0;
        if (!controlled_[i])
        {
            continue;
        }
        configured_ = true;
        passed = passed && normalized_[i] <= componentTolerances[i];
    }
    ++samples_;
    consecutive_ = !warmup_ && configured_ && passed
        ? min(consecutive_ + 1, label(20)) : 0;
    converged_ = consecutive_ >= 20;
    state_.set("components", names_);
    state_.set("references", reference_);
    state_.set("samples", samples_);
    state_.set("componentTolerances", componentTolerances);
    state_.set("consecutive", consecutive_);

    if (history_.valid() && historyEnabled_)
    {
        history_() << runTime_.value() << ' '
            << runTime_.deltaTValue() << ' '
            << runTime_.elapsedCpuTime();
        forAll(names_, i)
        {
            history_() << ' ' << normalized_[i];
        }
        history_() << ' ' << warmup_ << ' ' << consecutive_ << endl;
    }
    if (rawHistory_.valid() && historyEnabled_)
    {
        rawHistory_() << runTime_.value() << ' '
            << runTime_.deltaTValue() << ' '
            << runTime_.elapsedCpuTime();
        forAll(names_, i)
        {
            rawHistory_() << ' ' << absolute_[i];
        }
        rawHistory_() << ' ' << warmup_ << ' ' << consecutive_ << endl;
    }
}


void dgResidualMonitor::write(Ostream& os) const
{
    os << "DG raw residuals: iteration " << samples_
        << ", sample stage0" << nl;
    forAll(names_, i)
    {
        os << "    " << names_[i] << " = " << absolute_[i] << nl;
    }
    os << "DG normalized residuals: iteration " << samples_
        << ", sample stage0" << nl;
    forAll(names_, i)
    {
        os << "    " << names_[i] << " = " << normalized_[i];
        if (!controlled_[i]) os << " (monitor only)";
        os << nl;
    }
    if (warmup_)
    {
        os << "    reference warmup: " << samples_ << "/5" << nl;
    }
    else if (!configured_)
    {
        os << "    monitoring only: specify solutionControl/tolerances "
            << "for at least one registered field to enable convergence stopping"
            << nl;
    }
    else
    {
        os << "    residual criteria: " << consecutive_ << "/20";
        if (converged_) os << " -- converged";
        os << nl;
    }
}

} // End namespace Foam

// ************************************************************************* //
