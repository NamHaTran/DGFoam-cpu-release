# DGFoam

[![Documentation](https://img.shields.io/badge/docs-GitHub%20Pages-blue)](https://namhatran.github.io/DGFoam-cpu-release/)

DGFoam is a Discontinuous Galerkin CFD solver framework built on top of OpenFOAM. It is developed for compressible-flow simulation, high-order numerical-method research, and extensible solver development within a familiar OpenFOAM-style workflow.

The framework reuses OpenFOAM infrastructure for meshes, fields, dictionaries, case organization, and post-processing, while adding DG-specific data structures, polynomial degrees of freedom, Gauss-point operations, and numerical flux evaluation.

## Documentation

The user and developer documentation is published here:

**https://namhatran.github.io/DGFoam-cpu-release/**

The documentation includes installation notes, quick-start tutorials, theory background, user-guide pages, developer notes, and validation cases.

## Highlights

- Discontinuous Galerkin discretization for compressible CFD
- OpenFOAM-style case setup, field I/O, dictionaries, and utilities
- Support for DG degrees of freedom and cell/face Gauss-point data
- Numerical flux infrastructure for convective and diffusive terms
- Compressible Navier-Stokes solver development
- OpenFOAM-compatible post-processing workflows
- Validation cases for high-speed and hypersonic flow problems

## Current Scope

DGFoam is an active research and development code base. It is intended for studying and extending DG-based CFD methods rather than replacing production OpenFOAM finite-volume solvers directly.

The current focus is on:

- compressible flow solvers,
- high-order spatial discretization,
- boundary-condition development,
- validation against reference data,
- reusable DG mesh, field, and operator infrastructure,
- CPU execution using OpenFOAM libraries and `wmake`.

## Build the CPU release

Source your OpenFOAM environment, then run:

```bash
source etc/bashrc
./AllwmakeCPU
```

Use `./AllwcleanCPU` to clean the CPU build. See [release provenance](release-history/README.md) for the history extraction and source commit mapping.

## Quick Start

After building DGFoam and sourcing the OpenFOAM/DGFoam environment, try the `forwardStep` tutorial:

```sh
mkdir -p "$FOAM_RUN"
cp -r "$DGFOAM_TUTORIALS/DGCompressibleFoam/forwardStep" "$FOAM_RUN/"
cd "$FOAM_RUN/forwardStep"
./Allrun
```

For a fuller walkthrough, see the documentation:

- [Installation](https://namhatran.github.io/DGFoam-cpu-release/installation/)
- [Quick Start](https://namhatran.github.io/DGFoam-cpu-release/quick-start/)
- [User Guide](https://namhatran.github.io/DGFoam-cpu-release/user-guide/case-structure/)
- [Validation](https://namhatran.github.io/DGFoam-cpu-release/validation/overview/)

## Repository Layout

```text
applications/   OpenFOAM applications and utilities
docs/           MkDocs documentation source
src/            DGFoam libraries and solver infrastructure
tutorials/      Example and validation cases
mkdocs.yml      Documentation configuration
```

## Validation

The documentation contains validation material for representative compressible-flow cases, including a rarefied hypersonic argon flow over a wedge at Mach 10 and Knudsen number 0.01:

- [Hypersonic flow over a wedge](https://namhatran.github.io/DGFoam-cpu-release/validation/hypersonic-flow-over-a-wedge/)

## Author

DGFoam is developed by [Nam Ha Tran](https://github.com/NamHaTran).

## Acknowledgements

DGFoam is developed using ideas from the Discontinuous Galerkin method, high-order CFD, and the OpenFOAM software framework. The project builds on the OpenFOAM ecosystem for mesh handling, data I/O, runtime dictionaries, and post-processing workflows.
