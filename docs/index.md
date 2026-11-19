# DGFoam

**A Discontinuous Galerkin CFD solver framework based on OpenFOAM for compressible flow simulation and high-order CFD development.**

DGFoam is an open-source CFD solver framework developed to implement and study the **Discontinuous Galerkin (DG) method** within the OpenFOAM ecosystem.

The project focuses on compressible flow simulations, high-order spatial discretization, and extensible solver development.  
It reuses useful OpenFOAM infrastructure such as mesh handling, field I/O, dictionaries, case organization, and post-processing workflow, while introducing DG-specific data structures and numerical operators.

---

## What is DGFoam?

DGFoam is a CFD framework based on the **Discontinuous Galerkin method**.

In a classical finite volume method, each cell usually stores one mean value of the solution.  
In DGFoam, each cell stores multiple **degrees of freedom (DoFs)**, allowing the solution to vary inside the cell through local polynomial basis functions.

The numerical formulation is based on:

- local polynomial approximation inside each cell,
- volume integration using Gauss points,
- surface integration on cell faces,
- numerical fluxes between neighbouring cells,
- weak-form discretization of governing equations,
- OpenFOAM-style case setup and field I/O.

This makes DGFoam suitable for studying high-order CFD methods while keeping compatibility with familiar OpenFOAM workflows.

---

## Why DGFoam?

The main purpose of DGFoam is to provide a clear and extensible code base for DG-based CFD solver development.

The Discontinuous Galerkin method has several attractive properties:

- high-order accuracy inside each cell,
- local conservation,
- compact stencil,
- natural treatment of unstructured meshes,
- support for mixed cell types,
- good potential for parallel and GPU acceleration.

DGFoam is designed with the following goals:

- to build a readable DG solver structure,
- to solve compressible Navier-Stokes equations,
- to support multiple cell types and polynomial orders,
- to make new equations and numerical operators easier to implement,
- to keep the case setup close to OpenFOAM,
- to support CUDA execution alongside the CPU implementation.

---

## Current Capabilities

DGFoam is currently under active development.

The current implementation includes:

- compressible Navier-Stokes solver structure,
- DG cell and face data management,
- support for multiple cell types,
- configurable polynomial order per case,
- cell Gauss-point fields,
- face Gauss-point fields,
- volume and surface integration operators,
- numerical flux evaluation,
- OpenFOAM-style input/output,
- OpenFOAM-style case directory structure,
- VTK-based post-processing output.

Current executables include the CPU/GPU NSF pair
`DGCompressibleFoam` / `gDGCompressibleFoam` and their conservative
passive-scalar extensions. Shared DGCore workflow separates numerical state,
stage advancement and run control from application-owned equations.
CPU parallel runs use MPI; the current GPU mesh interface rejects processor
boundaries and runs on the supported local device mesh.

The implementation also includes optional self-diffusion, Physical/NonSmooth
shock capturing, residual-based convergence control, performance reports and
dimensioned mean fields for OpenFOAM function objects. Start with
[Code Structure](developer-guide/code-structure.md) for the architecture or
[Build System](developer-guide/build-system.md) for CPU/GPU build entry points.

Some features are still experimental and may change as the framework is improved.

---

## Applications

DGFoam is intended for research, validation, and development of high-order CFD methods.

Potential application areas include:

- compressible flow,
- supersonic flow,
- hypersonic flow,
- shock-dominated flow,
- rarefied gas flow modelling,
- high-order method validation,
- numerical flux development,
- boundary condition development,
- solver architecture experiments,
- GPU-oriented CFD development.

---

## Project Scope

DGFoam is not intended to replace OpenFOAM finite volume solvers directly.

Instead, it is developed as a research and development framework for:

- understanding DG methods in practical CFD implementation,
- testing high-order discretization strategies,
- developing modular solver components,
- experimenting with field/operator design,
- developing and comparing CPU and CUDA implementations.

---

## Documentation Structure

This documentation is organized into several sections.

### Installation

Instructions for building DGFoam and setting up the working environment.

### Quick Start

A short guide for running the first DGFoam case.

### Theory

Basic notes on the governing equations and the Discontinuous Galerkin formulation used in DGFoam.

### User Guide

Guides for case setup, input files, running simulations, and post-processing results.

### Developer Guide

Technical documentation for the code structure, field classes, numerical operators, boundary conditions, and solver extension.

### Validation

Benchmark cases and comparison results used to verify the implementation.

---

## Long-Term Goals

The long-term goals of DGFoam are:

1. Develop a clear and modular DG solver framework based on OpenFOAM.
2. Validate the solver using standard compressible-flow benchmark cases.
3. Provide complete user documentation for running DGFoam cases.
4. Provide developer documentation for extending the solver.
5. Improve the code structure for future GPU acceleration.
6. Support more physical models and boundary conditions.

---

## GitHub Repository

The source code is available here:

[https://github.com/NamHaTran/DGFoam](https://github.com/NamHaTran/DGFoam)

---

## Contact

For questions, discussions, or suggestions, please contact:

**Nam Ha Tran**

GitHub: [NamHaTran](https://github.com/NamHaTran)

---

## Acknowledgements

DGFoam is developed based on ideas from the Discontinuous Galerkin method, high-order CFD methods, and the OpenFOAM software framework.

Special thanks to the OpenFOAM community for providing a powerful open-source CFD infrastructure.
