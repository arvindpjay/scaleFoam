# Review of porousMedia4Foam

**Repository:** [https://github.com/csoulain/porousMedia4Foam](https://github.com/csoulain/porousMedia4Foam)
**Tested on:** OpenFOAM v11 (v11legacy branch)

## Overview
`porousMedia4Foam` is a mature, multi-scale open-source platform designed to simulate hydro-geochemical processes in porous media. Developed primarily by Cyprien Soulaine and collaborators, it represents a generic library combining flow and reactive transport in OpenFOAM.

## Core Features & Capabilities
1. **Coupling Architecture:**
   - It utilizes **PhreeqcRM** as a third-party shared library.
   - Operates on a **C++ API-based** Sequential Non-Iterative Approach (SNIA). Flow and transport are solved first, followed by a call to PhreeqcRM for the geochemical reactions.
   - It employs a **1:1 cell mapping**, where every OpenFOAM finite-volume cell maps exactly to one PhreeqcRM chemistry cell.
   - Updates physical properties such as porosity and permeability based on mineral precipitation/dissolution.

2. **Implemented Solvers:**
   - **`darcyFoam`**: Solves saturated single-phase flow using Darcy's law.
   - **`impesFoam`**: Solves unsaturated two-phase flow using Darcy's law (IMPES formulation).
   - **`dbsFoam`**: A hybrid-scale micro-continuum solver using the Darcy-Brinkman-Stokes (DBS) equations.
   - Additional explicit solvers included (`hybridPorousInterFoam`, `constantVelocityFoam`, `dbsSimpleFoam`).

3. **Code Structure:**
   - **`libraries/`**: Contains core models like `porousModels` (chemistry coupling, permeability updates), boundary conditions, and interface properties.
   - **`solvers/`**: Houses the actual application executables (e.g., darcyFoam).
   - **`ThirdParty/`**: Contains the source code for the `phreeqcrm` coupling engine.
   - **`tutorials/`**: A rich set of validation cases including 1D mineral fronts and calcite dissolution in microchannels.

## Relevance to Scale Modeling on Heated Surfaces
While `porousMedia4Foam` is an excellent baseline for how to structure a PhreeqcRM wrapper in OpenFOAM, it **lacks Conjugate Heat Transfer (CHT)**. It is built strictly for isothermal porous media flow. For a heated surface fouling model, its operator-splitting workflow and mass conservation updates are highly instructional, but the underlying momentum equations (Darcy-Brinkman) and the absence of an energy equation mean it cannot be used "out of the box" for water heater scaling.

## Available Examples
The library provides several hands-on tutorial and benchmark directories:
- **`darcyFoam-tutorials`**: Basic setups solving single-phase flow via Darcy's Law coupled with geochemistry.
- **`impesFoam-tutorials`**: Solves unsaturated two-phase flow with Darcy's law (IMPES approach).
- **`pM4F-Benchmarks`**: A dedicated suite containing benchmarking cases (like 1D mineral fronts and calcite dissolution) used to validate the code against **Benchmarks 1, 2, 3, 5 and 6 of Xie et al. (2015)** and **Benchmark 3a of Poonoosamy et al. (2018)**, with the PHREEQC `TRANSPORT` module as the reference for the simpler cases. **Not Engesgaard and Kipp**, which is named nowhere in the pM4F papers, and no reactive case carries a closed-form solution. *(Corrected 2026-09-02.)*

> **Corrected 2026-09-02.** These benchmarks are **code-to-code and published-benchmark** comparisons, not analytical ones. Cases 1, 1a and 2 reference PHREEQC `TRANSPORT` runs; cases 3 to 8 reference MIN3P and TOUGHREACT. No reactive case in this suite carries a closed-form solution, and the only analytical case in the repository is Buckley-Leverett, which is two-phase flow with no chemistry. The reactive suite is also outside the automated test runner, which only greps logs for crashes.
