# Review of gwaterFreakFoam (muFlowReacT)

**Repository:** [https://github.com/zguoch/gwaterFreakFoam](https://github.com/zguoch/gwaterFreakFoam)
**Also known as:** muFlowReacT (published by Atteia, Schäfer, and Prommer, 2024)

## Overview
`gwaterFreakFoam` is a reactive transport solver built around OpenFOAM and PhreeqcRM, designed specifically for groundwater and subsurface environmental modeling. It handles complex, field-scale groundwater scenarios such as generalized head boundary conditions, drains, and unsaturated zone diffusion.

## Core Features & Capabilities
1. **Coupling Architecture:**
   - Wraps PhreeqcRM as an OpenFOAM class loaded at runtime.
   - Built on top of the **OpenFOAM Foundation** branch.
   - Utilizes a 1:1 cell mapping geometry but supports focusing reactive transport onto specific subdomains.

2. **Performance Optimization:**
   - Instead of calculating chemistry on every single grid cell at every step, the code includes an optimization where PhreeqcRM is only called if the aqueous component concentrations have changed by more than a user-specified threshold. This offers tremendous computational savings for large simulation domains.

3. **Groundwater Specifics:**
   - Solvers and boundary conditions are explicitly tailored to address groundwater hydrology issues (like general-head boundaries that emulate distant boundary conditions in large aquifers).

## Relevance to Scale Modeling on Heated Surfaces
Similar to the previously reviewed libraries, `gwaterFreakFoam/muFlowReacT` does not model an energy equation natively and functions under strictly isothermal conditions. However, the performance optimization approach (only calling the heavy PhreeqcRM engine when absolute concentrations have crossed a predefined threshold) is an incredibly valuable architectural concept. 

If adopted in the `scaleFoam` project (which deals with long temporal scaling regimes), an optimization that only calls PhreeqcRM when local cell temperatures or concentrations shift past a threshold could drastically reduce the total compute time.

## Available Examples
The repository maintains a very lean set of examples, primarily geared towards verifying 1D transport. It includes:
- **`test1dEK`**: **Not an Engesgaard and Kipp case.** `EK` is electrokinetics. The example is a Nernst-Planck setup with advection commented out, and it ships without `system/`, without a mesh, without PHREEQC inputs and without a reference solution, so it is not runnable as given. The repository contains no analytical solution, no published benchmark and no error norm anywhere. *(Corrected 2026-09-02; the previous entry claimed this was the 1D redox mineral-front benchmark.)*
