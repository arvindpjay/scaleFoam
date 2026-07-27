# Review of GeoChemFoam

**Repository:** [https://github.com/GeoChemFoam/GeoChemFoam](https://github.com/GeoChemFoam/GeoChemFoam)
*(Note: Source code for GeoChemFoam 5.2 is actually hosted in a separate linked repository and heavily relies on precompiled Docker images for ease of use).*

## Overview
`GeoChemFoam` (developed at Heriot-Watt University by Dr. Julien Maes and Dr. Hannah Menke) is dubbed the "world's most advanced open source pore-scale numerical simulator based on OpenFOAM". Its primary application domain is pore-scale processes directly related to the energy transition and carbon sequestration (e.g., supercritical CO2 dissolving in brine).

## Core Features & Capabilities
1. **Focus on Multiphase and Pore-Scale Flow:**
   - Designed to run on micro-CT images and microfluidic geometries.
   - Includes volume-of-fluid (VOF) methods customized for two-phase flow with a Continuous Species Transfer formulation.
   - Excellent handling of phenomena like viscous fingering, drainage/imbibition, and low capillary number flows.

2. **Coupling Architecture:**
   - Targets **OpenFOAM (ESI fork)**.
   - Uses a modified PHREEQC reaction module wrapped via SNIA (Sequential Non-Iterative Approach).
   - Functions on a 1:1 cell mapping geometry.
   - *Crucial Note:* As detailed in the literature survey, while it runs PHREEQC, published versions rely almost exclusively on **equilibrium reactions**, calculating the saturation index without utilizing PHREEQC's kinetic (`RATES`) block.

3. **Conjugate Heat Transfer Capabilities:**
   - GeoChemFoam has added Conjugate Heat Transfer features over time (e.g., cold water injected into hot porous media).
   - It also handles Darcy-Stokes-Brinkman multi-scale permeability.

## Relevance to Scale Modeling on Heated Surfaces
While GeoChemFoam incorporates Conjugate Heat Transfer (unlike porousMedia4Foam), its central design philosophy centers around high-fidelity pore-scale physics (VOF, micro-CT) rather than macroscopic equipment-scale flow. Furthermore, its current implementations of PHREEQC only handle *equilibrium* reactions, making it insufficient for modeling the necessary *kinetic* precipitation rates (like the PWP rate law) that define crystallization fouling over time. It is an excellent reference for how to compile a PHREEQC coupling inside a Dockerized HPC environment.

## Available Examples
The `Examples` directory in GeoChemFoam focuses heavily on publishing specific scientific papers and training models:
- **`ChannelingPaper`**: Code/data setups corresponding to their publications on reactive dissolution channeling.
- **`Estaillades`**: Setup referencing specific micro-CT imaging of Estaillades carbonate, frequently used for dispersion and multiphase flow benchmarking.
- **`dispersionPaper`**: Simulations utilized to document solute dispersion mechanisms inside carbonate rock structures.
- **`FoamIberiaTraining`**: Tutorial materials that look like they were structurally prepared for training seminars on pore-scale modeling.
