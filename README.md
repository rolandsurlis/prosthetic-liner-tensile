# Tensile behaviour of a fabric-reinforced prosthetic liner: data, model and parameters

This repository contains the experimental data, finite element model and identified material parameters for the chapter *Orientation-dependent tensile behaviour of a fabric-reinforced prosthetic liner* in the PhD thesis *Open Measurement Infrastructure for Prosthetic Socket Design* (R. Surlis, University of Galway).

Specimens cut from one commercial silicone liner at different orientations and positions were tested in quasi-static, stepwise uniaxial tension to a nominal stretch of 1.6. A two-region finite element model (a coupled Ogden gel with a textile shell reinforced by two fibre families) was identified from the 0° and 90° specimens from the same band of the liner (A0 and T1). It was then used without refitting to predict the remaining specimens.

## Contents

| Path | Contents |
|---|---|
| `data/force_displacement/` | Measured time, crosshead displacement and force for every test (one CSV per test) |
| `data/specimens.csv` | Specimen geometry, orientation, set and test settings |
| `data/README.md` | Column definitions and units for the data files |
| `model/liner_ifea.jl` | Julia script that builds the FEBio model, runs the inverse FEA and makes the figures |
| `parameters/identified_parameters.csv` | Identified material parameters, in FEBio units |
| `results/specimen_response.csv` | Force and nominal stress at λ = 1.6 for each specimen |
| `results/prediction_errors.csv` | Fit and prediction errors of the model for each specimen |

Stereo digital image correlation (DIC) images are not included in this repository.

## Experiments

- **Specimens:** 35 mm wide strips cut from one liner.
  - *Orientation set:* A0–A75, cut at γ = 0–75° in 15° steps from one band, plus T1 (γ = 90°) from the same band.
  - *Thickness set:* T1, T3, T4 and T5, cut at γ = 90° from regions of increasing wall thickness.
  - γ is the angle between the loading axis and the longitudinal axis of the liner: 0° is longitudinal, 90° is circumferential.
- **Geometry:** the gauge length L0 and six thickness measurements for each specimen are in `data/specimens.csv`.
- **Testing machine:** ZwickRoell zwickiLine with a 100 N load cell.
- **Loading:** twelve increments of 0.05 L0, to λ = 1 + u/L0 = 1.6. The crosshead moved at 1.5 mm/min between increments and was held for about 5 s at each increment. T4 was loaded in larger increments to λ = 1.69.
- **Rate tests:** T5 was also loaded to λ = 1.6 at 100 and 150 mm/min, followed by a hold (files `T5V100_60` and `T5V150_60`).

## Model

`model/liner_ifea.jl` builds a specimen-specific model for each test from its L0 and thickness measurements. Units are mm, N and MPa.

- **Geometry and mesh:**
  - The width is 35 mm.
  - One face is flat and the other is a plane fitted through the six thickness measurements.
  - The gel is meshed with 20-node hexahedra (3 mm nominal element size).
  - The textile is an 8-node quadrilateral shell layer, 0.5 mm thick, on the fabric face.
- **Gel:** FEBio `Ogden unconstrained` with N = 2, c1 = c2 = c, m1 = −m2 = m = 2, and cp = κ′ = 100c.
- **Textile:** FEBio `solid mixture` of the same Ogden material and two `fiber-exp-pow` families (ksi = ξᵢ, beta = βᵢ, alpha = 0, lam0 = 1).
  - Family 1 runs along the longitudinal axis of the liner: n₁ = (cos(γ + 90°), 0, sin(γ + 90°)).
  - Family 2 runs circumferentially: n₂ = (cos γ, 0, sin γ).
- **Boundary conditions:**
  - The bottom face is fixed.
  - The top face is fixed in x and y.
  - The top face is displaced in z to the maximum measured displacement, in 20 steps.
- **Output:** the reaction force on the top face against its displacement.

### Parameter identification

- **Parameters identified:** c, ξ₁, ξ₂, β₁ and β₂. The exponent m is fixed at 2 and κ′ = 100c.
- **Data:** A0 and T1 were fitted together.
- **Residuals:** the differences between measured and simulated force at 20 equally spaced displacements per specimen, concatenated.
- **Optimiser:** Levenberg–Marquardt (LeastSquaresOptim.jl), with tanh box constraints, x_tol = 1e-4, f_tol = 1e-3 and at most 30 iterations.
- **Starting points:** two neutral starts with identical fibre families:
  - c = 0.05 MPa, ξ = 0.01 MPa, β = 4.5
  - c = 0.02 MPa, ξ = 0.05 MPa, β = 3.0
- **Result:** both converged to parameters within 0.9% of each other. The lower-cost set, from the first start, is reported in `parameters/identified_parameters.csv`.

| Parameter | Value |
|---|---|
| c | 42.3 kPa |
| m | 2 (fixed) |
| κ′ | 4234 kPa (= 100c) |
| ξ₁ (longitudinal) | 27.8 kPa |
| ξ₂ (circumferential) | 12.7 kPa |
| β₁ | 4.01 |
| β₂ | 3.13 |

## Running the model

Requirements:

- Julia with Comodo.jl, FEBio.jl, FileIO and LeastSquaresOptim.
- An FEBio 4 executable. The script calls `febio4`; edit `FEBIO_EXEC` near the top of the script if yours has a different name or path.

Set up the environment from the repository root:

```julia
julia --project=model
julia> using Pkg
julia> Pkg.instantiate()   # if model/Project.toml and Manifest.toml are present
```

Then set the options under `## Run settings` near the top of `model/liner_ifea.jl` and run it:

- `runMode = :identify` identifies the parameters from the specimens in `simSet`, starting from the neutral start selected below it.
- `runMode = :predict` simulates the specimens in `simSet` with the identified parameters.
- `simSet` selects the specimens:
  - `[1, 5]` for T1 and A0
  - `[2, 3, 4]` for T3–T5
  - `[6, 7, 8, 9, 10]` for the off-axis specimens

The script prints the RMSE for each specimen and writes figures to `results/figures/`.

With `runMode = :predict` and `simSet = [1, 5]`, the RMSE should be about 0.080 N for T1 and 0.062 N for A0.

## Licence

- Code (`model/`): MIT licence, see `LICENSE`.
- Data and parameters (`data/`, `parameters/`, `results/`): Creative Commons Attribution 4.0 International (CC BY 4.0), see `data/LICENSE.md`.

## Citation

If you use these data or the model, please cite the thesis chapter and this repository (see `CITATION.cff`).

## Acknowledgements

The model is built with [Comodo.jl](https://github.com/COMODO-research/Comodo.jl) and [FEBio.jl](https://github.com/febiosoftware/FEBio.jl) and solved with [FEBio](https://febio.org). `model/liner_ifea.jl` is adapted from a strip-with-shell-fibres demo distributed with FEBio.jl.
