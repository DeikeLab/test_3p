# test_3p

2D Basilisk simulation of a gravity wave under a viscous ice layer: three
phases (water / ice / air), each tracked with its own VOF tracer
(`f1` water, `f2` ice, `f3` air).

## Setup

| quantity | value |
|---|---|
| domain | 1 wavelength (L0 = 1), periodic in x |
| water depth h | 0.5 |
| ice thickness | 0.1 |
| wave steepness ak | 0.2 (initial Stokes wave in the water, ice at rest) |
| Reynolds number | RE = 1e5 (based on wavelength), mu_water = 1/RE |
| density ratios | ice/water = 0.9, air/water = 0.001 |
| viscosity ratios | ice/water = MURATIO (1e3 or 1e4), air/water = 17.4e-6/8.9e-4 |
| run time | TEND = 5.1 (~2 open-water periods, T = 2.51) |
| grid | quadtree, max level LEVEL (L9 = 512 cells per wavelength) |
| adaptation | wavelet on f1, f2 (tol 1e-4) and u (tol 5e-3) |
| CFL | 0.5 (VOF default) |

Initial interfaces are set with `fraction()` (sub-cell accurate), not a
cell-by-cell step.

## Mixture rules

Cell density and viscosity are mixtures of the three phases, weighted by
the volume fractions (defined in `wave_threephase.c`, used in
`sandbox/three-phase.h`):

- density, arithmetic mean:
  `rho = f1*rho1 + f2*rho2 + f3*rho3`,
  floored at the smallest phase density;
- viscosity, harmonic mean:
  `1/mu = f1/mu1 + f2/mu2 + f3/mu3`,
  floored at the smallest phase viscosity.

Current version ("C" below): density from the *filtered* volume fractions
(`FILTERED`, 3x3 smoothing of f1, f2, f3 in `three-phase.h`), viscosity at
faces from the *sharp* (unfiltered) volume fractions.

## Cases run (all 2D, interfaces from height functions, plotted without filtering)

Interface noise = rms of the interface elevation above Fourier mode 16, in
L9 cells, at t = T and t = 2T (water-ice / ice-air).

| version | density | viscosity | adapt tol (f) | 1e3 L9, 2T | 1e4 L9, 2T | comment |
|---|---|---|---|---|---|---|
| A | sharp, arithmetic | sharp, harmonic | 1e-2 | 0.32 / 0.26 | - | original figure setup |
| A' | sharp, arithmetic | sharp, harmonic | 1e-4 | 0.25 / 0.29 | 0.41 / 0.23 | tolerance alone does not help |
| B | filtered, arithmetic | filtered, harmonic | 1e-2 | 0.21 / 0.10 | 0.29 / 0.71 | 1e4: wave breaks into ~3 bumps, spikes on the ice top |
| B' | filtered, arithmetic | filtered, harmonic | 1e-4 | 0.16 / 0.11 | (as B) | |
| **C** | **filtered, arithmetic** | **sharp, harmonic** | **1e-4** | **0.06 / 0.07** | **0.05 / 0.10** | **current version** |
| C + arith. mu | filtered, arithmetic | sharp, arithmetic | 1e-4 | 0.01 / 0.01 | - | smooth, but arithmetic mu overestimates the viscosity at the interface |
| C + CFL 0.4 | filtered, arithmetic | sharp, harmonic | 1e-4 | 0.06 / 0.09 | - | time step is not the cause |
| C + sharp face mu | filtered, arithmetic | harmonic with exact sub-cell interface position (1D ghost fluid) | 1e-4 | 0.10 / 0.14 | - | no gain, ~2.4x slower |
| C + conserving | as B' + momentum-conserving advection (`conserving-3p.h`) | | 1e-4 | 0.17 / 0.15 | - | no gain |

Notes:

- Filtering the viscosity (B) smears the ice viscosity into neighbouring
  air/water cells; with the harmonic mean, a small air fraction makes those
  cells almost inviscid, which distorts the 1e4 case.
- Open issue (1e4, version C): mid-scale modes (4-5 per wavelength) on the
  ice top grow between T and 2T (amplitude ~15% of the wave at 2T), and the
  wave amplitude at 2T is ~30% lower than in A'. A resolution study
  (L8 / L9 / L10) is needed to decide whether this is physical or numerical.

## Usage

    bash run.sh 1e3 9              # MURATIO = 1e3, level 9 -> runs/mu1e3_L9
    bash run.sh 1e4 9 6 -DDTMAX=1e-3   # 1e4 needs a capped time step
    python3 make_figures.py runs/mu1e4_L9 384 _mu1e4_L9   # figures/

`run.sh <MURATIO> <LEVEL> [threads] [extra qcc flags]` builds
`wave_threephase.c` into the run folder and runs it. Output every 0.1 time
units in `runs/<case>/frames/`: fields on a uniform grid
(`frame_XXXX.bin`) and height-function interface positions
(`eta_XXXX.dat`: x, eta, id with id 1 = water-ice, 3 = ice-air).
