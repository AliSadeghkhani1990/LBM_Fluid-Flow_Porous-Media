# Two-Phase Flow in 2D Porous Media with the Lattice Boltzmann Method

MATLAB code that simulates immiscible two-phase flow through a 2D porous medium, with user-defined wettability (contact angle) and interfacial tension. It uses a **phase-field free-energy lattice Boltzmann method** on a D2Q9 lattice.

## MSc thesis

This code is based on my MSc thesis, which explains the theory, the model and its validation:

> Sadeghkhani, A. (2014). *Pore Scale Simulation of Wettability and Interfacial Tension on Two Phase Flow through Porous Media by Lattice Boltzmann Method*. MSc thesis, Petroleum University of Technology, Ahwaz Faculty of Petroleum Engineering, Iran. Supervisor: Prof. Mohammad Jamialahmadi. Advisor: Dr. Bahman Moslemi.

**[Read the thesis (PDF)](Master%20thesis_Ali-Sadeghkhani.pdf)**

## Video

[![LBM simulation of two-phase flow in porous media](https://img.youtube.com/vi/dyUztDz-DHA/hqdefault.jpg)](https://www.youtube.com/watch?v=dyUztDz-DHA)

[Watch the simulation on YouTube](https://www.youtube.com/watch?v=dyUztDz-DHA)

## Files

| File | Description |
|---|---|
| `Relative_Permeability_Porous_Media.m` | Main simulation code |
| `Master thesis_Ali-Sadeghkhani.pdf` | MSc thesis (2014) |
| `LICENSE` | Licence for the code (GNU GPL v3) |
| `200_200_Periodic.bmp` | Porous medium, 200 × 200 pixels, porosity about 0.60 (white = pore, black = solid) |

## Requirements

- MATLAB
- Image Processing Toolbox (for `im2bw`)

## How to run

1. Download or clone this repository.
2. Open the folder in MATLAB, so that the code and the `.bmp` file are both in the current folder.
3. Set the parameters below if you want to change them.
4. Run `Relative_Permeability_Porous_Media.m`.

The phase distribution is plotted every `tplot` steps. The run stops when the solution converges or after `maxT` steps, which can take many hours.

For a quick first test, set `sw=0.5` and `maxT=6000`. The two fluids separate clearly within this time. At `sw=0.8` they separate much more slowly.

## Main parameters

| Parameter | Line | Default | Meaning |
|---|---|---|---|
| `maxT` | 12 | 200000 | Maximum number of time steps |
| `tplot` | 13 | 100 | Steps between plots |
| `sw` | 17 | 0.8 | Wetting-phase saturation (non-wetting is `1 - sw`) |
| `contact_angle` | 18 | 30 | Contact angle in degrees (0 to 180) |
| `tau1` | 27 | 0.7 | Relaxation time of the wetting fluid (sets its viscosity) |
| `tau2` | 33 | 1.7 | Relaxation time of the non-wetting fluid (sets its viscosity) |
| `IntWidth` | 89 | 4 | Interface width |
| `sigma` | 89 | 0.003 | Interfacial tension |
| `fx` | 92 | 1.5e-5 | Body force that drives the flow |

All values are in lattice units.

## Output

- **Plot:** the order parameter `phi`. Positive values are the wetting phase, negative values are the non-wetting phase.
- **`kabs_p*` and `kabs_n*`:** the permeability to the wetting (`p`) and non-wetting (`n`) phase, measured at cross-sections of the domain. To get relative permeability, divide by the absolute permeability from a single-phase simulation of the same medium. `NaN` means that the phase is not present at that cross-section.

## Relation to the thesis

The method is the one described in the thesis. The example here uses a different porous medium (200 × 200, porosity about 0.60) from the thesis (100 × 100, porosity 0.75) and different parameter values, so it does not reproduce the thesis figures directly.

## Citation

If you use this code, please cite my MSc thesis:

> Sadeghkhani, A. (2014). *Pore Scale Simulation of Wettability and Interfacial Tension on Two Phase Flow through Porous Media by Lattice Boltzmann Method* [Master's thesis, Petroleum University of Technology]. GitHub. https://github.com/AliSadeghkhani1990/LBM_Fluid-Flow_Porous-Media

BibTeX:

```bibtex
@mastersthesis{sadeghkhani2014pore,
  author  = {Sadeghkhani, Ali},
  title   = {Pore Scale Simulation of Wettability and Interfacial Tension on Two Phase Flow through Porous Media by Lattice {Boltzmann} Method},
  school  = {Petroleum University of Technology},
  address = {Ahwaz, Iran},
  year    = {2014},
  url     = {https://github.com/AliSadeghkhani1990/LBM_Fluid-Flow_Porous-Media}
}
```

## Licence and acknowledgements

The code is released under the **GNU General Public License v3.0**. See the `LICENSE` file.

The notation and several formulas in this code closely follow [MP-LABS](https://github.com/carlosrosales/mplabs) (Multiphase Lattice Boltzmann Suite) by Carlos Rosales Fernandez and co-authors (GNU GPL v3 or later), whose user guide is cited in the thesis. The general structure is similar to `cylinder.m`, the MATLAB lattice Boltzmann sample by Jonas Latt (GNU GPL v2 or later).

The licence does not cover the thesis PDF. Please ask the author before reusing it beyond normal citation.

## Author

Ali Sadeghkhani, University of Leeds
[Google Scholar](https://scholar.google.com/citations?user=62wTUeUAAAAJ)
