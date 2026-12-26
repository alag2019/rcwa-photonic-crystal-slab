# RCWA for photonic-crystal slabs and metasurfaces

Compute reflection and transmission of layered structures that repeat in x and y.

![Output of the example](example.png)

## Background

Rigorous coupled-wave analysis writes the fields in each layer as a sum of diffraction orders and joins the layers with scattering matrices. It suits guided resonances of pillar arrays, bilayers and gratings, and is much faster than 3D FDTD for them.

## Requirements

- Tested with MATLAB R2024b (24.2) on Windows 11. No toolbox is needed.
- Everything else is in this repository.

## How to run

1. Download this repository and open it as the current folder in MATLAB.
2. Type:

```matlab
test_tool      % checks the installation, prints PASS
run_example    % runs the example and draws the figure
```

Layers can be uniform, contain circles, or be given on a grid. The example shows the resonance of silicon pillars in oxide, single and double.

## Files

| File | Content |
|---|---|
| `example.png` | figure made by the example |
| `rcwa.m` | Reflection and transmission of layered, 2D-periodic (square cell) structures. |
| `run_example.m` | example |
| `test_tool.m` | automatic checks |

## Functions: inputs and outputs

```text
o = rcwa(s,lambda)
  RCWA  Reflection and transmission of layered, 2D-periodic (square cell) structures.
     Rigorous coupled-wave analysis with scattering matrices.
     s.a       period along x and y           s.M  harmonics -M..M per axis (default 4)
     s.eps1, s.eps2  permittivity of the incidence and exit half-spaces
     s.theta, s.phi  incidence angles (rad, default 0),  s.pol [TE TM] amplitudes ([1 0])
     s.layers  cell array, light enters at layer 1; each layer is a struct with d and
               eps   (uniform layer), or
               rods  [x y r eps; ...] non-overlapping circles in background eps, or
               grid  n x n permittivity samples (rows x, columns y)
     Loss is imag(eps) > 0. Lengths share one unit.
     o.R, o.T total power;  o.r0, o.t0 zero-order [Ex;Ey] amplitudes;
     o.Rm, o.Tm power per diffraction order (columns: wavelengths), o.orders
```

## Checks

Airy formula for films at oblique incidence; within 0.01 of results stored in 2022 from the independent package grcwa, away from the sharp resonance; energy conservation.

## Limits

Square unit cell. Sharp resonances shift with the number of harmonics: increase M until they settle. The original scripts called the third-party grcwa; this is separate, self-written code.

## Origin

- Author: G. Alagappan
- Original codes: 2022-10 and 2023-07-05
- Rewritten, documented and tested as a stand-alone tool in December 2026.

## Authors and dates

Author: G. Alagappan. Original codes 2022-10 and 2023-07-05; rewritten or packaged in December 2026.

## Please cite

No paper was found that describes exactly this code. If you use it, please cite this repository and, where it fits, the related work:

- G. Alagappan, F. J. García-Vidal, and C. E. Png, "Fabry-Perot Resonance of Bilayer Metasurfaces", Phys. Rev. Lett. 133, 226901 (2024). https://doi.org/10.1103/PhysRevLett.133.226901

## Licence

No licence has been chosen yet. Please ask the author before you reuse or redistribute this code.
