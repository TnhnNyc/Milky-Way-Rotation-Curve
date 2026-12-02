# 🌌 Milky Way Rotation Curve and Dark Matter Mass Modeling

**Version 1.1** · *Under development*

**Keywords:** rotation curve · Milky Way · Jeans equation ·
red giant branch (RGB) stars · velocity moments

## Overview

The goal of this project is to measure the **rotation curve** of the Milky Way.

High-resolution spectroscopy from **APOGEE DR17** and astrometry from **Gaia DR3**
are combined, and **Red Giant Branch (RGB)** stars are selected as tracers of the
Galactic potential. Their observed positions and motions (RA, Dec, distance, proper
motions, radial velocity) are transformed into a **Galactocentric cylindrical frame**.
The stars are then grouped into radial bins, their velocity moments are computed,
and the **radial Jeans equation** is solved to obtain the circular velocity.
The Galactocentric frame parameters (solar position and velocity) follow
Jiao et al. (2023).

## Method: the Jeans equation

If the Milky Way potential is **axisymmetric** and the disc is in **equilibrium**,
a stellar tracer population obeys the radial Jeans equation in cylindrical
coordinates (Binney & Tremaine 2008, Eq. 4.222a):

```math
\frac{\partial (\nu \langle V_R \rangle)}{\partial t}
+ \frac{\partial (\nu \langle V_R^2 \rangle)}{\partial R}
+ \frac{\partial (\nu \langle V_R V_z \rangle)}{\partial z}
+ \nu \left( \frac{\langle V_R^2 \rangle - \langle V_\phi^2 \rangle}{R} + \frac{\partial \Phi}{\partial R} \right) = 0
```

where $\nu$ is the number density of the tracer stars, $\Phi$ is the gravitational
potential and $\langle \cdot \rangle$ is the mean value in a bin. In simple terms,
the **gravitational pull** of the Galaxy is balanced by the **rotation** and the
**random motions** of the stars.

The equation is simplified with four assumptions:

1. **Steady state:** the time-derivative term is zero.
2. **Exponential radial profile:** $\nu \propto e^{-R/h_R}$ with $h_R = 2.5$ kpc (Jurić et al. 2008).
3. **Symmetric disc:** $\partial \nu / \partial z = 0$ at the mid-plane.
4. **Circular velocity:** $V_c^2 = R\,\partial \Phi / \partial R$.

Solving for $V_c^2$ gives Equation (2) of Jiao et al. (2023):

```math
V_c^2 = \underbrace{\langle V_\phi^2 \rangle}_{\text{term 1}}
+ \underbrace{\frac{R - h_R}{h_R} \langle V_R^2 \rangle}_{\text{term 2}}
\underbrace{- R \, \frac{\partial \langle V_R^2 \rangle}{\partial R}}_{\text{term 3}}
\underbrace{- R \, \frac{\partial \langle V_R V_z \rangle}{\partial z}}_{\text{term 4}}
```

with $\langle V_X^2 \rangle = \langle V_X \rangle^2 + \sigma_{V_X}^2$ for $X = R, \phi, z$.

## Pipeline

1. **Data acquisition:** APOGEE DR17 and Gaia DR3 are downloaded and joined on `source_id`; duplicate APOGEE entries are removed.
2. **Quality cuts:** RUWE < 1.4 and relative distance error < 20 %; RGB stars are selected.
3. **Kinematics:** Galactocentric Cartesian and cylindrical positions and velocities.
4. **Radial binning:** 1-kpc bins from 9 to 35 kpc; only bins with at least 1,000 stars are kept (6 bins, 9.5–14.5 kpc, 108,037 stars).
5. **Velocity moments:** mean velocities, dispersions and mean-square velocities in each bin.
6. **Gradients:** radial gradient of $\langle V_R^2 \rangle$ and vertical gradient of the cross term $\langle V_R V_z \rangle$ (−3 < z < 3 kpc, 1-kpc z bins, √N-weighted linear fit).
7. **Rotation curve:** the terms are combined with the Jeans equation and compared with Jiao et al. (2023).

## Results

<p align="center">
  <img src="images/rotation_curve_jeans_equation.png" width="85%">
</p>

**Top:** circular velocity from this work compared with Jiao et al. (2023), Table 3.
**Bottom:** contribution of each term of the Jeans equation to $V_c^2$.

### Jeans equation terms and circular velocity

| R [kpc] | N stars | Term 1 [km²/s²] | Term 2 [km²/s²] | Term 3 [km²/s²] | Term 4 [km²/s²] | $V_c^2$ [km²/s²] | $V_c$ [km/s] |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 9.5 | 40,478 | 46,488.23 | 6,682.99 | 8,229.75 | −2,255.25 | 61,400.97 | **247.79** |
| 10.5 | 29,103 | 45,760.34 | 4,865.58 | 6,017.25 | −1,595.14 | 56,643.17 | **237.10** |
| 11.5 | 20,152 | 45,797.78 | 4,747.84 | 1,732.80 | −1,596.88 | 52,278.43 | **228.64** |
| 12.5 | 11,411 | 45,439.84 | 4,957.84 | 91.71 | −1,469.34 | 50,489.39 | **224.70** |
| 13.5 | 4,778 | 43,521.90 | 5,963.43 | 73.87 | −1,458.26 | 49,559.20 | **222.62** |
| 14.5 | 2,115 | 41,764.14 | 5,453.73 | 3,177.40 | −740.10 | 50,395.27 | **224.49** |

> $V_c^2$ = term 1 + term 2 + term 3. Term 4 (cross term) is computed but **not included** in the current results.

### Comparison with Jiao et al. (2023)

| R [kpc] | $V_c$ this work [km/s] | $V_c$ Jiao et al. (2023) [km/s] | Difference [km/s] |
|---:|---:|---:|---:|
| 9.5 | 247.79 | 221.75 ± 3.17 | +26.04 |
| 10.5 | 237.10 | 223.32 ± 3.02 | +13.78 |
| 11.5 | 228.64 | 220.72 ± 3.47 | +7.92 |
| 12.5 | 224.70 | 222.92 ± 3.19 | +1.78 |
| 13.5 | 222.62 | 224.16 ± 3.48 | −1.54 |
| 14.5 | 224.49 | 221.60 ± 4.20 | +2.89 |

Beyond 12 kpc the results agree with Jiao et al. (2023) within about 1σ.
In the inner bins (9.5–11.5 kpc) the circular velocity is higher, mainly because
of the large radial-gradient term (term 3).

## Updates in Version 1.1

1. Fixed the Galactocentric frame creation and velocity calculation (`mw_dynamics/kinematics.py`).
2. Removed duplicate stars with the same `APOGEE_ID` but different `LOCATION_ID` (`mw_dynamics/selection.py`).
3. Filled missing Gaia DR3 radial velocities (`mw_dynamics/selection.py`).
4. Replaced point-to-point differentiation with a continuous, function-based approach (notebook, Sections 3.4–3.5).
5. Fixed the square-root calculation of $V_c$ (notebook, Section 4).
6. Accounted for measurement uncertainties (`weighted_dist_error`, `radial_velocity_error`) in the quality cuts (notebook, Section 1.2).

## Roadmap

**Completed:** data download · RGB selection · stellar velocities · radial binning ·
velocity moments · Jeans equation terms · preliminary rotation curve

**In progress:** systematic uncertainty analysis

**Planned:** comparison with more literature rotation curves · multi-component mass
modeling · NFW dark matter halo fit · halo mass estimate · robustness tests

## References

1. Jiao, Y. et al. (2023). A&A, 678, A208.
2. Binney, J. & Tremaine, S. (2008). *Galactic Dynamics*, 2nd ed. Princeton University Press.
3. Jurić, M. et al. (2008). ApJ, 673, 864.
4. Abdurro'uf et al. (2022). *The Seventeenth Data Release of the Sloan Digital Sky Surveys* (APOGEE DR17). ApJS, 259, 35.
5. Gaia Collaboration, Vallenari, A. et al. (2023). *Gaia Data Release 3.* A&A, 674, A1.
