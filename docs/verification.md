# Synthetic verification report

**Keep the actual-data sweep on hold.** The seven-jet equations run and the thermal weights reproduce a separate forward solve. A stable iterative solution still shows appreciable sensitivity to discretisation. The values below apply only to the synthetic configurations.

## Test provenance

| Set | GitHub Actions | Source version |
|---|---|---|
| First-order baseline, domain, asymmetric inlet and closure checks | [Run 52680316951](https://github.com/Anindya001/Sodium-Jet-Mixing-CFD/actions/runs/52680316951) | [52725cf](https://github.com/Anindya001/Sodium-Jet-Mixing-CFD/tree/52725cfe1f412c485bce747c8769d74cd487fc6f) |
| Linear-upwind scalar transport | [Run 52702274195](https://github.com/Anindya001/Sodium-Jet-Mixing-CFD/actions/runs/52702274195) | [202c3b6](https://github.com/Anindya001/Sodium-Jet-Mixing-CFD/tree/202c3b67d8f090be8c64a4e1948eadeb43b84dac) |
| Matched guide tests | [Run 52702495837](https://github.com/Anindya001/Sodium-Jet-Mixing-CFD/actions/runs/52702495837) | [a8e8819](https://github.com/Anindya001/Sodium-Jet-Mixing-CFD/tree/a8e881988abf5b9c6aea7b9c5f60b80f65a455fb) |

The central fluid probe lies on the axis at z/D = 2.3. The synthetic baseline has P/D = 2, Re = 10,000 and Pr = 0.02. Each grid has a common nominal bulk velocity. Representing circular openings using polygonal faces leaves a nominal area deficit of 2.02%, 1.14% and 0.51% respectively on the three grids. As the inlet speed is prescribed, the flow also changes slightly between grids. These changes preclude a formal grid convergence claim.

Stock uses a constant turbulent Prandtl number of one. The other cases use the Kays correlation. The extent case increases both plenum height and lateral extent. The unequal case varies inlet speeds by jet. Linear cases change the thermal advection scheme only. All use first-order upwind treatment of momentum. Open, sleeve and well share a separate mesh topology. The well case includes both a sleeve and a cylindrical obstruction.

## Central probe and numerical checks

<!-- TABLES START -->

| Case | Cells | Self (%) | Six neighbours (%) | Ambient (%) | Flux imbalance | Steady screen |
|---|---:|---:|---:|---:|---:|---|
| stock | 38,016 | 97.50069 | 0.53143 | 1.96788 | 6.92e-11 | Pass |
| coarse | 38,016 | 98.43168 | 0.27443 | 1.29389 | 6.92e-11 | Pass |
| medium | 88,656 | 98.86914 | 0.17044 | 0.96042 | 3.52e-08 | Pass |
| fine | 304,128 | 99.23225 | 0.11544 | 0.65231 | 1.15e-08 | Pass |
| extent | 64,728 | 98.43296 | 0.27091 | 1.29614 | 2.48e-09 | Pass |
| unequal | 38,016 | 97.43638 | 0.45603 | 2.10758 | 2.13e-10 | Pass |
| linear-coarse | 38,016 | 99.07353 | 0.09437 | 0.83210 | 6.92e-11 | Pass |
| linear-medium | 88,656 | 99.30712 | 0.06465 | 0.62824 | 3.52e-08 | Pass |
| linear-fine | 304,128 | 99.49878 | 0.05914 | 0.44208 | 1.15e-08 | Pass |
| open | 55,152 | 98.51820 | 0.20394 | 1.27786 | 4.48e-11 | Pass |
| sleeve | 53,514 | 98.64597 | 0.33567 | 1.01837 | 5.85e-09 | Pass |
| well | 49,104 | 98.92263 | 0.31646 | 0.76090 | 4.56e-09 | Pass |

Changes in the central probe’s six-neighbour share are given in percentage points and relative to the first case in each pair.

- coarse to medium changes the share by -0.10399 percentage points (-37.89%).
- medium to fine changes the share by -0.05499 percentage points (-32.27%).
- linear-coarse to linear-medium changes the share by -0.02972 percentage points (-31.50%).
- linear-medium to linear-fine changes the share by -0.00550 percentage points (-8.51%).
- fine to linear-fine changes the share by -0.05630 percentage points (-48.77%).
- coarse to extent changes the share by -0.00352 percentage points (-1.28%).
- coarse to stock changes the share by +0.25701 percentage points (+93.65%).
- open to sleeve changes the share by +0.13173 percentage points (+64.59%).
- sleeve to well changes the share by -0.01921 percentage points (-5.72%).

Maximum errors across the cases listed above

- relative_flux_imbalance = 3.52e-08
- max_probe_closure_error = 2.74e-10
- max_probe_holdout_error = 1.05e-10
- last20_probe_drift = 5.41e-08

## Synthetic inverse sensitivity

The last column is the largest change in any reconstructed jet temperature for a unit error in the assumed ambient temperature, with the probe readings held fixed. The condition number applies to the seven jet columns alone.

| Case | 2-norm condition number | Maximum ambient sensitivity (K/K) |
|---|---:|---:|
| coarse | 1.02062 | 0.036766 |
| extent | 1.02013 | 0.036249 |
| fine | 1.00459 | 0.012321 |
| linear-coarse | 1.00389 | 0.013256 |
| linear-fine | 1.00134 | 0.006360 |
| linear-medium | 1.00266 | 0.009640 |
| medium | 1.01200 | 0.023521 |
| open | 1.02265 | 0.037981 |
| sleeve | 1.00186 | 0.014813 |
| stock | 1.02477 | 0.050701 |
| unequal | 1.01335 | 0.039757 |
| well | 1.00167 | 0.011784 |

The following test uses the second map to generate seven readings, then the first map to reconstruct the jet temperatures with a known ambient temperature. It enumerates the 256 corners of the unit cube of source temperatures and independently checks the analytical maximum. The result is the largest discrepancy over all seven reconstructed jets expressed as a percentage of the unit source span. It quantifies disagreement between numerical maps only.

| Inverse map | Forward map | Maximum discrepancy (% of span) |
|---|---|---:|
| coarse | medium | 1.2993 |
| medium | fine | 1.1076 |
| linear-coarse | linear-medium | 0.3589 |
| linear-medium | linear-fine | 0.3259 |
| fine | linear-fine | 0.5939 |
| coarse | stock | 1.3358 |
| coarse | extent | 0.0502 |
| open | sleeve | 2.2830 |
| sleeve | well | 0.3006 |

<!-- TABLES END -->

## Interpretation

On the 304,128-cell grid, switching thermal transport from first-order upwind to linear upwind reduces the six-neighbour fraction by 0.05630 percentage points, or 48.77% relative to first-order upwind. The last two linear-upwind grids differ by 0.00550 percentage points. Retain linear upwind as a candidate for further checks, with first-order upwind as a numerical diffusion comparison.

In the linear-upwind fine case, the total external contribution at the centre is 0.50122%. Only 0.05914% comes from neighbouring jets. The remaining 0.44208% comes from the ambient fluid. The distinction matters when fitting a mixing matrix to thermocouple readings.

* Row closure and the independent composite field test consistency of the numerical map. No experimental measurements enter either test. No coefficient has been clipped, rescaled or fitted to a target dilution.
* In this open-domain model, the self contribution plus the neighbouring contribution excludes the ambient term. Using one minus the self contribution as a neighbour estimate can therefore give a large relative error. The ambient fraction itself is model-dependent.
* The large difference between the two turbulent heat closures persists even with identical velocity fields on the coarse grid. Selection requires comparison against independent data. Greater agreement between successive mesh levels by itself cannot justify a closure.
* Compare the size of each change in the mixing row with a temperature-error budget. For fixed source temperatures and rows that sum to unity, the absolute prediction difference is bounded by half the source temperature range times the L1 distance between the rows. This is a bound on the difference between two models only. It does not bound error against a true temperature.

## Required checks before physical interpretation

1. Assess momentum discretisation, wall treatment, radial mesh distribution and inlet turbulence independently. Repeat refinement with matching inlet fluxes and examine full profile shapes, including off-axis points.
2. Reproduce the sodium triple-jet experiment under its own boundary conditions and compare the measured mean-temperature profiles and uncertainties. An unsteady model is required for fluctuation spectra.
3. Resolve the applicable outlet and guide dimensions, the sensing positions and boundary inflows. Test the importance of buoyancy. If it feeds back on the flow, the weights depend on the thermal operating point.
4. Check identifiability of the ambient and jet contributions, noise amplification and predictive error on separate cases before using a ROM for temperature reconstruction.

The archived [summaries](synthetic-results.json) come from diagnostics/summary.json in the workflow artifacts. Run `python3 analysis/compare.py` to reproduce the table. Each workflow artifact also contains the full probe matrix during its retention period.
