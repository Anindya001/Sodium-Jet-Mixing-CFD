# Illustrative liquid-sodium velocity study

This is an actual OpenFOAM computation on a simplified, assumed laboratory fixture. It is not an installed-reactor model, and its outputs must not be used as operational temperature corrections. The geometry is a seven-jet array with open lateral and upper boundaries. The assumed bore is 30 mm, pitch 60 mm and probe elevation 75 mm, with a 450 °C reference temperature. These are the selected **illustrative** inputs.

## Method

* The positive-speed set uses equal velocities of 0.25, 0.5, 1, 2, 3, 4, 5, 6 and 7 m/s, flat inlet profiles, impermeable adiabatic walls and open pressure boundaries. The upstream bore develops the velocity profile before the outlet.
* RNG k–epsilon and the Kays eddy-diffusivity correlation are the principal thermal-tracer model. The initial turbulence intensity is 5% and the length scale is 0.07 bore diameters. SST is a comparison at 3 m/s. The 3 and 7 m/s cases have an additional medium-grid check. Both advection terms use linear upwind.
* Constant liquid properties are evaluated from Argonne [SAS4A/SASSYS-1 section 12.13](https://sas-doc.nse.anl.gov/5.7.2/Part04/Ch12/12.13.html), equations 5, 7, 11 and 12.
* The stationary reference imposes zero velocity, laminar transport and fixed thermal-source and ambient reservoir values. Its result is conductive thermal influence, not a jet mixing measurement. Natural convection is excluded throughout. The lowest forced velocities may also be affected by buoyancy in a physical experiment.
* There are eight independent source fields and a ninth composite field for a superposition check. All seven probe rows, source flow rates, row closure, scalar bounds and residual screens are archived. The two sampled planes and the volumetric fields are retained in each Actions job artifact.

The supplied paper, [Maity et al. (2011)](https://doi.org/10.1016/j.nucengdes.2011.09.023), motivates the RANS comparison and inlet turbulence assumptions. It validates a different configuration against a quarter-scale water experiment; no validation of the present geometry or the sodium calculation is implied. Guide hardware, lateral imposed crossflow, buoyancy, sensor response and physical geometry tolerances remain outside this study.

## Reported quantities

At probe i, the self coefficient is the coefficient corresponding to jet i. The neighbour coefficient is the sum over the six other jet fields, ambient is tag 7 and total external influence is the sum of neighbour and ambient. Raw coefficients are retained without clipping or normalisation. The stationary conduction case is labelled separately.

To reproduce, dispatch the **Illustrative liquid-sodium velocity study** workflow, or invoke sweep/setup.py in the repository root with a valid speed, model and mesh. Each case requires a fresh case folder. The previous synthetic study is unaffected.
