# Seven-jet thermal mixing | OpenFOAM 12

The model computes the influence of seven circular jets and the surrounding fluid on seven virtual probes. All examples use synthetic inputs. This revision tests inverse reconstruction on synthetic data only. The actual velocity range remains unset.

[Illustrative velocity study](docs/velocity-study.md) · [Verification results](docs/verification.md) · [Evidence and unresolved inputs](docs/evidence.md) · [Synthetic inputs](config/synthetic.json)

## Reproduce a case

Use the [Foundation OpenFOAM 12 package](https://openfoam.org/download/12-ubuntu/) on Ubuntu with Python 3. In a fresh checkout run the following from the repository root.

```bash
source /opt/openfoam12/etc/bashrc
set -eo pipefail
python3 scripts/preflight.py
mkdir -p diagnostics
python3 scripts/build_kays.py
python3 scripts/variant.py linear-coarse
(cd verifyCase && blockMesh && checkMesh) | tee diagnostics/mesh.log
grep -q 'Mesh OK' diagnostics/mesh.log
(cd verifyCase && foamRun) > diagnostics/solve.log 2>&1
python3 scripts/assess.py verifyCase diagnostics
```

The generator refuses to overwrite an existing case. Preserve the previous verifyCase and diagnostics folders before running another variant. The GitHub Actions workflows save logs, probe histories and manifests as temporary artifacts for seven days. The summary data in docs are versioned.

| Workflow | Options | Purpose |
|---|---|---|
| Synthetic seven-jet verification | baseline, advection, all | The baseline suite runs stock, coarse, medium, fine, extent and unequal. Advection repeats three grids with linear upwind thermal transport. Pushes on matching paths run the advection suite. |
| Synthetic guide sensitivity | open, sleeve, well | Run matched grids with no obstruction, a sleeve, then a sleeve plus well. For local use replace the variant command by `python3 guided/setup_case.py well` or the desired case. |
| OpenFOAM installation and geometry checks | legacy | The earlier Cartesian mesh and separate tutorial test the installation. The old geometry.json file is independent of the new model. |

## Geometry and boundary conditions

* The inlet planes lie at −L, circular lips at zero and the upper plane at H. Six neighbouring centres lie at pitch P, starting on +x and progressing anticlockwise. The seven inlets have matching cross-sections. Buffer tiles extend the surrounding fluid without adding jets. The hexagonal tiles are a meshing device and do not specify the dimensions of an actual wrapper.
* D, P, H, L and z_probe use metres. U gives the seven inlet speeds in m/s. Each pair in probe_offsets gives a local x,y displacement in metres, applied to all seven axes. Keep the first offset at [0,0] when comparing the supplied results. The generator uses uniform axial inlet profiles and allows them to develop inside the passages. The k–ω SST model uses wall functions, an inlet turbulence intensity I and length scale l. Turbulent kinetic energy is 1.5(UI)² and ω = √k/(0.09^0.25 l). Ambient turbulence values use mean inlet speed.
* On the upper and lateral boundaries totalPressure and pressureInletOutletVelocity allow ambient entrainment and outflow. Stationary walls are impermeable and adiabatic. The lower surface is flat. The forced-convection model neglects buoyancy, temperature-dependent properties, conjugate heat transfer and sensor lag.
* The optional guide geometry is a concentric, finite-length annulus above each outlet. The idealised well is a closed-ended cylinder from its tip to the top boundary. The probe is in the fluid below the tip. All seven sites use identical hardware in these geometry tests. The reference has matching radial and axial subdivisions. The mesh is different from the baseline coarse mesh, so compare guide variants only with their own open reference. Edit the synthetic dimensions in guided/setup_case.py. The mesher assumes well OD < bore diameter < sleeve ID < sleeve OD < pitch and probe elevation below the well tip.

## Heat transport and outputs

The stock option uses thermal diffusivity alpha + nut/Prt. The Kays option uses alpha + nut²/(0.8 nut + 0.7 alpha), using the [Argonne report, equation 3](https://publications.anl.gov/anlpubs/2022/08/176974.pdf#page=10). The stock Prt setting is ignored in Kays mode. The build script generates a separately named function object locally from installed OpenFOAM v12 sources, retaining the GPL notices. It leaves the original installation untouched. Use the stock variant to run without this build.

For each fixed velocity solution, seven independent tags identify the jets. Tag 7 identifies ambient fluid entering at the open boundaries. The first eight tag values at each probe form one row of the thermal influence matrix. Tag 8 carries a separate non-uniform inlet pattern. Comparing it with the weighted sum tests linear superposition under the same field and discretisation. The probe table is ordered by offset, then jet index, using cell-point interpolation. The SIMPLE counter represents iterations.

At the central probe, sum tags 1–6 to obtain the neighbouring contribution. The complement of tag 0 also includes the ambient term. For a forward temperature prediction, multiply all eight weights by the corresponding source temperatures and sum. Seven probe readings alone cannot determine seven independent outlet temperatures and an unknown ambient temperature. An inverse solution would require a measured or otherwise constrained ambient contribution, matrix conditioning checks and noise propagation.

## Numerical limits

The provisional numerical checks require relative net flux imbalance below 1e−4, probe row-sum and superposition errors below 1e−3, and sampled tags within [−0.01, 1.01]. The steady screen separately requires drift below 1e−4 over 20 iterations and the last reported initial residual for each field below 1e−4. Failure of the steady screen produces a warning. Check summary.json as well as workflow status. A passing test does not demonstrate mesh independence, field-wide boundedness or physical validation.

The baseline uses first-order momentum and thermal upwinding. The linear variants change only thermal advection. They can produce local overshoots. Check refinement of the momentum discretisation separately before making any physical inference.

## Reproduce the numerical audit

The seven-by-eight matrices and scalar diagnostics are archived in [synthetic-results.json](docs/synthetic-results.json). The summaries preserve the reported numbers with no row renormalisation. Use Python 3 and NumPy for the reconstruction checks.

```bash
python3 analysis/compare.py
python3 analysis/reconstruction.py
python3 analysis/assemble.py  # regenerate the Markdown tables
```

To rebuild the collection, unpack each of the workflow artifacts into its own named directory below a common folder, then run `python3 analysis/archive.py FOLDER > collected.json`. Files from all three suites are required by default. The archive script accepts `--partial` to produce a subset.

The reconstruction test enumerates all binary combinations of seven jet temperatures and an ambient temperature. It uses two different forward maps and assumes the ambient value is known. The reported cross-model disagreement excludes actual measurement error and thermal response delays.
