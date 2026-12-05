# Data guide: Cu-TDPAT research article

## Reproduction principles

Original measured signals, author-supplied plotting data, derived numerical tables, literature values and designed molecular artwork have different provenance. Each is identified in the figure-specific README and source register. Reproduction means recalculating scientific quantities from the available underlying inputs and reproducing numerical plots; it does not mean reconstructing proprietary experiment acquisition, crystallographic refinement or electronic-structure calculations from unavailable inputs. Output files are written separately from immutable inputs.

## Panel-level map

| Panel | Source | Operation / output |
|---|---|---|
| 1a–c | Activated and low-loading coordinate models; canonical figure 1 | Original framework/topology drawings; expand crystallographic symmetry for the structural context. |
| 1d–e | Laboratory L1 coordinate model, CCDC 2307540 | Minimum-image Cu···Cu separations 6.547(1), 6.903(1) Å; central values computed independently; reported uncertainties retained. |
| 1f | Coordinate model, original structural scene | Linker and isolated-site illustration; supplied view. |
| 2a | `data/figure_02/raw/CO2_278K.csv` through `CO2_308K.csv`, fitted coefficients | Parse adsorption branch, pressure kPa→bar and mol/g→mmol/g. Evaluate common TSL with temperature-dependent affinity. Experimental points and curves in `isotherms/`. |
| 2b | Temperature-specific TSL coefficients and archived isostere table | Solve for pressure at each loading, regress ln p against 1/T; heat = −R × slope, kJ/mol. Replay 10,000 points. |
| 2c | `site_schematic/panel_c_schematic_spec.csv` | Site schematic; chemical illustration, not measurement. |
| 2d | `raw/thermodynamic_parameters_source.csv` | Component capacity, magnitude of adsorption enthalpy and entropy-like coefficient under stated Pa pressure convention. |
| 2e | `literature_comparison/` and `literature_sources/` | Compare selected conventional Cu sites, specifying coverage; see `provenance/literature_verification.csv` for independently accessed sources. |
| 2f | Common TSL parameters at 298 K | Calculate each contribution and sum at a shared pressure. |
| 3a–e | L1–L3 structures and `structural_panels.png` | Original scenes show progressive guest occupation; atom tables and Cu–guest distances independently calculated. |
| 3f | `site_occupancies.csv`, `individual_position_occupancies.csv`, `occupancy_metadata.json` | Chemical-class arithmetic means and sample SD across distinct positions, not refinement e.s.u.; linked pairs retain their shared refined fraction. |
| 4a | `co_dosing.csv` | Plot CO spectra vs wavenumber (cm⁻¹) at nominal pressures. |
| 4b | `co2_dosing.csv` | Plot dry CO₂ spectra; use manuscript pressure labels. |
| 4c | `co2_evacuation.csv` | Plot evacuation spectra at manuscript times; original source-label mapping is retained in metadata. |
| 4d | 4c spectral data, Gaussian fitting and bootstrap functions | Normalize fitted band height by initial height; estimate SD and apply documented monotonic projection. Not crystallographic occupancy. |
| 5a–c | Revised humid structure and original artwork | Symmetry-expanded guest contacts, occupancy, water-associated oxygen equivalents; annotate literal refinement values and reported e.s.u.s. |
| 5d | `air_dosing_source_preview.png`, digitization script | Trace plotted air-dose spectral curves and calibrate wavenumber; total air pressure in Torr. |
| 5e | `co2_after_hydration_source_preview.png`, digitization script | Trace plotted curves after deliberate hydration; published legend determines plotted subset. |
| 5f | Structural/IR evidence and supplied schematic | Conceptual representation of contrasting guest configurations, not an independent equilibrium measurement. |
| 6a–b | `raw/dry_breakthrough.csv`, `raw/humid_breakthrough.csv`, `calibration.json` | Centred 21-point rolling mean, recorded baseline/plateau affine normalization, selected time origin and second humid front; plot signals. |
| 6c | Normalized CO₂ traces | Linear interpolation for first 1% and 50% threshold crossings. |
| 6d | Normalized CO₂ and N₂ traces | CO₂ threshold crossing minus N₂ crossing at specified fraction. |
| 6e | Normalized CO₂ trace | 100 × (1 − normalized outlet response) at fixed elapsed times. |
| 6f | Derived thresholds, sharpness and contrast | Humid/dry × 100; sharpness 0.8/(t90−t10); common-window positive N₂−CO₂ contrast integrated 0–110 min by trapezoidal rule. |

## Supporting Information

- Characterization: the supplied N₂ isotherm, PXRD at 100/500 K, diffraction image and TGA are preserved as original artwork (`figures/supporting/si1.png` through `si5.png`). Native numerical records for these legacy figures are not supplied; the reported BET area is retained from the experimental narrative, not independently refitted.
- Isotherm fittings: `plot_adsorption_fits.py` generates both SI fitting plots. Temperature-specific coefficients at 278, 288 and 298 K are used for the isostere replay, whereas the common temperature-dependent model also predicts 308 K. The original MATLAB scripts are retained in `provenance/thermodynamic_fit/` for methodological context.
- Crystallography: `audit_all_crystals.py` produces atom, metadata, population and neutron-profile tables, and `render_crystallographic_tables.py` generates the LaTeX SI tables from those outputs. Count CO₂ using guest-carbon multiplicities times fractions; independently subtract 432 framework carbons. Count humid water equivalents using assigned oxygen positions and check the oxygen balance. Normalize by 48 Cu per cell or 16 × 803.055 g/mol dry formula mass. The refined oxygen-only populations are water equivalents rather than resolved H₂O molecules. The small laboratory L2 oxygen residual is consistent with the precision of reported site fractions.
- Neutron powder profile: recorded measured/calculated intensities, background and weights are retained; calculate Rp and Rwp over points with positive weight. The 10 K loaded structure is CCDC 2307533, refined with GSAS-II. The structural model is not rerun.
- Computational chemistry: energies and geometries are extracted from the June 2023 computational report. Tables 2–4 describe periodic calculations, Table 6 dry-cluster enthalpies, Table 7 functional comparison, Tables 8–9 hydrated-cluster energies/enthalpies. The full report text, selected numerical values and figures are supplied; no unsupported input/output simulation files are fabricated.
- Breakthrough methodology: 184 mg dry sample, 180 mg humid run (acquisition identifier), 108 µm glass beads, 313 K, 2 mL/min, dry or 80% RH humid He for 2 h then N₂/CO₂ 85:15, dry or humidified to 80% RH. The reported fully saturated control is qualitative and distinct from Figure 6. The precise humid bead mass, pressure and flow basis are not supplied.

## Verification and interpretation

`verify_inputs.py` checks exact SHA-256 input hashes. `reproduce.py` runs the standard analysis and compares the regenerated tables; the four assembled composites have matching pixels in the tested environment. `check_manuscript_values.py` verifies 55 selected quantities. `provenance/` contains the run status, table comparisons, isostere accuracy, tested package versions and the structural and literature source registers. These checks establish fidelity to the supplied records; neither an independent experimental repeat nor a new electronic-structure calculation is claimed. The three revised CIFs supersede earlier versions and are linked to CCDC accession numbers; external acceptance of the replacement is not independently established.

## Compact edition storage

Figures 3–6 are regenerated from the source artwork and numerical inputs; the expected decoded RGB hashes are recorded in `provenance/composite_hashes.json`, rather than distributing duplicate generated images. Figures 1 and 2 remain original supplied composites. Generated SI fitting and neutron-profile PDFs are likewise omitted.
