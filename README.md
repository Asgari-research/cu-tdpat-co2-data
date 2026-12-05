# Cooperative copper sites for CO₂ adsorption in a hydrated metal–organic framework

**Authors (manuscript order):** Mehrdad Asgari, Hassan Abedini, Manuel Ceballos Guzman, Himan Dev Singh, Ilia Kochetygov, Timo Felder, Craig M. Brown, Bess Vlaisavljevich, and Wendy Lee Queen.

**Affiliations (in order of first appearance):** (a) Laboratory for Functional Inorganic Materials (LFIM), Institute of Chemical Sciences and Engineering (ISIC), École Polytechnique Fédérale de Lausanne (EPFL), Lausanne 1015, Switzerland; (b) Department of Chemical Engineering and Biotechnology, University of Cambridge, Philippa Fawcett Drive, Cambridge CB3 0AS, UK; (c) Lucy Cavendish College, University of Cambridge, UK; (d) Department of Chemical Engineering, University of Science and Technology of Mazandaran, Behshahr 48518-78195, Iran; (e) Nanochemistry Department, Max Planck Institute for Solid State Research, Heisenbergstr. 1, 70569 Stuttgart, Germany; (f) Paul Scherrer Institut (PSI), Villigen CH-5232, Switzerland; (g) Department of Chemical and Biomolecular Engineering, University of Delaware, Newark, DE, 19716, USA; (h) NIST Center for Neutron Research, National Institute for Standards and Technology, Gaithersburg, MD, 20899, USA; (i) Department of Chemistry, University of South Dakota, Vermillion, South Dakota 57069, United States.

**Author–affiliation mapping:** Mehrdad Asgari (a, b, c); Hassan Abedini (a, d); Manuel Ceballos Guzman (e); Himan Dev Singh (a); Ilia Kochetygov (a, f); Timo Felder (a); Craig M. Brown (g, h); Bess Vlaisavljevich (i); Wendy Lee Queen (a). Wendy Lee Queen is the corresponding author.

## cu-tdpat-co2-data

Compact paper companion: no CIF or reflection files. The necessary structural fields, fractional coordinates, occupancies, symmetry and neutron profile are stored as open JSON records; the numerical analysis is independently replayable without retrieving any CIF.

This is the accompanying data and analysis package for the research article. The manuscript cites `cu-tdpat-co2-data`; the full archive is for detailed structural inspection. Both use identical scientific inputs where applicable and reproduce the same numerical results.

### Quick start

Python 3.11+ is recommended. Create a fresh environment from the repository root.

```bash
python -m venv .venv
# Windows PowerShell: .venv\Scripts\Activate.ps1
# macOS/Linux: source .venv/bin/activate
python -m pip install -r requirements.txt
python verify_inputs.py
python reproduce.py --workers 4 --out runs/full
python code/check_manuscript_values.py --out runs/manuscript_values.csv
python code/render_crystallographic_tables.py --data runs/full/audit_all_crystals --out runs/crystallographic_tables.tex
```

Use `--workers 1` for lower memory use. Output directories for `reproduce.py` must be new; all inputs are read-only. `requirements-tested.txt` records the exact versions used in the recorded execution; install it in a compatible Python environment to reproduce plotting more closely. Font and renderer differences may change pixels, but numerical comparisons use explicit tolerances.

### How to navigate

| Figure / SI | Inputs | Analysis / output |
|---|---|---|
| 1 | Structural models, original molecular artwork | `check_crystal_geometry.py`, `audit_all_crystals.py`; Cu pair distances; supplied topology illustration |
| 2 | Original volumetric exports, temperature-specific fitted coefficients, comparison literature | `rebuild_figure2.py`, `audit_original_fit.py`, `plot_adsorption_fits.py`; isotherms, heat, site contributions, benchmark and SI fittings |
| 3 | Structural records, Manuel's occupancy worksheet export and linked-site confirmations | `rebuild_occupancies.py`; means, positional SDs, comparison with atom fractions, Figure 3f and composite |
| 4 | Dry numerical spectra and fit settings | `update_figure4_panel.py`; Gaussian bands, relative heights, bootstrap SDs, composite |
| 5 | Humid structure, source graph previews and digitization metadata | `audit_humid_cif.py`, `reconstruct_humid_spectra.py`, `annotate_figure5.py`; contacts and reconstructed spectral curves |
| 6 | Recorded full-resolution CO₂/N₂ channels and calibration | `rebuild_figure6.py`, `update_figure6_integral.py`; normalized signals, threshold times and retention metrics |
| SI | Atomic-site tables, neutron profile, reported computational tables, experimental characterization artwork | `audit_all_crystals.py`, `render_crystallographic_tables.py`, `plot_adsorption_fits.py`; populations, tables, Rietveld profile and adsorption fittings |

Each `data/figure_0X/README.md` explains its source, units and processing. `figures/` holds the non-regenerable article and SI artwork. Figures 3–6 are assembled during reproduction and saved to `runs/full/publication_figures/`; their expected pixel hashes are retained in `provenance/composite_hashes.json`. Figures 1–2 are supplied as canonical artwork. The SI adsorption-fit plots and neutron profile are produced by the corresponding numerical workflows. Use `python reproduce.py --figure 2 --out runs/figure2` (or 1–6) to run a focused workflow. `redraw_final_tables.py` produces separate numerical redraws and crops of the supplied reference composites. The regenerated complete composites are saved by the main runner. `provenance/` records source digests, literature evidence, numerical comparisons, tested software and the structural release. `manifest.csv` verifies the exact distributed bytes. See `DATA_GUIDE.md` for detailed data-to-panel mapping.

### Scope

The numerical analysis is regenerated, not a new refinement or DFT calculation. Original molecular scenes and legacy SI characterization illustrations are provided as artwork. Dry DRIFTS uses supplied numerical plotting data; humid DRIFTS intensities are reconstructed from graph previews, not native instrument arrays. Original DFT outputs are unavailable; the June 2023 report is the primary source for tabulated computational results. Figure 6 is the 80% RH partially hydrated run after 2 h He conditioning; the separate fully saturated experiment is reported qualitatively.

The original CCDC files for the three replacement models are superseded by the author-supplied revised versions in this package; formal replacement confirmation is external to this archive. See `provenance/release_notes.md`.

### Citation and redistribution

Cite the accompanying research article and its original literature sources. The data repository is prepared for publication by the authors; confirm redistribution permissions and select an appropriate licence before making it public. No open licence is asserted on behalf of the coauthors.
