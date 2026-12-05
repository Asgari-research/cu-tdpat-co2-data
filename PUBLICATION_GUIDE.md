# Cu-TDPAT | Repository publication guide

## Repository names and descriptions

### 1. cu-tdpat-co2-data — manuscript companion (public when approved)
**Description:** Open-format numerical data and reproducible analysis for cooperative CO₂ adsorption at paired copper sites in hydrated Cu-TDPAT, including adsorption, spectroscopy, structural tables and breakthrough.

Intended URL: https://github.com/Asgari-research/cu-tdpat-co2-data

No CIF files. Includes selected crystallographic numeric fields in JSON, source/derived numerical tables, necessary artwork, scripts, documentation and verification records. This is the repository cited in the manuscript and SI.

### 2. cu-tdpat-co2-full — complete research archive
**Description:** Complete Cu-TDPAT crystallographic and numerical research archive, including canonical CIFs, experimental inputs, computational evidence, figure-reproduction workflows and detailed provenance.

Intended URL: https://github.com/Asgari-research/cu-tdpat-co2-full

Contains the complete supplied canonical CIFs, including embedded reflection data where present, plus the previous bare neutron reference. Keep private until coauthors agree on release and redistribution permissions.

## Upload instructions (Windows PowerShell)

1. Download and extract the appropriate ZIP into a dedicated directory. Open PowerShell in the directory containing README.md, reproduce.py and data/. Do not upload the ZIP as a single file; push its extracted contents.
2. Sign in at https://github.com/new. Choose the owner `Asgari-research`, enter the exact repository name and the description above. Create an empty private repository, without initializing with a README, licence or .gitignore. Repeat separately for the full archive. If the intended repository already exists, do not overwrite its history: review and commit the new files in an ordinary clone instead.
3. Validate locally before pushing:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
python verify_inputs.py
python reproduce.py --workers 4 --out runs/full
python code/check_manuscript_values.py --out runs/manuscript_value_checks.csv
python code/render_crystallographic_tables.py --data runs/full/audit_all_crystals --out runs/crystallographic_tables.tex
```

Use `--workers 1` if memory is limited. `runs/` and the virtual environment are ignored by Git. Each run output directory must be new.

4. For the compact repository, run:

```powershell
git init -b main
git add .
git commit -m "Cu-TDPAT manuscript data release"
git remote add origin https://github.com/Asgari-research/cu-tdpat-co2-data.git
git push -u origin main
```

5. For the full repository, open its separate extracted folder and use:

```powershell
git init -b main
git add .
git commit -m "Cu-TDPAT full structural and numerical archive"
git remote add origin https://github.com/Asgari-research/cu-tdpat-co2-full.git
git push -u origin main
```

Authentication is handled by GitHub or Git Credential Manager. Do not commit account credentials or personal access tokens. Each CIF is comfortably below GitHub's ordinary individual-file size limit.

6. Following coauthor approval and any relevant data redistribution permissions, select the appropriate licence. Change the compact repository visibility to public when required by the journal (or supply an authorized reviewer-access mechanism during review). Verify that the URL cited in the article resolves. Create a tagged release `v1.0.0` and use GitHub's Releases interface to record the exact archived version. If using a DOI archival service, record its DOI in the data availability statement once assigned; do not invent a DOI. The manuscript currently names the intended compact repository; neither remote has been created as part of this file preparation.

## Overleaf

Upload the Overleaf ZIP via New Project → Upload Project. Select `main.tex` and pdfLaTeX, then compile; select `si.tex` separately for the SI. The sources share authors, bibliography and figures. The SI tables were regenerated from the latest structural release and cross-checked against both repository workflows. The local environment uses supplied bibliography output files; BibTeX sources are included for normal Overleaf compilation.

## Release notes

The three newest author-provided CIFs replace the older exports corresponding to CCDC 2307535 (313 K), 2307537 (laboratory L3), and 2307538 (hydrated crystal). They are included verbatim in the full archive. The CCDC replacement process is external and its completion has not been independently confirmed. The remaining supplied accession files are retained once; the prior neutron bare reference is also retained. The scientific data, source scopes, and known limits of reconstruction are described in the repositories; no unsupported measurements or new simulations have been introduced.
