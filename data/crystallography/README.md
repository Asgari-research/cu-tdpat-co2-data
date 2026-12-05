# Crystallographic dataset

Compact paper companion: no CIF or reflection files. The necessary structural fields, fractional coordinates, occupancies, symmetry and neutron profile are stored as open JSON records; the numerical analysis is independently replayable without retrieving any CIF.

| Model | CCDC accession | Temperature as recorded |
|---|---|---|
| Activated | 1950131 | 293(2) K |
| Synchrotron 50 Torr | 2307535 | 313(2) K |
| Synchrotron L1 | 2307536 | 293(2) K |
| Synchrotron L2 | 2307534 | 293(2) K |
| Laboratory L1 | 2307540 | 150(2) K |
| Laboratory L2 | 2307539 | 150(2) K |
| Laboratory L3 | 2307537 | 150(2) K |
| Hydrated crystal | 2307538 | 102(2) K |
| Neutron bare | original supplied reference | unreported |
| Neutron loaded | 2307533 | 10 K |
| Additional activated references | 1950132, 1950135 | 293(2) K (literal fields) |

The three author-supplied revisions are the models used in this release. No superseded versions are included. The two additional activated models are references, not additional CO₂ adsorption experiments. The selected humid CIF omits the accession tag; its 2307538 correspondence follows the supplied archive and experimental identity.

`derived/all_atomic_sites.csv` records literal coordinate, displacement and occupancy strings with uncertainties; `multiplicity` is the number of unique periodic symmetry positions and `atoms_per_cell` is multiplicity × fraction. `cell_populations.csv` gives CO₂ per cell, per Cu and dry mass (mmol/g), and water-assigned oxygen equivalents. `refinement_metadata.csv` contains the literal refinement fields. `humid_contacts.csv` gives central distances calculated from rounded coordinates, while the SI retains literal bond-list distances and reported e.s.u.s. `neutron_profile.csv` contains observed, calculated, background and weights versus 2θ; non-positive weights are excluded from residuals.

Run `python code/audit_all_crystals.py --out runs/crystals` and `python code/render_crystallographic_tables.py --data runs/crystals --out runs/crystallographic_tables.tex`. The compact model JSON records are a lossless selection of the numerical fields needed by the calculation (including uncertainty strings and the powder profile). They are not full structure files for re-refinement. The logical CIF names in scripts/CSV source columns identify the original model even in the CIF-free edition.
