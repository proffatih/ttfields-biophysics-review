# Biophysics of Tumour Treating Fields — reproducibility archive (v2.0)

Code and computed results for the review *"The biophysics of Tumour Treating
Fields: capacitive coupling, dielectric dispersion and the intracellular
electric field"* (Yılmaz and Gül). The manuscript itself is not distributed
here; it will be linked from the journal DOI on publication.

Every computed figure and table of the article is produced by this code from
the analytical and finite-element models described in the text, with
parameters taken from published measurements (Table 2 of the article). No
experimental or patient data are used.

## Layout
| Path | Content |
|---|---|
| `code/ttf_model.py` | Analytical single-shell model: complex permittivity, effective permittivity, Clausius–Mossotti factors (whole cell vs medium; organelles vs cytoplasm), intracellular field, Schwan transmembrane potential, DEP force. All baseline parameters and ranges in `PARAMS` / `INTRA`. |
| `code/fem_cell.py` | Axisymmetric quasi-static finite-element model (gmsh + scikit-fem, P2 elements) of a shelled interphase or dividing (Cassini-oval) cell in a uniform field; thin-layer membrane preserving C<sub>m</sub>; validation against the analytical shelled sphere. |
| `code/run_fem_sweeps.py` | Frequency sweeps (10 kHz–20 MHz) of the furrow field-intensity gradient for all cases (radius, C<sub>m</sub>, neck ratio, conductivities, U87-MG parameters). |
| `code/force_table.py` | Force and energy magnitudes at the furrow (Table 3). |
| `code/make_figures.py` | Figures 2–8 of the article and `results/numbers.json`. |
| `code/tests/` | pytest suite (analytical limits, sign of the whole-cell CM factor, f<sub>β</sub> values, FE vs analytical sphere). |
| `code/results/` | Computed FE sweeps (`case_*.json`), field maps (`maps_*.npz`), force table and numbers. |
| `figures/` | Figures, named by article figure number (`fig2_…` … `fig8_…`). Figure 1 is a schematic and is not generated here. |

## Conventions
* Complex permittivity ε* = ε0ε′ − jσ/ω.
* **All field amplitudes are RMS.** With RMS fields the time-averaged DEP force is
  ⟨F⟩ = 2πε0ε<sub>s</sub>R³Re[K]∇|E<sub>rms</sub>|² (with peak amplitudes the prefactor is πε0ε<sub>s</sub>R³), and the power density is σE<sub>rms</sub>².
  The induced transmembrane potential is reported as a peak value.

## Reproduce
```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt
cd code
python -m pytest -q tests          # ~5 s
python run_fem_sweeps.py           # FE sweeps; skips cases already in results/ (~3 min per case)
python force_table.py              # Table 3
python make_figures.py             # Figures 2-8 -> ../figures/
```
The FE results are included, so `make_figures.py` and `force_table.py` run
without repeating the sweeps. Delete `code/results/case_<name>.json` to
recompute a case.

## Validation
For a spherical cell the FE intracellular field agrees with the exact
shelled-sphere solution to within 0.6 % from 10 kHz to 10 MHz (thin-layer
membrane of 50 nm; error O(d/R)); see `fem_cell.validate_sphere` and the tests.

## License
MIT (see `LICENSE`).
