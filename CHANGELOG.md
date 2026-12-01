# Changelog

## v2.0
* Rebuilt as a package: analytical model, finite-element model, sweeps, force table and figure script in separate modules.
* Fixed the v1 `make_figures.py`, which did not parse (duplicated docstring fragments introduced by an automated text replacement).
* Figure files renamed to match the article numbering.
* Parameters updated to measured values (extracellular conductivity 1.2 S/m baseline, range 0.5–2.0; effective membrane capacitance range up to 4.0 µF/cm²); RMS convention throughout.
* Added: Clausius–Mossotti factors of intracellular bodies relative to the cytoplasm; axisymmetric FE model of interphase and dividing cells with frequency sweeps; force/energy table; one-at-a-time sensitivity analysis; pytest suite; requirements file.
* Removed the schematic placeholders for Figures 1 and 6.

## v1.0
* Initial archive (analytical Figures 2–5).
