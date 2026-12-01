"""Run with:  python -m pytest -q tests   (from the code/ directory)."""
import os
import sys
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
import ttf_model as m  # noqa: E402


def test_cm_limits():
    p = m.base()
    # low-frequency whole-cell CM factor of an insulating shell -> -1/2
    assert abs(m.cell_K(2 * np.pi * 10.0, p).real + 0.5) < 1e-3
    # high-frequency limit set by conductivities (cytoplasm < medium -> negative)
    K_hf = m.cell_K(2 * np.pi * 1e7, p).real
    assert K_hf < 0


def test_whole_cell_ndep_in_band():
    p = m.base()
    for se in (0.5, 1.2, 1.5, 2.0):
        q = dict(p, sig_ext=se)
        f = np.linspace(1e5, 4e5, 50)
        assert np.all(m.cell_K(2 * np.pi * f, q).real < 0)


def test_fbeta_values():
    p = m.base()
    assert abs(m.f_beta(p) / 1e3 - 565.9) < 0.5
    assert abs(m.f_beta(dict(p, sig_ext=0.5)) / 1e3 - 489.7) < 0.5


def test_core_field_hf_limit():
    p = m.base()
    lim = 3 * p["sig_ext"] / (p["sig_cyt"] + 2 * p["sig_ext"])
    assert abs(m.core_field_ratio(2 * np.pi * 1e7, p) - lim) < 0.02


def test_fem_matches_analytic_sphere():
    try:
        import fem_cell as fc
    except ImportError:  # gmsh / scikit-fem not installed
        return
    out, _ = fc.validate_sphere(m.base(), freqs=(1e5, 2e5, 1e6))
    for f, fe, exact in out:
        assert abs(fe - exact) / exact < 0.01
