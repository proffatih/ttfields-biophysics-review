"""Analytical single-shell dielectric model of a cell exposed to an AC field.

Conventions
-----------
* Complex permittivity  eps* = eps0*eps_r - j*sigma/omega  (physics convention,
  time dependence exp(+j omega t)).
* All field amplitudes are RMS values. With |E| = E_rms the time-averaged
  dielectrophoretic force is  <F> = 2 pi eps0 eps_m R^3 Re[K] grad|E_rms|^2,
  and the ohmic power density is  p = sigma E_rms^2.
  The induced transmembrane potential returned by `delta_vm_pole` is the
  *peak* (amplitude) value, i.e. sqrt(2) * 1.5 R E_rms / sqrt(1+(w tau)^2).

All parameter values and their sources/ranges are collected in `PARAMS` and
listed in Table 1 of the article.
"""
import numpy as np

EPS0 = 8.8541878128e-12   # F/m
KB = 1.380649e-23         # J/K
T_BODY = 310.15           # K
KBT = KB * T_BODY         # 4.28e-21 J

TT_LO, TT_HI = 100e3, 400e3   # TTFields band used clinically/in vitro (Hz)

# Baseline parameters (Table 1). Ranges are used in the sensitivity analysis.
PARAMS = {
    #  name      baseline   low      high     unit
    "R":        (7.5e-6,   5e-6,    12e-6),   # cell radius, m
    "Cm":       (1.0e-2,   0.6e-2,  4.0e-2),  # specific membrane capacitance, F/m^2 (glioma lines 1.9-4.0, Memmel 2014)
    "d":        (5e-9,     4e-9,    7e-9),    # membrane thickness, m (sets eps_mem = Cm d/eps0)
    "sig_mem":  (1e-7,     1e-8,    1e-6),    # membrane conductivity, S/m
    "eps_cyt":  (60.0,     50.0,    80.0),    # cytoplasm relative permittivity
    "sig_cyt":  (0.3,      0.2,     0.8),     # cytoplasm conductivity, S/m
    "eps_ext":  (80.0,     70.0,    80.0),    # extracellular relative permittivity
    "sig_ext":  (1.2,      0.5,     2.0),     # extracellular (interstitial) conductivity, S/m (IT'IS ECF 2.0)
}


def base():
    """Return a dict with the baseline value of every parameter."""
    return {k: v[0] for k, v in PARAMS.items()}


def eps_star(eps_r, sigma, w):
    """Complex absolute permittivity."""
    return eps_r * EPS0 - 1j * sigma / w


def eps_mem_rel(p):
    """Relative membrane permittivity implied by Cm and d."""
    return p["Cm"] * p["d"] / EPS0


def shell_eps(w, R, d, eps_m, sig_m, eps_i, sig_i):
    """Effective complex permittivity of a single-shell sphere (Jones 1995)."""
    g3 = (R / (R - d)) ** 3
    em = eps_star(eps_m, sig_m, w)
    ei = eps_star(eps_i, sig_i, w)
    f = (ei - em) / (ei + 2 * em)
    return em * (g3 + 2 * f) / (g3 - f)


def cell_eps(w, p):
    return shell_eps(w, p["R"], p["d"], eps_mem_rel(p), p["sig_mem"],
                     p["eps_cyt"], p["sig_cyt"])


def cm_factor(eps_p, eps_med_c):
    """Clausius-Mossotti factor of a particle (complex eps_p) in a medium."""
    return (eps_p - eps_med_c) / (eps_p + 2 * eps_med_c)


def cell_K(w, p):
    """Whole-cell CM factor relative to the extracellular medium."""
    return cm_factor(cell_eps(w, p), eps_star(p["eps_ext"], p["sig_ext"], w))


def core_field_ratio(w, p):
    """|E_cyt/E0| inside the core of a concentric shelled sphere (exact)."""
    e1 = eps_star(eps_mem_rel(p), p["sig_mem"], w)
    e2 = eps_star(p["eps_cyt"], p["sig_cyt"], w)
    e3 = eps_star(p["eps_ext"], p["sig_ext"], w)
    rho = ((p["R"] - p["d"]) / p["R"]) ** 3
    D = (e1 + 2 * e3) * (e2 + 2 * e1) + 2 * rho * (e3 - e1) * (e1 - e2)
    return np.abs(9 * e3 * e1 / D)


def tau_m(p):
    """Membrane charging time constant (Schwan), s."""
    return p["R"] * p["Cm"] * (1 / p["sig_cyt"] + 0.5 / p["sig_ext"])


def f_beta(p):
    return 1 / (2 * np.pi * tau_m(p))


def delta_vm_pole(w, p, E_rms):
    """Peak induced transmembrane potential at the pole (V)."""
    return np.sqrt(2) * 1.5 * p["R"] * E_rms / np.sqrt(1 + (w * tau_m(p)) ** 2)


# --------------------------------------------------------------------------
# Intracellular bodies: CM factor relative to the CYTOPLASM.
# Each body is a single-shell sphere (or homogeneous sphere if shell is None).
# Values and sources: Table 2 of the article.
# --------------------------------------------------------------------------
INTRA = {
    # name: (radius m, shell dict or None, interior eps_r, interior sigma S/m)
    # vesicle: generic bilayer-bounded vesicle, lumen ~ cytosol
    "vesicle (r = 50 nm)": (50e-9, dict(Cm=1e-2, d=5e-9, sig=1e-7), 60.0, 0.3),
    # mitochondrion: Cm 0.5-1.3 uF/cm2, matrix 1/2-1/3 of medium (Pauly & Packer 1960)
    "mitochondrion (r = 0.5 µm)": (0.5e-6, dict(Cm=0.8e-2, d=7e-9, sig=1e-7), 60.0, 0.15),
    # nucleus (interphase): envelope 0.62 uF/cm2, nucleoplasm eps 52, 1.35 S/m (Asami 1989)
    "nucleus (r = 4 µm)": (4e-6, dict(Cm=0.62e-2, d=40e-9, sig=1e-7), 52.0, 1.35),
    # condensed chromosome (no envelope): homogeneous body; conductivity
    # not measured -> bracketed between cytosol (0.3) and nucleoplasm (1.35)
    "chromosome (homog., r = 1 µm)": (1.0e-6, None, 60.0, 1.35),
}


def intra_K(w, name, p, sig_int=None):
    Rp, shell, eps_i, sig_i = INTRA[name]
    if sig_int is not None:
        sig_i = sig_int
    medium = eps_star(p["eps_cyt"], p["sig_cyt"], w)
    if shell is None:
        ep = eps_star(eps_i, sig_i, w)
    else:
        em_rel = shell["Cm"] * shell["d"] / EPS0
        ep = shell_eps(w, Rp, shell["d"], em_rel, shell["sig"], eps_i, sig_i)
    return cm_factor(ep, medium)


def dep_force(Rp, eps_med_rel, reK, grad_E2_rms):
    """Time-averaged DEP force (N) for RMS fields."""
    return 2 * np.pi * EPS0 * eps_med_rel * Rp ** 3 * reK * grad_E2_rms
