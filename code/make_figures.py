#!/usr/bin/env python3
"""Reproduce the computed figures (2-8) and the numerical tables of
Yilmaz & Gul, 'The biophysics of Tumour Treating Fields: capacitive coupling,
dielectric dispersion and the intracellular electric field'.

Figure numbering below is the numbering of the article.
  fig2_dispersion          Fig. 2  beta-dispersion of the single-shell cell
  fig3_penetration         Fig. 3  intracellular field ratio and induced dVm
  fig4_field_maps          Fig. 4  E_cyt/E0 at 200 kHz vs (R, sigma_cyt) and (R, Cm)
  fig5_cm_factors          Fig. 5  Re[K]: whole cell vs medium, organelles vs cytoplasm
  fig6_fem_fields          Fig. 6  FE potential/field maps, interphase vs dividing cell
  fig7_furrow_frequency    Fig. 7  furrow field-intensity gradient vs frequency
  fig8_sensitivity         Fig. 8  one-at-a-time sensitivity analysis

Figures 6-7 need the FE results (run `python run_fem_sweeps.py` first).
Usage:  python make_figures.py   -> writes PDF+PNG to ../figures/ and
                                    numbers to results/numbers.json
Requires: numpy, scipy, matplotlib (FE sweep additionally: gmsh, scikit-fem).
Conventions: all field amplitudes are RMS (see ttf_model.py).
"""
import glob
import json
import os

import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt
from cycler import cycler

import ttf_model as m

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "..", "figures")
RES = os.path.join(HERE, "results")
PALETTE = ["#2E5A87", "#C44E52", "#55A868", "#CC8963", "#8172B3", "#64B5CD", "#8C8C8C"]
BAND = "#f2d6cf"

mpl.rcParams.update({
    "figure.dpi": 150, "savefig.dpi": 300, "savefig.bbox": "tight",
    "font.family": "serif", "font.serif": ["DejaVu Serif"], "mathtext.fontset": "dejavuserif",
    "font.size": 9, "axes.titlesize": 9.5, "axes.labelsize": 9, "legend.fontsize": 7.5,
    "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True,
    "grid.alpha": 0.25, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "axes.edgecolor": "#444444", "axes.linewidth": 0.9, "legend.frameon": False,
    "figure.facecolor": "white", "axes.prop_cycle": cycler(color=PALETTE),
    "lines.linewidth": 1.6,
})

F = np.logspace(3, 8, 1500)
W = 2 * np.pi * F
NUM = {}


def band(ax, label=True):
    ax.axvspan(m.TT_LO, m.TT_HI, color=BAND, lw=0, zorder=0)
    if label:
        ax.text(np.sqrt(m.TT_LO * m.TT_HI), 0.98, "TTFields\nband", transform=ax.get_xaxis_transform(),
                ha="center", va="top", fontsize=6.5, color="#7a2016")


def save(fig, name):
    os.makedirs(FIG, exist_ok=True)
    fig.savefig(os.path.join(FIG, name + ".pdf"))
    fig.savefig(os.path.join(FIG, name + ".png"), dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------- Fig 2
def fig2():
    p = m.base()
    e = m.cell_eps(W, p)
    fig, ax = plt.subplots(figsize=(4.2, 2.9))
    ax.semilogx(F, e.real / m.EPS0, color=PALETTE[0], label=r"$\varepsilon'_{\rm eff}$")
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel(r"Effective relative permittivity $\varepsilon'_{\rm eff}$", color=PALETTE[0])
    ax.set_yscale("log")
    ax2 = ax.twinx()
    ax2.semilogx(F, -e.imag * W, "--", color=PALETTE[1])
    ax2.set_ylabel(r"Effective conductivity $\sigma_{\rm eff}$ (S m$^{-1}$)", color=PALETTE[1])
    ax2.grid(False)
    ax2.spines["right"].set_visible(True)
    fb = m.f_beta(p)
    ax.axvline(fb, color="#555", lw=0.8, ls=":")
    ax.text(fb * 1.15, 0.05, r"$f_\beta$", transform=ax.get_xaxis_transform(), fontsize=8)
    band(ax)
    save(fig, "fig2_dispersion")
    NUM["f_beta_base_kHz"] = fb / 1e3
    NUM["tau_m_base_us"] = m.tau_m(p) * 1e6


# ---------------------------------------------------------------- Fig 3
def fig3():
    p = m.base()
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8))
    for R, c in zip((5e-6, 7.5e-6, 10e-6), PALETTE):
        q = dict(p, R=R)
        axs[0].semilogx(F, m.core_field_ratio(W, q), color=c, label=fr"$R$ = {R*1e6:g} µm")
        axs[1].semilogx(F, 1e3 * m.delta_vm_pole(W, q, 100.0), color=c, label=fr"$R$ = {R*1e6:g} µm")
        axs[0].axvline(m.f_beta(q), color=c, lw=0.7, ls=":")
    axs[0].set_ylabel(r"$E_{\rm cyt}/E_0$")
    axs[1].set_ylabel(r"Peak $\Delta V_m$ at pole (mV)")
    for ax, t in zip(axs, ("(a)", "(b)")):
        ax.set_xlabel("Frequency (Hz)")
        band(ax)
        ax.set_title(t, loc="left")
        ax.legend(loc="center left")
    w2 = 2 * np.pi * 2e5
    NUM["Ecyt_200k"] = {f"R{R*1e6:g}": float(m.core_field_ratio(w2, dict(p, R=R))) for R in (5e-6, 7.5e-6, 10e-6)}
    NUM["dVm_peak_lowf_mV_R7.5"] = float(1e3 * m.delta_vm_pole(2 * np.pi * 10, p, 100.0))
    NUM["dVm_peak_200k_mV_R7.5"] = float(1e3 * m.delta_vm_pole(w2, p, 100.0))
    fig.tight_layout()
    save(fig, "fig3_penetration")


# ---------------------------------------------------------------- Fig 4
def fig4():
    p = m.base()
    w2 = 2 * np.pi * 2e5
    Rs = np.linspace(3e-6, 15e-6, 160)
    sc = np.linspace(0.1, 1.0, 140)
    cms = np.linspace(0.5e-2, 3.0e-2, 140)
    A = np.array([[m.core_field_ratio(w2, dict(p, R=R, sig_cyt=s)) for R in Rs] for s in sc])
    B = np.array([[m.core_field_ratio(w2, dict(p, R=R, Cm=c)) for R in Rs] for c in cms])
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 2.9), gridspec_kw=dict(wspace=0.42))
    lv = np.linspace(0, 1.2, 13)
    for ax, Z, y, yl, t in ((axs[0], A, sc, r"Cytoplasmic conductivity $\sigma_c$ (S m$^{-1}$)", "(a)"),
                            (axs[1], B, cms * 100, r"Membrane capacitance $C_m$ (µF cm$^{-2}$)", "(b)")):
        cs = ax.contourf(Rs * 1e6, y, Z, levels=lv, cmap="viridis")
        cl = ax.contour(Rs * 1e6, y, Z, levels=lv[1::2], colors="w", linewidths=0.5)
        ax.clabel(cl, fontsize=6, fmt="%.1f")
        ax.set_xlabel(r"Cell radius $R$ (µm)")
        ax.set_ylabel(yl)
        ax.set_title(t, loc="left")
        ax.grid(False)
    axs[0].plot(p["R"] * 1e6, p["sig_cyt"], "w+", ms=8)
    axs[1].plot(p["R"] * 1e6, p["Cm"] * 100, "w+", ms=8)
    fig.colorbar(cs, ax=axs, label=r"$E_{\rm cyt}/E_0$ at 200 kHz", shrink=0.9)
    save(fig, "fig4_field_maps")


# ---------------------------------------------------------------- Fig 5
def fig5():
    p = m.base()
    fig, axs = plt.subplots(1, 2, figsize=(7.0, 2.8))
    for se, c in zip((0.5, 1.2, 1.5), PALETTE):
        axs[0].semilogx(F, m.cell_K(W, dict(p, sig_ext=se)).real, color=c,
                        label=fr"$\sigma_e$ = {se} S m$^{{-1}}$")
    axs[0].set_ylabel(r"Re$[K]$  (whole cell vs. medium)")
    names = list(m.INTRA)
    for n, c in zip(names, (PALETTE[3], PALETTE[4], PALETTE[2], PALETTE[5])):
        axs[1].semilogx(F, m.intra_K(W, n, p).real, color=c, label=n.replace("um", "µm"))
    for s, ls in ((0.3, ":"), (0.6, "--")):
        axs[1].semilogx(F, m.intra_K(W, names[3], p, sig_int=s).real, color=PALETTE[5], ls=ls, lw=1.0,
                        label=fr"chromosome, $\sigma_{{\rm chr}}$ = {s} S m$^{{-1}}$")
    axs[1].set_ylabel(r"Re$[K]$  (organelle vs. cytoplasm)")
    for ax, t in zip(axs, ("(a)", "(b)")):
        ax.axhline(0, color="k", lw=0.6)
        ax.set_ylim(-0.6, 1.05)
        ax.set_xlabel("Frequency (Hz)")
        band(ax, label=(t == "(a)"))
        ax.set_title(t, loc="left")
    axs[0].legend(loc="upper left", fontsize=6.5)
    axs[1].legend(loc="upper left", fontsize=6.0, ncol=1)
    fig.tight_layout()
    save(fig, "fig5_cm_factors")
    w2 = 2 * np.pi * 2e5
    NUM["ReK_cell_200k"] = {str(se): float(m.cell_K(w2, dict(p, sig_ext=se)).real) for se in (0.5, 1.2, 1.5)}
    NUM["f_beta_kHz_by_sige"] = {str(se): float(m.f_beta(dict(p, sig_ext=se)) / 1e3) for se in (0.5, 1.2, 1.5)}
    NUM["ReK_intra_200k"] = {n: float(m.intra_K(w2, n, p).real) for n in names}
    NUM["ReK_chromosome_vs_sigma_200k"] = {str(s): float(m.intra_K(w2, names[3], p, sig_int=s).real)
                                           for s in (0.3, 0.6, 1.0, 1.35)}


# ---------------------------------------------------------------- Fig 8
def fig8():
    p = m.base()
    w2 = 2 * np.pi * 2e5
    labels = {"R": r"$R$", "Cm": r"$C_m$", "sig_cyt": r"$\sigma_c$", "sig_ext": r"$\sigma_e$",
              "eps_cyt": r"$\varepsilon_c$", "eps_ext": r"$\varepsilon_e$", "d": r"$d$ (at fixed $C_m$)",
              "sig_mem": r"$\sigma_m$"}
    outs = {"fb": lambda q: m.f_beta(q) / 1e3,
            "E": lambda q: m.core_field_ratio(w2, q),
            "K": lambda q: m.cell_K(w2, q).real}
    rows = []
    for k, (b, lo, hi) in m.PARAMS.items():
        r = {"param": k, "base": b, "low": lo, "high": hi}
        for o, fn in outs.items():
            r[o] = (fn(dict(p, **{k: lo})), fn(dict(p, **{k: hi})))
        rows.append(r)
    base_vals = {o: fn(p) for o, fn in outs.items()}
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.6), sharey=True)
    order = sorted(rows, key=lambda r: abs(r["fb"][1] - r["fb"][0]))
    ys = np.arange(len(order))
    titles = {"fb": r"$f_\beta$ (kHz)", "E": r"$E_{\rm cyt}/E_0$ at 200 kHz", "K": r"Re$[K_{\rm cell}]$ at 200 kHz"}
    for ax, o in zip(axs, outs):
        for y, r in zip(ys, order):
            lo, hi = r[o]
            ax.barh(y, lo - base_vals[o], left=base_vals[o], color=PALETTE[0], height=0.6)
            ax.barh(y, hi - base_vals[o], left=base_vals[o], color=PALETTE[1], height=0.6)
        ax.axvline(base_vals[o], color="k", lw=0.7)
        ax.set_title(titles[o], fontsize=8.5)
        ax.grid(axis="y", visible=False)
    axs[0].set_yticks(ys, [labels[r["param"]] for r in order])
    from matplotlib.patches import Patch
    fig.tight_layout(rect=(0, 0.08, 1, 1))
    fig.legend(handles=[Patch(color=PALETTE[0], label="parameter at low end of range"),
                        Patch(color=PALETTE[1], label="parameter at high end of range")],
               loc="lower center", ncol=2, fontsize=7)
    save(fig, "fig8_sensitivity")
    NUM["sensitivity"] = [{k: (list(v) if isinstance(v, tuple) else v) for k, v in r.items()} for r in rows]
    NUM["sensitivity_base"] = base_vals


# ---------------------------------------------------------------- FE figures
def load_cases():
    cases = {}
    for fn in glob.glob(os.path.join(RES, "case_*.json")):
        with open(fn) as fh:
            d = json.load(fh)
        cases[d["name"]] = d
    return cases


def fig6():
    fns = [os.path.join(RES, f"maps_{n}.npz") for n in ("neck1.0", "base")]
    if not all(os.path.exists(f) for f in fns):
        print("fig6: FE maps missing - run run_fem_sweeps.py")
        return
    freqs = ("20000", "200000", "2000000")
    flabel = {"20000": "20 kHz", "200000": "200 kHz", "2000000": "2 MHz"}
    fig, axs = plt.subplots(2, 3, figsize=(6.4, 4.6), gridspec_kw=dict(hspace=0.06, wspace=0.04))
    vmax = 2.0
    lim = 0.75 * min(np.load(f)["200000_Z"].max() for f in fns) * 1e6
    for row, fn in enumerate(fns):
        d = np.load(fn)
        ro, zo = d["outline"]
        for col, f in enumerate(freqs):
            ax = axs[row, col]
            V = d[f"{f}_V"].copy()
            V[0, :] = V[1, :]   # axis column: dV/dr = 0 by symmetry (boundary points may fall outside the point locator)
            Rg, Zg = d[f"{f}_R"] * 1e6, d[f"{f}_Z"] * 1e6
            E2 = d[f"{f}_E2"]
            gR, gZ = d[f"{f}_gR"] * 1e6, d[f"{f}_gZ"] * 1e6
            Em = np.sqrt(np.where(d[f"{f}_valid"], E2, np.nan)) / 100.0
            # mirror about the axis into one full grid (avoids a seam at r = 0)
            Rf = np.concatenate([-Rg[:0:-1], Rg]); Zf = np.concatenate([Zg[:0:-1], Zg])
            Vf = np.concatenate([V.real[:0:-1], V.real])
            gRf = np.concatenate([-gR[::-1], gR]); gZf = np.concatenate([gZ[::-1], gZ])
            Emf = np.concatenate([Em[::-1], Em])
            im = ax.pcolormesh(gRf, gZf, Emf, cmap="magma", vmin=0, vmax=vmax, shading="auto", rasterized=True)
            lv = np.linspace(-lim * 1e-6 * 100, lim * 1e-6 * 100, 23)
            ax.contour(Rf, Zf, Vf, levels=lv, colors="#3a6ea5", linewidths=0.45, linestyles="solid")
            ax.plot(np.concatenate([-ro[::-1], ro]) * 1e6, np.concatenate([zo[::-1], zo]) * 1e6, color="k", lw=0.9)
            for sp in ax.spines.values():
                sp.set_visible(False)
            ax.set_xlim(-lim, lim)
            ax.set_ylim(-lim, lim)
            ax.set_aspect("equal")
            ax.grid(False)
            ax.set_xticks([])
            ax.set_yticks([])
            if row == 0:
                ax.set_title(flabel[f])
        axs[row, 0].set_ylabel(("(a) interphase" if row == 0 else "(b) dividing, neck 0.3") +
                               "\n" + r"field axis $\uparrow$")
    cb = fig.colorbar(im, ax=axs, shrink=0.7, label=r"$|E_{\rm cyt}|/E_0$ (cytoplasm)")
    save(fig, "fig6_fem_fields")


def fig7():
    cases = load_cases()
    need = ("base", "R5", "R10", "Cm0.6", "Cm1.5", "Cm2.5", "Cm4.0")
    if not all(n in cases for n in need):
        print("fig7: FE sweeps missing:", [n for n in need if n not in cases])
        return
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7))
    groups = (
        (("R5", "base", "R10"), (r"$R$ = 5 µm", r"$R$ = 7.5 µm", r"$R$ = 10 µm"), "(a)"),
        (("Cm0.6", "base", "Cm1.5", "Cm2.5", "Cm4.0"), (r"$C_m$ = 0.6", r"$C_m$ = 1.0", r"$C_m$ = 1.5", r"$C_m$ = 2.5", r"$C_m$ = 4.0 µF cm$^{-2}$"), "(b)"),
        (tuple(n for n in ("neck0.6", "base", "neck0.15") if n in cases),
         tuple(l for n, l in (("neck0.6", "neck 0.6"), ("base", "neck 0.3"), ("neck0.15", "neck 0.15")) if n in cases), "(c)"),
    )
    NUM["fem_peaks"] = {}
    for ax, (names, labs, t) in zip(axs, groups):
        for n, l, c in zip(names, labs, PALETTE):
            d = cases[n]
            f = np.array(d["f"])
            G = np.array(d["gradE2_max"])
            ax.loglog(f, G, color=c, label=l)
            if d["f_peak"]:
                ax.axvline(d["f_peak"], color=c, lw=0.6, ls=":")
        ax.set_xlabel("Frequency (Hz)")
        band(ax, label=(t == "(a)"))
        ax.set_title(t, loc="left")
        ax.legend(fontsize=6.3, loc="lower right")
    axs[0].set_ylabel(r"max $|\nabla|E|^2|$ at furrow (V$^2$ m$^{-3}$)")
    fig.tight_layout()
    save(fig, "fig7_furrow_frequency")
    for n, d in cases.items():
        NUM["fem_peaks"][n] = dict(f_peak_kHz=(d["f_peak"] / 1e3 if d["f_peak"] else None),
                                   f_beta_kHz=d["f_beta"] / 1e3,
                                   gradE2_peak=max(d["gradE2_max"]),
                                   n_elements=d["n_elements"])


if __name__ == "__main__":
    for fn in (fig2, fig3, fig4, fig5, fig8, fig6, fig7):
        fn()
    os.makedirs(RES, exist_ok=True)
    with open(os.path.join(RES, "numbers.json"), "w") as fh:
        json.dump(NUM, fh, indent=1, default=float)
    print(json.dumps({k: v for k, v in NUM.items() if k != "sensitivity"}, indent=1, default=float))
