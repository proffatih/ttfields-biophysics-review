"""Frequency sweeps of the axisymmetric FE model (Figures 6 and 7, Table 3).

Writes results/case_<name>.json for every case and results/maps_<name>.npz
for the two field-map cases. Existing case files are skipped (delete to rerun).
Run:  python run_fem_sweeps.py [case ...]   (about 3 min per case on a laptop CPU)
"""
import json
import os
import sys

import numpy as np

import ttf_model as m
import fem_cell as fc

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
FREQS = np.logspace(4, 7.3, 34)          # 10 kHz - 20 MHz
E0 = 100.0                                # 1 V/cm RMS

CASES = {
    "base":        dict(),
    "R5":          dict(R=5e-6),
    "R10":         dict(R=10e-6),
    "Cm0.6":       dict(Cm=0.6e-2),
    "Cm1.5":       dict(Cm=1.5e-2),
    "Cm2.5":       dict(Cm=2.5e-2),
    "neck1.0":     dict(neck=1.0),
    "neck0.6":     dict(neck=0.6),
    "neck0.15":    dict(neck=0.15),
    "sige0.5":     dict(sig_ext=0.5),
    "sige1.5":     dict(sig_ext=1.5),
    "sigc0.6":     dict(sig_cyt=0.6),
    "margin0.5":   dict(margin=0.5e-6),
    "U87":         dict(R=6.7e-6, Cm=2.82e-2),
    "Cm4.0":       dict(Cm=4.0e-2),
    "sige2.0":     dict(sig_ext=2.0),
}


def peak_freq(f, y):
    """Peak of y(log f) by parabolic interpolation around the maximum."""
    k = int(np.argmax(y))
    if k in (0, len(y) - 1):
        return float(f[k])
    x = np.log10(f[k - 1:k + 2])
    a, b, _ = np.polyfit(x, y[k - 1:k + 2], 2)
    return float(10 ** (-b / (2 * a)))


def run_case(item):
    name, over = item
    p = m.base()
    neck = over.pop("neck", 0.3)
    margin = over.pop("margin", None)
    p.update(over)
    mesh, lab, g = fc.build_mesh(p["R"], neck)
    fem = fc.CellFEM(mesh, lab, g, p)
    res = fc.furrow_metrics(fem, FREQS, E0=E0, margin=margin)
    G = np.array([r["gradE2_max"] for r in res])
    out = dict(
        name=name, params=p, neck_ratio=neck, margin=margin,
        n_elements=int(mesh.t.shape[1]), neck_radius=g["neck"],
        f=FREQS.tolist(),
        Ecyt_mean=[r["Ecyt_mean"] for r in res],
        Efurrow_max=[r["Efurrow_max"] for r in res],
        gradE2_max=G.tolist(),
        f_peak=peak_freq(FREQS, G) if neck < 0.999 else None,
        f_beta=float(m.f_beta(p)),
    )
    maps = None
    if name in ("base", "neck1.0"):
        maps = {}
        for f in (2e4, 2e5, 2e6):
            phi = fem.solve(f, E0)
            L = max(2.0 * g["zmax"], 27e-6)   # common extent for the two map cases
            rr = np.linspace(0, L, 260)
            zz = np.linspace(-L, L, 520)
            Rg, Zg = np.meshgrid(rr, zz, indexing="ij")
            pts = np.vstack([Rg.ravel(), Zg.ravel()])
            V = (fc.fast_probes(fem.basis, pts) @ phi).reshape(Rg.shape)
            r1 = fc.furrow_metrics(fem, [f], E0=E0)[0]
            maps[f"{int(f)}"] = dict(V=V, R=Rg, Z=Zg, E2=r1["E2_map"],
                                     gR=r1["grid"][0], gZ=r1["grid"][1],
                                     valid=r1["valid"])
        maps["outline"] = np.array(g["outline"])
    print(f"done {name}", file=sys.stderr, flush=True)
    return out, maps


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    only = sys.argv[1:] or list(CASES)
    for name in only:
        fn = os.path.join(OUT, f"case_{name}.json")
        if os.path.exists(fn):
            continue
        o, mp = run_case((name, dict(CASES[name])))
        if mp:
            flat = {}
            for k, v in mp.items():
                if isinstance(v, dict):
                    for kk, vv in v.items():
                        flat[f"{k}_{kk}"] = vv
                else:
                    flat[k] = v
            np.savez_compressed(os.path.join(OUT, f"maps_{name}.npz"), **flat)
        with open(fn, "w") as fh:
            json.dump(o, fh, indent=1)
        print(name, "f_peak", o["f_peak"], "f_beta", round(o["f_beta"]), flush=True)
