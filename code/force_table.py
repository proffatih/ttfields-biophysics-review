"""Force and energy magnitudes at the cleavage furrow (Table 3 of the article).

Uses the FE furrow field and field-intensity gradient of the baseline
dividing cell (results/case_base.json) at 200 kHz and E0 = 1 V/cm RMS,
and scales to 3 V/cm (forces and energies scale with E0^2).
Comparators: kBT at 37 C; kinesin stall force 5-6 pN (Svoboda & Block 1994).
Tubulin dimer dipole 1740 D (Mershin et al. 2004); septin 2/6/7 complex
2711 D (Gera et al. 2015).
Writes results/force_table.json.
"""
import json
import os

import numpy as np

import ttf_model as m

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "results")
DEBYE = 3.33564e-30            # C m
ETA_CYT = 3e-3                 # Pa s, effective cytoplasmic viscosity for organelle-scale drift (lower bound; water 0.7e-3)
F_KINESIN = 5.5e-12            # N
T_MITOSIS = 3600.0             # s, order of the duration of mitosis


def main(f=2e5):
    with open(os.path.join(RES, "case_base.json")) as fh:
        d = json.load(fh)
    fr = np.log10(d["f"])
    G1 = 10 ** np.interp(np.log10(f), fr, np.log10(d["gradE2_max"]))   # V^2/m^3 at 1 V/cm
    E1 = np.interp(np.log10(f), fr, d["Efurrow_max"]) * 100.0          # V/m at 1 V/cm
    p = m.base()
    w = 2 * np.pi * f
    rows = []
    for E0 in (1.0, 3.0):
        s2 = E0 ** 2
        G, E = G1 * s2, E1 * E0
        for name in m.INTRA:
            Rp = m.INTRA[name][0]
            if "nucleus" in name:
                continue
            reK = m.intra_K(w, name, p).real
            if "chromosome" in name:
                reK = max(m.intra_K(w, name, p, sig_int=s).real for s in (0.3, 0.6, 1.0, 1.35))
            F = abs(m.dep_force(Rp, p["eps_cyt"], reK, G))
            U = abs(2 * np.pi * m.EPS0 * p["eps_cyt"] * Rp ** 3 * reK * E ** 2)
            v = F / (6 * np.pi * ETA_CYT * Rp)
            rows.append(dict(E0_Vcm=E0, body=name, radius_m=Rp, ReK=reK, force_N=F,
                             force_over_kinesin=F / F_KINESIN,
                             force_over_thermal=F / (m.KBT / Rp),
                             energy_J=U, energy_over_kT=U / m.KBT,
                             drift_um_per_hour=v * T_MITOSIS * 1e6))
        for name, pD in (("tubulin dimer (1740 D)", 1740), ("septin 2/6/7 complex (2711 D)", 2711)):
            U = pD * DEBYE * E
            rows.append(dict(E0_Vcm=E0, body=name, dipole_D=pD, energy_J=U, energy_over_kT=U / m.KBT))
    # rotational relaxation of a tubulin dimer (sphere of hydrodynamic radius 4 nm)
    a = 4e-9
    tau_rot = 8 * np.pi * 0.7e-3 * a ** 3 / (2 * m.KBT)
    out = dict(f_Hz=f, gradE2_furrow_1Vcm=G1, E_furrow_1Vcm=E1, rows=rows,
               tau_rot_tubulin_s=tau_rot, half_period_s=1 / (2 * f))
    with open(os.path.join(RES, "force_table.json"), "w") as fh:
        json.dump(out, fh, indent=1)
    for r in rows:
        print({k: (f"{v:.3g}" if isinstance(v, float) else v) for k, v in r.items()})
    print("gradE2", G1, "E_furrow", E1, "tau_rot", tau_rot)


if __name__ == "__main__":
    main()
