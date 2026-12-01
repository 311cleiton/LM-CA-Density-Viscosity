"""Temperature against density in the viscosity: task 2.5 of reports/2026-11-30-TODO-manuscript-v03-LM-CA.md (group 17).

At each of the 18 states of our viscosity (CSV/pressure_terms.csv, written by ES_theory.jl), two measures of how much the
temperature, rather than the density, controls the viscosity:

- E_V/E_p, the ratio of the isochoric to the isobaric activation energy of the viscosity:
      E_V/E_p = (d ln eta/dT)_V / (d ln eta/dT)_p = 1 + (alpha_p/kappa_T) (d ln eta/dp)_T / (d ln eta/dT)_p.
  It is 1 when the viscosity depends on the temperature alone, and 0 when it depends on the density alone.
- gamma, the density-scaling exponent of the Rosenfeld-reduced viscosity, Eq. (S15) of the manuscript, recomputed here
  from the measured derivatives (check against gamma_etatilde_data of pressure_terms.csv).

Each is given from the data, with the standard uncertainty that the pressure gives the measured effect (u(p) = 0.9 MPa
over a step of 4.9 MPa, a relative uncertainty of 0.9/4.9 of (d ln eta/dp)_T, as in Section 2.4 of the manuscript), and
as entropy scaling predicts it: with the calorimetric c_p,res (effect_ES_cal_pct), and with each parameter set
(effect_model_pct). V, alpha_p and kappa_T are those of set B at 2.55 MPa, as for the calorimetric c_p,res of the
manuscript. Writes CSV/activation_ratio.csv; prints the means per mixture.

Run from this folder (Python 3, standard library only):
    python -I tools/activation_ratio.py > logs/activation_ratio.log
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DP = 4.9                     # MPa, from 0.1 to 5 MPa
U_REL = 0.9 / DP             # relative standard uncertainty of (d ln eta/dp)_T from u(p) = 0.9 MPa
SETS = ["B", "D", "E", "A2"]


def table(name):
    with open(os.path.join(HERE, "CSV", name), encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


rows = table("pressure_terms.csv")
by = {(r["candidate"], r["mixture"], r["T_K"]): r for r in rows}
states = sorted({(r["mixture"], r["T_K"]) for r in rows if r["candidate"] == "B"}, key=lambda s: (s[0], float(s[1])))
assert len(states) == 18, len(states)


def ev_ep(a_over_k, dlnp, dlnT):
    return 1 + a_over_k * dlnp / dlnT


def gamma_eta(T, kT, alpha, dlnp, dlnT):
    """Eq. (S15): -(d ln eta~/dp)_T / (kappa_T T [(d ln eta~/dT)_p + (alpha/kappa_T)(d ln eta~/dp)_T]), kappa_T in 1/MPa."""
    gp = dlnp - (2 / 3) * kT
    gT = dlnT + (2 / 3) * alpha - 1 / (2 * T)
    return -gp / (kT * T * (gT + alpha / kT * gp))


out, worst = [], 0.0
for mix, Ts in states:
    b = by[("B", mix, Ts)]
    T = float(Ts)
    alpha = float(b["alpha_p_1_K"])
    kT = float(b["kappa_T_1_Pa"]) * 1e6                     # 1/MPa
    a_over_k = alpha / kT                                   # MPa/K
    dlnT = float(b["dlneta_dT_data_1_K"])
    dlnp = float(b["dlneta_dp_data_1_MPa"])
    r = {"mixture": mix, "T_K": T}
    r["EV_Ep_data"] = ev_ep(a_over_k, dlnp, dlnT)
    r["u_EV_Ep_data"] = abs(r["EV_Ep_data"] - 1) * U_REL
    r["EV_Ep_ES_cal"] = ev_ep(a_over_k, math.log1p(float(b["effect_ES_cal_pct"]) / 100) / DP, dlnT)
    for s in SETS:
        e = float(by[(s, mix, Ts)]["effect_model_pct"])
        r["EV_Ep_" + s] = ev_ep(a_over_k, math.log1p(e / 100) / DP, dlnT)
    g = gamma_eta(T, kT, alpha, dlnp, dlnT)
    worst = max(worst, abs(g / float(b["gamma_etatilde_data"]) - 1))
    lo, hi = sorted((gamma_eta(T, kT, alpha, dlnp * (1 - U_REL), dlnT), gamma_eta(T, kT, alpha, dlnp * (1 + U_REL), dlnT)))
    r.update({"gamma_eta_data": g, "gamma_eta_lo": lo, "gamma_eta_hi": hi, "gamma_sres_cal": float(b["gamma_sres_cal"]),
              "gamma_sres_B": float(b["gamma_sres"])})
    out.append(r)

print("Temperature against density in the viscosity (tools/activation_ratio.py)")
print(f"check: gamma of the reduced viscosity recomputed from the measured derivatives equals pressure_terms.csv "
      f"within {worst:.1e} (relative)")
assert worst < 1e-6
cols = list(out[0].keys())
with open(os.path.join(HERE, "CSV", "activation_ratio.csv"), "w", encoding="utf-8", newline="\n") as f:
    f.write("# E_V/E_p = 1 + (alpha_p/kappa_T)(d ln eta/dp)_T/(d ln eta/dT)_p and the density-scaling exponent gamma of the "
            "reduced viscosity (Eq. S15), by tools/activation_ratio.py from CSV/pressure_terms.csv\n")
    f.write("# data: measured derivatives (VFT slope, measured effect); u: from u(p) = 0.9 MPa (relative 0.9/4.9 of "
            "(d ln eta/dp)_T); ES_cal: entropy scaling with the calorimetric c_p,res; B, D, E, A2: entropy scaling with "
            "each set; V, alpha_p, kappa_T of set B at 2.55 MPa; gamma_eta_lo/hi: the measured effect changed by its "
            "standard uncertainty\n")
    w = csv.DictWriter(f, fieldnames=cols, lineterminator="\n")
    w.writeheader()
    for r in out:
        w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})


def mean(v):
    return sum(v) / len(v)


for mix in ("1:1", "1:2"):
    R = [r for r in out if r["mixture"] == mix]
    print(f"LM:CA {mix}: E_V/E_p data {mean([r['EV_Ep_data'] for r in R]):.2f} (range "
          f"{min(r['EV_Ep_data'] for r in R):.2f}-{max(r['EV_Ep_data'] for r in R):.2f}, standard uncertainty "
          f"{mean([r['u_EV_Ep_data'] for r in R]):.2f}); entropy scaling, calorimetric c_p,res "
          f"{mean([r['EV_Ep_ES_cal'] for r in R]):.2f}; sets "
          + ", ".join(f"{s} {mean([r['EV_Ep_' + s] for r in R]):.2f}" for s in SETS))
    print(f"           gamma of the reduced viscosity: data {min(r['gamma_eta_data'] for r in R):.2f}-"
          f"{max(r['gamma_eta_data'] for r in R):.2f} (with u: {min(r['gamma_eta_lo'] for r in R):.2f}-"
          f"{max(r['gamma_eta_hi'] for r in R):.2f}); gamma of s_res, calorimetric "
          f"{min(r['gamma_sres_cal'] for r in R):.2f}-{max(r['gamma_sres_cal'] for r in R):.2f}")
print("written: CSV/activation_ratio.csv")
