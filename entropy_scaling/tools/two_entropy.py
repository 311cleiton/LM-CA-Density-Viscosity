"""Scaling with two entropies (exploratory): task 2.6 of reports/2026-11-30-TODO-manuscript-v03-LM-CA.md (group 17).

Entropy scaling makes the reduced viscosity a function of s_res. Heating and compression change s_res through the four
terms of SAFT-VR Mie, the association term among them (the share of each term:
CSV/entropy_terms.csv). This script asks whether a viscosity that responds to the entropy of the bonds with a
different weight w,
    s_w = s_res + (w - 1) S_assoc,
reproduces the measured effect of pressure, and whether one w found with one mixture predicts the other. w = 1 is
entropy scaling. As for s_res (Eqs. 16 and 17 and S10 of the manuscript), a fit at 0.1 MPa that reproduces the measured
temperature derivative of the viscosity predicts
    (d ln eta/dp)_T = (2/3) kappa_T - [(d ln eta/dT)_p + (2/3) alpha_p - 1/(2T)] (dT/dp)_sw,
    (dT/dp)_sw = -[(ds_res/dp)_T + (w - 1)(dS_assoc/dp)_T] / [(ds_res/dT)_p + (w - 1)(dS_assoc/dT)_p],
with the derivatives of each set at 2.55 MPa (CSV/entropy_terms.csv) and the measured temperature derivative
(CSV/pressure_terms.csv). The effect is 100 [exp((d ln eta/dp)_T 4.9 MPa) - 1], averaged over the nine temperatures.

For each set, w is found so that the mean effect of one mixture equals the measured one, and the other mixture is then
predicted with that w. Writes CSV/two_entropy.csv; prints the summary.

Run from this folder (Python 3, standard library only):
    python -I tools/two_entropy.py > logs/two_entropy.log
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DP = 4.9
SETS = ["B", "D", "E", "A2"]
MIX = ["1:1", "1:2"]


def table(name):
    with open(os.path.join(HERE, "CSV", name), encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


et = {(r["set"], r["mixture"], float(r["T_K"])): r for r in table("entropy_terms.csv")}
pt = {(r["candidate"], r["mixture"], float(r["T_K"])): r for r in table("pressure_terms.csv")}
temps = sorted({k[2] for k in et if k[0] == "B" and k[1] == "1:1"})
assert len(temps) == 9
measured = {m: sum(float(pt[("B", m, T)]["effect_data_pct"]) for T in temps) / 9 for m in MIX}


def effect(s, m, T, w):
    e, p = et[(s, m, T)], pt[(s, m, T)]
    kT = float(e["kappa_T_1_Pa"]) * 1e6                      # 1/MPa
    al = float(e["alpha_p_1_K"])
    dT = float(e["dsdT_p"]) + (w - 1) * float(e["dSdT_p_assoc"])
    dp = float(e["dsdp_T"]) + (w - 1) * float(e["dSdp_T_assoc"])          # per MPa
    dTdp = -dp / dT
    ST = float(p["dlneta_dT_data_1_K"])
    Sp = (2 / 3) * kT - (ST + (2 / 3) * al - 1 / (2 * T)) * dTdp
    return 100 * math.expm1(Sp * DP)


def mean_effect(s, m, w):
    return sum(effect(s, m, T, w) for T in temps) / len(temps)


def solve_w(s, m, lo=1.0, hi=200.0):
    """w at which the mean effect of mixture m equals the measured one (bisection; the effect falls as w rises)."""
    f = lambda w: mean_effect(s, m, w) - measured[m]
    if f(lo) * f(hi) > 0:
        return float("nan")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if f(lo) * f(mid) <= 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


# check: w = 1 is the relation of tools/scan_pressure_effect.jl
spe = {r["id"]: r for r in table("scan_pressure_effect.csv") if r["source"] == "group"}
worst = max(abs(mean_effect(s, m, 1.0) - float(spe[s][f"effect_mean_{m.replace(':', '_')}_pct"])) for s in SETS for m in MIX)
print("Scaling with two entropies, s_res + (w - 1) S_assoc (tools/two_entropy.py)")
print(f"check: w = 1 gives the mean effect of CSV/scan_pressure_effect.csv within {worst:.1e} % (absolute)")
assert worst < 1e-6
print(f"measured mean effect: 1:1 {measured['1:1']:.2f} %, 1:2 {measured['1:2']:.2f} %")

rows = []
for s in SETS:
    share = {m: float(et[(s, m, 313.15)]["share_assoc_dT"]) for m in MIX}
    line = f"  {s:3s} association share of (ds_res/dT)_p at 313.15 K: {100 * share['1:1']:.0f}/{100 * share['1:2']:.0f} %;"
    for fit, pred in (("1:1", "1:2"), ("1:2", "1:1")):
        w = solve_w(s, fit)
        if math.isnan(w):
            line += f" fitted to {fit}: no w within 1-200;"
            rows.append({"set": s, "fitted_to": fit, "w": "NaN", "effect_fit_pct": "NaN", "predicted": pred,
                         "effect_pred_pct": "NaN", "measured_pred_pct": f"{measured[pred]:.4f}"})
            continue
        ep = mean_effect(s, pred, w)
        line += f" w from {fit} = {w:.2f} -> {pred} {ep:.2f} % (measured {measured[pred]:.2f} %);"
        rows.append({"set": s, "fitted_to": fit, "w": f"{w:.6g}", "effect_fit_pct": f"{mean_effect(s, fit, w):.4f}",
                     "predicted": pred, "effect_pred_pct": f"{ep:.4f}", "measured_pred_pct": f"{measured[pred]:.4f}"})
    print(line)

with open(os.path.join(HERE, "CSV", "two_entropy.csv"), "w", encoding="utf-8", newline="\n") as f:
    f.write("# scaling with s_res + (w - 1) S_assoc, by tools/two_entropy.py: w fitted to the mean effect of one mixture, the other "
            "predicted; effects are means over the nine temperatures (%)\n")
    wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
    wr.writeheader()
    wr.writerows(rows)
print("written: CSV/two_entropy.csv")
