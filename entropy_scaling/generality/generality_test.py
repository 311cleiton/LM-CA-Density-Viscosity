"""Generality of the test of entropy scaling at 0.1 MPa: task 2.8 of reports/2026-11-30-TODO-manuscript-v03-LM-CA.md.

Eqs. (16), (17) and (S10) of the manuscript give the pressure coefficient of the viscosity that entropy scaling predicts
from properties at 0.1 MPa alone, if the reduced viscosity is a function of s_res:
    (d ln eta/dp)_T = (2/3) kappa_T - [(d ln eta/dT)_p + (2/3) alpha_p - 1/(2T)] (dT/dp)_sres,
    (dT/dp)_sres    = T (V alpha_p - R kappa_T)/(c_p,res + R - R T alpha_p).
Here the relation used for LM:CA is
applied to reference fluids with and without hydrogen bonds, with the properties of the NIST Chemistry WebBook
(data/, fetched by webbook_fetch.py): the predicted effect of 4.9 MPa, 100 [exp((d ln eta/dp)_T 4.9 MPa) - 1], against the
effect of the WebBook viscosities at 5 and 0.1 MPa.

The inputs, as for LM:CA: kappa_T from the speed of sound and the heat capacities (kappa_T = Cp/(Cv rho c^2)); alpha_p from
the same properties (kappa_T - kappa_S = T V alpha_p^2/Cp); c_p,res = Cp - Cp(1e-4 MPa), the dilute gas standing for the
ideal gas; (d ln eta/dT)_p from central differences of the viscosity along each isobar, averaged over the two isobars;
the other properties averaged over 0.1 and 5 MPa (the midpoint of the step, as for LM:CA). Also E_V/E_p, the ratio of
the isochoric to the isobaric activation energy of the viscosity, from the WebBook viscosities and as entropy scaling
predicts it (activation_ratio.py). Interior temperatures only (central differences).

Run from the entropy_scaling folder (Python 3, standard library only):
    python -I generality/generality_test.py > logs/generality_test.log
Writes generality/generality_test.csv.
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
R = 8.314462618
DP = 4.9
# molar masses [g/mol] (IUPAC atomic weights)
MW = {"water": 18.015, "methanol": 32.042, "hexane": 86.175, "heptane": 100.202, "octane": 114.229, "decane": 142.282,
      "dodecane": 170.334, "toluene": 92.138, "cyclohexane": 84.159}
HB = {"water": True, "methanol": True}


def isobar(name, tag):
    with open(os.path.join(DATA, f"{name}_{tag}.tsv"), encoding="utf-8") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    return {float(r["Temperature (K)"]): r for r in rows}


def props(r, M):
    rho = float(r["Density (kg/m3)"])
    cp, cv, c = float(r["Cp (J/mol*K)"]), float(r["Cv (J/mol*K)"]), float(r["Sound Spd. (m/s)"])
    V = M * 1e-3 / rho                                     # m3/mol
    kS = 1 / (rho * c * c)                                 # 1/Pa
    kT = kS * cp / cv
    alpha = math.sqrt(max(kT - kS, 0.0) * cp / (float(r["Temperature (K)"]) * V))
    return {"V": V, "kT": kT * 1e6, "alpha": alpha, "cp": cp, "eta": float(r["Viscosity (uPa*s)"]), "phase": r["Phase"]}


rows, summary = [], {}
for name, M in MW.items():
    p1, p5, ig = isobar(name, "p0.1"), isobar(name, "p5"), isobar(name, "ig")
    Ts = sorted(T for T in p1 if T in p5 and T in ig)
    for k in range(1, len(Ts) - 1):
        T, Tm, Tp = Ts[k], Ts[k - 1], Ts[k + 1]
        if any(p1[t]["Phase"] != "liquid" or p5[t]["Phase"] != "liquid" for t in (Tm, T, Tp)) or ig[T]["Phase"] != "vapor":
            continue
        a, b = props(p1[T], M), props(p5[T], M)
        S1 = (math.log(float(p1[Tp]["Viscosity (uPa*s)"])) - math.log(float(p1[Tm]["Viscosity (uPa*s)"]))) / (Tp - Tm)
        S5 = (math.log(float(p5[Tp]["Viscosity (uPa*s)"])) - math.log(float(p5[Tm]["Viscosity (uPa*s)"]))) / (Tp - Tm)
        ST = (S1 + S5) / 2
        V, kT, al = (a["V"] + b["V"]) / 2, (a["kT"] + b["kT"]) / 2, (a["alpha"] + b["alpha"]) / 2
        cpres = (a["cp"] + b["cp"]) / 2 - float(ig[T]["Cp (J/mol*K)"])
        dTdp = T * (V * 1e6 * al - R * kT) / (cpres + R - R * T * al) * 1e-6 * 1e6   # K/MPa (V in m3/mol, kT in 1/MPa)
        # units: V alpha [m3/(mol K)] and R kappa_T [J/(mol K MPa)] = [m3 MPa... ] -> both per MPa when V is in m3/mol and
        # multiplied by 1e6 Pa/MPa; written out below for clarity
        dTdp = T * (V * al * 1e6 - R * kT) / (cpres + R - R * T * al)                  # K/MPa
        Sp = (2 / 3) * kT - (ST + (2 / 3) * al - 1 / (2 * T)) * dTdp                 # 1/MPa
        pred = 100 * math.expm1(Sp * DP)
        actual = 100 * (b["eta"] / a["eta"] - 1)
        a_over_k = al / kT                                                         # MPa/K
        Sp_act = math.log(b["eta"] / a["eta"]) / DP
        ev_act = 1 + a_over_k * Sp_act / ST
        ev_pred = 1 + a_over_k * Sp / ST
        rows.append({"fluid": name, "hydrogen_bonded": HB.get(name, False), "T_K": T, "cp_res_J_mol_K": cpres,
                     "dTdp_sres_K_MPa": dTdp, "effect_actual_pct": actual, "effect_ES_pct": pred,
                     "ratio": pred / actual if actual != 0 else float("nan"), "EV_Ep_actual": ev_act, "EV_Ep_ES": ev_pred})
    R_ = [r for r in rows if r["fluid"] == name]
    if R_:
        summary[name] = R_

with open(os.path.join(HERE, "generality_test.csv"), "w", encoding="utf-8", newline="\n") as f:
    f.write("# entropy scaling at 0.1 MPa applied to WebBook properties (generality_test.py): predicted and actual effect of 4.9 MPa on "
            "the viscosity (%), their ratio, and E_V/E_p actual and predicted\n")
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()), lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in r.items()})


def mean(v):
    return sum(v) / len(v)


print("Entropy scaling at 0.1 MPa applied to reference fluids (NIST WebBook); effect of 4.9 MPa on the viscosity")
print(f"{'fluid':12s} {'H-bonds':7s} {'T range (K)':12s} {'actual (%)':>16s} {'predicted (%)':>16s} {'ratio':>12s} {'E_V/E_p act.':>13s} {'E_V/E_p ES':>11s}")
for name, R_ in summary.items():
    act = [r["effect_actual_pct"] for r in R_]
    pre = [r["effect_ES_pct"] for r in R_]
    rat = [r["ratio"] for r in R_]
    print(f"{name:12s} {str(HB.get(name, False)):7s} {R_[0]['T_K']:.0f}-{R_[-1]['T_K']:.0f}      {min(act):6.2f} to {max(act):6.2f} "
          f"{min(pre):6.2f} to {max(pre):6.2f} {min(rat):5.2f} to {max(rat):5.2f} {mean([r['EV_Ep_actual'] for r in R_]):13.2f} "
          f"{mean([r['EV_Ep_ES'] for r in R_]):11.2f}")
print("written: generality/generality_test.csv")
