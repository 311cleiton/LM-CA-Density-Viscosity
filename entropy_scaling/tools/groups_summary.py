"""Summary of the seven groups: the criteria of the framework next to the performance of entropy scaling for the
viscosity. Reads CSV/parameter_sets.csv (criteria), CSV/es_params.csv, CSV/es_points.csv, CSV/es_conditioning.csv,
CSV/zero_density.csv (entropy-scaling fits), CSV/pressure_terms.csv, CSV/cv_terms.csv, CSV/eos_points.csv (thermodynamic
terms) and CSV/scan_pressure_effect.csv (the relation with an exact fit at 0.1 MPa). Writes CSV/groups_summary.csv and
prints the table with its checks.

Phi_eta is the sum over the two mixtures of the mean of [ln(eta_calc/eta_exp)]^2. At 0.1 MPa it is the objective that
the entropy-scaling fit minimizes: the fit minimizes the sum of the squares of the deviations of ln eta^s, which equal
those of ln eta (the scaling adds the same term to the model and the data at each point), and both mixtures have 9
points. At 5 MPa, Phi_eta measures the prediction.

Run from this folder (Python 3, standard library only):
    python -I tools/groups_summary.py > logs/groups_summary.log
"""
import csv
import math
import os
import statistics

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CSV = os.path.join(HERE, "CSV")
GROUPS = ["0", "A", "A2", "B", "C2", "D", "E"]
MIXTURES = ["1:1", "1:2"]
T0 = 313.15
ok_all = True


def check(ok, what):
    global ok_all
    ok_all &= bool(ok)
    print(("  ok       " if ok else "  PROBLEM  ") + what)


def read(name):
    with open(os.path.join(CSV, name), encoding="utf-8") as f:
        return list(csv.DictReader(line for line in f if not line.startswith("#")))


def one(rows, **kw):
    sel = [r for r in rows if all(r[k] == v for k, v in kw.items())]
    assert len(sel) == 1, (kw, len(sel))
    return sel[0]


ps, ep, pts = read("parameter_sets.csv"), read("es_params.csv"), read("es_points.csv")
cond, zd, pt = read("es_conditioning.csv"), read("zero_density.csv"), read("pressure_terms.csv")
cv, eos, sc = read("cv_terms.csv"), read("eos_points.csv"), read("scan_pressure_effect.csv")
print("================ SUMMARY OF THE GROUPS: entropy_scaling (p03-viscosity) ================")
check([r["group"] for r in ps] == GROUPS, "parameter_sets.csv has the groups " + ", ".join(GROUPS))
check([r["candidate"] for r in ep if r["variant"] == "full"] == GROUPS, "es_params.csv has the full fits of the groups in the same order")

out = []
for g in GROUPS:
    p = one(ps, group=g)
    e = one(ep, candidate=g, variant="full")
    full = [r for r in pts if r["candidate"] == g and r["variant"] == "full"]
    row = {"group": g, "meets_all_criteria": p["meets_all_criteria"], "criteria_failed": p["criteria_failed"],
           "S_over_S_ref": float(p["S_over_S_ref"]), "eligible": p["eligible"], "X_class_name": p["X_class_name"],
           "X_all": float(p["X_all"]), "RDkT_mean_1_1": float(p["RDkT_mean_1_1"]), "RDkT_mean_1_2": float(p["RDkT_mean_1_2"]),
           "RDkT_maxabs": float(p["RDkT_maxabs"])}
    for P, tag in ((1e5, "01"), (50e5, "5")):
        sub = [r for r in full if float(r["p_Pa"]) == P]
        lr = {m: [math.log(float(r["eta_model_mPa_s"]) / float(r["eta_exp_mPa_s"])) for r in sub if r["mixture"] == m] for m in MIXTURES}
        dev = [float(r["dev_pct"]) for r in sub]
        row[f"Phi_eta_{tag}"] = sum(statistics.fmean(x * x for x in lr[m]) for m in MIXTURES)
        row[f"AARD_{tag}_pct"] = statistics.fmean(abs(d) for d in dev)
        row[f"MAXD_{tag}_pct"] = max(abs(d) for d in dev)
        row[f"MRD_{tag}_pct"] = statistics.fmean(dev)
        check(len(sub) == 18 and all(len(lr[m]) == 9 for m in MIXTURES), f"{g:<2} {len(sub)} points at {P / 1e6:g} MPa, 9 per mixture")
    check(abs(row["AARD_01_pct"] / float(e["AARD_1bar_pct"]) - 1) < 1e-6 and abs(row["AARD_5_pct"] / float(e["AARD_50bar_pct"]) - 1) < 1e-6,
          f"{g:<2} AARD at 0.1 and 5 MPa from es_points.csv equal those of es_params.csv")
    for m in MIXTURES:
        k = m.replace(":", "_")
        row[f"effect_model_{k}_pct"] = float(e[f"dp_effect_model_{m}_pct"])
        row[f"effect_data_{k}_pct"] = float(e[f"dp_effect_data_{m}_pct"])
        row[f"ratio_{k}"] = row[f"effect_model_{k}_pct"] / row[f"effect_data_{k}_pct"]
        rows_pt = [r for r in pt if r["candidate"] == g and r["mixture"] == m]
        mean_pt = statistics.fmean(float(r["effect_model_pct"]) for r in rows_pt)
        check(abs(mean_pt - row[f"effect_model_{k}_pct"]) < 1e-6,
              f"{g:<2} {m}: the mean of effect_model_pct of pressure_terms.csv equals the effect of es_params.csv ({mean_pt:.4f} %)")
        c = one(cv, candidate=g, mixture=m, T_K=f"{T0:.2f}") if any(r["T_K"] == f"{T0:.2f}" for r in cv) else \
            next(r for r in cv if r["candidate"] == g and r["mixture"] == m and abs(float(r["T_K"]) - T0) < 1e-6)
        row[f"cp_res_{k}_313"] = float(c["cp_res_J_mol_K"])
        row[f"cv_res_{k}_313"] = float(c["cv_res_J_mol_K"])
        row[f"cv_assoc_{k}_313"] = float(c["cv_assoc_J_mol_K"])
        row[f"cv_chain_{k}_313"] = float(c["cv_chain_J_mol_K"])
        row[f"cp_minus_cv_{k}_313"] = float(c["cp_minus_cv_res_J_mol_K"])
        q = next(r for r in eos if r["candidate"] == g and r["mixture"] == m and float(r["p_Pa"]) == 1e5 and abs(float(r["T_K"]) - T0) < 1e-6)
        row[f"s_res_{k}_313"] = float(q["s_res_J_mol_K"])
        row[f"s_s_{k}_313"] = float(q["s_s"])
        r2 = next(r for r in pt if r["candidate"] == g and r["mixture"] == m and abs(float(r["T_K"]) - T0) < 1e-6)
        row[f"dTdp_sres_{k}_313"] = float(r2["dTdp_sres_K_MPa"])
        row[f"alpha_p_{k}_313"] = float(r2["alpha_p_1_K"])
        row[f"kappa_T_{k}_313"] = float(r2["kappa_T_1_Pa"])
    row["cond"] = float(one(cond, candidate=g)["sv1"]) / float(one(cond, candidate=g)["sv8"])
    row["fallback"] = any(r["fallback"] == "true" for r in zd if r["candidate"] == g)
    s = one(sc, source="group", id=g)
    row["AARD_5_exact_fit_pct"] = float(s["AARD_5MPa_pct"])
    row["Phi_eta_5_exact_fit"] = float(s["Phi_eta_5"])
    out.append(row)

cols = list(out[0].keys())
with open(os.path.join(CSV, "groups_summary.csv"), "w", newline="", encoding="utf-8") as f:
    f.write("# The seven groups: criteria of the framework (parameter_sets.csv) and entropy scaling of the viscosity, by tools/groups_summary.py\n")
    f.write("# Phi_eta: sum over 1:1 and 1:2 of the mean of [ln(eta_calc/eta_exp)]^2 (01: 0.1 MPa, fitted; 5: 5 MPa, predicted); AARD, MAXD, MRD: mean absolute, largest absolute and mean relative deviation in %\n")
    f.write("# effect: mean over the temperatures of 100 [eta(5 MPa)/eta(0.1 MPa) - 1]; ratio = model/data; *_313: LM:CA 1:1 or 1:2 at 313.15 K and 0.1 MPa (cp, cv in J/mol/K; dTdp_sres, alpha_p, kappa_T at 2.55 MPa)\n")
    f.write("# cond: condition number of the design matrix of the eight alphas; *_exact_fit: the relation of tools/scan_pressure_effect.jl with an exact fit at 0.1 MPa\n")
    w = csv.DictWriter(f, fieldnames=cols, lineterminator="\n")
    w.writeheader()
    for r in out:
        w.writerow({k: (f"{v:.10g}" if isinstance(v, float) else v) for k, v in r.items()})

print("\nGroup | meets | Phi_rho/ref | X     | kT max|RD| | Phi_eta 0.1 | AARD 0.1 | Phi_eta 5 | AARD 5 | effect 1:1 / 1:2 (ratio) | c_p,res 313 | c_v,assoc 313 (1:1)")
for r in out:
    print(f"{r['group']:<5} | {r['meets_all_criteria']:<5} | {r['S_over_S_ref']:11.3f} | {r['X_all']:.3f} | {r['RDkT_maxabs']:10.2f} | "
          f"{r['Phi_eta_01']:11.2e} | {r['AARD_01_pct']:8.3f} | {r['Phi_eta_5']:9.2e} | {r['AARD_5_pct']:6.2f} | "
          f"{r['effect_model_1_1_pct']:5.2f} / {r['effect_model_1_2_pct']:5.2f} ({r['ratio_1_1']:.2f}/{r['ratio_1_2']:.2f}) | "
          f"{r['cp_res_1_1_313']:5.1f} / {r['cp_res_1_2_313']:5.1f} | {r['cv_assoc_1_1_313']:6.1f}")
d = out[0]
print(f"data  | measured effect {d['effect_data_1_1_pct']:.2f} / {d['effect_data_1_2_pct']:.2f} %")
print("\nAll checks passed:", ok_all)
