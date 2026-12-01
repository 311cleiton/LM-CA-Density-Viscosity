"""Extracts Table S2 of the Supporting Information of Sas et al. (2021): the properties of DL-menthol + decanoic acid 1:1
([Mth:Dec]) derived from their densities up to 60 MPa (isothermal compressibility, isobaric expansivity, cp - cv and the
internal pressure), for task 2.4 of reports/2026-11-30-TODO-manuscript-v03-LM-CA.md (group 17).

Source (only read): literature/papers_Evalvisc/SI-2021-Sas-High-pressure-densities-and-derived.docx, the fourth table of
the file (Tables S1-S4 follow two tables of figures). The table holds blocks of fourteen pressures, each block with two
temperatures side by side: the values of the first temperature in columns 3-6 and those of the second in columns 7-10
(merged cells repeat a value in the first columns of the last blocks). The script checks the layout and the first and
last values against the table as printed.

Run from the saft folder (Python 3 with python-docx; isolated mode):
    python -I tools/extract_sas.py > logs/extract_sas.log
Writes CSV/sas2021_Mth_Dec.csv.
"""
import os
import re

import docx

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(os.path.dirname(HERE), "literature", "papers_Evalvisc", "SI-2021-Sas-High-pressure-densities-and-derived.docx")
OUT = os.path.join(HERE, "CSV", "sas2021_Mth_Dec.csv")

d = docx.Document(SRC)
caps = [p.text.strip() for p in d.paragraphs if p.text.strip().startswith("Table S")]
assert caps[1].startswith("Table S2. Derived Thermodynamic Properties of [Mth:Dec]"), caps
t = d.tables[3]
rows = [[c.text.strip().replace("\n", " ") for c in r.cells] for r in t.rows]
assert rows[0][2].startswith("κT") and rows[0][6].startswith("κT"), rows[0]
temp = lambda s: float(re.sub(r"[^0-9.]", "", s)) if re.search(r"\d", s) else None
out, T1, T2 = [], None, None
for r in rows[1:]:
    if not r[0] or r[0].startswith("p /"):                   # a header row: the temperatures of the block
        T1, T2 = temp(r[2]), temp(r[6]) if len(r) > 6 else None
        continue
    p = float(r[0])
    for T, k in ((T1, 2), (T2, 6)):
        if T is None or not r[k]:
            continue
        out.append((T, p, float(r[k]), float(r[k + 1]), float(r[k + 2]), float(r[k + 3])))
out.sort()
# checks against the table as printed (first and last rows of the first block, the last block)
get = {(T, p): v for (T, p, *v) in out}
assert get[(293.15, 0.1)] == [0.6785, 0.8168, 0.3202, 352.8]
assert get[(303.15, 60.0)] == [0.4916, 0.6650, 0.2948, 350.1]
assert get[(343.15, 0.1)] == [0.9070, 0.8896, 0.3471, 336.5]
assert get[(413.15, 60.0)] == [0.7504, 0.7039, 0.3181, 327.5]
temps = sorted({T for T, *_ in out})
press = sorted({p for _, p, *_ in out})
assert all(sum(1 for T, p, *_ in out if T == Tk) == len(press) for Tk in temps)
with open(OUT, "w", encoding="utf-8", newline="\n") as f:
    f.write("# Sas et al. (2021), J. Chem. Thermodyn. 162, 106578, Supporting Information Table S2: [Mth:Dec], DL-menthol + decanoic "
            "acid 1:1, properties derived from their densities; extracted by tools/extract_sas.py\n")
    f.write("T_K,p_MPa,kappaT_1_GPa,alpha_1e3_1_K,cp_minus_cv_kJ_kg_K,pint_MPa\n")
    for T, p, k, a, c, pi in out:
        f.write(f"{T:.2f},{p:g},{k:.4f},{a:.4f},{c:.4f},{pi:.1f}\n")
print(f"Sas et al. (2021), Table S2 ([Mth:Dec] 1:1): {len(out)} rows, {len(temps)} temperatures "
      f"({temps[0]:.2f}-{temps[-1]:.2f} K), {len(press)} pressures ({press[0]:g}-{press[-1]:g} MPa); checks passed")
print("written:", os.path.relpath(OUT, HERE))
