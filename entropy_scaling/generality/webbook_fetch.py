"""Fetches liquid properties of reference fluids from the NIST Chemistry WebBook (Thermophysical Properties of Fluid
Systems) for the generality test of task 2.8 of reports/2026-11-30-TODO-manuscript-v03-LM-CA.md (group 17).

For each fluid, three isobars in steps of 5 K: 0.1 MPa and 5 MPa in the liquid (density, Cp, Cv, speed of sound,
viscosity), and 1e-4 MPa in the vapor (Cp of the dilute gas, the ideal-gas heat capacity to within the second virial
correction, which is negligible at 100 Pa). The WebBook computes them from the reference equations of state and the
viscosity correlations it cites. The files are saved as fetched (tab-separated), with the URL and the date in
data/PROVENANCE.csv; a file already present is not fetched again.

Run from the entropy_scaling folder (Python 3, standard library only):
    python -I generality/webbook_fetch.py > logs/webbook_fetch.log
"""
import datetime
import os
import time
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
os.makedirs(DATA, exist_ok=True)
URL = ("https://webbook.nist.gov/cgi/fluid.cgi?Action=Data&Wide=on&ID={id}&Type=IsoBar&Digits=7&P={p}&THigh={th}&TLow={tl}"
       "&TInc=5&RefState=DEF&TUnit=K&PUnit=MPa&DUnit=kg%2Fm3&HUnit=kJ%2Fmol&WUnit=m%2Fs&VisUnit=uPa*s&STUnit=N%2Fm")
# fluid: (WebBook ID, lowest and highest temperature of the liquid range used, hydrogen-bonded)
FLUIDS = {
    "water": ("C7732185", 280, 360, True),
    "methanol": ("C67561", 280, 325, True),
    "ethanol": ("C64175", 280, 340, True),
    "hexane": ("C110543", 280, 330, False),
    "heptane": ("C142825", 280, 350, False),
    "octane": ("C111659", 280, 360, False),
    "decane": ("C124185", 280, 360, False),
    "dodecane": ("C112403", 280, 360, False),
    "toluene": ("C108883", 280, 360, False),
    "cyclohexane": ("C110827", 290, 340, False),
}
prov_file = os.path.join(DATA, "PROVENANCE.csv")
prov = {}
if os.path.exists(prov_file):
    for line in open(prov_file, encoding="utf-8").read().splitlines()[1:]:
        prov[line.split(",")[0]] = line
for name, (fid, tl, th, hb) in FLUIDS.items():
    for tag, p in (("p0.1", "0.1"), ("p5", "5"), ("ig", "0.0001")):
        fn = f"{name}_{tag}.tsv"
        path = os.path.join(DATA, fn)
        if os.path.exists(path):
            print("present:", fn)
            continue
        url = URL.format(id=fid, p=p, th=th, tl=tl)
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (research script)"})
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                text = r.read().decode("utf-8", errors="replace")
        except Exception as err:
            print("FAILED:", fn, err)
            continue
        if not text.startswith("Temperature (K)"):
            print("NOT DATA:", fn, text[:120].replace("\n", " "))
            continue
        open(path, "w", encoding="utf-8", newline="\n").write(text)
        prov[fn] = f"{fn},{name},{fid},{p},{tl},{th},{hb},{datetime.date.today()},{url}"
        print(f"fetched: {fn} ({len(text.splitlines()) - 1} rows)")
        time.sleep(2)
with open(prov_file, "w", encoding="utf-8", newline="\n") as f:
    f.write("file,fluid,webbook_id,p_MPa,T_low_K,T_high_K,hydrogen_bonded,date,url\n")
    for k in sorted(prov):
        f.write(prov[k] + "\n")
print("written:", os.path.relpath(prov_file, HERE))
