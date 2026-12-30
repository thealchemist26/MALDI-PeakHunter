import sys, time, json, requests, collections
sys.path.insert(0, ".")
from msmatchview_core import *
from msmatchview_calibration import *
s = requests.Session(); B = "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound"
def get(url, **k):
    for wait in (0, 3, 8, 15):
        time.sleep(wait + .3)
        r = s.post(url, timeout=120, **k) if k else s.get(url, timeout=60)
        if r.status_code not in (503, 504): return r
    return r
peaks = parse_peaks(open("examples/simulated_fingermark.csv").read())
c = calibrate(peaks, read_ions(REFERENCE_SETS["Skin and fingermark ions (+)"][1])[0])
import csv
T = 5
P = "MolecularFormula,Title,MonoisotopicMass,LiteratureCount,PatentCount,AnnotationTypeCount,Charge,IsotopeAtomCount,CovalentUnitCount"
def search(mz, a, want, label):
    w = mz * T / 1e6; t = time.time()
    r = get(f"{B}/monoisotopic_mass/range/{a.neutral_mass(mz-w):.6f}/{a.neutral_mass(mz+w):.6f}/cids/JSON")
    if r.status_code != 200: print(label, "HTTP", r.status_code, r.text[:150]); return
    cids = r.json()["IdentifierList"]["CID"]; t1 = time.time() - t; props = []
    for i in range(0, len(cids), 2000):
        r = get(f"{B}/cid/property/{P}/JSON", data={"cid": ",".join(map(str, cids[i:i+2000]))})
        if r.status_code != 200: print(label, "props HTTP", r.status_code, r.text[:300]); return
        props += r.json()["PropertyTable"]["Properties"]
    err = lambda p: abs(mz - a.mz(float(p["MonoisotopicMass"]))) / mz * 1e6
    names = {want[0].lower()}
    f = want[1]
    known = [p for p in props if p.get("Title", "").lower() in names]
    old = sorted(props[:1000], key=err)[:5]
    clean = [p for p in props if not p.get("Charge") and not p.get("IsotopeAtomCount") and p.get("CovalentUnitCount", 1) == 1]
    new = sorted(clean, key=lambda p: -(p.get("LiteratureCount") or 0))
    rank = lambda l: next((i for i, p in enumerate(l, 1) if p in known), None)
    print(f"{label}: cids {len(cids)} sorted {cids==sorted(cids)} times {t1:.1f}/{time.time()-t:.1f}s; known in all {bool(known)}, index {[cids.index(p['CID']) for p in known]}, "
          f"rank by error among first 1000 {rank(sorted(props[:1000], key=err))}, by literature {rank(new)} of {len(clean)}; formulas {len({p['MolecularFormula'] for p in clean})}")
    print("   shown now:", [(p.get("Title"), p["MolecularFormula"], round(err(p),1)) for p in old])
    print("   by literature:", [(p.get("Title"), p["MolecularFormula"], p.get("LiteratureCount"), p.get("PatentCount"), p.get("AnnotationTypeCount")) for p in new[:4]], flush=True)
for row in csv.DictReader(open("examples/example_compounds.csv")):
    if row["in_example"] != "yes": continue
    a = ADDUCTS[row["adduct"]]; true = a.mz(monoisotopic_mass(row["formula"]))
    raw = min(peaks, key=lambda p: abs(float(c.correct(p[0])) - true))[0]
    search(float(c.correct(raw)), a, (row["name"], row["formula"]), f"{row['name']} {row['formula']} recalibrated")
    if len(sys.argv) > 1: search(raw, a, (row["name"], row["formula"]), f"{row['name']} as measured")
