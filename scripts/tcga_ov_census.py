"""Count TCGA-OV patients that have a CT series on TCIA AND a FIGO stage in GDC,
split by tissue source site. Needs internet. Usage: python tcga_ov_census.py
Writes census_patients.csv and census_site_by_stage.csv"""
import requests, csv, json, collections

# 1) FIGO stage from GDC
r = requests.get("https://api.gdc.cancer.gov/cases", params={
    "filters": json.dumps({"op": "in", "content": {"field": "project.project_id", "value": ["TCGA-OV"]}}),
    "fields": "submitter_id,diagnoses.figo_stage",
    "size": "1000", "format": "JSON"}, timeout=120)
r.raise_for_status()
stage = {}
for h in r.json()["data"]["hits"]:
    d = h.get("diagnoses") or [{}]
    stage[h["submitter_id"]] = (d[0].get("figo_stage") or "").strip()
print("GDC patients:", len(stage))

# 2) CT series from TCIA (public NBIA API)
r = requests.get("https://services.cancerimagingarchive.net/nbia-api/services/v1/getSeries",
                 params={"Collection": "TCGA-OV", "Modality": "CT", "format": "json"}, timeout=300)
r.raise_for_status()
ct = collections.defaultdict(int)
for s in r.json():
    ct[s["PatientID"]] += 1
print("Patients with CT on TCIA:", len(ct))

def group(f):
    f = f.upper().replace("STAGE", "").strip()
    if f.startswith(("I ", "IA", "IB", "IC")) or f in ("I", "II") or f.startswith("II"):
        return "EARLY" if not f.startswith("III") else "ADVANCED"
    if f.startswith(("III", "IV")): return "ADVANCED"
    return "UNKNOWN"

rows = []
for pid in sorted(ct):
    f = stage.get(pid, "")
    rows.append([pid, pid.split("-")[1], f, group(f), ct[pid]])
with open("census_patients.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["patient", "site", "figo", "group", "n_ct_series"]); w.writerows(rows)

tab = collections.defaultdict(collections.Counter)
for _, site, _, g, _ in rows: tab[site][g] += 1
with open("census_site_by_stage.csv", "w", newline="") as fh:
    w = csv.writer(fh); w.writerow(["site", "EARLY", "ADVANCED", "UNKNOWN"])
    for s in sorted(tab): w.writerow([s, tab[s]["EARLY"], tab[s]["ADVANCED"], tab[s]["UNKNOWN"]])
tot = collections.Counter(r[3] for r in rows)
print("\nsite  early advanced unknown")
for s in sorted(tab): print(s, tab[s]["EARLY"], tab[s]["ADVANCED"], tab[s]["UNKNOWN"])
print("TOTAL", dict(tot))
