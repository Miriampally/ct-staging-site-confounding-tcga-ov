"""For patients in need_download.csv: list CT series on TCIA, pick a candidate main series,
write series_candidates.csv (all series) and download_picks.tcia (for NBIA Data Retriever).
Usage: python pick_series.py need_download.csv"""
import sys, csv, re, requests, collections
need = [r["patient"] for r in csv.DictReader(open(sys.argv[1]))]
r = requests.get("https://services.cancerimagingarchive.net/nbia-api/services/v1/getSeries",
                 params={"Collection": "TCGA-OV", "Modality": "CT", "format": "json"}, timeout=300)
r.raise_for_status()
by = collections.defaultdict(list)
for s in r.json():
    if s["PatientID"] in need: by[s["PatientID"]].append(s)
BAD = re.compile(r"scout|locali[sz]er|topogram|dose|report|scanogram|coronal|sagittal|mpr|bone|lung", re.I)
def num(x):
    try: return int(x)
    except: return 0
picks = []
with open("series_candidates.csv", "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["patient","pick","series_uid","description","images","date","body_part","protocol","size_mb"])
    for pid in need:
        ss = by.get(pid, [])
        ok = [s for s in ss if num(s.get("ImageCount")) >= 40 and not BAD.search(s.get("SeriesDescription") or "")]
        best = max(ok, key=lambda s: num(s.get("ImageCount")), default=None)
        if best: picks.append(best["SeriesInstanceUID"])
        for s in ss:
            w.writerow([pid, "PICK" if s is best else "", s["SeriesInstanceUID"], s.get("SeriesDescription"),
                        s.get("ImageCount"), s.get("StudyDate") or s.get("SeriesDate"), s.get("BodyPartExamined"),
                        s.get("ProtocolName"), round(num(s.get("FileSize"))/1e6, 1)])
        print(pid, "series:", len(ss), "| pick:", (best or {}).get("SeriesDescription"), (best or {}).get("ImageCount"))
with open("download_picks.tcia", "w") as fh:
    fh.write("downloadServerUrl=https://public.cancerimagingarchive.net/nbia-download/servlet/DownloadServlet\n"
             "includeAnnotation=true\nnoOfrRetry=4\nDatabaseName=nbiaDatabase\nListOfSeriesToDownload=\n")
    fh.write("\n".join(picks) + "\n")
print("\npatients with a pick:", len(picks), "of", len(need))
