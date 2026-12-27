"""Download TCIA series listed in series_choices_expansion.csv (public TCGA-OV data).
Usage: python download_series.py series_choices_expansion.csv "D:\\path\\CMB_OV_expansion_DICOM"
Saves <out>/<patient>/<series_uid>/*.dcm. Safe to re-run: finished series are skipped."""
import sys, os, csv, io, zipfile, time, requests
src, out = sys.argv[1], sys.argv[2]
URL = "https://services.cancerimagingarchive.net/nbia-api/services/v1/getImage"
rows = list(csv.DictReader(open(src)))
ok = fail = 0
for i, r in enumerate(rows, 1):
    pid, uid = r["tcga_patient_id"], r["series_uid"]
    dest = os.path.join(out, pid, uid)
    if os.path.isdir(dest) and any(f.lower().endswith(".dcm") for f in os.listdir(dest)):
        print(f"[{i}/{len(rows)}] {pid} already done"); ok += 1; continue
    for attempt in range(1, 4):
        try:
            resp = requests.get(URL, params={"SeriesInstanceUID": uid}, stream=True, timeout=600)
            resp.raise_for_status()
            buf = io.BytesIO()
            for chunk in resp.iter_content(1 << 20): buf.write(chunk)
            os.makedirs(dest, exist_ok=True)
            with zipfile.ZipFile(buf) as z: z.extractall(dest)
            n = len([f for f in os.listdir(dest) if f.lower().endswith(".dcm")])
            print(f"[{i}/{len(rows)}] {pid} ok, {n} files, {buf.tell()/1e6:.0f} MB"); ok += 1; break
        except Exception as e:
            print(f"[{i}/{len(rows)}] {pid} attempt {attempt} failed: {e}"); time.sleep(5)
    else:
        fail += 1
print(f"\nDONE. ok={ok} failed={fail}")
