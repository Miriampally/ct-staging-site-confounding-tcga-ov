# Lists every CT series (UID, description, slice count) for given patients, so the right one can be copied into series_choices.csv
import sys
from pathlib import Path
from collections import defaultdict
import pydicom
root = Path(sys.argv[1])
for pid in sys.argv[2:]:
    s = defaultdict(lambda: [0, "", ""])
    for fp in (Path(root) / pid).rglob("*"):
        if not fp.is_file(): continue
        try: ds = pydicom.dcmread(str(fp), stop_before_pixels=True, force=True)
        except Exception: continue
        u = str(getattr(ds, "SeriesInstanceUID", ""))
        if not u: continue
        s[u][0] += 1; s[u][1] = str(getattr(ds, "SeriesDescription", "")); s[u][2] = str(getattr(ds, "ProtocolName", ""))
    print(f"\n== {pid} ==")
    for u, (n, d, p) in sorted(s.items(), key=lambda kv: -kv[1][0]):
        print(f"{n:4d} slices | {d} | {p} | {u}")
