# -*- coding: utf-8 -*-
"""
Unified CT rebuild for TCGA-OV staging (all patients, ONE route).
Every patient: raw HU volume + REAL voxel spacing -> clip [-1000,400] ->
resample (mode 'spacing': 3.0/1.5/1.5 mm, axis order z,y,x; mode 'fixed': 64x128x128)
-> the unchanged V4.2 91-feature extractor.

Sources of the raw HU volume:
  * patients listed in --series-csv  : read from DICOM (series chosen by UID)
  * all other patients in --ref-csv  : Stage-17 V1 HU volume (.npy) + its spacing columns
Usage (Command Prompt, venv active):
  python ct_rebuild_unified.py --ref-csv <33 MODELING_READY csv> --v1-summary <stage17V1_volume_summary.csv>
      --dicom-root "<...\\TCGA-OV>" --series-csv series_choices.csv --mode spacing --out out_spacing
"""
import argparse, sys, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy.ndimage import zoom

HU_LOW, HU_HIGH = -1000.0, 400.0
TARGET_SPACING = (3.0, 1.5, 1.5)      # z, y, x  (mm)
TARGET_FIXED = (64, 128, 128)         # z, y, x

# ---------------- V4.2 feature extractor (copied unchanged) ----------------
def safe_stats(x):
    x = np.asarray(x, dtype=np.float64); x = x[np.isfinite(x)]
    if x.size == 0: raise ValueError("No finite voxels available.")
    q = np.percentile(x, [1, 5, 10, 25, 50, 75, 90, 95, 99])
    mean = float(np.mean(x)); std = float(np.std(x))
    if std > 0:
        skew = float(np.mean(((x - mean) / std) ** 3)); kurt = float(np.mean(((x - mean) / std) ** 4) - 3.0)
    else: skew = 0.0; kurt = 0.0
    return {"mean": mean, "std": std, "min": float(np.min(x)), "max": float(np.max(x)),
            "p01": float(q[0]), "p05": float(q[1]), "p10": float(q[2]), "p25": float(q[3]), "p50": float(q[4]),
            "p75": float(q[5]), "p90": float(q[6]), "p95": float(q[7]), "p99": float(q[8]),
            "skewness": skew, "kurtosis_excess": kurt}

def histogram_fractions(x):
    x = np.asarray(x, dtype=np.float64); n = max(len(x), 1)
    bands = {"lt_neg1000": x < -1000, "neg1000_neg500": (x >= -1000) & (x < -500),
             "neg500_neg100": (x >= -500) & (x < -100), "neg100_0": (x >= -100) & (x < 0),
             "zero_100": (x >= 0) & (x < 100), "100_300": (x >= 100) & (x < 300),
             "300_500": (x >= 300) & (x < 500), "500_1000": (x >= 500) & (x < 1000), "ge_1000": x >= 1000}
    return {f"frac_{k}": float(v.sum() / n) for k, v in bands.items()}

def gradient_features(arr):
    a = np.asarray(arr, dtype=np.float32); grads = np.gradient(a)
    mag = np.sqrt(grads[0] ** 2 + grads[1] ** 2 + grads[2] ** 2)
    flat = mag.ravel().astype(np.float64); q = np.percentile(flat, [25, 50, 75, 90, 95, 99])
    return {"grad_mean": float(np.mean(flat)), "grad_std": float(np.std(flat)), "grad_p25": float(q[0]),
            "grad_p50": float(q[1]), "grad_p75": float(q[2]), "grad_p90": float(q[3]), "grad_p95": float(q[4]),
            "grad_p99": float(q[5]), "grad_max": float(np.max(flat))}

def spatial_grid_features(arr):
    a = np.asarray(arr, dtype=np.float32)
    z_e = np.linspace(0, a.shape[0], 4, dtype=int); y_e = np.linspace(0, a.shape[1], 4, dtype=int)
    x_e = np.linspace(0, a.shape[2], 4, dtype=int); out = {}
    for iz in range(3):
        for iy in range(3):
            for ix in range(3):
                b = a[z_e[iz]:z_e[iz+1], y_e[iy]:y_e[iy+1], x_e[ix]:x_e[ix+1]]
                k = f"grid_z{iz+1}_y{iy+1}_x{ix+1}"
                out[f"{k}_mean"] = float(np.mean(b)) if b.size else np.nan
                out[f"{k}_std"] = float(np.std(b)) if b.size else np.nan
    return out

def extract_features(arr):
    arr = np.asarray(arr)
    if arr.ndim != 3 or arr.size == 0 or not np.isfinite(arr).all(): raise ValueError("bad volume")
    x = arr.ravel().astype(np.float64); f = {}
    f["volume_dim_z"], f["volume_dim_y"], f["volume_dim_x"] = (int(s) for s in arr.shape)
    f["voxel_count"] = int(arr.size)
    f.update({f"intensity_{k}": v for k, v in safe_stats(x).items()})
    f.update(histogram_fractions(x)); f.update(gradient_features(arr)); f.update(spatial_grid_features(arr))
    return f

# ---------------- raw HU loaders ----------------
def load_v1(path, sp):
    vol = np.load(path).astype(np.float32)
    if vol.ndim != 3: raise ValueError(f"V1 volume ndim={vol.ndim}")
    return vol, sp   # V1 stores (slices, rows, cols) = (z,y,x); sp already (z,y,x)

def load_dicom_series(pid, uid, root):
    import pydicom
    pdir = Path(root) / pid
    if not pdir.exists(): raise FileNotFoundError(f"no folder {pdir}")
    files = list(pdir.rglob("*.dcm")) or [p for p in pdir.rglob("*") if p.is_file()]
    sl = []
    for fp in files:
        try: ds = pydicom.dcmread(str(fp), force=True)
        except Exception: continue
        if str(getattr(ds, "SeriesInstanceUID", "")) != uid or not hasattr(ds, "PixelData"): continue
        if "LOCALIZER" in [str(t).upper() for t in getattr(ds, "ImageType", [])]: continue
        arr = ds.pixel_array.astype(np.float32)
        hu = arr * float(getattr(ds, "RescaleSlope", 1.0) or 1.0) + float(getattr(ds, "RescaleIntercept", 0.0) or 0.0)
        iop = np.array(getattr(ds, "ImageOrientationPatient", [1,0,0,0,1,0]), float)
        normal = np.cross(iop[:3], iop[3:]); ipp = np.array(getattr(ds, "ImagePositionPatient", [0,0,0]), float)
        sl.append((float(np.dot(ipp, normal)), int(getattr(ds, "InstanceNumber", 0) or 0), hu,
                   [float(v) for v in ds.PixelSpacing]))
    if len(sl) < 5: raise RuntimeError(f"only {len(sl)} slices for series {uid}")
    sl.sort(key=lambda s: (s[0], s[1]))
    shapes = {s[2].shape for s in sl}
    if len(shapes) != 1: raise RuntimeError(f"inconsistent shapes {shapes}")
    pos = np.array([s[0] for s in sl]); dz = np.diff(pos)
    dz = dz[dz > 1e-3]
    if dz.size == 0: raise RuntimeError("no distinct slice positions")
    sz = float(np.median(dz)); sy, sx = sl[0][3]       # PixelSpacing = [row(y), col(x)]
    return np.stack([s[2] for s in sl]).astype(np.float32), (sz, sy, sx)

# ---------------- one standardisation for everyone ----------------
def standardise(vol, sp, mode):
    v = np.clip(vol, HU_LOW, HU_HIGH)
    if mode == "spacing":
        zf = [sp[i] / TARGET_SPACING[i] for i in range(3)]          # (z,y,x) spacing / target (z,y,x)
    else:
        zf = [TARGET_FIXED[i] / v.shape[i] for i in range(3)]
    out = zoom(v, zoom=zf, order=1, mode="nearest", prefilter=False).astype(np.float32)
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref-csv", required=True); ap.add_argument("--v1-summary", required=True)
    ap.add_argument("--dicom-root", required=True); ap.add_argument("--series-csv", required=True)
    ap.add_argument("--mode", choices=["spacing", "fixed"], default="spacing")
    ap.add_argument("--out", required=True); ap.add_argument("--only", default="")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    ref = pd.read_csv(a.ref_csv, dtype=str)[["tcga_patient_id", "endpoint"]]
    ser = pd.read_csv(a.series_csv, dtype=str).fillna("")
    v1 = pd.read_csv(a.v1_summary, dtype=str).fillna("")
    ser["tcga_patient_id"] = ser["tcga_patient_id"].str.strip().str.upper()
    ref["tcga_patient_id"] = ref["tcga_patient_id"].str.strip().str.upper()
    ext = ser[~ser["tcga_patient_id"].isin(ref["tcga_patient_id"])][["tcga_patient_id", "endpoint"]]
    cohort = pd.concat([ref, ext]).drop_duplicates("tcga_patient_id").reset_index(drop=True)
    uid = dict(zip(ser["tcga_patient_id"], ser["series_uid"].str.strip()))
    v1 = v1.set_index(v1["tcga_patient_id"].str.upper())
    if a.only: cohort = cohort[cohort.tcga_patient_id.isin(a.only.split(","))]
    rows, qc = [], []
    for i, r in cohort.iterrows():
        pid, ep = r.tcga_patient_id, r.endpoint.upper(); t0 = time.time()
        try:
            if pid in uid and uid[pid]:
                vol, sp = load_dicom_series(pid, uid[pid], a.dicom_root); src = "DICOM"
            else:
                m = v1.loc[pid]
                if m["status"] != "SUCCESS": raise RuntimeError("V1 status " + m["status"])
                sp = (float(m["spacing_z"]), float(m["spacing_y"]), float(m["spacing_x"]))
                vol, sp = load_v1(m["volume_npy"], sp); src = "V1_NPY"
            std = standardise(vol, sp, a.mode)
            f = extract_features(std)
            rows.append({"tcga_patient_id": pid, "endpoint": ep, **f})
            qc.append({"tcga_patient_id": pid, "source": src, "raw_shape_zyx": "x".join(map(str, vol.shape)),
                       "spacing_zyx_mm": ",".join(f"{s:.4g}" for s in sp), "raw_hu_min": float(vol.min()),
                       "raw_hu_max": float(vol.max()), "std_shape_zyx": "x".join(map(str, std.shape)), "status": "OK"})
            print(f"[{i+1}/{len(cohort)}] {pid} {src} raw {vol.shape} sp {sp} -> {std.shape} ({time.time()-t0:.0f}s)", flush=True)
        except Exception as e:
            qc.append({"tcga_patient_id": pid, "status": f"BLOCKED: {e}"}); print(f"[{i+1}] {pid} BLOCKED: {e}", flush=True)
    pd.DataFrame(qc).to_csv(out / "rebuild_qc.csv", index=False)
    df = pd.DataFrame(rows).sort_values("tcga_patient_id")
    df.to_csv(out / f"REBUILT_FEATURES_{a.mode}.csv", index=False)
    print(f"\nDone. {len(df)} patients, {df.shape[1]-2} features -> {out}")

if __name__ == "__main__":
    main()
