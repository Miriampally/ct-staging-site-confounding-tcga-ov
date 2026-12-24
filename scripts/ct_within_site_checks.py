"""
Within-site test: do the CT features separate EARLY from ADVANCED *beyond* tissue source site?
Internal 33-patient table only; the six external patients are not read.

Usage:
  python ct_within_site_checks.py "<path to ...MODELING_READY_DATASET.csv>" --perms 500

Method
 1. Repeated 10x5 stratified CV on all 33 patients (same as before), out-of-fold score per patient (mean over repeats).
 2. Stratified AUC = share of EARLY-vs-ADVANCED patient pairs, counted only WITHIN the same site, in which the
    ADVANCED patient gets the higher score (ties = 0.5). Sites with only one class add no pairs.
 3. Null = labels permuted WITHIN each site (keeps the site-stage association), full CV repeated each time.
    A model that only reads site gets a stratified AUC near 0.5 and no p-value below 0.05.
Positive class = ADVANCED.
"""
import argparse
import numpy as np, pandas as pd
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from joblib import Parallel, delayed

ap = argparse.ArgumentParser()
ap.add_argument("csv"); ap.add_argument("--perms", type=int, default=500); ap.add_argument("--jobs", type=int, default=-1)
ap.add_argument("--drop-alt-route", action="store_true")
a = ap.parse_args()

df = pd.read_csv(a.csv, encoding="utf-8-sig").dropna(subset=["endpoint"]).reset_index(drop=True)
if a.drop_alt_route:
    df = df[df["voxel_count"].round() != 1048576].reset_index(drop=True)
    print("dropped alternative-route patients; remaining:", len(df))
y = (df["endpoint"].str.upper() == "ADVANCED").astype(int).values
site = df["tcga_patient_id"].astype(str).str.split("-").str[1].values
feat = [c for c in df.columns if c not in ("tcga_patient_id", "endpoint")]
GEOM = [c for c in ["volume_dim_x", "volume_dim_y", "volume_dim_z", "voxel_count"] if c in feat]
EXTR = [c for c in ["intensity_min", "intensity_max", "frac_lt_neg1000", "frac_ge_1000", "grad_max"] if c in feat]
SETS = {
    "all 91 features": df[feat].values,
    "all minus geometry+extremes (9)": df[[c for c in feat if c not in GEOM + EXTR]].values,
    "geometry+extremes only (9)": df[GEOM + EXTR].values,
}

def model():
    return make_pipeline(StandardScaler(), SVC(kernel="rbf", C=1.0, gamma="scale", class_weight="balanced"))

def oof_scores(X, yy):
    rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=42)
    oof = np.zeros((10, len(yy)))
    for k, (tr, te) in enumerate(rskf.split(X, yy)):
        oof[k // 5, te] = model().fit(X[tr], yy[tr]).decision_function(X[te])
    return oof.mean(axis=0)

def strat_auc(score, yy):
    num = den = 0.0
    for s in np.unique(site):
        m = site == s
        e, d = score[m & (yy == 0)], score[m & (yy == 1)]
        for ev in e:
            num += np.sum(d > ev) + 0.5 * np.sum(d == ev)
            den += len(d)
    return num / den if den else np.nan

def perm_once(X, seed):
    rng = np.random.RandomState(seed)
    yp = y.copy()
    for s in np.unique(site):
        idx = np.where(site == s)[0]
        yp[idx] = rng.permutation(y[idx])
    return strat_auc(oof_scores(X, yp), yp)

pairs = {s: int(((site == s) & (y == 0)).sum() * ((site == s) & (y == 1)).sum()) for s in np.unique(site)}
print("EARLY x ADVANCED pairs available within each site:", pairs, "total", sum(pairs.values()))

rows = []
for name, X in SETS.items():
    sc = oof_scores(X, y)
    obs = strat_auc(sc, y)
    ps = {}
    for s in np.unique(site):
        m = site == s
        if (y[m] == 0).any() and (y[m] == 1).any():
            from sklearn.metrics import roc_auc_score
            ps[s] = round(roc_auc_score(y[m], sc[m]), 3)
    null = np.array(Parallel(n_jobs=a.jobs)(delayed(perm_once)(X, 5000 + i) for i in range(a.perms)))
    p = (1 + np.sum(null >= obs)) / (1 + len(null))
    rows.append(dict(feature_set=name, within_site_AUC=round(obs, 3), per_site_AUC=str(ps),
                     null_mean=round(float(null.mean()), 3), null_97_5=round(float(np.percentile(null, 97.5)), 3),
                     perm_p_within_site=round(float(p), 3)))
    print(rows[-1], flush=True)

out = pd.DataFrame(rows); out.to_csv("within_site_summary.csv", index=False)
print("\n", out.to_string(index=False))
