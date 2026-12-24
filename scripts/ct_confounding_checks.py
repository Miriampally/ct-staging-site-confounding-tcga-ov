"""
Internal-only confounding checks on the locked 33-patient CT feature table.
Does NOT read or touch the six external patients.

Usage (Command Prompt, venv active):
  python ct_confounding_checks.py "<path to ...MODELING_READY_DATASET.csv>" --perms 200

Positive class = ADVANCED (as in the earlier sensitivity/specificity columns).
AUC is identical whichever class is called positive.
Outputs: confounding_checks_summary.csv and confounding_site_crosstab.csv
in the current folder, and a printed table.
"""
import argparse, sys
import numpy as np, pandas as pd
from sklearn.model_selection import RepeatedStratifiedKFold, LeaveOneOut
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVC
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score, balanced_accuracy_score
from joblib import Parallel, delayed

ap = argparse.ArgumentParser()
ap.add_argument("csv")
ap.add_argument("--perms", type=int, default=200)
ap.add_argument("--jobs", type=int, default=-1)
ap.add_argument("--drop-alt-route", action="store_true",
                help="drop patients whose voxel_count == 1048576 (the 64x128x128 alternative preprocessing route)")
a = ap.parse_args()

df = pd.read_csv(a.csv, encoding="utf-8-sig")
df = df.dropna(subset=["endpoint"]).reset_index(drop=True)
alt = (df["voxel_count"].round() == 1048576).astype(float).values
print(f"patients on the alternative 64x128x128 route: {int(alt.sum())} "
      f"(early {int(((alt==1)&(df['endpoint'].str.upper()=='EARLY')).sum())}, advanced {int(((alt==1)&(df['endpoint'].str.upper()=='ADVANCED')).sum())})")
if a.drop_alt_route:
    df = df[alt == 0].reset_index(drop=True)
    alt = np.zeros(len(df))
    print("dropped alternative-route patients; remaining:", len(df))
y = (df["endpoint"].str.upper() == "ADVANCED").astype(int).values
pid = df["tcga_patient_id"].astype(str)
site = pid.str.split("-").str[1]
feat = [c for c in df.columns if c not in ("tcga_patient_id", "endpoint")]
print(f"patients={len(df)} early={(y==0).sum()} advanced={(y==1).sum()} features={len(feat)}")

# site crosstab
ct = pd.crosstab(site, df["endpoint"])
ct.to_csv("confounding_site_crosstab.csv")
print("\nTissue source site vs stage:\n", ct.to_string())

GEOM = [c for c in ["volume_dim_x", "volume_dim_y", "volume_dim_z", "voxel_count"] if c in feat]
EXTR = [c for c in ["intensity_min", "intensity_max", "frac_lt_neg1000", "frac_ge_1000", "grad_max"] if c in feat]
GEOM_EXTR = GEOM + EXTR
Xsite = pd.get_dummies(site, prefix="site").astype(float)

def svm():
    return make_pipeline(StandardScaler(), SVC(kernel="rbf", C=1.0, gamma="scale", class_weight="balanced"))
def lr():
    return LogisticRegression(C=1.0, class_weight="balanced", max_iter=1000)

SETS = {
    "all 91 features (reference)":              (df[feat].values, svm),
    "all minus geometry (4)":                   (df[[c for c in feat if c not in GEOM]].values, svm),
    "all minus geometry+extremes (9)":          (df[[c for c in feat if c not in GEOM_EXTR]].values, svm),
    "geometry only (4)":                        (df[GEOM].values, svm),
    "geometry+extremes only (9)":               (df[GEOM_EXTR].values, svm),
    "tissue-source site only":                  (Xsite.values, lr),
}
if alt.sum() > 0:
    SETS["preprocessing route flag only (1 binary)"] = (alt.reshape(-1, 1), lr)

def cv_auc(X, make, yy, seed=42):
    rskf = RepeatedStratifiedKFold(n_splits=5, n_repeats=10, random_state=seed)
    fold_aucs, oof = [], np.zeros((10, len(yy)))
    for k, (tr, te) in enumerate(rskf.split(X, yy)):
        m = make().fit(X[tr], yy[tr])
        s = m.decision_function(X[te])
        oof[k // 5, te] = s
        if len(np.unique(yy[te])) == 2:
            fold_aucs.append(roc_auc_score(yy[te], s))
    return float(np.mean(fold_aucs)), np.mean(oof, axis=0)

def lopo(X, make, yy):
    s = np.zeros(len(yy))
    for tr, te in LeaveOneOut().split(X):
        s[te] = make().fit(X[tr], yy[tr]).decision_function(X[te])
    return roc_auc_score(yy, s), balanced_accuracy_score(yy, (s > 0).astype(int))

def one_perm(X, make, seed):
    rng = np.random.RandomState(seed)
    return cv_auc(X, make, rng.permutation(y), seed=42)[0]

rows = []
for name, (X, make) in SETS.items():
    if X.shape[1] == 0:
        continue
    mean_auc, oof_mean = cv_auc(X, make, y)
    pooled = roc_auc_score(y, oof_mean)
    l_auc, l_bal = lopo(X, make, y)
    null = np.array(Parallel(n_jobs=a.jobs)(delayed(one_perm)(X, make, 1000 + i) for i in range(a.perms)))
    p = (1 + np.sum(null >= mean_auc)) / (1 + len(null))
    rows.append(dict(feature_set=name, n_features=X.shape[1], mean_fold_AUC=round(mean_auc, 3),
                     patient_pooled_AUC=round(pooled, 3), LOPO_AUC=round(l_auc, 3),
                     LOPO_balanced_acc=round(l_bal, 3),
                     null_mean=round(null.mean(), 3), null_97_5=round(np.percentile(null, 97.5), 3),
                     perm_p=round(p, 3)))
    print(rows[-1], flush=True)

out = pd.DataFrame(rows)
out.to_csv("confounding_checks_summary.csv", index=False)
print("\n", out.to_string(index=False))
print("\nNote: reference row is my re-implementation (StandardScaler + SVC C=1, gamma=scale, balanced); "
      "it can differ slightly from your V5.26.0 AUC of 0.787. Compare rows against this reference, not against 0.787.")
