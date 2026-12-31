"""Fills Tables 2-4 and the example figure for the OLIVES next-visit paper.

Usage:  python 03_paper_results.py olives_eye_visit_table.csv
Needs:  pip install pandas scikit-learn matplotlib
CPU only. Outputs go to the folder paper_results.
"""
import sys, time, platform
from pathlib import Path
import numpy as np, pandas as pd, sklearn, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.linear_model import Ridge
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor

UNSTABLE = 0.10   # relative CST change that defines "unstable": agree this with a clinician BEFORE running
B = 2000          # patient-level bootstrap samples
FEATS = ["CST", "BCVA", "CST_change_prev", "BCVA_change_prev", "weeks_to_next", "weeks_since_prev",
         "weeks_from_baseline", "CST_baseline", "BCVA_baseline", "is_prime", "arm_GILA", "arm_Monthly", "arm_TREX"]
SHARED = FEATS[:9]   # cross-trial models use only inputs that exist in both trials (no trial or treatment-group flags)
MODELS = {
    "Ridge": lambda: Ridge(alpha=1.0),
    "Gradient boosting": lambda: HistGradientBoostingRegressor(max_depth=3, learning_rate=0.05, max_iter=300, random_state=0),
    "Random forest": lambda: RandomForestRegressor(n_estimators=500, min_samples_leaf=5, random_state=0, n_jobs=-1),
}

def load(path):
    d = pd.read_csv(path).sort_values(["trial", "Eye_ID", "visit_num"]).reset_index(drop=True)
    d["prev2_CST"] = d.groupby(["trial", "Eye_ID"]).CST.shift(2)
    x = d.dropna(subset=["next_CST", "next_BCVA", "weeks_to_next", "prev_CST"]).copy()
    x["is_prime"] = (x.trial == "PRIME").astype(int)
    for a in ["GILA", "Monthly", "TREX"]:
        x[f"arm_{a}"] = (x.arm == a).astype(int)
    missing = x[FEATS].isna().any(axis=1).sum()
    if missing:
        print(f"Dropped {missing} pairs with an unknown previous interval"); x = x.dropna(subset=FEATS)
    c1 = (x.CST - x.prev_CST).abs() / x.prev_CST
    c2 = (x.prev_CST - x.prev2_CST).abs() / x.prev2_CST
    x["stability"] = np.where(x.prev2_CST.isna(), "too few visits",
                              np.where((c1 >= UNSTABLE) | (c2 >= UNSTABLE), "unstable", "stable"))
    return d, x.reset_index(drop=True)

def fit_predict(make, x, tr, te, target, change, feats=FEATS):
    y = x[f"next_{target}"] - (x[target] if change else 0)
    p = make().fit(x.loc[tr, feats], y[tr]).predict(x.loc[te, feats])
    return p + (x.loc[te, target].values if change else 0)

def row(x, mask, pred, target):
    """MAE, paired difference from persistence and skill, with patient-level bootstrap 95% CIs."""
    s = x[mask]; y = s[f"next_{target}"].values; p = pred[mask]
    e, e0 = np.abs(p - y), np.abs(s[target].values - y)
    code, u = pd.factorize(s.Patient_ID)
    n = np.bincount(code); se = np.bincount(code, e); s0 = np.bincount(code, e0)
    pick = np.random.RandomState(0).randint(0, len(u), (B, len(u)))
    N = n[pick].sum(1); m, m0 = se[pick].sum(1) / N, s0[pick].sum(1) / N
    ci = lambda v: np.percentile(v, [2.5, 97.5])
    ok = np.abs(p - y) <= (0.10 * y if target == "CST" else 5)
    out = dict(pairs=len(s), eyes=s.groupby(["trial", "Eye_ID"]).ngroups, patients=len(u), MAE=e.mean())
    out["MAE_lo"], out["MAE_hi"] = ci(m)
    out["diff_vs_persistence"] = e.mean() - e0.mean(); out["diff_lo"], out["diff_hi"] = ci(m - m0)
    out["skill"] = 1 - e.mean() / e0.mean(); out["within_10pct_or_5_letters"] = ok.mean()
    return out

def main(path):
    t0 = time.time(); out = Path("paper_results"); out.mkdir(exist_ok=True)
    d, x = load(path)
    print(f"{len(d)} eye-visits; {len(x)} pairs from {x.groupby(['trial','Eye_ID']).ngroups} eyes, {x.Patient_ID.nunique()} patients")
    assert x.groupby("Patient_ID").fold.nunique().max() == 1, "A patient appears in more than one fold"
    everyone = np.ones(len(x), bool); pooled, cross = [], []; keep = {}
    for target in ["CST", "BCVA"]:
        preds = {"Persistence": x[target].values.astype(float)}
        for name, make in MODELS.items():
            for change in [False, True]:
                p = np.full(len(x), np.nan)
                for f in sorted(x.fold.unique()):
                    te = (x.fold == f).values; p[te] = fit_predict(make, x, ~te, te, target, change)
                preds[name + (" (change)" if change else "")] = p
        keep[target] = preds
        groups = {"All": everyone, "TREX-DME": (x.trial == "TREX-DME").values, "PRIME": (x.trial == "PRIME").values}
        for g in ["stable", "unstable", "too few visits"]:
            groups["Previously " + g] = (x.stability == g).values
        for g, m in groups.items():
            if m.any():
                pooled += [dict(target=target, group=g, model=k, **row(x, m, p, target)) for k, p in preds.items()]
        for a, b in [("PRIME", "TREX-DME"), ("TREX-DME", "PRIME")]:
            tr, te = (x.trial == a).values, (x.trial == b).values
            q = {"Persistence": x[target].values.astype(float)}
            for name, make in MODELS.items():
                for change in [False, True]:
                    p = np.full(len(x), np.nan); p[te] = fit_predict(make, x, tr, te, target, change, SHARED)
                    q[name + (" (change)" if change else "")] = p
            cross += [dict(target=target, train=a, test=b, model=k, **row(x, te, p, target)) for k, p in q.items()]
    P, C = pd.DataFrame(pooled).round(3), pd.DataFrame(cross).round(3)
    P.to_csv(out / "pooled_and_stability.csv", index=False); C.to_csv(out / "cross_trial.csv", index=False)

    # Example eyes: two where the random forest (change) beat persistence most, two where it did worst (at least 6 pairs)
    k = "Random forest (change)"; z = x.assign(pred=keep["CST"][k])
    z["gain"] = (z.CST - z.next_CST).abs() - (z.pred - z.next_CST).abs()
    g = z.groupby(["trial", "Eye_ID"]).gain.agg(["mean", "size"]); g = g[g["size"] >= 6].sort_values("mean")
    picks = list(g.index[-2:][::-1]) + list(g.index[:2])
    fig, ax = plt.subplots(2, 2, figsize=(7, 5))
    for i, (a, key) in enumerate(zip(ax.flat, picks)):
        e = z[(z.trial == key[0]) & (z.Eye_ID == key[1])]; w = e.week + e.weeks_to_next
        a.plot(w, e.next_CST, "o-", color="black", ms=3, label="Measured"); a.plot(w, e.CST, "--", color="#999999", label="Persistence")
        a.plot(w, e.pred, color="#0072B2", label=k)
        a.set_title(f"{'Model better' if i < 2 else 'Model worse'}, {key[0]}", fontsize=9); a.set_xlabel("Study week"); a.set_ylabel("CST (µm)")
    fig.tight_layout(rect=(0, 0.05, 1, 1)); fig.legend(*ax.flat[0].get_legend_handles_labels(), loc="lower center", ncol=3, fontsize=8, frameon=False); fig.savefig(out / "example_eyes.png", dpi=300)

    chk = P[P.group.eq("All") & P.model.isin(["Persistence", "Ridge", "Gradient boosting"])]
    expect = {("CST", "Persistence"): 16.4, ("CST", "Ridge"): 16.7, ("CST", "Gradient boosting"): 17.8,
              ("BCVA", "Persistence"): 2.9, ("BCVA", "Ridge"): 2.9, ("BCVA", "Gradient boosting"): 3.6}
    lines = [f"Pairs: {len(x)} (expected 1308)"]
    for r in chk.itertuples():
        w = expect[(r.target, r.model)]
        lines.append(f"{r.target} {r.model}: {r.MAE:.1f} (expected {w}) {'OK' if abs(r.MAE - w) <= 0.051 else 'DIFFERENT'}")
    lines += [f"Unstable threshold: {UNSTABLE:.0%}", f"Python {platform.python_version()}, pandas {pd.__version__}, "
              f"numpy {np.__version__}, scikit-learn {sklearn.__version__}", f"Runtime: {time.time()-t0:.0f} s on {platform.system()}"]
    (out / "run_check.txt").write_text("\n".join(lines), encoding="utf-8"); print("\n".join(lines)); print("Saved to", out.resolve())

if __name__ == "__main__":
    if len(sys.argv) != 2: sys.exit("Usage: python 03_paper_results.py olives_eye_visit_table.csv")
    main(sys.argv[1])
