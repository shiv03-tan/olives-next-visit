"""Checks on the unstable-eye result. Usage: python 04_robustness.py olives_eye_visit_table.csv (run 03 first)."""
import sys, importlib.util
from pathlib import Path
import numpy as np, pandas as pd
spec = importlib.util.spec_from_file_location("r", Path(__file__).with_name("03_paper_results.py"))
r = importlib.util.module_from_spec(spec); spec.loader.exec_module(r)
d, x = r.load(sys.argv[1]); T = "CST"; cur = x.CST.values.astype(float); y = x.next_CST.values
folds = sorted(x.fold.unique()); P = {"Persistence": cur, "Mean of last 2 visits": (x.CST + x.prev_CST).values / 2}
one = np.zeros(len(x))                                  # one parameter: next = current + b * last change
for f in folds:
    te = (x.fold == f).values; a = x.CST_change_prev.values
    b = (a[~te] * (y - cur)[~te]).sum() / (a[~te] ** 2).sum(); one[te] = cur[te] + b * a[te]; print(f"fold {f}: b = {b:.3f}")
P["Last change only (1 parameter)"] = one
for name, mk in r.MODELS.items():
    p = np.zeros(len(x))
    for f in folds:
        te = (x.fold == f).values; p[te] = r.fit_predict(mk, x, ~te, te, T, True)
    P[name + " (change)"] = p
size = np.fmax((x.CST - x.prev_CST).abs() / x.prev_CST, (x.prev_CST - x.prev2_CST).abs() / x.prev2_CST).values
has = x.prev2_CST.notna().values; trex = (x.trial == "TREX-DME").values; res = []
G = {}
for t in [.05, .10, .15, .20]:
    G[f"unstable >= {t:.0%}"] = has & (size >= t); G[f"stable < {t:.0%}"] = has & (size < t)
u = has & (size >= .10); s = has & (size < .10); early = (x.weeks_from_baseline <= 16).values
G.update({"unstable, TREX-DME": u & trex, "stable, TREX-DME": s & trex, "unstable, PRIME": u & ~trex, "stable, PRIME": s & ~trex,
          "unstable, first 16 weeks": u & early, "unstable, after 16 weeks": u & ~early})
for g, m in G.items():
    res += [dict(group=g, model=k, **r.row(x, m, p, T)) for k, p in P.items()]
tr = ~trex; q = {"Persistence": cur}
for name, mk in r.MODELS.items():
    p = np.full(len(x), np.nan); p[trex] = r.fit_predict(mk, x, tr, trex, T, True, r.SHARED); q[name + " (change)"] = p
for g, m in {"PRIME to TREX-DME, unstable": u & trex, "PRIME to TREX-DME, stable": s & trex}.items():
    res += [dict(group=g, model=k, **r.row(x, m, p, T)) for k, p in q.items()]
# is the unstable-minus-stable difference in gain itself clear? patient-level bootstrap
code, ids = pd.factorize(x.Patient_ID); pick = np.random.RandomState(0).randint(0, len(ids), (r.B, len(ids)))
for k in P:
    if k == "Persistence": continue
    gain = np.abs(P[k] - y) - np.abs(cur - y); v = []
    for m in (u, s):
        v.append(np.bincount(code, gain * m)[pick].sum(1) / np.bincount(code, m)[pick].sum(1))
    lo, hi = np.percentile(v[0] - v[1], [2.5, 97.5]); print(f"{k}: unstable minus stable gain {gain[u].mean()-gain[s].mean():.2f} ({lo:.2f} to {hi:.2f})")
R = pd.DataFrame(res).round(3); R.to_csv("paper_results/robustness.csv", index=False)
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 200)
print(R[["group", "model", "pairs", "eyes", "patients", "MAE", "diff_vs_persistence", "diff_lo", "diff_hi", "skill"]].to_string())
