#!/usr/bin/env python3
"""
Add Mantel-Haenszel 95% confidence intervals to the heavy-chain table.

Reads the stratum 2x2 tables written by analyze_K31E_DDS_heavy_chain_final.py,
recomputes the MH odds ratio as a check against the stored value, then adds
the interval and both forms of the test.

    python3 mh_confint.py [outdir]

Default outdir: K31E_DDS_heavy_chain_final
"""

import csv
import math
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from statsmodels.stats.contingency_tables import StratifiedTable

out = Path(sys.argv[1] if len(sys.argv) > 1 else "K31E_DDS_heavy_chain_final")
strat_path = out / "K31E_DDS_stratum_tables.tsv"
stats_path = out / "K31E_DDS_heavy_chain_stats.tsv"

# ---- stratum tables, in file order -----------------------------------
tables, order = defaultdict(list), []
with strat_path.open() as f:
    for row in csv.DictReader(f, delimiter="\t"):
        feat = row["feature"]
        if feat not in tables:
            order.append(feat)
        cpos, cneg = int(row["case_pos"]), int(row["case_neg"])
        bpos, bneg = int(row["bg_pos"]), int(row["bg_neg"])
        # same filter the original analysis applied
        if (cpos + cneg) > 0 and (bpos + bneg) > 0:
            tables[feat].append([[cpos, cneg], [bpos, bneg]])

# ---- stored values, to verify reproduction ---------------------------
stored = {}
with stats_path.open() as f:
    for row in csv.DictReader(f, delimiter="\t"):
        stored[row["feature"]] = (float(row["MH_OR"]), float(row["MH_p"]),
                                  int(row["MH_strata"]))

rows = []
print(f"{'feature':24s} {'MH OR':>8s} {'stored':>8s} {'match':>6s} "
      f"{'95% CI':>16s} {'score P':>9s} {'corr P':>9s} {'k':>3s}")
print("-" * 92)

for feat in order:
    tabs = tables[feat]
    arr = np.array(tabs, dtype=float).transpose(1, 2, 0)
    st = StratifiedTable(arr, shift_zeros=False)

    orv = float(st.oddsratio_pooled)
    try:
        lo, hi = st.oddsratio_pooled_confint()
        lo, hi = float(lo), float(hi)
    except Exception:
        lo = hi = math.nan

    defined = (orv > 0) and np.isfinite(orv) and np.isfinite(lo) and np.isfinite(hi)
    ci = f"{lo:.2f}–{hi:.2f}" if defined else "undefined"

    p_score = float(st.test_null_odds().pvalue)
    try:
        p_corr = float(st.test_null_odds(correction=True).pvalue)
    except Exception:
        p_corr = math.nan

    s_or, s_p, s_k = stored.get(feat, (math.nan, math.nan, -1))
    ok = "OK" if (abs(orv - s_or) < 1e-6 and len(tabs) == s_k) else "DIFF"

    print(f"{feat:24s} {orv:8.4f} {s_or:8.4f} {ok:>6s} {ci:>16s} "
          f"{p_score:9.4f} {p_corr:9.4f} {len(tabs):3d}")

    # ready-to-paste cell for the manuscript table
    if defined:
        cell = f"{orv:.2f} ({lo:.2f}–{hi:.2f})"
    else:
        cell = "—"
    rows.append([feat, cell, f"{p_score:.3f}" if defined else "—",
                 "yes" if defined else "no events"])

# ---- flag Wald-vs-score disagreement at the boundary -----------------
print()
for feat in order:
    tabs = tables[feat]
    arr = np.array(tabs, dtype=float).transpose(1, 2, 0)
    st = StratifiedTable(arr, shift_zeros=False)
    orv = float(st.oddsratio_pooled)
    if orv <= 0 or not np.isfinite(orv):
        continue
    try:
        lo, hi = (float(v) for v in st.oddsratio_pooled_confint())
    except Exception:
        continue
    p = float(st.test_null_odds().pvalue)
    excl = (lo > 1.0) or (hi < 1.0)
    if excl != (p < 0.05):
        print(f"NOTE  {feat}: interval {'excludes' if excl else 'includes'} 1 "
              f"while score P = {p:.4f}. Wald interval and score test "
              f"disagree near the boundary; report both and say which is which.")

with (out / "K31E_DDS_MH_confint.tsv").open("w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["feature", "MH_OR_95CI", "MH_p", "estimable"])
    w.writerows(rows)
print(f"\nWROTE {out / 'K31E_DDS_MH_confint.tsv'}")
