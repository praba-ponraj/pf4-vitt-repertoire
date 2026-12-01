#!/usr/bin/env python3
"""
Build Figures 1-2 and Tables 1-2 for the K31E manuscript.

    python3 make_displays.py              # everything
    python3 make_displays.py fig1 table2   # just those
    python3 make_displays.py --formats png,pdf   # also write PDF

Every number lives in the DATA block below, with the log file it came from.
Edit the block, rerun. Counts are given as n/N; percentages and exact
Clopper-Pearson confidence intervals are computed, never typed.

Set a count to None to drop that row from a figure without deleting it.

Outputs: PNG (600 dpi) for figures by default, TSV + Markdown for tables.
Add --formats png,pdf,svg for vector copies at submission time.
Requires: matplotlib, scipy.
"""

import argparse
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats

# =====================================================================
# DATA
# =====================================================================

# --- Figure 1 -------------------------------------------------------
# K31E frequency by donor x compartment x allele.
# source: analyze_jaffe_k31e_statistics.log, analyze_phad_k31e_compartments.log
# (study, donor, allele, compartment, k31e_n, total_N)
# None for k31e_n means "not yet extracted" -> row is skipped.
FIG1 = [
    ("Jaffe", "D-3", "*02", "Naive",       0,  3286),
    ("Jaffe", "D-3", "*02", "Unsorted",     6, 2741),
    ("Jaffe", "D-3", "*02", "Memory",      14,  452),
    ("Jaffe", "D-3", "*02", "Plasmablast",  2,   51),
    ("Jaffe", "D-3", "*04", "Naive",        2, 2451),
    ("Jaffe", "D-3", "*04", "Memory",       1,  177),
    ("Phad",  "D-1", "*02", "Memory",      65, 1590),
    ("Phad",  "D-1", "*02", "Plasma",      43,  599),
    ("Phad",  "D-2", "*04", "Memory",      79, 1697),
    ("Phad",  "D-2", "*04", "Plasma",      33,  267),
    ("Phad",  "D-2", "*01", "Memory",      13,  252),
    ("Phad",  "D-2", "*01", "Plasma",       5,  115),
]

# --- Figure 2, panel A ----------------------------------------------
# Mean V-region nucleotide SHM (%), K31E- vs K31E+.
# source: K31E_nt_SHM_analysis.log
# (short label, K31E- mean, K31E+ mean, n K31E+, P)
SHM_PAIRS = [
    ("Jaffe D-3\n*02 memory", 4.934, 5.859, 14, "0.18"),
    ("Phad D-1\n*02 memory",  4.589, 5.461, 65, "0.015"),
    ("Phad D-1\n*02 plasma",  6.081, 6.824, 43, "0.091"),
    ("Phad D-2\n*04 memory",  4.730, 7.095, 79, "5.6e-9"),
    ("Phad D-2\n*04 plasma",  7.506, 8.576, 33, "0.016"),
]

# --- Figure 2, panel B ----------------------------------------------
# Odds ratios at three levels of inference.
# source: K31E_nt_SHM_analysis.log, K31E_clonality_sensitivity.log
# (group header, [(model, OR, lo, hi, P), ...])
FOREST = [
    ("Phad D-1 *02 · SHM, per +1%", [
        ("Record level",     1.0714, 1.0149, 1.1310, "0.013"),
        ("CDR-L3 clustered", 1.0714, 1.0043, 1.1429, "0.037"),
        ("One per CDR-L3",   1.0284, 0.9610, 1.1005, "0.42"),
    ]),
    ("Phad D-2 *04 · SHM, per +1%", [
        ("Record level",     1.1716, 1.1113, 1.2352, "4.3e-9"),
        ("CDR-L3 clustered", 1.1716, 1.1052, 1.2419, "1.0e-7"),
        ("One per CDR-L3",   1.1123, 1.0433, 1.1858, "0.0011"),
    ]),
    ("Phad D-1 *02 · plasma vs memory", [
        ("Record level",     1.6408, 1.0942, 2.4605, "0.017"),
        ("CDR-L3 clustered", 1.6408, 0.8235, 3.2692, "0.16"),
        ("One per CDR-L3",   1.2607, 0.7533, 2.1098, "0.38"),
    ]),
    ("Phad D-2 *04 · plasma vs memory", [
        ("Record level",     1.8929, 1.2011, 2.9833, "0.006"),
        ("CDR-L3 clustered", 1.8929, 0.9746, 3.6767, "0.060"),
        ("One per CDR-L3",   1.6471, 0.9624, 2.8190, "0.069"),
    ]),
]

# --- Table 1 ---------------------------------------------------------
# Dataset provenance. source: oas_manifest.tsv
# (study, donors, files, sequences, compartments)
# (dataset type, study, donors, data units, sequences, compartments)
TABLE1 = [
    ("Paired BCR", "Jaffe et al., 2022",  "Donor-3",          24, 350209,
     "naive, memory, plasmablast, unsorted"),
    ("Paired BCR", "Phad et al., 2022",   "Donor-1, Donor-2", 42, 205056,
     "memory, plasma"),
    ("Paired BCR", "James et al., 2020",  "390c, 417c",       22,  12103,
     "unsorted"),
    ("Paired BCR", "Eccles et al., 2020", "Healthy-1",         3,    771,
     "RV+ B cells"),
]
TABLE1_BULK = ("Bulk light chain", "Soto et al., 2019", "HIP1, HIP2, HIP3",
               23, 85186188, "unsorted bulk light chain")

# --- Table 2 ---------------------------------------------------------
# source: K31E_DDS_heavy_chain_final.log
DDS_PROVENANCE = [
    ("Jaffe et al., 2022", "Donor-3", "Memory",      "*02",  7),
    ("Jaffe et al., 2022", "Donor-3", "Plasmablast", "*02",  1),
    ("Jaffe et al., 2022", "Donor-3", "Unsorted",    "*02",  3),
    ("Phad et al., 2022",  "Donor-1", "Memory",      "*02", 27),
    ("Phad et al., 2022",  "Donor-1", "Plasma",      "*02", 13),
    ("Phad et al., 2022",  "Donor-2", "Memory",      "*01",  1),
]
DDS_N = 52
DDS_DISTINCT_CDRL3 = 44
DDS_MAX_RECURRENCE = 3

# (feature, case_n, case_N, bg_n, bg_N, pooled_OR, fisher_P,
#  MH_OR, MH_lo, MH_hi, MH_P).  None where no events were observed.
# source: K31E_DDS_heavy_chain_stats.tsv, K31E_DDS_MH_confint.tsv
HEAVY = [
    ("IGHJ3",                   7, 52, 1502, 9477, 0.8259, "0.85",
     0.7653, 0.34, 1.71, "0.52"),
    ("VITT IGHV",              16, 52, 1878, 9477, 1.7984, "0.055",
     1.7653, 0.97, 3.21, "0.059"),
    ("Acidic HCDR3 (>=3 D/E)", 11, 52, 2781, 9477, 0.6460, "0.22",
     0.8370, 0.43, 1.64, "0.61"),
    ("VITT IGHV + IGHJ3",       1, 52,  278, 9477, 0.6488, ">0.99",
     0.5742, 0.08, 4.19, "0.58"),
    ("VITT IGHV + acidic",      3, 52,  601, 9477, 0.9042, ">0.99",
     1.0310, 0.32, 3.34, "0.96"),
    ("IGHJ3 + acidic",          0, 52,  640, 9477, None,  "0.048",
     None,  None, None, None),
    ("All three",               0, 52,  106, 9477, None,  ">0.99",
     None,  None, None, None),
]

# =====================================================================
# STYLE  (Okabe-Ito subset; validated CVD dE 9.6 worst adjacent pair)
# =====================================================================

BLUE, VERM, GREEN, SKY, PURPLE = "#0072B2", "#D55E00", "#009E73", "#56B4E9", "#CC79A7"
INK, MUTED, GRID, FAINT = "#1a1a1a", "#595959", "#d9d9d9", "#f0f0f0"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
    "font.size": 8,
    "axes.labelsize": 8.5, "axes.titlesize": 9.5,
    "xtick.labelsize": 7.5, "ytick.labelsize": 7.5,
    "axes.edgecolor": INK, "axes.linewidth": 0.7,
    "xtick.color": INK, "ytick.color": INK,
    "text.color": INK, "axes.labelcolor": INK,
    "legend.frameon": False, "legend.fontsize": 7.5,
})


SUP = str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻")


def fmt_p(p):
    """'5.6e-9' -> '5.6 \u00d7 10\u207b\u2079'. Plain decimals pass through.

    If the superscript minus renders as a box in your PDF viewer, the font
    lacks U+207B: put "DejaVu Sans" first in font.sans-serif, or swap the
    return below for the mathtext form:
        return f"${m}\\times10^{{{e}}}$"
    """
    if "e" not in p:
        return p
    m, e = p.split("e")
    return f"{m} \u00d7 10{e.translate(SUP)}"


def cp(k, n, conf=0.95):
    """Clopper-Pearson exact interval, returned as percentages."""
    if n == 0:
        return 0.0, 0.0, 0.0
    a = 1 - conf
    lo = 0.0 if k == 0 else stats.beta.ppf(a / 2, k, n - k + 1)
    hi = 1.0 if k == n else stats.beta.ppf(1 - a / 2, k + 1, n - k)
    return 100 * k / n, 100 * lo, 100 * hi


FORMATS = ["png"]          # overridden by --formats
DPI = 600


def save(fig, stem):
    for ext in FORMATS:
        fig.savefig(f"{stem}.{ext}", dpi=DPI, bbox_inches="tight",
                    facecolor="white")
    plt.close(fig)
    print("WROTE " + " / ".join(f"{stem}.{e}" for e in FORMATS))


# =====================================================================
# FIGURE 1
# =====================================================================

def fig1():
    rows = [r for r in FIG1 if r[4] is not None]
    if not rows:
        print("fig1: no rows with counts; fill FIG1", file=sys.stderr)
        return

    labels, pct, lo, hi, cols, ns = [], [], [], [], [], []
    palette = {"Naive": MUTED, "Unsorted": SKY, "Memory": BLUE,
               "Plasma": VERM, "Plasmablast": VERM}

    for study, donor, allele, comp, k, n in rows:
        p, l, h = cp(k, n)
        labels.append(f"{study} {donor} {allele}  ·  {comp}")
        pct.append(p); lo.append(p - l); hi.append(h - p)
        cols.append(palette.get(comp, GREEN))
        ns.append(f"{k}/{n}")

    y = np.arange(len(labels))[::-1]
    fig, ax = plt.subplots(figsize=(6.6, 0.33 * len(labels) + 1.3))
    ax.set_axisbelow(True)
    ax.xaxis.grid(True, color=GRID, lw=0.6)

    for i in range(len(labels)):
        ax.errorbar(pct[i], y[i], xerr=[[lo[i]], [hi[i]]], fmt="none",
                    ecolor=cols[i], elinewidth=1.6, capsize=0, zorder=3)
        ax.plot(pct[i], y[i], "o", color=cols[i], ms=7,
                mec="white", mew=1.3, zorder=4)
        ax.annotate(ns[i], xy=(1.02, y[i]), xycoords=("axes fraction", "data"),
                    ha="left", va="center", fontsize=7, color="black")

    ax.set_yticks(y); ax.set_yticklabels(labels)
    ax.tick_params(axis="y", length=0)
    ax.set_xlabel("K31E frequency (%), with exact 95% CI")
    ax.set_xlim(left=-0.4)
    ax.set_ylim(-0.7, len(labels) - 0.3)
    ax.spines[["top", "right", "left"]].set_visible(False)

    handles = [plt.Line2D([], [], marker="o", ls="", color=c, ms=6.5,
                          mec="white", mew=1.2, label=k)
               for k, c in [("Naive", MUTED), ("Unsorted", SKY),
                            ("Memory", BLUE), ("Plasma / plasmablast", VERM)]]
    ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(1.0, 1.01),
              ncol=4, handletextpad=0.35, columnspacing=1.4)

    save(fig, "Figure1_K31E_compartments")


# =====================================================================
# FIGURE 2
# =====================================================================

def fig2():
    fig = plt.figure(figsize=(7.2, 8.2))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.55], hspace=0.38,
                          left=0.14, right=0.97, top=0.95, bottom=0.07)

    # ---- panel A: dumbbell, strata on x ----------------------------
    ax = fig.add_subplot(gs[0])
    ax.set_axisbelow(True)
    ax.yaxis.grid(True, color=GRID, lw=0.6)

    x = np.arange(len(SHM_PAIRS))
    for i, (lab, neg, pos, n, p) in enumerate(SHM_PAIRS):
        ax.plot([i, i], [neg, pos], "-", color=GRID, lw=3.0,
                solid_capstyle="round", zorder=2)
        ax.plot(i, neg, "o", color="white", mec=MUTED, mew=1.6, ms=7, zorder=4)
        ax.plot(i, pos, "o", color=BLUE, mec="white", mew=1.3, ms=7.5, zorder=4)
        ax.annotate(f"P = {fmt_p(p)}", xy=(i, max(neg, pos) + 0.32), ha="center",
                    va="bottom", fontsize=7, color=INK)
        ax.annotate(f"n = {n}", xy=(i, min(neg, pos) - 0.30), ha="center",
                    va="top", fontsize=6.8, color=INK)

    ax.set_xticks(x)
    ax.set_xticklabels([s[0] for s in SHM_PAIRS], fontsize=7.2,
                       linespacing=1.3)
    ax.set_xlim(-0.55, len(SHM_PAIRS) - 0.45)
    ax.set_ylim(3.9, 9.8)
    ax.set_ylabel("Mean V-region nucleotide SHM (%)")
    ax.set_title("A   K31E and V-region somatic mutation across healthy repertoires",
                 loc="left", fontweight="bold", pad=10)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(handles=[
        plt.Line2D([], [], marker="o", ls="", color="white", mec=MUTED,
                   mew=1.5, ms=6.5, label="K31E negative"),
        plt.Line2D([], [], marker="o", ls="", color=BLUE, mec="white",
                   mew=1.2, ms=6.5, label="K31E positive")],
        loc="upper left", ncol=2, handletextpad=0.35, columnspacing=1.2)

    # ---- panel B: forest -------------------------------------------
    ax2 = fig.add_subplot(gs[1])
    rows, ticks, ticklabels = [], [], []
    y = 0.0
    for gi, (glab, entries) in enumerate(FOREST):
        ticks.append(y); ticklabels.append(glab)   # header row
        rows.append(("header", y, glab))
        y += 1.0
        for model, orv, lo, hi, p in entries:
            rows.append(("data", y, (model, orv, lo, hi, p, gi)))
            ticks.append(y); ticklabels.append("      " + model)
            y += 1.0
        y += 0.45

    TXT_X = 4.6
    ax2.axvline(1.0, color=MUTED, lw=0.9, ls=(0, (4, 3)), zorder=1)
    for gx in (0.75, 1.5, 2, 3, 4):
        ax2.axvline(gx, color=FAINT, lw=0.6, zorder=0)

    for kind, yy, payload in rows:
        if kind == "header":
            continue
        model, orv, lo, hi, p, gi = payload
        sig = lo > 1.0
        col = BLUE if gi < 2 else VERM
        ax2.plot([lo, hi], [yy, yy], "-", color=col, lw=1.8,

                 solid_capstyle="round", zorder=3)
        ax2.plot([orv], [yy], "o", ms=7, zorder=4,
                 color=col if sig else "white", mec=col, mew=1.6)
        ax2.annotate(f"{orv:.2f}  ({lo:.2f}–{hi:.2f})    P = {fmt_p(p)}",
                     xy=(TXT_X, yy), ha="left", va="center",
                     fontsize=7, color=INK)

    ax2.set_yticks(ticks)
    ax2.set_yticklabels(ticklabels, fontsize=7.3)
    for t, (kind, _, _) in zip(ax2.get_yticklabels(), rows):
        if kind == "header":
            t.set_fontweight("bold")
    ax2.tick_params(axis="y", length=0, pad=2)
    ax2.set_ylim(y - 0.45 - 0.6, -0.6)
    ax2.set_xscale("log")
    ax2.set_xlim(0.68, 13.0)
    ax2.set_xticks([0.75, 1, 1.5, 2, 3, 4])
    ax2.set_xticklabels(["0.75", "1", "1.5", "2", "3", "4"])
    ax2.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    ax2.set_xlabel("Odds ratio for K31E (log scale)")
    ax2.set_title("B   Sensitivity analyses accounting for repeated CDR-L3 sequences",
                  loc="left", fontweight="bold", pad=10)
    ax2.spines[["top", "right", "left"]].set_visible(False)
    ax2.spines["bottom"].set_bounds(0.68, 4.0)

    save(fig, "Figure2_K31E_SHM")


# =====================================================================
# TABLES
# =====================================================================

def _emit(stem, header, rows, notes=()):
    with open(f"{stem}.tsv", "w") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            # Markdown emphasis must not leak into a tab-separated file
            f.write("\t".join(str(c).replace("**", "") for c in r) + "\n")
    with open(f"{stem}.md", "w") as f:
        f.write("| " + " | ".join(header) + " |\n")
        f.write("| " + " | ".join("---" for _ in header) + " |\n")
        for r in rows:
            f.write("| " + " | ".join(str(c) for c in r) + " |\n")
        for n in notes:
            f.write(f"\n{n}\n")
    print(f"WROTE {stem}.tsv / .md")


def table1():
    hdr = ["Dataset type", "Study", "Donors", "Data units", "Sequences",
           "Compartments"]
    rows = [[t, s, d, f"{u}", f"{n:,}", c] for t, s, d, u, n, c in TABLE1]
    tot_u = sum(x[3] for x in TABLE1)
    tot_n = sum(x[4] for x in TABLE1)
    rows.append(["Paired BCR", "**Paired total**", "6 individuals",
                 f"{tot_u}", f"{tot_n:,}", ""])
    t, s, d, u, n, c = TABLE1_BULK
    rows.append([t, s, d, f"{u}", f"{n:,}", c])
    _emit("Table1_datasets", hdr, rows, notes=[
        "Paired totals are heavy- and light-chain pairs. The bulk dataset is "
        "light chain only and was analysed separately.",
    ])


def table2():
    hdr = ["Feature", "K31E+DDS n/N (%)", "95% CI (cases)",
           "Matched background n/N (%)", "OR", "Fisher P",
           "MH OR (95% CI)", "MH P"]
    DASH = "—"
    rows = []
    for feat, cn, cN, bn, bN, orv, fp, mh, mlo, mhi, mp in HEAVY:
        p, l, h = cp(cn, cN)
        bp = 100 * bn / bN
        rows.append([
            feat,
            f"{cn}/{cN} ({p:.1f})",
            f"{l:.1f}–{h:.1f}",
            f"{bn}/{bN} ({bp:.1f})",
            f"{orv:.2f}" if orv is not None else DASH,
            fmt_p(fp),
            (f"{mh:.2f} ({mlo:.2f}–{mhi:.2f})"
             if mh is not None else DASH),
            fmt_p(mp) if mp is not None else DASH,
        ])
    prov = "; ".join(f"{st} {dn} {cp_} {al} n={k}"
                     for st, dn, cp_, al, k in DDS_PROVENANCE)
    _emit("Table2_heavy_chain", hdr, rows, notes=[
        f"**Cases** ({DDS_N}): {prov}.",
        f"{DDS_DISTINCT_CDRL3} distinct CDR-L3 amino-acid sequences among "
        f"{DDS_N} receptors; maximum recurrence {DDS_MAX_RECURRENCE}.",
        "**Background**: IGLV3-21 paired receptors from the same donor x "
        "compartment strata, excluding K31E+DDS cases.",
        "MH = Mantel-Haenszel common odds ratio stratified by donor x "
        "compartment, with Robins-Breslow-Greenland confidence limits and "
        "an uncorrected score test. Continuity-corrected P values were "
        "higher for every feature and altered no inference. Seven "
        "comparisons were made; no feature is significant after accounting "
        "for multiplicity. An em dash denotes a feature with no events "
        "among the 52 cases, for which the odds ratio is a boundary value "
        "and the interval is not estimable.",
        "The complete three-feature VITT heavy-chain phenotype occurred in "
        "106/9,477 (1.12%) matched background receptors. Based on the three "
        "background marginal frequencies, 0.92% would be expected under "
        "independence. At the observed 1.12% background frequency, only "
        "0.58 such receptors would be expected among 52 K31E+DDS receptors; "
        "therefore the observed zero is not evidence of depletion.",
    ])


# =====================================================================

TARGETS = {"fig1": fig1, "fig2": fig2, "table1": table1, "table2": table2}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("targets", nargs="*",
                    help="any of: " + ", ".join(TARGETS))
    ap.add_argument("--formats", default="png",
                    help="comma-separated: png, pdf, svg (default: png)")
    ap.add_argument("--dpi", type=int, default=600,
                    help="raster resolution (default: 600)")
    a = ap.parse_args()

    FORMATS[:] = [f.strip().lower() for f in a.formats.split(",") if f.strip()]
    unknown = [f for f in FORMATS if f not in ("png", "pdf", "svg")]
    if unknown:
        ap.error(f"unsupported format(s): {', '.join(unknown)}")
    DPI = a.dpi
    chosen = a.targets or list(TARGETS)
    bad = [t for t in chosen if t not in TARGETS]
    if bad:
        ap.error(f"unknown target(s): {', '.join(bad)}")
    for t in chosen:
        TARGETS[t]()
