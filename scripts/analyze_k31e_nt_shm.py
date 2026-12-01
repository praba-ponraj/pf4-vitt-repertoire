#!/usr/bin/env python3

import csv
import gzip
import json
import math
import sys
from pathlib import Path
from collections import Counter

import numpy as np
from scipy.stats import beta, mannwhitneyu
import statsmodels.api as sm
import statsmodels.formula.api as smf

from analyze_paired_iglv321 import (
    aligned_k31e,
    first_call,
    gene_from_call,
)

DATA_DIR = Path(sys.argv[1] if len(sys.argv) > 1 else "paried-naive-human")

# ------------------------------------------------------------
# Helpers
# ------------------------------------------------------------

def read_meta(path):
    with gzip.open(path, "rt", newline="") as f:
        line = f.readline()
    return json.loads(next(csv.reader([line]))[0])


def allele(vcall):
    x = first_call(vcall)
    if "*" not in x:
        return "UNASSIGNED"
    return x.split("*", 1)[1]


def exact_ci(k, n):
    if n == 0:
        return float("nan"), float("nan")

    alpha = 0.05

    lo = 0.0 if k == 0 else beta.ppf(
        alpha / 2, k, n - k + 1
    )

    hi = 1.0 if k == n else beta.ppf(
        1 - alpha / 2, k + 1, n - k
    )

    return lo, hi


def median(x):
    if not x:
        return float("nan")
    return float(np.median(x))


def nt_shm(query, germ):
    """
    Count nucleotide mismatches over callable aligned V-region positions.

    Callable:
      query and germline both A/C/G/T

    Excludes:
      gaps, dots, N, ambiguous bases, other symbols

    Returns:
      callable_nt, mismatches, shm_fraction, shm_percent
    """

    query = (query or "").upper()
    germ = (germ or "").upper()

    callable_nt = 0
    mismatches = 0

    for q, g in zip(query, germ):
        if q not in "ACGT":
            continue
        if g not in "ACGT":
            continue

        callable_nt += 1

        if q != g:
            mismatches += 1

    if callable_nt == 0:
        return None

    frac = mismatches / callable_nt

    return callable_nt, mismatches, frac, 100 * frac


def get_nt_fields(row):
    """
    Handle likely paired OAS field naming.
    """

    candidates = [
        (
            "v_sequence_alignment_light",
            "v_germline_alignment_light"
        ),
        (
            "sequence_alignment_light",
            "germline_alignment_light"
        ),
        (
            "v_sequence_alignment",
            "v_germline_alignment"
        ),
        (
            "sequence_alignment",
            "germline_alignment"
        ),
    ]

    for qf, gf in candidates:
        q = row.get(qf, "") or ""
        g = row.get(gf, "") or ""

        if q and g:
            return q, g, qf, gf

    return "", "", None, None


def classify_dataset(meta):
    author = str(meta.get("Author", ""))
    subject = str(meta.get("Subject", ""))
    btype = str(meta.get("BType", ""))

    # Jaffe Donor-3
    if "Jaffe" in author and subject == "Donor-3":
        if btype == "Naive-B-Cells":
            return "Jaffe_D3", "Naive"
        if btype == "Memory-B-Cells":
            return "Jaffe_D3", "Memory"

    # Phad Donor-1
    if "Phad" in author and subject == "Donor-1":
        if btype == "Memory-B-Cells":
            return "Phad_D1", "Memory"
        if btype == "Plasma-B-Cells":
            return "Phad_D1", "Plasma"

    # Phad Donor-2
    if "Phad" in author and subject == "Donor-2":
        if btype == "Memory-B-Cells":
            return "Phad_D2", "Memory"
        if btype == "Plasma-B-Cells":
            return "Phad_D2", "Plasma"

    return None, None


TARGET_ALLELE = {
    "Jaffe_D3": "02",
    "Phad_D1": "02",
    "Phad_D2": "04",
}


# ------------------------------------------------------------
# Load records
# ------------------------------------------------------------

records = []
field_counter = Counter()
skipped_no_nt = Counter()
skipped_bad_nt = Counter()

for path in sorted(DATA_DIR.glob("*.csv.gz")):

    try:
        meta = read_meta(path)
    except Exception:
        continue

    dataset, compartment = classify_dataset(meta)

    if dataset is None:
        continue

    target_allele = TARGET_ALLELE[dataset]

    with gzip.open(path, "rt", newline="") as h:

        next(h)
        reader = csv.DictReader(h)

        for row in reader:

            vcall = first_call(
                row.get("v_call_light", "")
            )

            if gene_from_call(vcall) != "IGLV3-21":
                continue

            if allele(vcall) != target_allele:
                continue

            k31e = aligned_k31e(row)

            if k31e is None:
                continue

            qnt, gnt, qfield, gfield = get_nt_fields(row)

            if not qnt or not gnt:
                skipped_no_nt[dataset] += 1
                continue

            result = nt_shm(qnt, gnt)

            if result is None:
                skipped_bad_nt[dataset] += 1
                continue

            callable_nt, mismatches, shm_frac, shm_pct = result

            field_counter[(qfield, gfield)] += 1

            records.append({
                "dataset": dataset,
                "compartment": compartment,
                "allele": target_allele,
                "K31E": int(bool(k31e)),
                "callable_nt": callable_nt,
                "nt_mismatches": mismatches,
                "SHM_fraction": shm_frac,
                "SHM_percent": shm_pct,
                "cdr3": row.get("cdr3_aa_light", "") or "",
                "cdr2": row.get("cdr2_aa_light", "") or "",
            })


print("=" * 100)
print("NUCLEOTIDE ALIGNMENT QC")
print("=" * 100)

print("Records retained:", len(records))

print("\nAlignment fields used:")
for k, v in field_counter.most_common():
    print(" ", k, ":", v)

print("\nSkipped for missing nucleotide alignment:")
for k, v in sorted(skipped_no_nt.items()):
    print(" ", k, ":", v)

print("\nSkipped for zero callable nucleotide positions:")
for k, v in sorted(skipped_bad_nt.items()):
    print(" ", k, ":", v)


# ------------------------------------------------------------
# Basic QC by dataset / compartment
# ------------------------------------------------------------

print()
print("=" * 100)
print("NUCLEOTIDE SHM SUMMARY")
print("=" * 100)

for dataset in ["Jaffe_D3", "Phad_D1", "Phad_D2"]:

    print()
    print(dataset, "IGLV3-21*" + TARGET_ALLELE[dataset])

    comps = (
        ["Naive", "Memory"]
        if dataset == "Jaffe_D3"
        else ["Memory", "Plasma"]
    )

    for comp in comps:

        rr = [
            x for x in records
            if x["dataset"] == dataset
            and x["compartment"] == comp
        ]

        if not rr:
            continue

        shm = [x["SHM_percent"] for x in rr]
        kp = [
            x["SHM_percent"]
            for x in rr
            if x["K31E"]
        ]
        kn = [
            x["SHM_percent"]
            for x in rr
            if not x["K31E"]
        ]

        nk = sum(x["K31E"] for x in rr)

        print(
            f"  {comp:8s} "
            f"n={len(rr):5d} "
            f"K31E={nk:4d} "
            f"({100*nk/len(rr):.4f}%) | "
            f"SHM mean={np.mean(shm):.3f}% "
            f"median={np.median(shm):.3f}%"
        )

        if kp and kn:

            U, p = mannwhitneyu(
                kp,
                kn,
                alternative="two-sided"
            )

            print(
                f"           "
                f"K31E+ SHM mean={np.mean(kp):.3f}% "
                f"median={np.median(kp):.3f}% | "
                f"K31E- mean={np.mean(kn):.3f}% "
                f"median={np.median(kn):.3f}% | "
                f"MW p={p:.6g}"
            )


# ------------------------------------------------------------
# SHM bins
# ------------------------------------------------------------

def shm_bin(x):
    if x < 2:
        return "0-<2%"
    if x < 4:
        return "2-<4%"
    if x < 6:
        return "4-<6%"
    if x < 8:
        return "6-<8%"
    if x < 10:
        return "8-<10%"
    return ">=10%"


BIN_ORDER = [
    "0-<2%",
    "2-<4%",
    "4-<6%",
    "6-<8%",
    "8-<10%",
    ">=10%",
]


print()
print("=" * 100)
print("K31E FREQUENCY BY NUCLEOTIDE SHM BURDEN")
print("=" * 100)

bin_rows = []

for dataset in ["Jaffe_D3", "Phad_D1", "Phad_D2"]:

    comps = (
        ["Naive", "Memory"]
        if dataset == "Jaffe_D3"
        else ["Memory", "Plasma"]
    )

    print()
    print(
        dataset,
        "IGLV3-21*" + TARGET_ALLELE[dataset]
    )

    for comp in comps:

        print("\n ", comp)

        rr0 = [
            x for x in records
            if x["dataset"] == dataset
            and x["compartment"] == comp
        ]

        for b in BIN_ORDER:

            rr = [
                x for x in rr0
                if shm_bin(x["SHM_percent"]) == b
            ]

            if not rr:
                continue

            k = sum(x["K31E"] for x in rr)
            n = len(rr)

            lo, hi = exact_ci(k, n)

            print(
                f"    {b:8s} "
                f"{k:3d}/{n:5d} = "
                f"{100*k/n:7.3f}% "
                f"(95% CI {100*lo:.3f}-{100*hi:.3f})"
            )

            bin_rows.append([
                dataset,
                TARGET_ALLELE[dataset],
                comp,
                b,
                n,
                k,
                100*k/n,
                100*lo,
                100*hi,
            ])


# ------------------------------------------------------------
# Logistic regression
# ------------------------------------------------------------

def fit_models(dataset, reference_compartment):

    rr = [
        x.copy()
        for x in records
        if x["dataset"] == dataset
    ]

    if not rr:
        return

    # Center SHM only for numerical stability.
    # A one-unit coefficient still means +1 percentage point SHM.
    shm_mean = np.mean(
        [x["SHM_percent"] for x in rr]
    )

    for x in rr:
        x["SHM_centered"] = (
            x["SHM_percent"] - shm_mean
        )

    import pandas as pd

    df = pd.DataFrame(rr)

    print()
    print("-" * 100)
    print(
        dataset,
        "IGLV3-21*" + TARGET_ALLELE[dataset]
    )
    print("-" * 100)

    # Model 1: SHM + compartment
    formula1 = (
        "K31E ~ SHM_centered + "
        f"C(compartment, Treatment(reference='{reference_compartment}'))"
    )

    try:
        m1 = smf.glm(
            formula=formula1,
            data=df,
            family=sm.families.Binomial()
        ).fit()

        print("\nMODEL 1: K31E ~ SHM + compartment")
        print(m1.summary())

        print("\nOdds ratios:")

        for name, coef in m1.params.items():

            ci = m1.conf_int().loc[name]

            print(
                f"  {name}: "
                f"OR={math.exp(coef):.4f}, "
                f"95% CI "
                f"{math.exp(ci[0]):.4f}-"
                f"{math.exp(ci[1]):.4f}, "
                f"p={m1.pvalues[name]:.6g}"
            )

    except Exception as e:
        print("\nMODEL 1 FAILED:", repr(e))
        m1 = None

    # Model 2: interaction
    formula2 = (
        "K31E ~ SHM_centered * "
        f"C(compartment, Treatment(reference='{reference_compartment}'))"
    )

    try:
        m2 = smf.glm(
            formula=formula2,
            data=df,
            family=sm.families.Binomial()
        ).fit()

        print(
            "\nMODEL 2: "
            "K31E ~ SHM * compartment"
        )

        print(m2.summary())

        print("\nOdds ratios:")

        for name, coef in m2.params.items():

            ci = m2.conf_int().loc[name]

            print(
                f"  {name}: "
                f"OR={math.exp(coef):.4f}, "
                f"95% CI "
                f"{math.exp(ci[0]):.4f}-"
                f"{math.exp(ci[1]):.4f}, "
                f"p={m2.pvalues[name]:.6g}"
            )

    except Exception as e:
        print("\nMODEL 2 FAILED:", repr(e))
        m2 = None


print()
print("=" * 100)
print("LOGISTIC REGRESSION")
print("=" * 100)

# Jaffe may show separation because naive *02 has zero K31E.
# Still attempt it, but interpret cautiously.
fit_models("Jaffe_D3", "Naive")

# Primary mechanistic tests
fit_models("Phad_D1", "Memory")
fit_models("Phad_D2", "Memory")


# ------------------------------------------------------------
# Write record-level data
# ------------------------------------------------------------

with open(
    "K31E_nt_SHM_record_level.tsv",
    "w",
    newline=""
) as f:

    fields = [
        "dataset",
        "compartment",
        "allele",
        "K31E",
        "callable_nt",
        "nt_mismatches",
        "SHM_fraction",
        "SHM_percent",
        "cdr2",
        "cdr3",
    ]

    w = csv.DictWriter(
        f,
        fieldnames=fields,
        delimiter="\t"
    )

    w.writeheader()

    for x in records:
        w.writerow(x)


with open(
    "K31E_nt_SHM_bins.tsv",
    "w",
    newline=""
) as f:

    w = csv.writer(
        f,
        delimiter="\t"
    )

    w.writerow([
        "dataset",
        "allele",
        "compartment",
        "SHM_bin",
        "n",
        "K31E_n",
        "K31E_percent",
        "CI_low_percent",
        "CI_high_percent",
    ])

    w.writerows(bin_rows)


print()
print("=" * 100)
print("OUTPUT")
print("=" * 100)

print("WROTE: K31E_nt_SHM_record_level.tsv")
print("WROTE: K31E_nt_SHM_bins.tsv")
