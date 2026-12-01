#!/usr/bin/env python3

import csv
import gzip
import json
import math
import sys
from pathlib import Path
from collections import defaultdict

from scipy.stats import fisher_exact, mannwhitneyu, beta

from analyze_paired_iglv321 import (
    aligned_k31e,
    first_call,
    gene_from_call,
)

DATA_DIR = Path(sys.argv[1] if len(sys.argv) > 1 else "paried-naive-human")


def read_meta(path):
    with gzip.open(path, "rt", newline="") as f:
        line = f.readline()
    return json.loads(next(csv.reader([line]))[0])


def allele(vcall):
    x = first_call(vcall)
    if "*" not in x:
        return "UNASSIGNED"
    return x.split("*", 1)[1]


def aa_diff_count(seq, germ):
    n = 0
    for g, q in zip(germ, seq):
        if g in "-.X*" or q in "-.X*":
            continue
        if g != q:
            n += 1
    return n


def mean(x):
    return sum(x) / len(x) if x else float("nan")


def median(x):
    if not x:
        return float("nan")
    x = sorted(x)
    n = len(x)
    if n % 2:
        return x[n // 2]
    return (x[n//2 - 1] + x[n//2]) / 2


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


# ------------------------------------------------------------
# Collect Phad IGLV3-21 records
# ------------------------------------------------------------

records = []

for path in sorted(DATA_DIR.glob("*.csv.gz")):

    meta = read_meta(path)

    author = str(meta.get("Author", ""))
    subject = str(meta.get("Subject", ""))
    btype = str(meta.get("BType", ""))

    if "Phad" not in author:
        continue

    if subject not in {"Donor-1", "Donor-2"}:
        continue

    if btype not in {"Memory-B-Cells", "Plasma-B-Cells"}:
        continue

    with gzip.open(path, "rt", newline="") as h:

        next(h)
        reader = csv.DictReader(h)

        for row in reader:

            vcall = first_call(row.get("v_call_light", ""))

            if gene_from_call(vcall) != "IGLV3-21":
                continue

            k = aligned_k31e(row)

            if k is None:
                continue

            saa = row.get(
                "v_sequence_alignment_aa_light", ""
            ) or ""

            gaa = row.get(
                "v_germline_alignment_aa_light", ""
            ) or ""

            cdr2 = row.get("cdr2_aa_light", "") or ""
            cdr3 = row.get("cdr3_aa_light", "") or ""

            records.append({
                "subject": subject,
                "BType": btype,
                "allele": allele(vcall),
                "v_call": vcall,
                "K31E": bool(k),
                "DDS": cdr2 == "DDS",
                "E_DDS": bool(k) and cdr2 == "DDS",
                "cdr2": cdr2,
                "cdr3": cdr3,
                "AA_diff": aa_diff_count(saa, gaa),
            })


print("Total Phad IGLV3-21 records:", len(records))


# ------------------------------------------------------------
# Summarize strata
# ------------------------------------------------------------

def summarize(rr):

    total = len(rr)
    kp = [x for x in rr if x["K31E"]]
    kn = [x for x in rr if not x["K31E"]]
    dds = [x for x in rr if x["DDS"]]
    edds = [x for x in rr if x["E_DDS"]]

    allmut = [x["AA_diff"] for x in rr]
    kpmut = [x["AA_diff"] for x in kp]
    knmut = [x["AA_diff"] for x in kn]

    cdr3 = set(
        x["cdr3"] for x in kp
        if x["cdr3"]
    )

    lo, hi = exact_ci(len(kp), total)

    if kpmut and knmut:
        u, p = mannwhitneyu(
            kpmut,
            knmut,
            alternative="two-sided"
        )
    else:
        u, p = float("nan"), float("nan")

    return {
        "total": total,
        "K31E": len(kp),
        "K31E_pct": 100 * len(kp) / total if total else 0,
        "CI_lo": 100 * lo,
        "CI_hi": 100 * hi,
        "DDS": len(dds),
        "DDS_pct": 100 * len(dds) / total if total else 0,
        "E_DDS": len(edds),
        "E_DDS_pct": 100 * len(edds) / total if total else 0,
        "distinct_K31E_CDRL3": len(cdr3),

        "all_mean": mean(allmut),
        "all_median": median(allmut),

        "K31E_mean": mean(kpmut),
        "K31E_median": median(kpmut),

        "nonK_mean": mean(knmut),
        "nonK_median": median(knmut),

        "MW_U": u,
        "MW_p": p,
    }


# ------------------------------------------------------------
# Determine allele inventory
# ------------------------------------------------------------

alleles = defaultdict(set)

for x in records:
    alleles[x["subject"]].add(x["allele"])


print()
print("=" * 115)
print("PHAD DONOR x COMPARTMENT x IGLV3-21 ALLELE")
print("=" * 115)


output_rows = []

for subject in ["Donor-1", "Donor-2"]:

    print()
    print("#" * 115)
    print(subject)
    print("#" * 115)

    subject_alleles = sorted(alleles[subject])

    # ALL first
    for al in ["ALL"] + subject_alleles:

        print()
        print(f"ALLELE: {al}")
        print("-" * 115)

        for btype in ["Memory-B-Cells", "Plasma-B-Cells"]:

            rr = [
                x for x in records
                if x["subject"] == subject
                and x["BType"] == btype
                and (al == "ALL" or x["allele"] == al)
            ]

            if not rr:
                continue

            s = summarize(rr)

            print(
                f"{btype:18s} "
                f"n={s['total']:5d} | "
                f"K31E={s['K31E']:4d} "
                f"({s['K31E_pct']:7.3f}%; "
                f"CI {s['CI_lo']:.3f}-{s['CI_hi']:.3f}) | "
                f"DDS={s['DDS']:4d} ({s['DDS_pct']:7.3f}%) | "
                f"E+DDS={s['E_DDS']:3d} ({s['E_DDS_pct']:7.3f}%) | "
                f"K31E_CDRL3={s['distinct_K31E_CDRL3']:3d}"
            )

            print(
                f"{'':18s} "
                f"AA mutations ALL "
                f"mean={s['all_mean']:.2f} "
                f"median={s['all_median']:.2f} | "
                f"K31E+ mean={s['K31E_mean']:.2f} "
                f"median={s['K31E_median']:.2f} | "
                f"K31E- mean={s['nonK_mean']:.2f} "
                f"median={s['nonK_median']:.2f} | "
                f"MW p={s['MW_p']:.4g}"
            )

            output_rows.append([
                subject,
                btype,
                al,
                s["total"],
                s["K31E"],
                f"{s['K31E_pct']:.8f}",
                f"{s['CI_lo']:.8f}",
                f"{s['CI_hi']:.8f}",
                s["DDS"],
                f"{s['DDS_pct']:.8f}",
                s["E_DDS"],
                f"{s['E_DDS_pct']:.8f}",
                s["distinct_K31E_CDRL3"],
                f"{s['all_mean']:.6f}",
                f"{s['all_median']:.6f}",
                f"{s['K31E_mean']:.6f}",
                f"{s['K31E_median']:.6f}",
                f"{s['nonK_mean']:.6f}",
                f"{s['nonK_median']:.6f}",
                s["MW_U"],
                s["MW_p"],
            ])


# ------------------------------------------------------------
# Memory vs plasma K31E Fisher tests
# ------------------------------------------------------------

print()
print("=" * 115)
print("MEMORY vs PLASMA K31E FREQUENCY")
print("=" * 115)

for subject in ["Donor-1", "Donor-2"]:

    print()
    print(subject)

    for al in ["ALL"] + sorted(alleles[subject]):

        mem = [
            x for x in records
            if x["subject"] == subject
            and x["BType"] == "Memory-B-Cells"
            and (al == "ALL" or x["allele"] == al)
        ]

        pla = [
            x for x in records
            if x["subject"] == subject
            and x["BType"] == "Plasma-B-Cells"
            and (al == "ALL" or x["allele"] == al)
        ]

        if not mem or not pla:
            continue

        mk = sum(x["K31E"] for x in mem)
        pk = sum(x["K31E"] for x in pla)

        table = [
            [pk, len(pla) - pk],
            [mk, len(mem) - mk],
        ]

        OR, p = fisher_exact(
            table,
            alternative="two-sided"
        )

        print(
            f"  {al:10s} "
            f"Memory {mk}/{len(mem)} "
            f"({100*mk/len(mem):.3f}%) -> "
            f"Plasma {pk}/{len(pla)} "
            f"({100*pk/len(pla):.3f}%) | "
            f"OR={OR:.3f} | p={p:.6g}"
        )


# ------------------------------------------------------------
# Mutation burden change memory -> plasma
# ------------------------------------------------------------

print()
print("=" * 115)
print("OVERALL AA MUTATION BURDEN: MEMORY vs PLASMA")
print("=" * 115)

for subject in ["Donor-1", "Donor-2"]:

    print()
    print(subject)

    for al in ["ALL"] + sorted(alleles[subject]):

        mem = [
            x["AA_diff"] for x in records
            if x["subject"] == subject
            and x["BType"] == "Memory-B-Cells"
            and (al == "ALL" or x["allele"] == al)
        ]

        pla = [
            x["AA_diff"] for x in records
            if x["subject"] == subject
            and x["BType"] == "Plasma-B-Cells"
            and (al == "ALL" or x["allele"] == al)
        ]

        if not mem or not pla:
            continue

        U, p = mannwhitneyu(
            pla,
            mem,
            alternative="two-sided"
        )

        print(
            f"  {al:10s} "
            f"Memory mean={mean(mem):.2f}, median={median(mem):.2f} | "
            f"Plasma mean={mean(pla):.2f}, median={median(pla):.2f} | "
            f"MW p={p:.6g}"
        )


# ------------------------------------------------------------
# Write table
# ------------------------------------------------------------

outfile = "Phad_K31E_allele_compartment_mutation.tsv"

with open(outfile, "w", newline="") as f:

    w = csv.writer(f, delimiter="\t")

    w.writerow([
        "Subject",
        "BType",
        "Allele",
        "IGLV321_total",
        "K31E_n",
        "K31E_percent",
        "K31E_CI_low_percent",
        "K31E_CI_high_percent",
        "DDS_n",
        "DDS_percent",
        "E_DDS_n",
        "E_DDS_percent",
        "distinct_K31E_CDRL3",
        "AA_mut_all_mean",
        "AA_mut_all_median",
        "AA_mut_K31E_mean",
        "AA_mut_K31E_median",
        "AA_mut_nonK31E_mean",
        "AA_mut_nonK31E_median",
        "K31E_vs_nonK_MW_U",
        "K31E_vs_nonK_MW_p",
    ])

    w.writerows(output_rows)


print()
print("WROTE:", outfile)
