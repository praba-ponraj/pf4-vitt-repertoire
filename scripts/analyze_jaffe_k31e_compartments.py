#!/usr/bin/env python3
"""
Reproduce Jaffe Donor-3 IGLV3-21 allele-by-compartment K31E frequencies
used in Figure 1.

Uses the validated germline-aligned K31E caller from
analyze_paired_iglv321.py. No codon-mapping logic is included.

Usage:
    python3 scripts/analyze_jaffe_k31e_compartments.py PAIRED_DIR

Writes:
    Jaffe_K31E_allele_compartment.tsv
"""

import csv
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

from scipy.stats import beta
from analyze_paired_iglv321 import aligned_k31e, first_call, gene_from_call

DATA_DIR = Path(sys.argv[1] if len(sys.argv) > 1 else "paried-naive-human")
OUTFILE = Path("Jaffe_K31E_allele_compartment.tsv")

STUDY = "Jaffe et al., 2022"
SUBJECT = "Donor-3"

COMPARTMENT_ORDER = {
    "Naive-B-Cells": 0,
    "Unsorted-B-Cells": 1,
    "Memory-B-Cells": 2,
    "Plasmablast": 3,
}

COMPARTMENT_LABEL = {
    "Naive-B-Cells": "Naive",
    "Unsorted-B-Cells": "Unsorted",
    "Memory-B-Cells": "Memory",
    "Plasmablast": "Plasmablast",
}

EXPECTED = {
    ("Naive", "02"): (0, 3286),
    ("Unsorted", "02"): (6, 2741),
    ("Memory", "02"): (14, 452),
    ("Plasmablast", "02"): (2, 51),
    ("Naive", "04"): (2, 2451),
    ("Memory", "04"): (1, 177),
}


def read_meta(path):
    with gzip.open(path, "rt", newline="") as f:
        first = f.readline()
    return json.loads(next(csv.reader([first]))[0])


def allele_from_call(vcall):
    call = first_call(vcall)
    return call.split("*", 1)[1] if "*" in call else "UNASSIGNED"


def exact_ci(k, n, confidence=0.95):
    if n == 0:
        return 0.0, 0.0
    alpha = 1.0 - confidence
    lo = 0.0 if k == 0 else beta.ppf(alpha / 2.0, k, n - k + 1)
    hi = 1.0 if k == n else beta.ppf(1.0 - alpha / 2.0, k + 1, n - k)
    return 100.0 * lo, 100.0 * hi


counts = defaultdict(lambda: {
    "n": 0,
    "k31e": 0,
    "dds": 0,
    "e_dds": 0,
    "k31e_cdr3": set(),
})

qc_iglv321 = 0
qc_anchor_fail = 0
matched_files = 0

files = sorted(DATA_DIR.glob("*.csv.gz"))
if not files:
    raise SystemExit(f"No *.csv.gz files found in {DATA_DIR}")

for path in files:
    meta = read_meta(path)

    if meta.get("Author") != STUDY or meta.get("Subject") != SUBJECT:
        continue

    btype = str(meta.get("BType", ""))
    if btype not in COMPARTMENT_LABEL:
        continue

    matched_files += 1

    with gzip.open(path, "rt", newline="") as f:
        next(f)
        for row in csv.DictReader(f):
            vcall = first_call(row.get("v_call_light", ""))
            if gene_from_call(vcall) != "IGLV3-21":
                continue

            qc_iglv321 += 1
            k31e = aligned_k31e(row)

            if k31e is None:
                qc_anchor_fail += 1
                continue

            al = allele_from_call(vcall)
            cdr2 = row.get("cdr2_aa_light", "") or ""
            cdr3 = row.get("cdr3_aa_light", "") or ""
            dds = "DDS" in cdr2

            for key in ((btype, al), (btype, "ALL")):
                x = counts[key]
                x["n"] += 1
                x["k31e"] += int(bool(k31e))
                x["dds"] += int(dds)
                x["e_dds"] += int(bool(k31e) and dds)
                if k31e and cdr3:
                    x["k31e_cdr3"].add(cdr3)

if matched_files == 0:
    raise SystemExit("No Jaffe Donor-3 files found")

output_rows = []

for (btype, al), x in sorted(
    counts.items(),
    key=lambda z: (
        COMPARTMENT_ORDER.get(z[0][0], 99),
        0 if z[0][1] == "ALL" else 1,
        z[0][1],
    ),
):
    n = x["n"]
    k = x["k31e"]
    lo, hi = exact_ci(k, n)

    output_rows.append({
        "Subject": SUBJECT,
        "BType": COMPARTMENT_LABEL[btype],
        "Allele": al,
        "IGLV321_total": n,
        "K31E_n": k,
        "K31E_percent": 100.0 * k / n if n else 0.0,
        "K31E_CI_low_percent": lo,
        "K31E_CI_high_percent": hi,
        "DDS_n": x["dds"],
        "DDS_percent": 100.0 * x["dds"] / n if n else 0.0,
        "E_DDS_n": x["e_dds"],
        "E_DDS_percent": 100.0 * x["e_dds"] / n if n else 0.0,
        "distinct_K31E_CDRL3": len(x["k31e_cdr3"]),
    })

fieldnames = list(output_rows[0].keys())

with OUTFILE.open("w", newline="") as f:
    w = csv.DictWriter(
        f, fieldnames=fieldnames, delimiter="\t", lineterminator="\n"
    )
    w.writeheader()
    w.writerows(output_rows)

observed = {
    (r["BType"], r["Allele"]):
    (int(r["K31E_n"]), int(r["IGLV321_total"]))
    for r in output_rows
}

print(f"Matched Jaffe files: {matched_files}")
print(f"IGLV3-21 records: {qc_iglv321}")
print(f"Anchor failures: {qc_anchor_fail}")
print()

ok = True
for key, expected in EXPECTED.items():
    obs = observed.get(key)
    passed = obs == expected
    ok &= passed
    status = "OK" if passed else f"MISMATCH expected {expected}"
    print(key[0], key[1], obs, status)

if qc_anchor_fail != 0:
    ok = False
    print("ERROR: non-zero anchor failures")

print(f"WROTE {OUTFILE}")

if not ok:
    raise SystemExit("Figure 1 Jaffe validation FAILED")

print("ALL SIX FIGURE 1 JAFFE CHECKPOINTS REPRODUCE")
