#!/usr/bin/env python3

import csv
import gzip
import json
import sys
from pathlib import Path
from collections import defaultdict, Counter

from analyze_paired_iglv321 import (
    aligned_k31e,
    first_call,
    gene_from_call,
)

DATA_DIR = Path(sys.argv[1] if len(sys.argv) > 1 else "paried-naive-human")

def read_oas_metadata(path):
    """
    OAS metadata line is a one-field CSV record containing JSON.
    Decode the CSV quoting first, then parse JSON.
    """
    with gzip.open(path, "rt", newline="") as f:
        first_line = f.readline()

    fields = next(csv.reader([first_line]))
    return json.loads(fields[0])

def direct_dds(row):
    return "DDS" in (row.get("cdr2_aa_light", "") or "")

def cdr_l3(row):
    return row.get("cdr3_aa_light", "") or ""

files = sorted(DATA_DIR.glob("*.csv.gz"))

print(f"Found {len(files)} paired files in {DATA_DIR}")

if len(files) != 91:
    print(f"WARNING: expected 91 files, found {len(files)}")

stats = defaultdict(Counter)
k31e_cdr3 = defaultdict(set)

for i, path in enumerate(files, 1):

    meta = read_oas_metadata(path)

    study = str(meta.get("Author", "UNKNOWN"))
    subject = str(meta.get("Subject", "UNKNOWN"))
    btype = str(meta.get("BType", "UNKNOWN"))

    key = (study, subject, btype)

    print(
        f"[{i:02d}/{len(files)}] {path.name} | "
        f"{study} | {subject} | {btype}"
    )

    with gzip.open(path, "rt", newline="") as handle:

        next(handle)
        reader = csv.DictReader(handle)

        required = {
            "v_call_light",
            "v_sequence_alignment_aa_light",
            "v_germline_alignment_aa_light",
            "cdr2_aa_light",
            "cdr3_aa_light",
        }

        missing = required - set(reader.fieldnames or [])
        if missing:
            raise RuntimeError(
                f"{path}: missing columns {sorted(missing)}"
            )

        for row in reader:

            stats[key]["total_pairs"] += 1

            lv_call = first_call(row.get("v_call_light", ""))
            lv_gene = gene_from_call(lv_call)

            if lv_gene != "IGLV3-21":
                continue

            stats[key]["iglv321"] += 1

            k31e = aligned_k31e(row)

            if k31e is None:
                stats[key]["anchor_fail"] += 1
                continue

            dds = direct_dds(row)

            if k31e:
                stats[key]["k31e"] += 1

                c3 = cdr_l3(row)
                if c3:
                    k31e_cdr3[key].add(c3)

            if dds:
                stats[key]["direct_dds"] += 1

            if dds and k31e:
                stats[key]["dds_k31e"] += 1

outfile = "subject_btype_k31e.tsv"

columns = [
    "study",
    "subject",
    "BType",
    "total_pairs",
    "IGLV3_21",
    "anchor_fail",
    "K31E",
    "K31E_pct_IGLV321",
    "distinct_K31E_CDRL3",
    "direct_DDS",
    "DDS_K31E",
    "K31E_pct_direct_DDS",
]

with open(outfile, "w", newline="") as f:

    writer = csv.DictWriter(
        f,
        fieldnames=columns,
        delimiter="\t"
    )

    writer.writeheader()

    for key in sorted(stats):

        study, subject, btype = key
        s = stats[key]

        kpct = (
            100 * s["k31e"] / s["iglv321"]
            if s["iglv321"] else 0
        )

        dpct = (
            100 * s["dds_k31e"] / s["direct_dds"]
            if s["direct_dds"] else 0
        )

        writer.writerow({
            "study": study,
            "subject": subject,
            "BType": btype,
            "total_pairs": s["total_pairs"],
            "IGLV3_21": s["iglv321"],
            "anchor_fail": s["anchor_fail"],
            "K31E": s["k31e"],
            "K31E_pct_IGLV321": f"{kpct:.4f}",
            "distinct_K31E_CDRL3": len(k31e_cdr3[key]),
            "direct_DDS": s["direct_dds"],
            "DDS_K31E": s["dds_k31e"],
            "K31E_pct_direct_DDS": f"{dpct:.4f}",
        })

print()
print("=" * 110)
print("SUBJECT x B-CELL TYPE")
print("=" * 110)

grand = Counter()

for key in sorted(stats):

    study, subject, btype = key
    s = stats[key]

    grand.update(s)

    kpct = (
        100 * s["k31e"] / s["iglv321"]
        if s["iglv321"] else 0
    )

    dpct = (
        100 * s["dds_k31e"] / s["direct_dds"]
        if s["direct_dds"] else 0
    )

    print(
        f"{study} | {subject} | {btype} | "
        f"pairs={s['total_pairs']} | "
        f"IGLV3-21={s['iglv321']} | "
        f"K31E={s['k31e']} ({kpct:.3f}%) | "
        f"DDS={s['direct_dds']} | "
        f"DDS+K31E={s['dds_k31e']} ({dpct:.3f}%)"
    )

print()
print("=" * 110)
print("GLOBAL QC")
print("=" * 110)

print("Total pairs:", grand["total_pairs"])
print("IGLV3-21:", grand["iglv321"])
print("Anchor failures:", grand["anchor_fail"])
print("K31E:", grand["k31e"])
print("Direct DDS:", grand["direct_dds"])
print("Direct DDS + K31E:", grand["dds_k31e"])

print()
print(f"WROTE {outfile}")
