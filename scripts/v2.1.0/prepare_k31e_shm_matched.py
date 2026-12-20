#!/usr/bin/env python3

from pathlib import Path
from collections import Counter
import pandas as pd

# Reuse original validated functions and selection criteria.
src = Path("analyze_k31e_nt_shm.py").read_text()
exec(src.split("records = []", 1)[0])

DATA_DIR = Path("../paried-naive-human")
records = []
qc = Counter()

for path in sorted(DATA_DIR.glob("*.csv.gz")):
    meta = read_meta(path)
    dataset, compartment = classify_dataset(meta)

    if dataset is None:
        continue

    with gzip.open(path, "rt", newline="") as h:
        next(h)

        for row in csv.DictReader(h):
            v = first_call(row.get("v_call_light", ""))

            if gene_from_call(v) != "IGLV3-21":
                continue

            if allele(v) != TARGET_ALLELE[dataset]:
                continue

            k31e = aligned_k31e(row)

            if k31e is None:
                continue

            qnt, gnt, _, _ = get_nt_fields(row)
            original = nt_shm(qnt, gnt)

            if original is None:
                continue

            qc["original"] += 1

            qnt = qnt.upper()
            gnt = gnt.upper()

            gaa = row["v_germline_alignment_aa_light"]
            k = gaa.find("NIGSKS") + 4
            pos = 3 * sum(c not in "-." for c in gaa[:k])

            gcod = gnt[pos:pos+3]
            qcod = qnt[pos:pos+3]

            if gcod not in ("AAA", "AAG"):
                qc["mapping_fail"] += 1
                continue

            if len(qcod) != 3 or any(
                c not in "ACGT" for c in qcod
            ):
                qc["uncallable"] += 1
                continue

            if bool(k31e) != (qcod in ("GAA", "GAG")):
                qc["discordant"] += 1
                continue

            n, m, frac, pct = original

            removed = sum(
                a != b for a, b in zip(gcod, qcod)
            )

            n_ex = n - 3
            m_ex = m - removed

            assert n_ex > 0
            assert 0 <= m_ex <= n_ex

            records.append({
                "dataset": dataset,
                "compartment": compartment,
                "allele": TARGET_ALLELE[dataset],
                "K31E": int(bool(k31e)),
                "callable_nt": n,
                "nt_mismatches": m,
                "SHM_fraction": frac,
                "SHM_percent": pct,
                "cdr2": row.get("cdr2_aa_light", "") or "",
                "cdr3": row.get("cdr3_aa_light", "") or "",
                "K31_germline_codon": gcod,
                "K31_query_codon": qcod,
                "K31_codon_mismatches": removed,
                "callable_nt_excluded": n_ex,
                "nt_mismatches_excluded": m_ex,
                "SHM_fraction_excluded": m_ex / n_ex,
                "SHM_percent_excluded": 100 * m_ex / n_ex,
            })

            qc["pass"] += 1

print("QC:", dict(qc))

df = pd.DataFrame(records)

assert qc["original"] == 7891
assert len(df) == 7638
assert df["K31E"].sum() == 225

df.to_csv(
    "K31E_SHM_matched_audit.tsv",
    sep="\t", index=False
)

fields = [
    "dataset", "compartment", "allele", "K31E",
    "callable_nt", "nt_mismatches",
    "SHM_fraction", "SHM_percent", "cdr2", "cdr3"
]

for mode in ["inclusive", "excluded"]:
    out = df.copy()

    if mode == "excluded":
        for col in [
            "callable_nt", "nt_mismatches",
            "SHM_fraction", "SHM_percent"
        ]:
            out[col] = out[col + "_excluded"]

    dest = Path("matched_" + mode)
    dest.mkdir(exist_ok=True)

    out[fields].to_csv(
        dest / "K31E_nt_SHM_record_level.tsv",
        sep="\t", index=False
    )

print("\nMATCHED COHORT")
print(df.groupby(
    ["dataset", "compartment", "K31E"]
).size().unstack(fill_value=0))

print("\nMATCHED SHM COMPARISONS")

for key, d in df.groupby(["dataset", "compartment"]):
    pos = d[d.K31E == 1]
    neg = d[d.K31E == 0]

    if pos.empty or neg.empty:
        continue

    print("\n", *key)

    for col in ["SHM_percent", "SHM_percent_excluded"]:
        p = mannwhitneyu(
            pos[col], neg[col], alternative="two-sided"
        ).pvalue

        print(
            f"{col}: "
            f"n+={len(pos)} n-={len(neg)} "
            f"mean+={pos[col].mean():.4f} "
            f"mean-={neg[col].mean():.4f} "
            f"diff={pos[col].mean()-neg[col].mean():.4f} "
            f"P={p:.6g}"
        )
