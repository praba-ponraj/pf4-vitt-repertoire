from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/derived/v2.1.0"
import csv
import re

original = Path(
    DATA / "original_regression_models.tsv"
)

output = Path(
    ROOT / "results/reported/v2.1.0/supplementary/Table_S4_K31E_CDRL3_sensitivity_models.tsv"
)

rows = []

fields = [
    "analysis", "dataset", "allele", "compartment",
    "term", "model", "OR", "CI_low", "CI_high", "P",
    "n_obs", "n_positive", "n_negative",
    "mean_SHM_positive", "mean_SHM_negative",
    "mean_difference"
]

# Preserve original regression results.
with original.open() as f:
    for row in csv.DictReader(f, delimiter="\t"):
        row["analysis"] = "original_codon_included"
        rows.append(row)

assert len(rows) == 12

alleles = {
    "Jaffe_D3": "02",
    "Phad_D1": "02",
    "Phad_D2": "04"
}

# Observation counts from completed matched analyses.
counts = {
    "Phad_D1": {
        "record": 2065,
        "cdr3_clustered": 2065,
        "cdr3_collapsed": 1344
    },
    "Phad_D2": {
        "record": 1859,
        "cdr3_clustered": 1859,
        "cdr3_collapsed": 1204
    }
}

# Extract completed matched regression results.
for folder, analysis in [
    ("matched_inclusive", "matched_codon_included"),
    ("matched_excluded", "matched_codon_excluded")
]:
    log = DATA / folder / "K31E_clonality_sensitivity.txt"

    dataset = None
    model = None
    start = len(rows)

    for line in log.read_text().splitlines():
        line = line.strip()

        if line in ("Phad_D1", "Phad_D2"):
            dataset = line
            model = None

        elif line.startswith("1. RECORD-LEVEL"):
            model = "record"

        elif line.startswith("2. CDR-L3 CLUSTER"):
            model = "cdr3_clustered"

        elif line.startswith("3. ONE RECORD"):
            model = "cdr3_collapsed"

        elif line.startswith("4. CDR-L3 RECURRENCE"):
            model = None

        if dataset is None or model is None:
            continue

        match = re.match(
            r"(Plasma OR|SHM OR per \+1%)="
            r"([\d.]+) \(95% CI ([\d.]+)-([\d.]+)\),"
            r"\s*p=([\d.eE+-]+)",
            line
        )

        if match:
            label, OR, low, high, p = match.groups()

            rows.append({
                "analysis": analysis,
                "dataset": dataset,
                "allele": alleles[dataset],
                "term": (
                    "plasma_vs_memory"
                    if label == "Plasma OR"
                    else "SHM_per_1pct"
                ),
                "model": model,
                "OR": OR,
                "CI_low": low,
                "CI_high": high,
                "P": p,
                "n_obs": counts[dataset][model]
            })

    assert len(rows) - start == 10, folder

# Extract completed Mann-Whitney comparisons.
dataset = None
compartment = None
start = len(rows)

for line in (DATA / "K31E_SHM_matched.txt").read_text().splitlines():
    line = line.strip()

    match = re.fullmatch(
        r"(Jaffe_D3|Phad_D1|Phad_D2)\s+(Memory|Plasma)",
        line
    )

    if match:
        dataset, compartment = match.groups()
        continue

    match = re.match(
        r"(SHM_percent(?:_excluded)?):\s+"
        r"n\+=(\d+)\s+n-=(\d+)\s+"
        r"mean\+=([\d.]+)\s+mean-=([\d.]+)\s+"
        r"diff=([\d.]+)\s+P=([\d.eE+-]+)",
        line
    )

    if match:
        measure, npos, nneg, mpos, mneg, diff, p = match.groups()

        rows.append({
            "analysis": (
                "matched_codon_excluded"
                if measure.endswith("_excluded")
                else "matched_codon_included"
            ),
            "dataset": dataset,
            "allele": alleles[dataset],
            "compartment": compartment,
            "term": "SHM_positive_vs_negative",
            "model": "mann_whitney",
            "P": p,
            "n_obs": int(npos) + int(nneg),
            "n_positive": npos,
            "n_negative": nneg,
            "mean_SHM_positive": mpos,
            "mean_SHM_negative": mneg,
            "mean_difference": diff
        })

assert len(rows) - start == 10
assert len(rows) == 42

with output.open("w") as f:
    writer = csv.DictWriter(
        f, fieldnames=fields, delimiter="\t"
    )
    writer.writeheader()
    writer.writerows(rows)

print("WROTE:", output)
print("Original regression rows: 12")
print("Matched regression rows: 20")
print("Matched Mann-Whitney rows: 10")
print("Total data rows:", len(rows))
