#!/usr/bin/env python3

import math
import sys
import numpy as np
import pandas as pd
import statsmodels.api as sm
import statsmodels.formula.api as smf

INFILE = sys.argv[1] if len(sys.argv) > 1 else "K31E_nt_SHM_record_level.tsv"

df = pd.read_csv(INFILE, sep="\t")

# Restrict to Phad analyses
df = df[df["dataset"].isin(["Phad_D1", "Phad_D2"])].copy()

MODEL_RESULTS = []

print("=" * 100)
print("K31E CLONALITY SENSITIVITY ANALYSIS")
print("=" * 100)


def safe_or(model, term):
    b = model.params[term]
    lo, hi = model.conf_int().loc[term]
    return (
        math.exp(b),
        math.exp(lo),
        math.exp(hi),
        model.pvalues[term]
    )


def save_model_results(dataset, allele, model_name, model):
    plasma_key = next(
        k for k in model.params.index if 'T.Plasma' in k
    )
    for term_name, term_key in [
        ('SHM_per_1pct', 'SHM_centered'),
        ('plasma_vs_memory', plasma_key),
    ]:
        OR, lo, hi, p = safe_or(model, term_key)
        MODEL_RESULTS.append({"dataset": dataset, "allele": allele, "term": term_name, "model": model_name, "OR": OR, "CI_low": lo, "CI_high": hi, "P": p, "n_obs": int(model.nobs)})


def analyze(dataset):

    d = df[df["dataset"] == dataset].copy()

    # remove missing/empty CDR-L3
    d["cdr3"] = d["cdr3"].fillna("").astype(str)
    d = d[d["cdr3"] != ""].copy()

    d["SHM_centered"] = (
        d["SHM_percent"] - d["SHM_percent"].mean()
    )

    term = (
        "C(compartment, Treatment(reference='Memory'))"
        "[T.Plasma]"
    )

    print()
    print("#" * 100)
    print(dataset)
    print("#" * 100)

    print(
        "Records:",
        len(d),
        "| distinct CDR-L3:",
        d["cdr3"].nunique()
    )

    # --------------------------------------------------------
    # 1. Ordinary record-level model
    # --------------------------------------------------------

    formula = (
        "K31E ~ SHM_centered + "
        "C(compartment, Treatment(reference='Memory'))"
    )

    m0 = smf.glm(
        formula=formula,
        data=d,
        family=sm.families.Binomial()
    ).fit()

    save_model_results(dataset, "02" if dataset == "Phad_D1" else "04", "record", m0)

    OR, lo, hi, p = safe_or(m0, term)

    print()
    print("1. RECORD-LEVEL MODEL")
    print(
        f"Plasma OR={OR:.4f} "
        f"(95% CI {lo:.4f}-{hi:.4f}), "
        f"p={p:.6g}"
    )

    # --------------------------------------------------------
    # 2. Cluster-robust SE by CDR-L3
    # --------------------------------------------------------

    mc = smf.glm(
        formula=formula,
        data=d,
        family=sm.families.Binomial()
    ).fit(
        cov_type="cluster",
        cov_kwds={"groups": d["cdr3"]}
    )

    save_model_results(dataset, "02" if dataset == "Phad_D1" else "04", "cdr3_clustered", mc)

    OR, lo, hi, p = safe_or(mc, term)

    print()
    print("2. CDR-L3 CLUSTER-ROBUST MODEL")
    print(
        f"Plasma OR={OR:.4f} "
        f"(95% CI {lo:.4f}-{hi:.4f}), "
        f"p={p:.6g}"
    )

    shm_term = "SHM_centered"
    ORs, los, his, ps = safe_or(mc, shm_term)

    print(
        f"SHM OR per +1%={ORs:.4f} "
        f"(95% CI {los:.4f}-{his:.4f}), "
        f"p={ps:.6g}"
    )

    # --------------------------------------------------------
    # 3. Collapse to one record per CDR-L3 per compartment
    #
    # For K31E:
    # use max, because if that CDR-L3 occurs with K31E anywhere
    # in that compartment it is counted once as K31E-positive.
    #
    # For SHM:
    # median burden among records sharing that CDR-L3.
    # --------------------------------------------------------

    collapsed = (
        d.groupby(
            ["compartment", "cdr3"],
            as_index=False
        )
        .agg(
            K31E=("K31E", "max"),
            SHM_percent=("SHM_percent", "median"),
            records=("K31E", "size")
        )
    )

    collapsed["SHM_centered"] = (
        collapsed["SHM_percent"]
        - collapsed["SHM_percent"].mean()
    )

    print()
    print("3. ONE RECORD PER CDR-L3 PER COMPARTMENT")

    for comp in ["Memory", "Plasma"]:
        z = collapsed[
            collapsed["compartment"] == comp
        ]

        if len(z):
            print(
                f"{comp}: "
                f"K31E-positive CDR-L3 "
                f"{int(z['K31E'].sum())}/{len(z)} "
                f"= {100*z['K31E'].mean():.3f}%"
            )

    md = smf.glm(
        formula=formula,
        data=collapsed,
        family=sm.families.Binomial()
    ).fit()

    save_model_results(dataset, "02" if dataset == "Phad_D1" else "04", "cdr3_collapsed", md)

    OR, lo, hi, p = safe_or(md, term)

    print(
        f"Plasma OR={OR:.4f} "
        f"(95% CI {lo:.4f}-{hi:.4f}), "
        f"p={p:.6g}"
    )

    ORs, los, his, ps = safe_or(
        md,
        "SHM_centered"
    )

    print(
        f"SHM OR per +1%={ORs:.4f} "
        f"(95% CI {los:.4f}-{his:.4f}), "
        f"p={ps:.6g}"
    )

    # --------------------------------------------------------
    # Recurrence / expansion descriptive QC
    # --------------------------------------------------------

    print()
    print("4. CDR-L3 RECURRENCE")

    for comp in ["Memory", "Plasma"]:

        z = d[d["compartment"] == comp]

        kp = z[z["K31E"] == 1]
        kn = z[z["K31E"] == 0]

        print(
            f"{comp}: "
            f"K31E records={len(kp)}, "
            f"distinct K31E CDR-L3={kp['cdr3'].nunique()}, "
            f"records/distinct={len(kp)/kp['cdr3'].nunique():.3f}"
            if len(kp) and kp["cdr3"].nunique()
            else f"{comp}: no K31E"
        )

        if len(kn) and kn["cdr3"].nunique():
            print(
                f"{comp}: "
                f"K31E- records={len(kn)}, "
                f"distinct K31E- CDR-L3="
                f"{kn['cdr3'].nunique()}, "
                f"records/distinct="
                f"{len(kn)/kn['cdr3'].nunique():.3f}"
            )

    collapsed.to_csv(
        f"{dataset}_CDRL3_collapsed.tsv",
        sep="\t",
        index=False
    )


for dataset in ["Phad_D1", "Phad_D2"]:
    analyze(dataset)

pd.DataFrame(MODEL_RESULTS).to_csv(
    "K31E_CDRL3_sensitivity_models.tsv",
    sep="\t",
    index=False
)

print()
print("WROTE:")
print("  Phad_D1_CDRL3_collapsed.tsv")
print("  Phad_D2_CDRL3_collapsed.tsv")
print("  K31E_CDRL3_sensitivity_models.tsv")
