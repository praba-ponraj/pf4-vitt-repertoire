# Version 2.1.0 reproduction instructions

The original analysis scripts are retained to preserve
computational provenance.

## Requirements

Python with numpy, scipy, pandas and statsmodels.
See the main repository README for the previous
release environment.

## Reproduce the matched SHM analysis

From the repository root, define:

    REPO="$(pwd)"

Create a separate working directory:

    mkdir -p "$REPO/reproduction/v2.1.0"

Copy the analysis scripts:

    cp "$REPO"/scripts/v2.1.0/*.py "$REPO/reproduction/v2.1.0/"

Place or symlink the paired OAS data directory at:

    "$REPO/reproduction/paried-naive-human"

The directory spelling is retained from the original
analysis environment. Obtain the raw data using
data/manifest/paired_oas_manifest.tsv.

Run:

    cd "$REPO/reproduction/v2.1.0"
    PYTHONPATH="$REPO/scripts" python3 prepare_k31e_shm_matched.py | tee K31E_SHM_matched.log

Expected cohort: 7,638 receptors, including 225
K31E-positive receptors.

Run the dependence sensitivity analyses:

    for mode in inclusive excluded; do
        (
            cd "matched_${mode}"
            python3 ../analyze_k31e_clonality_sensitivity.py | tee K31E_clonality_sensitivity.log
        )
    done

The archived outputs are provided in
data/derived/v2.1.0/.

## Reassemble Supplementary Table S4

From the repository root:

    python3 scripts/v2.1.0/assemble_table_s4.py

This uses the archived regression results and logs.
No raw OAS data are required for this step.

Expected output: 42 data rows plus the header.

CDR-L3 grouping is a dependence sensitivity analysis,
not clonal lineage reconstruction.
