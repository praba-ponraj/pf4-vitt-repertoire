# Healthy human B-cell repertoires reveal somatic acquisition and background frequencies of VITT-associated antibody features

**Authors:** Joel D. Prabakaran and Prabakaran Ponraj

**Zenodo concept DOI: [10.5281/zenodo.23087012](https://doi.org/10.5281/zenodo.23087012)**

**Current release: v2.1.0 — DOI: 10.5281/zenodo.25438293**

**Previous archived release: v2.0.1, DOI: 10.5281/zenodo.24730711**

## Version 2.1.0: Reproducibility release

Version 2.1.0 adds a matched sensitivity analysis addressing
potential mathematical coupling between K31E status and
V-region nucleotide somatic hypermutation (SHM).

### Matched SHM sensitivity analysis

Of 7,891 original receptors, 7,638 (96.8%) passed the
codon-mapping and concordance criteria, including 225
K31E-positive receptors.

Exclusions:
- Unsuccessful germline codon mapping: 250
- Uncallable query codons: 3
- Amino-acid/nucleotide K31E discordance: 0

SHM was calculated with and without the K31 codon in
the same matched receptors, retaining the original
amino-acid-based K31E classification.

Excluding the K31 codon attenuated SHM differences
across all five antigen-experienced strata.
Significant differences persisted in Phad Donor-2
memory and plasma cells. The SHM association also
persisted in the CDR-L3 cluster-robust and collapsed
models in Donor-2, but not in Donor-1.

The matched cohort includes the Jaffe Donor-3
IGLV3-21*02 naive compartment.

### New repository contents

- `scripts/v2.1.0/`: matched analysis and assembly scripts.
- `data/derived/v2.1.0/`: audit, matched outputs and logs.
- `results/reported/v2.1.0/supplementary/`: seven final tables.
- `results/reported/v2.1.0/figures/`: retained figures.

### Current supplementary table mapping

| Table | Contents |
|---|---|
| S1 | Paired dataset composition |
| S2 | DDS(D) proxy heavy-chain sensitivity analysis |
| S3 | K31E frequencies by allele and compartment |
| S4 | Original and matched SHM sensitivity analyses |
| S5 | Germline K31 codon and nucleotide mapping |
| S6 | Donor-by-compartment heavy-chain contingency tables |
| S7 | Annotations for the 52 direct K31E+DDS receptors |

Table S4 contains 42 data rows: 12 original regression
estimates, 20 matched regression estimates and 10
matched Mann-Whitney comparisons.

Figures 1 and 2 retain the original analyses.
Figure 2 uses codon-inclusive SHM.

Earlier outputs and supplementary table numbering
are retained for historical reproducibility.
The v2.0.0 supplementary table mapping below does
not apply to the revised manuscript.

### Reassemble Supplementary Table S4

From the repository root:

    python3 scripts/v2.1.0/assemble_table_s4.py

This reconstructs Table S4 from the archived original
regression results and matched analysis logs.


## Repository purpose

This repository contains analysis code, data provenance, derived outputs, figures, and supplementary tables supporting analyses of antibody sequence features associated with vaccine-induced immune thrombocytopenia and thrombosis (VITT) in healthy human B-cell repertoires.

Version 2.0.0 extends the original repertoire-frequency analysis by examining B-cell compartment, somatic hypermutation (SHM), IGLV3-21 allele, nucleotide codon context, repeated CDR-L3 sequences, and matched heavy-chain features.

The primary paired analysis uses 568,139 heavy-light B-cell receptor pairs from six healthy individuals represented by 91 OAS data units. A separate bulk light-chain reference comprises 85,186,188 sequences from three healthy adults.

Raw OAS sequence files are not redistributed. Reproducibility is supported through OAS manifests, analysis scripts, derived outputs, and manuscript-facing tables and figures.

## Version history

### v2.1.0

Adds matched codon-inclusive and codon-excluded SHM sensitivity analyses and updated supplementary tables.

### v2.0.1

Corrects `SHA256SUMS`, which incorrectly included an untracked compiled Python cache file that was not part of the repository archive. No scientific analyses, derived results, figures, tables, or analysis scripts were changed.

### v2.0.0

Expanded analysis of the VITT-associated IGLV3-21 K31E substitution and the combined K31E+DDS light-chain state.

Major additions include B-cell compartment analysis; nucleotide-level SHM analysis; sensitivity analysis accounting for repeated identical CDR-L3 amino-acid sequences; IGLV3-21 allele-specific analysis; nucleotide mapping of the K31 codon across IGLV3-21*01, *02, *03, and *04; direct analysis of 52 healthy paired receptors carrying K31E+DDS; donor- and compartment-matched heavy-chain analysis; Mantel-Haenszel stratified effect estimates; and manuscript Figures 1-2, Tables 1-2, and Supplementary Tables S1-S8.

### v1.1.1

Corrected paired-repertoire bookkeeping and manuscript traceability. The paired dataset contains 91 OAS data units from six healthy individuals and 568,139 paired heavy-light receptors.

### v1.1.0

Added expanded provenance, derived outputs, allele analyses, CDR-L3 analyses, and paired-repertoire sensitivity analyses.

### v1.0.0

Initial public reproducibility release.

## Data sources

All repertoire data were obtained from Observed Antibody Space (OAS).

The repository contains manifests identifying the source OAS files:

- `data/manifest/bulk_oas_manifest.tsv`
- `data/manifest/paired_oas_manifest.tsv`

The paired manifest contains 91 OAS data units representing six healthy individuals from four studies. The bulk manifest contains 23 OAS data units from three healthy adults.

Raw OAS sequence files are not included in this repository. They should be obtained from OAS using the manifests and remain subject to the original source terms.


## Core datasets

### Paired BCR dataset

The paired analysis contains:

- 568,139 paired heavy-light receptors
- six healthy individuals
- four studies
- 91 OAS data units
- 16,464 IGLV3-21 receptors
- 278 K31E-positive IGLV3-21 receptors
- 7,424 receptors with direct DDS in the light-chain CDR2
- 52 receptors with the combined direct K31E+DDS state

The six individuals are represented by Jaffe Donor-3, Phad Donors 1 and 2, James 390c and 417c, and Eccles Healthy-1.

### Bulk light-chain dataset

The bulk reference contains:

- 85,186,188 light-chain sequences
- three healthy adults
- 1,455,792 IGLV3-21 sequences
- 43,585 K31E-positive IGLV3-21 sequences

K31E therefore occurred in 2.99% of IGLV3-21 sequences in this independent large-scale reference.

## K31E definition and nucleotide mapping

The analysis operationally identifies the lysine at **IMGT position 37**, corresponding to **K31 in Wang et al.**, using the germline-aligned amino-acid anchor `NIGSKS` plus an offset of four residues.

The same operational caller is used across the paired and bulk analyses.

The final nucleotide analysis maps the corresponding codon in IGLV3-21*01, *02, *03, and *04. The germline codon is `AAA` within the same local germline nucleotide context:

`GGAAGTAAAAGTGTG`

Among 262 K31E-positive sequences with unambiguous nucleotide mapping, all encoded glutamate at the corresponding query position:

- `AAA -> GAA`: 183
- `AAA -> GAG`: 79

The remaining K31E-positive records were not included in the nucleotide-route count because the corresponding codon could not be mapped unambiguously.

## B-cell compartment analysis

Jaffe Donor-3 provides the primary within-individual naive-to-memory comparison.

Across all assigned IGLV3-21 alleles:

- naive: 2/5,740 K31E-positive receptors (0.035%)
- memory: 16/652 (2.45%)

For IGLV3-21*02 specifically:

- naive: 0/3,286
- memory: 14/452 (3.10%)
- Fisher exact P = 1.19 x 10^-13

The 14 K31E-positive IGLV3-21*02 memory receptors had 14 distinct CDR-L3 amino-acid sequences. Seven retained the germline-encoded DDS motif, producing the combined K31E+DDS light-chain state.

Phad Donors 1 and 2 provide independent antigen-experienced repertoire replication. K31E frequencies in their dominant memory allele strata were 4.09% and 4.66%, respectively.

Frequency nevertheless varied across donor, allele, and compartment strata. For example, Jaffe Donor-3 IGLV3-21*04 memory had 1/177 K31E-positive receptors (0.56%), whereas Phad Donor-2 IGLV3-21*04 memory had 79/1,697 (4.66%). The data therefore support recurrent acquisition in healthy antigen-experienced repertoires but not a universal fixed frequency.

## Somatic hypermutation and CDR-L3 sensitivity

Nucleotide SHM was calculated from aligned query and germline V-region nucleotide sequences.

Analyses include:

- record-level SHM comparisons
- logistic models incorporating SHM and compartment
- cluster-robust inference grouping identical CDR-L3 amino-acid sequences
- a sensitivity analysis retaining one record per identical CDR-L3 sequence per compartment

The CDR-L3 analysis is a dependence sensitivity analysis and is not intended as lineage reconstruction.

In Phad Donor-1, record-level modeling associated both plasma compartment and SHM burden with K31E. After clustering by identical CDR-L3, the SHM association remained detectable, whereas the compartment estimate became less precise. After retaining one record per CDR-L3 per compartment, neither association remained significant.

In Phad Donor-2 IGLV3-21*04, the SHM association persisted after both cluster-robust analysis and CDR-L3 collapse. The apparent memory-to-plasma enrichment attenuated after accounting for repeated CDR-L3 sequences.


## Direct K31E+DDS heavy-chain analysis

The primary combined-feature analysis in v2.0.0 uses the **direct DDS sequence state**, rather than allele identity as a proxy.

Fifty-two healthy paired receptors carried both K31E and direct DDS. These represented 44 distinct CDR-L3 amino-acid sequences, with a maximum recurrence of three records for any one CDR-L3 sequence.

The 52 receptors were distributed as follows:

- Jaffe Donor-3 memory: 7
- Jaffe Donor-3 plasmablast: 1
- Jaffe Donor-3 unsorted: 3
- Phad Donor-1 memory: 27
- Phad Donor-1 plasma: 13
- Phad Donor-2 memory: 1

Heavy-chain features were compared with 9,477 donor- and compartment-matched healthy IGLV3-21 background receptors.

We detected no enrichment of the reported VITT-associated heavy-chain features:

- IGHJ3: Mantel-Haenszel OR 0.77, 95% CI 0.34-1.71
- acidic HCDR3: OR 0.84, 95% CI 0.43-1.64
- a VITT-reported IGHV gene: OR 1.77, 95% CI 0.97-3.21, P = 0.059

Confidence intervals were wide. In particular, the VITT-reported IGHV estimate remains compatible with enrichment of up to approximately three-fold.

The complete three-feature VITT heavy-chain phenotype occurred in 106/9,477 (1.12%) matched background receptors. Based on the three marginal background frequencies, 0.92% would be expected under independence.

None of the 52 K31E+DDS receptors carried all three heavy-chain features. At the observed matched-background frequency of 1.12%, only 0.58 such receptors would be expected among 52.

## DDS(D) proxy sensitivity analysis

Earlier analyses used an allele-level DDS(D) proxy defined by direct DDS or assignment to IGLV3-21*02/*03.

The paired dataset contains 9,394 receptors meeting this proxy definition.

Within these receptors:

- K31E: 133/9,394 (1.42%)
- IGHJ3: 1,613/9,394 (17.2%)
- acidic HCDR3: 2,556/9,394 (27.2%)
- VITT-reported IGHV: 1,839/9,394 (19.6%)
- VITT-reported IGHV + IGHJ3: 309/9,394 (3.3%)

This allele-level proxy analysis is retained as a supplementary sensitivity analysis. The direct K31E+DDS analysis is the primary combined-feature analysis in v2.0.0.


## Repository structure

The v2.0.0 additions are organized under:

- `data/derived/v2.0.0/` for derived analysis outputs
- `results/reported/v2.0.0/figures/` for final manuscript figures
- `results/reported/v2.0.0/supplementary/` for Supplementary Tables S1-S8
- `scripts/` for analysis and display-generation code

The existing `data/derived/paired_iglv321_results.tsv` contains 91 per-data-unit rows followed by a final `TOTAL` row. The `TOTAL` row must not be counted as an additional OAS data unit.

## Manuscript-facing outputs

### Main displays

- **Figure 1:** K31E frequency across healthy B-cell compartments and assigned IGLV3-21 alleles.
- **Figure 2:** K31E, nucleotide SHM, and dependence-sensitivity analyses.
- **Table 1:** paired and bulk repertoire datasets.
- **Table 2:** heavy-chain features among 52 direct K31E+DDS receptors and matched healthy background receptors.

### Supplementary tables

- **Table S1:** K31E frequency by nucleotide SHM bin.
- **Table S2:** DDS(D)-proxy heavy-chain sensitivity analysis.
- **Table S3:** publication-safe annotations for the 52 direct K31E+DDS receptors.
- **Table S4:** donor-by-compartment 2x2 tables underlying Mantel-Haenszel analyses.
- **Table S5:** IGLV3-21 germline K31 codon/context and nucleotide mapping by allele.
- **Table S6:** Phad Donor-2 IGLV3-21*01 memory-versus-plasma analysis.
- **Table S7:** Phad allele/compartment K31E, DDS, CDR-L3 diversity, and mutation-burden summary.
- **Table S8:** record-level, CDR-L3 cluster-robust, and CDR-L3-collapsed logistic-model estimates underlying the dependence-sensitivity analysis.

## Manuscript traceability

Every number in the manuscript maps to one script and one output file.

| Manuscript location | Claim | Script | Output file |
|---|---|---|---|
| Figure 1 | K31E by compartment and IGLV3-21 allele | `analyze_jaffe_k31e_compartments.py`, `analyze_phad_k31e_compartments.py` | `Jaffe_K31E_allele_compartment.tsv`, `Phad_K31E_allele_compartment_mutation.tsv` |
| Figure 2A | Nucleotide SHM by K31E status | `analyze_k31e_nt_shm.py` | `K31E_nt_SHM_record_level.tsv` |
| Figure 2B | Odds ratios at three levels of inference | `analyze_k31e_clonality_sensitivity.py` | `K31E_CDRL3_sensitivity_models.tsv` |
| Table 1 | Dataset composition | `oas_manifest.py` | `paired_oas_manifest.tsv`, `bulk_oas_manifest.tsv` |
| Table 2 | Heavy-chain features and matched background | `analyze_K31E_DDS_heavy_chain_final.py`, `mh_confint.py` | `K31E_DDS_heavy_chain_stats.tsv`, `K31E_DDS_MH_confint.tsv` |
| Table 2 footnote | Provenance of the 52 cases | `analyze_K31E_DDS_heavy_chain_final.py` | `K31E_DDS_provenance.tsv` |
| Table S1 | K31E by nucleotide SHM bin | `analyze_k31e_nt_shm.py` | `K31E_nt_SHM_bins.tsv` |
| Table S2 | DDS(D) proxy heavy-chain analysis | `analyze_paired_iglv321.py` | `paired_iglv321_results.tsv`, `TOTAL` row |
| Table S3 | Annotations for the 52 K31E+DDS receptors | `analyze_K31E_DDS_heavy_chain_final.py` | `K31E_DDS_52_receptors_public.tsv` |
| Table S4 | Donor-by-compartment 2x2 tables | `analyze_K31E_DDS_heavy_chain_final.py` | `K31E_DDS_stratum_tables.tsv` |
| Table S5 | Germline K31 codon and context by allele | `analyze_iglv321_k31_codon_final.py` | `IGLV321_K31_codon_final.tsv` |
| Table S6 | Phad Donor-2 *01 memory versus plasma | `analyze_K31E_DDS_heavy_chain_final.py` | `Phad_D2_IGLV321_01_K31E.tsv` |
| Table S7 | Phad allele and compartment summary | `analyze_phad_k31e_compartments.py` | `Phad_K31E_allele_compartment_mutation.tsv` |
| Table S8 | Dependence-sensitivity model estimates | `analyze_k31e_clonality_sensitivity.py` | `K31E_CDRL3_sensitivity_models.tsv` |
| QC | Subject and compartment totals | `analyze_subject_btype_k31e.py` | `subject_btype_k31e.tsv` |

Provenance chain: OAS source and accession → manifest → analysis script → derived output → manuscript display. The v1.1.1 traceability rows for the bulk and paired analyses are retained above under the v1.1.1 benchmarks.

## Expected reproducibility results

### v1.1.1 retained reproducibility benchmarks

The following benchmarks are retained from v1.1.1 so that results already archived under the Zenodo concept DOI remain directly verifiable. In v2.0.0, the DDS(D) proxy analysis below is treated as an allele-level sensitivity analysis; the direct sequence-observed DDS analysis is primary.


#### Bulk light-chain analysis

| Group | K31E / IGLV3-21 | Frequency |
|---|---:|---:|
| HIP1 | 18,727 / 545,394 | 3.434% |
| HIP2 | 6,564 / 328,217 | 2.000% |
| HIP3 | 18,294 / 582,181 | 3.142% |
| Total | 43,585 / 1,455,792 | 2.994% |

The bulk input contained 85,186,188 sequences; 773 IGLV3-21 sequences
(0.053%) had an unanchored K31 position.

#### CDR-L3 distribution of K31E

The distinct-CDR-L3 count for each donor is reported independently by
`k31e_clonality.py` and by section (A) of `k31e_allele_runs.py`; the two
agree exactly (e.g. HIP2: 1,093 in both).

| Donor | K31E sequences | Distinct CDR-L3 sequences | Most abundant CDR-L3, share |
|---|---:|---:|---:|
| HIP1 | 18,727 | 3,778 | 6.37% |
| HIP2 (all 9 runs) | 6,564 | 1,093 | 13.54% |
| HIP3 | 18,294 | 2,762 | 8.42% |

#### Abundance-removal sensitivity

K31E frequency among anchored IGLV3-21 sequences after removing the N
most abundant K31E-associated CDR-L3 amino-acid sequences:

| Removed | HIP1 | HIP2 (all 9 runs) | HIP3 |
|---|---:|---:|---:|
| none | 3.4365% | 2.0005% | 3.1435% |
| top 1 | 3.2176% | 1.7296% | 2.8789% |
| top 5 | 2.8517% | 1.4401% | 2.4498% |
| top 10 | 2.6454% | 1.3300% | 2.1860% |
| top 25 | 2.2101% | 1.1240% | 1.8017% |

#### Run-level heterogeneity (HIP2)

Among HIP2 runs with at least 1,000 IGLV3-21 sequences, K31E frequency ranged
from 0.16% to 2.17%. Three runs with the highest IGLV3-21 yield (~2.3% of
sequences) gave 2.06–2.17%; three with lower yield (~0.29%) gave 0.16–0.25%.
Three further runs yielded 6, 11 and 12 IGLV3-21 sequences and contribute
negligibly. This heterogeneity was identified during analysis and is reported
as a limitation; no run was excluded.

#### Paired analysis and sequence-observed DDS sensitivity

| Measure | Full DDS(D) proxy | DDS observed | \*02/\*03 only |
| --- | ---: | ---: | ---: |
| Pairs | 9,394 | 7,424 (79.03%) | 1,970 (20.97%) |
| K31E | 133 (1.42%) | 52 (0.70%) | 81 (4.11%) |
| IGHJ3 | 1,613 (17.17%) | 1,300 (17.51%) | 313 (15.89%) |
| Acidic HCDR3 (≥3 D/E) | 2,556 (27.21%) | 2,033 (27.38%) | 523 (26.55%) |
| VITT-reported IGHV | 1,839 (19.58%) | 1,464 (19.72%) | 375 (19.04%) |
| VITT IGHV + IGHJ3 | 309 (3.29%) | 237 (3.19%) | 72 (3.65%) |
| Complete five-feature combination | 0 | 0 | 0 |

Total paired input: 568,139 pairs from 91 OAS data units; 16,464
IGLV3-21 pairs; 0 unanchored K31 positions.

### v2.0.0 analyses

#### Compartment and allele frequencies

K31E frequency by donor, assigned IGLV3-21 allele and B-cell compartment.
Allele assignments are descriptive repertoire annotations, not genotypes.

| Donor / allele | Compartment | K31E / IGLV3-21 | % |
|---|---|---:|---:|
| Jaffe D-3 *02 | naive | 0 / 3,286 | 0.00 |
| Jaffe D-3 *02 | unsorted | 6 / 2,741 | 0.22 |
| Jaffe D-3 *02 | memory | 14 / 452 | 3.10 |
| Jaffe D-3 *02 | plasmablast | 2 / 51 | 3.92 |
| Jaffe D-3 *04 | naive | 2 / 2,451 | 0.08 |
| Jaffe D-3 *04 | memory | 1 / 177 | 0.56 |
| Phad D-1 *02 | memory | 65 / 1,590 | 4.09 |
| Phad D-1 *02 | plasma | 43 / 599 | 7.18 |
| Phad D-2 *04 | memory | 79 / 1,697 | 4.66 |
| Phad D-2 *04 | plasma | 33 / 267 | 12.36 |
| Phad D-2 *01 | memory | 13 / 252 | 5.16 |
| Phad D-2 *01 | plasma | 5 / 115 | 4.35 |

Jaffe Donor-3 *02, naive versus memory: Fisher exact P = 1.19 x 10^-13.

K31E frequency differed between donors within the same allele background:
Jaffe Donor-3 *04 memory 1/177 versus Phad Donor-2 *04 memory 79/1,697, with
comparable mean nucleotide SHM (4.96% and 4.84%). The small Jaffe *04 memory
sample limits interpretation.

#### Germline codon and substitution routes

The germline K31 codon is AAA within the local nucleotide context
GGAAGTAAAAGTGTG, identical across IGLV3-21*01, *02, *03 and *04 across 16,094
mapped records. Of 278 K31E-positive records, 262 mapped to nucleotide
resolution and all 262 encoded glutamate at the anchored codon: AAA to GAA in
183 and AAA to GAG in 79. The remaining 16 K31E-positive records did not
yield unambiguous nucleotide mapping at the anchored codon.

| Allele | Codon | Context | Mapped | K31E detected | K31E nt-mapped | Encoding E |
|---|---|---|---:|---:|---:|---:|
| IGLV3-21*01 | AAA | GGAAGTAAAAGTGTG | 524 | 19 | 15 | 15 |
| IGLV3-21*02 | AAA | GGAAGTAAAAGTGTG | 9,133 | 131 | 124 | 124 |
| IGLV3-21*03 | AAA | GGAAGTAAAAGTGTG | 18 | 1 | 1 | 1 |
| IGLV3-21*04 | AAA | GGAAGTAAAAGTGTG | 6,419 | 127 | 122 | 122 |

#### Nucleotide somatic hypermutation

Mean V-region nucleotide SHM (%) in K31E-negative versus K31E-positive
receptors, by donor, allele and compartment, with Mann-Whitney P.

| Stratum | K31E- | K31E+ | n (K31E+) | P |
|---|---:|---:|---:|---:|
| Jaffe D-3 *02 memory | 4.93 | 5.86 | 14 | 0.18 |
| Phad D-1 *02 memory | 4.59 | 5.46 | 65 | 0.015 |
| Phad D-1 *02 plasma | 6.08 | 6.82 | 43 | 0.091 |
| Phad D-2 *04 memory | 4.73 | 7.10 | 79 | 5.6 x 10^-9 |
| Phad D-2 *04 plasma | 7.51 | 8.58 | 33 | 0.016 |

#### Clonality sensitivity

Odds ratios for K31E at three levels of inference, from
`K31E_CDRL3_sensitivity_models.tsv`. CDR-L3 clustering and collapsing are
sensitivity analyses for dependence arising from repeated identical CDR-L3
amino-acid sequences; they are not formal clonal lineage reconstruction.

| Donor / allele | Term | Model | OR (95% CI) | P | n |
|---|---|---|---|---:|---:|
| Phad D-1 *02 | SHM, per +1% | record | 1.071 (1.015-1.131) | 0.013 | 2,189 |
| Phad D-1 *02 | SHM, per +1% | CDR-L3 clustered | 1.071 (1.004-1.143) | 0.037 | 2,189 |
| Phad D-1 *02 | SHM, per +1% | one per CDR-L3 | 1.028 (0.961-1.101) | 0.42 | 1,427 |
| Phad D-1 *02 | plasma vs memory | record | 1.641 (1.094-2.460) | 0.017 | 2,189 |
| Phad D-1 *02 | plasma vs memory | CDR-L3 clustered | 1.641 (0.824-3.269) | 0.16 | 2,189 |
| Phad D-1 *02 | plasma vs memory | one per CDR-L3 | 1.261 (0.753-2.110) | 0.38 | 1,427 |
| Phad D-2 *04 | SHM, per +1% | record | 1.172 (1.111-1.235) | 4.3 x 10^-9 | 1,964 |
| Phad D-2 *04 | SHM, per +1% | CDR-L3 clustered | 1.172 (1.105-1.242) | 1.0 x 10^-7 | 1,964 |
| Phad D-2 *04 | SHM, per +1% | one per CDR-L3 | 1.112 (1.043-1.186) | 0.0011 | 1,272 |
| Phad D-2 *04 | plasma vs memory | record | 1.893 (1.201-2.983) | 0.0060 | 1,964 |
| Phad D-2 *04 | plasma vs memory | CDR-L3 clustered | 1.893 (0.975-3.677) | 0.060 | 1,964 |
| Phad D-2 *04 | plasma vs memory | one per CDR-L3 | 1.647 (0.962-2.819) | 0.069 | 1,272 |

Cluster-robust estimation adjusts the standard errors only; the point estimate
is identical to the record-level model by construction. Collapsing to one
record per CDR-L3 per compartment reduced the number of observations by about
35% in both donors and changes the quantity estimated from a record-level to a
clonotype-level frequency.

The record-level estimates are produced independently by
`analyze_k31e_nt_shm.py` (Model 1) and `analyze_k31e_clonality_sensitivity.py`
and agree to four decimal places.

#### Matched heavy-chain comparison

52 receptors carrying the direct sequence-observed K31E+DDS state, across 44
distinct CDR-L3 amino-acid sequences with maximum recurrence 3. Matched
background: 9,477 IGLV3-21 paired receptors from the same six donor x
compartment strata, excluding the cases.

| Feature | Cases | Background | MH OR (95% CI) | MH P |
|---|---:|---:|---|---:|
| IGHJ3 | 7/52 (13.5%) | 1,502/9,477 (15.8%) | 0.77 (0.34-1.71) | 0.52 |
| VITT IGHV | 16/52 (30.8%) | 1,878/9,477 (19.8%) | 1.77 (0.97-3.21) | 0.059 |
| Acidic HCDR3 | 11/52 (21.2%) | 2,781/9,477 (29.3%) | 0.84 (0.43-1.64) | 0.61 |
| VITT IGHV + IGHJ3 | 1/52 (1.9%) | 278/9,477 (2.9%) | 0.57 (0.08-4.19) | 0.58 |
| VITT IGHV + acidic | 3/52 (5.8%) | 601/9,477 (6.3%) | 1.03 (0.32-3.34) | 0.96 |
| IGHJ3 + acidic | 0/52 | 640/9,477 (6.8%) | not estimable | - |
| All three | 0/52 | 106/9,477 (1.1%) | not estimable | - |

Mantel-Haenszel estimates are stratified by donor x compartment with
Robins-Breslow-Greenland confidence limits and an uncorrected score test.
Continuity-corrected P values were higher for every feature and altered no
inference. Seven comparisons were made; no feature is significant after
accounting for multiplicity. Where no events were observed among the cases the
odds ratio is a boundary value and the interval is not estimable.

The complete three-feature heavy-chain phenotype occurred in 106/9,477 (1.12%)
of matched background receptors, against 0.92% expected from the three
background marginal frequencies under independence. At that background
frequency 0.58 such receptors would be expected among 52 cases, so the observed
zero is not evidence of depletion.

#### K31E counts at three levels

Three nested counts appear across the manuscript and supplement and refer to
different sets:

| Count | Set |
|---:|---|
| 278 | all K31E-positive IGLV3-21 paired receptors |
| 133 | K31E within the allele-level DDS(D) proxy set (9,394 receptors) |
| 52 | receptors carrying the complete direct K31E+DDS state |

The difference between 133 and 52 is 81 receptors assigned *02 or *03 that
carry K31E but no longer retain DDS in CDR-L2.

## Requirements

The v2.0.0 analyses were run with Python 3.13.13 using numpy 2.5.1, scipy 1.18.1, pandas 3.0.3, statsmodels 0.15.0, and matplotlib 3.11.0. These versions document the release environment and are not intended as minimum-version requirements.

## Reproducing the analyses

The v2.0.0 analysis is implemented in the following scripts:

- `scripts/analyze_subject_btype_k31e.py`
- `scripts/analyze_k31e_nt_shm.py`
- `scripts/analyze_k31e_clonality_sensitivity.py`
- `scripts/analyze_phad_k31e_compartments.py`
- `scripts/analyze_K31E_DDS_heavy_chain_final.py`
- `scripts/mh_confint.py`
- `scripts/analyze_iglv321_k31_codon_final.py`
- `scripts/make_displays_v4.py`

The subject/compartment, nucleotide-SHM, Phad, and codon-analysis scripts accept the paired OAS input directory as a command-line argument. The CDR-L3 sensitivity analysis accepts the record-level nucleotide-SHM table as its input. The heavy-chain analysis accepts the paired OAS input directory and an output directory.

The final display generator produces the manuscript-facing figures and tables from the validated analysis outputs.

Earlier diagnostic codon-mapping scripts are not part of the v2.0.0 analysis. `analyze_iglv321_k31_codon_final.py` is the authoritative codon analysis.

## Interpretation

These analyses provide healthy-repertoire reference frequencies and sequence-context information for antibody features reported in VITT.

The principal v2.0.0 observation is that the VITT-associated IGLV3-21 K31E substitution can be recurrently acquired through somatic mutation in healthy human B-cell repertoires. The combined K31E+DDS light-chain state is also detectable in healthy paired receptors.

These observations concern repertoire occurrence and sequence context. They do not establish that healthy receptors carrying these features have the antigen specificity, affinity, functional properties, or pathogenic activity of VITT antibodies.

Likewise, failure to detect statistically significant enrichment of the examined heavy-chain features among 52 K31E+DDS receptors should not be interpreted as evidence that heavy-chain features are irrelevant. Confidence intervals remain compatible with biologically meaningful effects for some features.

## Data availability and citation

GitHub repository: https://github.com/praba-ponraj/pf4-vitt-repertoire

Zenodo concept DOI: 10.5281/zenodo.23087012

Version-specific DOI for v2.0.1: 10.5281/zenodo.24730711. The DOI for each release is shown on its Zenodo record.

See CITATION.cff for citation metadata.

## License

Code and repository-authored materials are released under the MIT License unless otherwise noted.

Raw OAS data are not redistributed and remain subject to the terms of their original sources.
