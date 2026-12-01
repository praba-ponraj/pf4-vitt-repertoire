#!/usr/bin/env python3
"""
Germline K31 codon, local nucleotide context, and observed K31E nucleotide
routes across IGLV3-21 alleles.

Supersedes analyze_iglv321_k31_codon_context.py and
analyze_iglv321_k31_context_validated.py, both of which are incorrect:

  * ..._codon_context.py        mapped 0 records (field-name error)
  * ..._context_validated.py    located the WRONG lysine. It searched for the
                                first K downstream of the NIGSKS anchor and
                                landed on sequential index 37, the lysine in
                                WYQQ(K)PGQ in framework 2. Its own output
                                shows the failure: 0 of 278 K31E records
                                validated at the nucleotide level, with the
                                query codon still reading AAG/K.

This script uses the anchor and offset from the production caller in
analyze_paired_iglv321.py (GERMLINE_CONTEXT = "NIGSKS", GERMLINE_K_OFFSET = 4)
and never searches for a lysine. The germline and query nucleotide alignments
are mutually aligned, so one index serves both.

Note on nomenclature: the anchored residue is IMGT position 37, which is K31
in the numbering used by Wang et al. For a six-residue CDR1-IMGT, gaps are
placed from the centre of the loop outward, so NIGSKS occupies IMGT 27, 28,
29, 36, 37, 38. The sequential position in the ungapped OAS alignment is 30.
These are three labels for one residue.

    python3 analyze_iglv321_k31_codon_final.py [DATA_DIR]

Writes IGLV321_K31_codon_final.tsv and prints a summary.
"""

import csv
import gzip
import sys
from collections import Counter, defaultdict
from pathlib import Path

AA_CONTEXT = "NIGSKS"
K_OFFSET = 4

_B = "TCAG"
_AA = ("FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRR"
       "VVVVAAAADDEEGGGG")


def translate(codon):
    try:
        return _AA[16 * _B.index(codon[0]) + 4 * _B.index(codon[1])
                   + _B.index(codon[2])]
    except (ValueError, IndexError):
        return "?"


def first_call(x):
    return (x or "").split(",")[0].strip()


def main(data_dir):
    germline = defaultdict(Counter)   # allele -> (codon, context) -> n
    routes = defaultdict(Counter)     # allele -> (gcodon, qcodon, aa) -> n
    status = defaultdict(Counter)
    k31e_seen = Counter()

    for path in sorted(Path(data_dir).glob("*.csv.gz")):
        with gzip.open(path, "rt", newline="") as h:
            next(h)                                  # OAS metadata line
            for row in csv.DictReader(h):
                vcall = first_call(row.get("v_call_light"))
                if not vcall.startswith("IGLV3-21*"):
                    continue
                allele = vcall.split("*", 1)[1]

                gaa = (row.get("v_germline_alignment_aa_light") or "").upper()
                saa = (row.get("v_sequence_alignment_aa_light") or "").upper()
                gnt = (row.get("v_germline_alignment_light") or "").upper()
                snt = (row.get("v_sequence_alignment_light") or "").upper()

                p = gaa.find(AA_CONTEXT)
                if p < 0:
                    status[allele]["NO_AA_ANCHOR"] += 1
                    continue

                kpos = p + K_OFFSET
                if kpos >= len(gaa) or kpos >= len(saa):
                    status[allele]["AA_RANGE"] += 1
                    continue
                if gaa[kpos] != "K":
                    status[allele]["GERMLINE_NOT_K_AA"] += 1
                    continue

                is_k31e = saa[kpos] == "E"
                if is_k31e:
                    k31e_seen[allele] += 1

                # non-gap residues before the anchored K keep the frame
                # correct when the amino-acid alignment carries gaps
                pos = 3 * sum(c not in "-." for c in gaa[:kpos])
                if pos + 3 > len(gnt) or pos + 3 > len(snt):
                    status[allele]["NT_RANGE"] += 1
                    continue

                gcod, qcod = gnt[pos:pos + 3], snt[pos:pos + 3]
                if translate(gcod) != "K":
                    status[allele][f"GERMLINE_NOT_K_NT_{gcod}"] += 1
                    continue

                ctx = gnt[max(0, pos - 6):pos + 9]
                germline[allele][(gcod, ctx)] += 1
                status[allele]["MAPPED"] += 1

                if is_k31e:
                    routes[allele][(gcod, qcod, translate(qcod))] += 1

    # ---- report ------------------------------------------------------
    rows = []
    total_k31e = total_valid = 0

    for allele in sorted(germline):
        print(f"\nIGLV3-21*{allele}")
        for (cod, ctx), n in germline[allele].most_common(3):
            print(f"  germline {cod}({translate(cod)})  context={ctx}  n={n}")

        seen = k31e_seen[allele]
        valid = sum(n for (_, _, aa), n in routes[allele].items() if aa == "E")
        mapped_k31e = sum(routes[allele].values())
        total_k31e += seen
        total_valid += valid

        print(f"  K31E detected={seen}  nucleotide-mapped={mapped_k31e}  "
              f"encoding E={valid}")
        for (g, q, aa), n in routes[allele].most_common():
            print(f"    {g} -> {q}({aa})  n={n}")

        for key, n in sorted(status[allele].items()):
            if key != "MAPPED":
                print(f"  [{key}] {n}")

        top = germline[allele].most_common(1)
        cod, ctx = top[0][0] if top else ("", "")
        rows.append([f"IGLV3-21*{allele}", cod, translate(cod), ctx,
                     status[allele]["MAPPED"], seen, mapped_k31e, valid])

    print(f"\nTOTAL K31E detected={total_k31e}  encoding E at the "
          f"anchored codon={total_valid}")

    with open("IGLV321_K31_codon_final.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["allele", "germline_K_codon", "germline_K_aa",
                    "germline_context_nt", "mapped_records",
                    "K31E_detected", "K31E_nt_mapped", "K31E_encoding_E"])
        w.writerows(rows)
    print("\nWROTE IGLV321_K31_codon_final.tsv")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "paried-naive-human")
