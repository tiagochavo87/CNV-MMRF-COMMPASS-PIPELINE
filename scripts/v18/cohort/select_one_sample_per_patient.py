#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""Select one copy-number segment file per patient (V18 cohort, 908 patients).

Manuscript item: cohort definition (Methods; Figure 1, "One sample per patient").
Filters the consolidated segment tables to the file listed for each patient in the selection table (earliest
visit; bone marrow preferred over peripheral blood; ties broken by file name). Standard library only. The original
tables are never modified: filtered copies are written to --out-dir.

Inputs:  --in-dir with combined_cnvs.txt, combined_cnvs_classified_adjusted.tsv, combined_cnvs_filtrado_somatica.txt
         (V17 consolidated tables, 1,010 files); --selection data/selection_one_sample_per_patient_908.tsv
Outputs: the same three tables with the suffix _uma_amostra ("one sample") in --out-dir
Usage:   python select_one_sample_per_patient.py --in-dir <tables> --selection <selection.tsv> --out-dir <folder>
"""
import argparse, csv, os

ap = argparse.ArgumentParser()
ap.add_argument("--in-dir", required=True)
ap.add_argument("--selection", required=True)
ap.add_argument("--out-dir", required=True)
a = ap.parse_args()

with open(a.selection, encoding="utf-8") as fh:
    keep = {r["source_file"] for r in csv.DictReader(fh, delimiter="\t")}
print("files kept:", len(keep))

TABLES = {"combined_cnvs.txt": "combined_cnvs_uma_amostra.txt",
          "combined_cnvs_classified_adjusted.tsv": "combined_cnvs_classified_adjusted_uma_amostra.tsv",
          "combined_cnvs_filtrado_somatica.txt": "combined_cnvs_filtrado_somatica_uma_amostra.txt"}
for src, dst in TABLES.items():
    p = os.path.join(a.in_dir, src)
    if not os.path.exists(p):
        print("not found, skipped:", p); continue
    n_in = n_out = 0; pats = set()
    with open(p, encoding="utf-8", newline="") as fi, \
         open(os.path.join(a.out_dir, dst), "w", encoding="utf-8", newline="") as fo:
        header = fi.readline(); fo.write(header)
        cols = header.rstrip("\r\n").split("\t")
        i_src, i_pat = cols.index("source_file"), cols.index("Participant_ID")
        for line in fi:
            n_in += 1
            f = line.rstrip("\r\n").split("\t")
            if f[i_src] in keep:
                fo.write(line); n_out += 1; pats.add(f[i_pat])
    print(f"{src}: {n_in:,} rows -> {dst}: {n_out:,} rows, {len(pats)} patients")
