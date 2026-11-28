#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
gerar_tabelas_uma_amostra.py

Filters the consolidated segment tables to ONE file per patient, using
01_entrada/selecao_amostras_908.tsv (earliest visit; bone marrow preferred over
peripheral blood; ties broken by file name). Standard library only.
The original tables are never modified: filtered copies are written to --out-dir.

Usage (PowerShell), from the V18 folder:
    python .\\02_scripts\\gerar_tabelas_uma_amostra.py `
        --in-dir "..\\03_dados_processados" --selection ".\\01_entrada\\selecao_amostras_908.tsv" `
        --out-dir ".\\01_entrada"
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
