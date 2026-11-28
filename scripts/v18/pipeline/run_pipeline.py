#!/usr/bin/env python3
"""
Executa o notebook CNV_MMRF_COMMPASS_V17_Rodado.ipynb fora do Colab, célula a célula,
sobre uma tabela de segmentos já consolidada (em vez de baixar do GDC).

Uso:
  python run_pipeline.py --notebook CNV_MMRF_COMMPASS_V17_Rodado.ipynb \
      --segments combined_cnvs_uma_amostra.txt --gdc-files gdc_cnv_files.tsv \
      --os-df os_df_patient_level.tsv --cytoband cytoBand_hg38.tsv \
      --chromsizes hg38.chrom.sizes --out-dir saida --run-id V18

O código das análises é o do notebook, sem alteração. São substituídas apenas as células
de entrada:
  3) listagem do GDC  -> lê gdc_cnv_files.tsv e mantém os arquivos presentes em --segments
  4) download         -> pulada
  6) leitura dos .seg -> lê --segments (mesmas colunas de combined_cnvs.txt)
  13) clínica/OS      -> lê os_df_patient_level.tsv (saída da própria célula no V17)
A célula final de backup (.zip + download do Colab) é pulada.
"""
import argparse, json, os, sys, time, traceback, io, contextlib, shutil, re

ap = argparse.ArgumentParser()
ap.add_argument("--notebook", required=True)
ap.add_argument("--segments", required=True)
ap.add_argument("--gdc-files", required=True)
ap.add_argument("--os-df", required=True)
ap.add_argument("--cytoband", required=True)
ap.add_argument("--chromsizes", required=True)
ap.add_argument("--out-dir", required=True)
ap.add_argument("--run-id", default="V18")
ap.add_argument("--start", type=int, default=0)
ap.add_argument("--stop", type=int, default=10**6)
ap.add_argument("--skip", default="5,88")
a = ap.parse_args()

for k in ["notebook", "segments", "gdc_files", "os_df", "cytoband", "chromsizes", "out_dir"]:
    setattr(a, k, os.path.abspath(getattr(a, k)))

import matplotlib
matplotlib.use("Agg")

os.makedirs(a.out_dir, exist_ok=True)
os.chdir(a.out_dir)
LOGS = os.path.join(a.out_dir, "logs_execucao")
os.makedirs(LOGS, exist_ok=True)

nb = json.load(open(a.notebook, encoding="utf-8"))
cells = [(i, "".join(c["source"])) for i, c in enumerate(nb["cells"]) if c["cell_type"] == "code"]
skip = {int(x) for x in a.skip.split(",") if x.strip()}

BASE = os.path.join("outputs", f"run_{a.run_id}")

REPL = {}

# célula 2: só troca o RUN_ID
def patch_cell2(src):
    return re.sub(r'RUN_ID = "[^"]*"', f'RUN_ID = "{a.run_id}"', src, count=1)

REPL[4] = f'''
# 3) GDC: lista de arquivos lida do disco (sem consulta à API)
files_df = pd.read_csv(r"{a.gdc_files}", sep="\\t")
_keep = pd.read_csv(r"{a.segments}", sep="\\t", usecols=["source_file"])["source_file"].unique()
files_df = files_df[files_df["file_name"].isin(_keep)].reset_index(drop=True)
print(f"[OK] arquivos CNV mantidos: {{len(files_df)}} | pacientes: {{files_df['cases.submitter_id'].nunique()}}")
files_df_path = os.path.join(RAW_DIR, "gdc_cnv_files.tsv")
files_df.to_csv(files_df_path, sep="\\t", index=False)
export_df_stats(files_df, "gdc_cnv_files")
'''

REPL[7] = f'''
# 6) LOAD: tabela consolidada já existente (mesmo esquema de combined_cnvs.txt)
VALID_CHR = set([str(i) for i in range(1,23)] + ["X","Y"])
df_all = pd.read_csv(r"{a.segments}", sep="\\t", dtype={{"Chromosome": "string"}}, low_memory=False)
print(f"[OK] Segmentos carregados: {{len(df_all):,}} | arquivos: {{df_all['source_file'].nunique()}}")
df_all["Chromosome"] = df_all["Chromosome"].astype("string")
df_all["Start"] = pd.to_numeric(df_all["Start"], errors="coerce")
df_all["End"]   = pd.to_numeric(df_all["End"], errors="coerce")
df_all["Segment_Mean"] = pd.to_numeric(df_all["Segment_Mean"], errors="coerce")
df_all["Participant_ID"] = df_all["Participant_ID"].astype("string")
df_all = df_all[df_all["Chromosome"].isin(VALID_CHR)]
df_all = df_all[df_all["Start"].notna() & df_all["End"].notna()]
df_all = df_all[df_all["End"] > df_all["Start"]]
df_all = df_all[df_all["Participant_ID"].notna()]
df_cnvs_final = df_all[["Chromosome","Start","End","Segment_Mean","source_file","file_id","Participant_ID"]].copy()
df_cnvs_final["__JOIN_ID__"] = df_cnvs_final["Participant_ID"].astype("string")
parq_path = os.path.join(PROC_DIR, "cnv_segments.parquet")
tsv_path  = os.path.join(PROC_DIR, "combined_cnvs.txt")
df_cnvs_final.to_parquet(parq_path, index=False)
df_cnvs_final.to_csv(tsv_path, sep="\\t", index=False)
export_df_stats(df_cnvs_final, "df_cnvs_final")
print("pacientes:", df_cnvs_final["Participant_ID"].nunique(), "| arquivos:", df_cnvs_final["source_file"].nunique())
'''

REPL[18] = '''
# célula 18 (clinical.tsv bruto) substituída pela leitura de os_df_patient_level.tsv na célula 19.
# Mantidos os utilitários que células posteriores usam.
import glob, re
def _find_first(paths):
    for p in paths:
        hits = glob.glob(p, recursive=True)
        if hits:
            return sorted(hits)[0]
    return None
def pick_col(df, candidates):
    for c in candidates:
        if c in df.columns:
            return c
    return None
print("[INFO] clínica: usa os_df_patient_level.tsv")
'''

REPL[19] = f'''
# 13) OS/CLINICAL LOCKDOWN: lê a tabela paciente-nível gerada por esta mesma célula no V17
import re
os_df = pd.read_csv(r"{a.os_df}", sep="\\t", low_memory=False)
os_df["Participant_ID"] = os_df["Participant_ID"].astype(str)
os_df["__JOIN_ID__"] = os_df["Participant_ID"].astype(str)
STAGE_COLUMNS_AVAILABLE = sorted([c for c in os_df.columns
    if ("iss_stage" in c.lower()) or re.search(r"(?:^|\\.|_)(stage|staging)(?:$|_|\\.)", c.lower())])
audit = {{
    "n_patients": int(os_df.shape[0]),
    "n_dead": int(os_df["event"].sum()),
    "n_alive": int((1 - os_df["event"]).sum()),
    "age_non_null": int(os_df["age"].notna().sum()),
    "gender_non_null": int(os_df["demographic.gender"].notna().sum()),
    "iss_non_null": int(os_df["diagnoses.iss_stage"].notna().sum()),
}}
audit_path = os.path.join(LOG_DIR, "clinical_input_audit.txt")
with open(audit_path, "w") as f:
    for k, v in audit.items():
        f.write(f"{{k}}\\t{{v}}\\n")
out_os = os.path.join(RES_DIR, "os_df_patient_level.tsv")
os_df.to_csv(out_os, sep="\\t", index=False)
print("[OK] os_df carregado:", os_df.shape, audit)
'''

class Tee(io.TextIOBase):
    def __init__(self, *streams): self.streams = streams
    def write(self, s):
        for st in self.streams:
            st.write(s); st.flush()
        return len(s)
    def flush(self):
        for st in self.streams: st.flush()

g = {"__name__": "__main__", "display": lambda *x, **k: [print(v) for v in x]}
status = []
status_path = os.path.join(LOGS, "status_celulas.tsv")
master = open(os.path.join(LOGS, "execucao_completa.log"), "a", encoding="utf-8")

# insumos em cache nos caminhos que o notebook espera
os.makedirs(os.path.join(BASE, "processed"), exist_ok=True)
os.makedirs(os.path.join(BASE, "raw"), exist_ok=True)
shutil.copy(a.cytoband, os.path.join(BASE, "processed", "cytoBand_hg38.tsv"))
shutil.copy(a.chromsizes, os.path.join(BASE, "processed", "hg38.chrom.sizes"))

for idx, src in cells:
    if idx < a.start or idx > a.stop:
        continue
    if idx in skip:
        status.append((idx, "pulada", 0.0, "")); continue
    if idx == 2:
        src = patch_cell2(src)
    if idx in REPL:
        src = REPL[idx]
    # magics/shell do Colab, se houver
    src = "\n".join(("# " + l) if l.lstrip().startswith(("!", "%")) else l for l in src.split("\n"))
    t0 = time.time()
    hdr = f"\n{'='*30} CELULA {idx} {'='*30}\n"
    master.write(hdr); master.flush()
    sys.__stdout__.write(hdr); sys.__stdout__.flush()
    err = ""
    try:
        with contextlib.redirect_stdout(Tee(master)), contextlib.redirect_stderr(Tee(master)):
            exec(compile(src, f"<celula_{idx}>", "exec"), g)
        st = "ok"
    except BaseException as e:
        if isinstance(e, KeyboardInterrupt):
            raise
        st = "ERRO"
        err = f"{type(e).__name__}: {e}"[:400].replace("\n", " ")
        master.write(traceback.format_exc()); master.flush()
    dt = time.time() - t0
    try:
        import matplotlib.pyplot as _plt
        _plt.close("all")
    except Exception:
        pass
    status.append((idx, st, round(dt, 1), err))
    sys.__stdout__.write(f"[celula {idx}] {st} em {dt:.1f}s {err}\n"); sys.__stdout__.flush()
    with open(status_path, "w", encoding="utf-8") as f:
        f.write("celula\tstatus\tsegundos\terro\n")
        for r in status:
            f.write("\t".join(map(str, r)) + "\n")

print("FIM")
