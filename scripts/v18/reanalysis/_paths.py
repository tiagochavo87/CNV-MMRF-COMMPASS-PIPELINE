"""Input and output paths for the V18 reanalysis scripts.

Environment variables (defaults follow the folder layout in scripts/v18/README.md):
    COMMPASS_ROOT      local copy of the project folder (default: current directory)
    COMMPASS_RESULTS   notebook `results/` folder of the V18 run
    COMMPASS_SEGMENTS  classified segment table of the V18 run (one sample per patient)
    COMMPASS_OUT       folder where outputs are written
"""
import os

ROOT = os.environ.get("COMMPASS_ROOT", ".")
V18 = os.path.join(ROOT, "V18_uma_amostra_por_paciente")
RES = os.environ.get("COMMPASS_RESULTS", os.path.join(V18, "05_resultados_pipeline", "results"))
SEGMENTS = os.environ.get("COMMPASS_SEGMENTS",
                          os.path.join(V18, "01_entrada", "combined_cnvs_classified_adjusted_uma_amostra.tsv"))
OUT_ROOT = os.environ.get("COMMPASS_OUT", os.path.join(V18, "reanalysis_outputs"))


def out_dir(name):
    path = os.path.join(OUT_ROOT, name)
    os.makedirs(path, exist_ok=True)
    return path
