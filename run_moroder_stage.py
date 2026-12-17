"""Execute one original notebook and check its expected files before recording success."""
from pathlib import Path
import csv
import sys
import yaml
import json
import os
os.environ.setdefault("MPLBACKEND", "Agg")

def check_fastqs(results, raw):
    with (results / "manifest_runs.csv").open(encoding="utf-8-sig") as f:
        rows = list(csv.DictReader(f))
    if len(rows) != 2566:
        raise ValueError(f"Expected 2,566 runs, found {len(rows)}. Check the manifest.")
    missing = []
    for row in rows:
        files = list((raw / row["srr"]).glob("*.fastq.gz"))
        if len(files) != (2 if row["layout"].upper() == "PAIRED" else 1) or any(f.stat().st_size == 0 for f in files):
            missing.append(row["srr"])
    if missing:
        raise RuntimeError(f"Check FASTQ inputs for {len(missing)} runs including {missing[:12]}. See README for the SRA fallback.")

def run(stage, source, stamp):
    cfg = yaml.safe_load(Path("config.yaml").read_text(encoding="utf-8"))
    results = Path(cfg["dirs"]["results"])
    required = {
        "00": ["manifest_runs.csv", "libraries.csv"],
        "01": ["download_status.csv"],
        "02": ["qc/fastp_runs.csv"],
        "05": ["qc/library_qc.csv"],
        "05_again": ["qc/library_qc.csv"],
        "11": ["aim4/postmortem_vs_last_premortem.csv"],
        "12": ["aim4/wilcoxon_paper_vs_premortem.csv", "aim4/within_between_slopes.csv"],
        "15": ["traditional/library_qc_traditional.csv", "traditional/nnls_fractions.csv"],
        "16": ["traditional/aim1_cluster_genes.csv", "traditional/gsea_traditional.csv"],
        "17": ["traditional/aim3/de_counts_summary.csv"],
        "18": ["traditional/survival/cox_results_all.csv", "traditional/survival/survival_summary.csv"],
    }
    if stage == "02":
        check_fastqs(results, Path(cfg["dirs"]["fastq"]))
    # All project code cells are plain Python. Use a clean process per notebook
    # and a shared namespace across cells. Skip interactive displays in batch mode.
    nb = json.loads(Path(source).read_text(encoding="utf-8"))
    namespace = {"__name__": "__main__", "display": lambda *args, **kwargs: None}
    for i, cell in enumerate(nb["cells"], 1):
        if cell["cell_type"] == "code":
            code = compile("".join(cell["source"]), f"{source} cell {i}", "exec")
            exec(code, namespace)
    for name in required.get(stage, []):
        path = results / name
        if not path.is_file() or not path.stat().st_size:
            raise RuntimeError(f"Missing or empty output {path}")
    dest = Path(stamp)
    dest.parent.mkdir(parents=True, exist_ok=True)
    dest.write_text(source + "\n", encoding="utf-8")

if __name__ == "__main__":
    run(*sys.argv[1:])

