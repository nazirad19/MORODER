"""Optional notebook-level orchestration. Run from a fresh MORODER checkout."""
from pathlib import Path
import yaml

settings = yaml.safe_load(Path("config.yaml").read_text(encoding="utf-8"))
if settings["dry_run"] or settings.get("download_subset") or Path(settings["project_dir"]).resolve() != Path.cwd():
    raise ValueError("Use project_dir: ., dry_run: false and download_subset: null. Preview with snakemake -n.")

# Distinct names preserve the required second QC pass after the identity checks.
order = ["00", "01", "02", "03", "04", "05", "06", "05_again", "15", "16", "17", "18"]
parent = {**dict(zip(order[1:], order)), "12": "11"}
names = {s: next(Path(".").glob(s[:2] + "_*.ipynb")).name for s in order + ["11"]}
names["12"] = "12_counts_only.ipynb"
def done(stage):
    return f"work/orchestration/{stage}.ok"

def requirements(w):
    deps = [done(parent[w.stage])] if w.stage in parent else []
    if w.stage == "00":
        deps.append(settings["runs_csv"])
    if w.stage == "06":
        deps.extend(str(Path(settings["zenodo_variant_dir"]) / (name + ".tsv"))
                    for name in ["breast", "PDAC", "NSCLC", "colorectal", "control"])
    if w.stage == "11":
        deps.append(settings["table7_csv"])
    return deps

rule all:
    input: done("18"), done("12")

rule counts:
    input: done("12")

rule expression:
    input: done("18")

rule notebook:
    input:
        source=lambda w: names[w.stage],
        common=["config.yaml", "moroder_utils.py", "run_moroder_stage.py", "Snakefile"],
        deps=requirements
    output:
        "work/orchestration/{stage}.ok"
    wildcard_constraints:
        stage="|".join(names)
    shell:
        "python run_moroder_stage.py {wildcards.stage:q} {input.source:q} {output:q}"

