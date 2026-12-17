# MORODER pipeline (protocol v1.0)

Twelve notebooks that implement `MORODER_study_protocol` from raw FASTQ to the four aims. All logic lives in `moroder_utils.py`; the notebooks are thin, ordered steps. One file, `config.yaml`, controls everything.

## Setup on the server

```bash
unzip MORODER_pipeline_bundle.zip && cd MORODER_pipeline   # work/, refs/, results/ are created here: ~204 GB raw FASTQ + a similar amount of trimmed reads + ~50 GB references/indexes at peak (raw FASTQ can be deleted after notebook 02)
mamba env create -f environment.yml          # or: conda env create -f environment.yml
conda activate moroder
python -m ipykernel install --user --name moroder
# edit config.yaml: jobs and threads (and salmon: decoys: none if < ~40 GB RAM); run the notebooks from this folder
```

`inputs/` must contain:
* `ctc_dataset_runs.csv` (dataset survey, one row per SRA run);
* `newcomer_supp_table7_serial_ctc_counts.csv` (Newcomer et al. Supplementary Table 7);
* `zenodo_cgi/` (the top-level `breast.tsv`, `PDAC.tsv`, `NSCLC.tsv`, `colorectal.tsv`, `control.tsv` from Zenodo 10.5281/zenodo.15829402).

## Order

| Notebook | What it does | Rough cost |
|---|---|---|
| 00_setup_manifest | tool versions, adapters, manifest (2,566 runs, 1,122 libraries, ~204 GB) | seconds |
| 01_download_fastq | ENA download, MD5-checked, resumable | hours (network) |
| 02_trim_read_qc | FastQC, fastp, read-1 50 bp crop, MultiQC, run flags | ~1–3 h |
| 03_salmon_index_quant | GENCODE v46 + vM35 decoy-aware index; salmon per library (full and crop) | index ~1–2 h, ~40 GB RAM; quant ~2–4 h |
| 04_import_gene_matrices | tximport logic → gene × library parquet matrices | minutes |
| 05_library_qc | QC metrics, fixed + MAD thresholds, CTC identity, library flow | seconds |
| 06_alignment_identity | STAR 2-pass, featureCounts, somalier relatedness, Zenodo variant support | ~2–4 h, ~32 GB RAM |
| 05_library_qc (again) | re-run so variant support enters the identity call | seconds |
| 07_contamination | reference profiles, marker-scaling (primary) and NNLS (secondary), blood-gene list | minutes |
| 08_aim1_cluster_programme | pseudo-cluster DE (B = 100), secondary contrasts, sensitivity, replication, gene sets | ~1–3 h (8 CPUs) |
| 09_aim2_wbc_contact | CTC–WBC vs homotypic (patients; xenograft human genes) | minutes |
| 10_aim3_terminal | terminal identity/composition, signature scores, between-study null | minutes |
| 11_aim4_counts_near_death | two-part GEE on Supplementary Table 7 | seconds |

Test first: set `download_subset` to a few SRR accessions and `dry_run: true` to see the commands, then run for real.
Every shell step writes a `.done` flag only after success, so re-running a notebook resumes where it stopped. Failures are listed at the end of each parallel step and are never silently skipped.

## Outputs

`results/` holds the QC tables, library flow, contamination estimates, the DE tables with evidence labels (`aim1/aim1_results_with_evidence.csv`), gene-set results, between-study null, Aim 4 model tables, and figures in `results/figures/`. Record any deviation from the protocol in `deviations.md` (date, what, why).

## What was tested before delivery

All 12 notebooks were smoke-tested on Windows in a sandbox without the bioinformatics binaries. Each notebook's code cells were executed in order in one Python process; the sandbox blocks Jupyter kernels, so they did not run through a Jupyter kernel. Every notebook finished without error (logs in `smoke_test/`).

| Notebook | How it was run |
|---|---|
| 00 | real |
| 01 | real ENA download with MD5 check of 3 small runs (6 files) |
| 02, 03, 06 | dry run: commands generated and inspected, tools not executed |
| 04, 05, 07–11 | real, on salmon-format `quant.sf` files built from the deposited GEO count matrices of the 1,038 libraries that have them (one or two GENCODE v46 transcripts per gene, real transcript lengths). Notebook 11 used the real Supplementary Table 7. |

Smoke-test settings that differ from the server defaults:

* B = 4 primary draws and 2 per sensitivity analysis (server: 100 and 20);
* `n_cpus: 1`, because the sandbox blocks the process pipes PyDESeq2 uses for parallel work.

Not tested here:

* the tools themselves (fastp, FastQC, MultiQC, salmon, STAR, featureCounts, somalier, bcftools);
* the xenograft species split (the deposited matrices are already split by species);
* the featureCounts sensitivity analysis and variant support (no BAM files);
* GSE135992 (no mock data built);
* exploratory GSEA (Enrichr download blocked in the sandbox).

Run 02/03/06 on a few libraries first (`download_subset`) and check `logs/` and `work/*/`.

**Note on independence.** The smoke test ran the analysis code on the deposited counts of the same libraries that the study will reprocess. The changes made during testing were all driven by QC and diagnostics, never by DE results:

* identity threshold on purified references;
* MAD outliers within cell state;
* globin genes excluded from deconvolution markers;
* marker-scaling contamination estimate;
* pooled libraries excluded;
* block parsing fixed;
* correlation-adjusted set tests.

They are recorded in the protocol (v1.1). Freeze the protocol before running the reprocessed data, and log anything later in `deviations.md`.
