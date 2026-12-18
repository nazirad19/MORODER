# MORODER

**Nazira Dunbayeva and Anel Umirbaeva**  
Both authors contributed equally to this project.

**CBIO 7102 · Circulating tumour cell clusters and the timing of changes near death**

Can a change in circulating tumour cells be detected while patients are alive? We compared single cells with clusters, checked the expression signals in xenografts, and separated changes between living visits from differences at autopsy. A separate survival analysis tests gene scores in tumour tissue.

| Report result | Where to start |
| --- | --- |
| Cluster genes and pathway enrichment | [15](15_traditional_qc.ipynb) and [16](16_traditional_aim1_aim2.ipynb) |
| Autopsy and living-cohort comparisons | [17](17_traditional_aim3.ipynb) |
| Serial counts and paired tests | [11](11_aim4_counts_near_death.ipynb) and [12](12_counts_only.ipynb) |
| TCGA and METABRIC survival | [18](18_traditional_survival.ipynb) |

This package accompanies the December 2026 report on circulating tumour cell (CTC) clusters and counts near death. The final expression analyses use notebooks 15 through 18. The older protocol, ORIGINAL_README.md and notebooks 07-10, 13 and 14/14b describe earlier analyses. Running them alone gives different results.

## Run with Snakemake

Use [Snakemake](SNAKEMAKE.md) to schedule the notebooks or follow the [manual instructions](#manual-execution-and-expected-results) to inspect each step in Jupyter. The workflow uses the same analysis code. We added it after the original project analyses.

### Set up the environment

Use a Linux x86-64 machine and run notebooks from this directory. Allow approximately 204 GB for raw data, at least as much for cleaned reads, and additional space for the genome indexes, alignments and intermediate files. The decoy-aware Salmon index needs about 40 GB RAM. Check storage and thread counts in config.yaml before running.

```bash
git clone https://github.com/nazirad19/MORODER.git
cd MORODER
conda env create -f environment.yml
conda activate moroder
python -m pip install 'snakemake==9.27.2'
```

### Choose what to run

| Target | Inputs | Preview without launching jobs |
| --- | --- | --- |
| `counts` | [Local Table 7 extract](#preparing-the-clinical-input) only | `snakemake -n --cores 1 counts` |
| `expression` | Run inventory, five Zenodo files and reference data | `snakemake -n --cores 1 expression` |
| `all` | Both sets of inputs | `snakemake -n --cores 1 all` |

Prepare the inputs for your chosen target before previewing it. Remove `-n` to execute. For example, `snakemake --cores 1 counts` runs the clinical analysis without downloading sequencing reads. The scheduler runs one notebook at a time. Individual tools still use the thread counts in `config.yaml`.

We verified the manifest and reproduced the clinical count comparisons with this workflow. The complete 14-stage graph passed a dry run with placeholder variant files. The sequencing and survival stages still need an end-to-end run. See the [workflow guide](SNAKEMAKE.md) for checkpoints, recovery and data requirements.

### Data sources

- Run `xz -dk inputs/ctc_dataset_runs.csv.xz` to unpack the sequencing run inventory. The project filters it to six series and excludes repeated libraries from GSE111065. Obtain reads through the download notebook. If the five missing GSE295441 runs are absent from ENA, retrieve their corresponding SRA FASTQ files at the manifest paths and verify the SRA read totals.
- inputs/newcomer_supp_table7_serial_ctc_counts.csv is a local input. Download Supplementary Table 7 from Newcomer et al., Nature Medicine (2025), https://doi.org/10.1038/s41591-025-03966-3. Prepare it with the instructions below. Patient measurements and variant files stay outside version control.
- For notebook 06 fetch the top-level breast.tsv, PDAC.tsv, NSCLC.tsv, colorectal.tsv and control.tsv from https://doi.org/10.5281/zenodo.15829402 into inputs/zenodo_cgi/. Donor variant tables are excluded from this distribution. Do not use the similarly named subdirectories.
- For pathway tests allow access to Enrichr or place the exact MSigDB_Hallmark_2020, Reactome_2022 and GO_Cellular_Component_2023 files as `<collection>.gmt` in refs/genesets/. Notebook 18 queries cBioPortal and caches results under work/cbioportal/. Preserve reference files, cohort snapshots and package versions when repeating the study.

## Preparing the clinical input

For the count analysis you can skip the sequencing downloads. From the project root, run `python prepare_table7.py /path/to/table7.xlsx` in the environment above. The script accepts an Excel sheet or a CSV with the published column headings, one row per visit. It looks for the Patient, Cohort and Visit header row. For a workbook with several sheets, pass `--sheet "Sheet name"` if necessary. If the source uses a multirow heading, flatten it to the names in `prepare_table7.py` first. Retain original patient codes, visit numbers, Post-Mortem labels, zero counts and missing values. Leave dates out. Check the expected 48 living visits from 21 cancer patients, 21 cancer autopsies, nine living control visits and ten control autopsies. The source has an unmeasured final visit for one cancer patient. This matters for the paired test.

## Manual execution and expected results

To run interactively, use the same Conda environment. You can skip installing Snakemake for this route.

```bash
python -m pip install jupyterlab nbconvert
python -m ipykernel install --user --name moroder
jupyter lab
```

Run each listed notebook top to bottom with the moroder kernel. Use a fresh output directory and leave dry_run false for an analysis. For example, this command runs the setup notebook.

```bash
jupyter nbconvert --to notebook --execute 00_setup_manifest.ipynb --ExecutePreprocessor.kernel_name=moroder --ExecutePreprocessor.timeout=-1 --output 00_executed.ipynb
```

1. Run 00, 01, 02, 03 and 04. Check the manifest (2,566 runs, 1,122 libraries). These steps prepare reads, quantify against the combined human and mouse reference, and make gene matrices. Use full-length matrices for the final analyses. Older cropped matrices are auxiliary.
2. Run 05, 06 and then 05 again for library metrics, alignment and identity checks. Run 15_traditional_qc to apply the final adaptive QC and NNLS blood-fraction estimates. Use results/traditional/library_qc_traditional.csv and nnls_fractions.csv. Expect 941 retained libraries. The original QC calls in 05 do not define eligibility in the final report.
3. Run 16_traditional_aim1_aim2. The adjusted direct cluster contrast and the comparison involving white cells produce aim1_results_traditional.csv, aim1_cluster_genes.csv and gsea_traditional.csv under results/traditional/. Check 53 adjusted patient genes at FDR < 0.05 and six with same-direction xenograft P < 0.05. The custom panels are HYPOTHESIS_SETS in moroder_utils.py.
4. Run 17_traditional_aim3 for full and depth-matched autopsy contrasts. Inspect results/traditional/aim3/de_counts_summary.csv. The reference comparison tests 9,642 genes at full depth. The exonic fraction is descriptive.
5. Run 11_aim4_counts_near_death and 12_counts_only for the clinical analysis. The latter is an output-cleared copy of the setup and Aim 4 cells from notebook 12, so it does not require legacy expression outputs. Check results/aim4/postmortem_vs_last_premortem.csv, wilcoxon_paper_vs_premortem.csv and within_between_slopes.csv. The last living visit is a distinct comparison from the first available visit.
6. Run 18_traditional_survival after 16. Check results/traditional/survival/cox_results_all.csv, random_set_null.csv and survival_summary.csv. The report uses overall survival, with an estimated procoagulant HR per SD of 1.13 for pooled TCGA and 1.08 for METABRIC. Returned values may change if the public databases change.

The original protocol documents the starting design. The revised pipeline uses adaptive QC, direct pseudobulk contrasts, NNLS adjustment, preranked GSEA, matched-depth comparisons and an exploratory survival analysis. The legacy smoke tests do not establish that this revision runs end to end. No raw FASTQs or computed matrices are bundled. This distribution contains the analysis notebooks and helper code, with notebook output cells cleared. It does not include the separate exploratory 88-laboratory screen or code for the final typesetting of figures. The article focuses on results covered by the notebooks. The original supplemental terminal_rna_integrity.csv is absent, so the optional RNA-integrity diagnostics in notebook 17 require a separate upstream file. They are not used to select samples or estimate the reported expression contrasts. The archived legacy notebook 13 holds superseded results. Notebook 18 replaces it for survival.
