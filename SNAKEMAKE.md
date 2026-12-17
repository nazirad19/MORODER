# Running MORODER with Snakemake

This optional workflow runs the original notebooks in dependency order. It was added after the CBIO 7102 report. The report describes the original notebook analyses.

## Start in a fresh directory

Use the Linux environment and input instructions in [README.md](README.md). Start from the repository root, where the Snakefile and config.yaml are stored. For the clinical counts alone you can skip the sequencing manifest and the Zenodo files. Create the environment from environment.yml once. Install the scheduler in that environment.

```bash
conda activate moroder
python -m pip install 'snakemake==9.27.2'
```

The runner uses the active Python interpreter. It executes the plain Python cells in order in a separate process for each notebook. The notebook files stay unchanged and Jupyter does not need to be open. Check the job counts and tool threads in config.yaml against the server allocation. Leave project_dir set to the current directory, dry_run false and download_subset null. The examples schedule one notebook at a time. Each notebook can still launch multiple processes and threads internally. The default trimming and Salmon steps can each request 32 threads.

## Choose a target

| Target | Inputs to prepare | Execution order |
| --- | --- | --- |
| counts | Local Table 7 CSV prepared as in the README | 11, then 12_counts_only |
| expression | Decompressed run inventory, five Zenodo tables, reference and database access | 00, 01, 02, 03, 04, 05, 06, 05 again, 15, 16, 17, 18 |
| all | Inputs from both rows | Both branches |

Preview the planned jobs with `-n`. Remove it only when ready to execute. To run just the count analysis use the following commands.

```bash
snakemake -n --cores 1 counts
snakemake --cores 1 counts
```

For the full run, preview with `snakemake -n --cores 1 all` and launch with `snakemake --cores 1 all`. The expression branch can download about 204 GB of raw reads and needs substantial additional storage and RAM. You can also run `snakemake --cores 1 expression` on its own.

## Checkpoints and recovery

The full graph passed a dry run with Snakemake 9.27.2 and placeholder paths for the external variant tables. Notebook 00 produced the expected 2,566 runs and 1,122 libraries. Notebooks 11 and 12_counts_only reproduced the paired clinical comparisons on the local count extract. The large sequencing and survival stages have not been run through this wrapper.

Each successful notebook writes a small completion file under work/orchestration. The second pass of notebook 05 has its own file. Source notebooks remain unchanged. Before trimming, the runner checks the manifest size and the number of nonempty FASTQs per run. If ENA lacks a run, supply the verified FASTQ files in `work/fastq/<SRR>/` using the SRA fallback described in the README and repeat the command. Keep clinical inputs and outputs local.

The workflow tracks notebook completion. It does not monitor every intermediate file or database change. Check the output tables listed in the README before interpreting a run. Use a fresh project directory for changed parameters, code, or data, as individual notebooks also cache intermediate results. To repeat only the counts in place, use `snakemake --cores 1 --forceall counts`. Local logs can include sensitive input values. Keep the .snakemake directory private.

