---
title: "MORODER — full study protocol (pre-specified analysis plan)"
subtitle: "Tumour-intrinsic expression of circulating tumour cell clusters, and CTC dynamics near death"
author: "Anel Umirbaeva, Nazira Dunbayeva — CBIO 7102"
date: "Version 1.1, 22 November 2026 (to be frozen before any reprocessed data are analysed)"
---

# Change log

**v1.1 (22 Nov 2026), from pipeline smoke-testing.** All changes are technical: they were driven by QC and diagnostics, not by DE results.

1. CTC-identity threshold is set on purified reference blood cells only; bulk 'WBC' collections carry an epithelial tail.
2. MAD outliers are computed within study × origin × cell state.
3. Globin genes are excluded from deconvolution markers (no red-cell reference).
4. Marker scaling is the primary contamination estimate; NNLS is secondary.
5. Pooled libraries are excluded from cell-level contrasts.
6. GSE180097 blocks use sampling time (10h/22h).
7. Unstable-LFC reporting flag added.
8. Inter-gene correlation is always estimated in set tests.
9. Aim 3 circularity caveat added.

# 0. Why the design changed after the midterm

Three findings from the data audit change the study. Each is documented in the dataset survey files.

1. **The midterm comparator is a duplicate.** All 172 CTC libraries in GSE111065, including the 69 patient libraries analysed at the midterm, are re-deposits of GSE109761 libraries. They match run for run on read and base counts, and the titles differ only by a "#2" suffix. GSE109761 (Szczerba et al. 2019) is therefore the primary antemortem cohort; GSE111065 contributes only its 38 unique cell-line libraries. Pooling the two would double count every library.
2. **No RNA library carries time-to-death information.** All 29 GSE295441 libraries were drawn at autopsy. They have no per-library vessel site, timepoint or days-to-death field. RNA can therefore describe terminal CTCs, but cannot test proximity to death.
3. **Death proximity can be studied with counts.** Supplementary Table 7 of Newcomer et al. (2025) gives per-visit total, single and cluster CTC concentrations for 21 cancer patients and 10 controls. Time is indexed by visit before death; there are no calendar dates.

The study therefore separates two questions. RNA addresses what is *tumour-intrinsic* in CTC clusters. Counts address *when* clusters appear relative to death.

# 1. Aims and pre-specified hypotheses

| Aim | Question | Data | Primary analysis | Status of the result |
|---|---|---|---|---|
| **1 (primary)** | Which genes are expressed differently by tumour cells in homotypic CTC clusters compared with single CTCs, once input amount and blood-cell contamination are controlled? | GSE109761 patients (discovery); GSE180097 and GSE109761 xenografts, GSE180097 patient 2 (replication) | Donor-level pseudobulk DE: real clusters vs size-matched pseudo-clusters | Confirmatory |
| 2 (secondary) | Does contact with white blood cells change tumour-cell expression (CTC–WBC vs homotypic clusters)? | GSE109761 (CTC fractions of dissociated CTC–WBC clusters; xenograft human reads) | Species-split xenograft DE; patient CTC-fraction DE | Secondary, replication of Szczerba 2019 |
| 3 (descriptive) | What are terminal CTCs (GSE295441) made of, are they tumour cells, and do they carry the Aim 1 cluster programme beyond ordinary between-study variation? | GSE295441; antemortem studies for calibration | Variant-based identity; deconvolution; rank-based signature scores against an empirical between-study null | Descriptive |
| 4 (descriptive) | How do CTC and cluster counts change over the last visits before death? | Newcomer Supp. Table 7 | Two-part (hurdle) GEE model on visits-before-death | Descriptive / candidate |

**Pre-specified hypotheses.**

- H1a. Cell–cell junction genes are higher in real clusters than in size-matched pseudo-clusters. These include desmosome and adherens-junction genes, with plakoglobin (JUP) as the published positive control (Aceto et al. 2014).
- H1b. Tumour-intrinsic procoagulant genes (F3, ANO6, PROCR, SERPINE1, PLAUR, F2R, F2RL1, TFPI2, PDPN) are higher in clusters. Platelet-specific transcripts (PPBP, PF4, ITGA2B, GP9, GP1BB, TUBB1) are treated as contamination markers, not as tumour biology.
- H1c. Most of the midterm cluster-vs-single signal is explained by input amount and contamination. This hypothesis is designed to be falsifiable: if the real-cluster contrast is much weaker than the naive contrast, that is itself a reportable result.
- H3. The terminal–antemortem difference in Aim 1 signature scores lies within the range of differences between independent antemortem studies. The alternative is that it exceeds that range.
- H4. The probability of detecting any CTC rises over the final premortem visits. Post-mortem positivity in controls defines the background.

# 2. Data

## 2.1 Included series

| Series | Role | Libraries used | Read layout | Size (GB, gz) | Notes |
|---|---|---|---|---|---|
| GSE109761 (Szczerba 2019) | Aim 1 discovery; Aim 2; blood-cell references | 121 patient; 200 xenograft; 51 mouse-model; 98 reference blood (76 human) | SE 76, NextSeq 500 | 50.3 | 7 donors with singles and homotypic clusters (Br7, Br11, Br16, Br23, Br39, Br57, Br61); 9 counting CTC–WBC (adds Br30, Br37) |
| GSE180097 (Diamantopoulou 2022) | Aim 1 replication; species split | 36 patient (patient 2); 270 xenograft (Br16, LM2) | SE 72, NextSeq 500, 4 runs per GSM | 40.9 | Sampling time (10h/22h; day/night for the patient) is in the titles and enters the model as a block |
| GSE295441 (Newcomer 2025) | Aim 3 terminal cohort | 29 | 24 PE 2×151 + 5 SE 101, NovaSeq X Plus | 49.0 | GSM8948195–97 (patient 022) are effectively empty (15–60 reads) |
| GSE144495 | Aim 3 null calibration | 195 single CTCs, 41 breast-cancer donors | PE 51/101, HiSeq 2000 | 56.0 | Different lab, capture (CTC-iChip) and chemistry (SMARTer v3) |
| GSE111065 (cell lines only) | Blood-free tumour reference | 38 | SE 76 | 5.4 | CTC libraries are duplicates of GSE109761 and are excluded |
| GSE135992 | Platelet-contamination reference | 84 | SE 50/51, HiSeq 2500 | 2.3 | MDA-MB-453 spiked into blood, ± antiplatelet treatment (Fudan University) |

Total: about 204 GB in 2,566 runs after removal of redundant copies. Optional extensions: GSE157743 (second null calibrator: melanoma single CTCs plus healthy-donor WBC), GSE126669 (xenograft clusters) and GSE249233 (Aceto-lab patient CTC pools); together about 28.6 GB. GSE202650 (97.9 GB for 12 samples) is not recommended.

## 2.2 Excluded series and why

- **SOLiD colour-space data** (7 MGH series, including GSE51827, the only other patient set with singles and clusters): fastp and salmon cannot process colour-space reads, so these cannot enter a uniform pipeline. We cite them, but do not reanalyse them.
- **Droplet (10x) CTC data** (GSE303593, GSE294399, GSE337705/6, GSE107747, GSE288451): different technology and unit of measurement.
- **Bulk or pooled CTC RNA and Fluidigm C1 single-cell series**: no per-cluster libraries.

## 2.3 Units and identity rules

- **Pooled libraries.** Libraries made from pools of several CTCs or clusters (24 in GSE180097, e.g. 'pool of 10 CTC clusters') are a different unit. They are excluded from cell-level contrasts and kept only for description.
- **Unit of inference.** The biological replicate is the **donor**, or the mouse for xenograft data where the mouse ID is recorded. A library is never the unit for a confirmatory p-value.
- **Shared donors.** Br16 and Br61 exist as patient samples and as xenografts. They are one genetic donor each: they may contribute to discovery and replication only if the replication libraries are independent, which they are. They are never counted twice in a single test.
- **Genotype check.** Donor identity is checked with germline genotypes before analysis (somalier on genome alignments; §3.6). This resolves GSM8948190 (titled patient 037, labelled 021). It also tests whether any GSE295441, GSE180097 or Basel donor is the same person as another.

# 3. Preprocessing (identical for every library)

All steps run from one configuration file and one pinned conda environment. Tool versions are written to a log at run time.

## 3.1 Acquisition

- FASTQ files are downloaded from ENA (`fastq_ftp`), and each file is checked against the ENA `fastq_md5`. A failed checksum is retried, never ignored.
- Every run is recorded in `ctc_dataset_runs.csv`. Runs flagged `redundant_copy` are not downloaded.
- Each run is trimmed and QC'd separately. A library (GSM) is then quantified in one salmon call from all of its runs that have reads after trimming (all of GSE180097 has 4 runs per GSM).

## 3.2 Read QC and trimming

- FastQC on raw reads, then **fastp** with:
  - Adapters: Nextera transposase (CTGTCTCTTATACACATCT) and the Smart-seq2 ISPCR/TSO oligos, given explicitly as an adapter FASTA (auto-detection is unreliable for single-end data).
  - Poly-G trimming for two-colour instruments (NextSeq, NovaSeq), poly-X trimming, sliding-window quality 20, minimum length 25.
- MultiQC summarises FastQC, fastp and salmon per series.
- Pre-specified run-level flags: post-trim reads < 50,000; adapter content > 50%; duplication rate in the top 1% of its study.

## 3.3 Read-length harmonisation (cross-study analyses only)

Read length ranges from 50 to 151 bp, and 5 of the 29 terminal libraries are single-end. For every **cross-study** comparison (Aim 3), each library is therefore also quantified from **read 1 only, cropped to 50 bp** (fastp `--max_len1 50`). Within-study analyses (Aims 1–2) use full reads. Running both versions lets us show how much a cross-study difference depends on read geometry.

## 3.4 Quantification

- **salmon** (selective alignment, `-l A`, `--seqBias`, plus `--gcBias` for paired-end libraries).
- A **decoy-aware combined index**: GENCODE human v46 and mouse vM35 transcriptomes, with both primary genome assemblies as decoys.
  - Every library is quantified against the same index, so human-only libraries are processed identically. Any mouse signal in them is reported as a QC metric.
  - For xenograft and mouse-model libraries, transcripts are summed per species. The **human-assigned** counts are the tumour signal; the **mouse-assigned** fraction measures host-cell contamination.
- Gene-level summarisation uses tximport logic (pytximport) with `countsFromAbundance = lengthScaledTPM`. This is the recommended input for count-based DE tools that cannot take per-gene offsets, such as PyDESeq2.
- The gene universe for DE is protein-coding and lncRNA genes. Mitochondrial and ribosomal genes are kept for QC.

## 3.5 Genome alignment (subset, for identity and variants)

Libraries from GSE295441, all patient libraries and GSE180097 patient 2 are also aligned with **STAR** (2-pass, GRCh38 + GENCODE v46) for three purposes:

1. Germline genotype concordance between libraries (somalier), to verify donors (§2.3).
2. Tumour identity in GSE295441: allele counts at the authors' somatic variant positions (Zenodo 10.5281/zenodo.15829402; use the top-level `<type>.tsv` files, because the subfolders are mislabelled).
3. A sensitivity quantification with featureCounts, which matches the authors' own pipeline.

If the server cannot provide the roughly 32 GB of RAM STAR needs, HISAT2 is the pre-specified fallback.

## 3.6 Library QC (pre-specified)

The following metrics are computed per library: post-trim reads, salmon mapping rate, detected genes (count ≥ 1), mitochondrial fraction, human/mouse fraction, epithelial, leukocyte, erythroid and platelet marker fractions, and inferred blood-cell fractions (§4).

- **Fixed exclusions:** fewer than 50,000 assigned reads, fewer than 1,000 detected genes, or mapping rate below 20%.
- **Study-specific outliers:** more than 3 MADs below the study × origin × cell-state median of log detected genes (singles are compared with singles, clusters with clusters), or above the median of mitochondrial fraction. These libraries are flagged; they are excluded in the primary analysis and retained in a sensitivity analysis.
- **Tumour identity**, required for Aim 1 libraries:
  - Epithelial marker fraction above the 99th percentile of the purified reference blood-cell libraries (GSE109761 platelets, granulocytes, monocytes, NK, T and B cells), i.e. distinguishable from blood. The bulk 'WBC' reference collections are not used for the threshold because they carry an epithelial tail; or at least 2 alternate reads at the patient's somatic variant sites (GSE295441). Non-epithelial CTCs are kept in a flagged sensitivity set rather than silently dropped.
  - The midterm cutoff (log2(1 + summed marker CPM) ≥ 2) is abandoned: it corresponds to about 3 CPM.
- Every exclusion is written to a QC table, and a CONSORT-style flow diagram is reported for each study.

# 4. Contamination model

Clusters are captured together with platelets and white blood cells, and the midterm cluster signal contained platelet and T-cell transcripts (F2R, THBS1, CCL5). Contamination is therefore modelled explicitly, in three independent ways.

1. **Reference-based deconvolution.**
   - References: GSE109761 human reference libraries (platelets 8, granulocytes 6, monocytes 8, NK 8, T 8, B 8, bulk WBC 30) and blood-free tumour profiles (GSE111065 cell lines, plus human-assigned xenograft reads).
   - Marker genes are selected in the references only. The primary per-library estimate for each blood cell type is marker scaling: the library's read share in that type's markers divided by the same share in the pure reference. Tumour fraction is the remainder.
   - Non-negative least squares on all reference profiles is reported as a secondary, descriptive estimate together with its residual. In single-cell CTC data the tumour profile fits poorly, and normalised NNLS coefficients then overstate contaminants.
   - There is no red-cell reference, and platelet RNA contains globin transcripts. Globin genes are therefore excluded from the marker set, and erythroid content is reported separately by the erythroid marker panel.
   - Validation: in xenograft libraries the true host fraction is known from the species split, and the deconvolution estimate must track it.
2. **Blood-gene exclusion list.** Genes with log2 fold change > 5 in any blood reference versus tumour lines and reference TPM > 50 are listed before DE. They are reported separately, never as tumour biology. GSE135992 checks that the list captures platelet-derived transcripts in spiked samples.
3. **Species split (the cleanest control).** In xenografts, host platelets and WBCs are mouse. Human-assigned reads are therefore tumour-derived by construction, and Aim 1 replication runs on them.

# 5. Statistical analysis

## 5.1 Aim 1 — tumour-intrinsic cluster programme

**The design problem.** Singles always contain one cell, while clusters contain 2–5 (GSE109761 patients: 89 one-cell libraries, 20 two-cell, 8 three-cell, 4 four-cell, 1 five-cell). Cell number cannot be added as a covariate because it is collinear with state. The pre-specified solution is a **pseudo-cluster** comparator.

- **Pseudo-clusters.** For each donor, singles from that donor are summed in silico in groups matching the cell-number distribution of that donor's real clusters. Both groups are then downsampled to matched depth.
  - Donors need ≥ 2 singles and ≥ 1 homotypic cluster. Six donors qualify (Br7, Br11, Br16, Br39, Br57, Br61). Br23 has 1 single, so it contributes only to the naive contrast.
  - The construction is repeated B = 100 times with different random draws.
- **Primary contrast.** Real homotypic clusters vs pseudo-clusters, aggregated to a **pseudobulk** per donor × group, in GSE109761 patients.
  - PyDESeq2 with `~ donor + group`; Wald test; Benjamini–Hochberg FDR.
  - Log fold changes are shrunk with apeGLM for ranking and display.
  - For each gene we report the median adjusted p-value across the 100 draws, and the fraction of draws with FDR < 0.05.
- **Secondary contrasts:**
  - The naive clusters-vs-singles pseudobulk, which redoes the midterm analysis correctly.
  - Pseudo-clusters vs singles, which isolates the input-amount artefact.
  - The difference between the naive and primary results is the answer to H1c.
- **Reporting flag.** Genes with FDR < 0.1 whose apeGLM-shrunk |log2FC| is below 0.1 are flagged `lfc_unstable` (the effect rests on few libraries). The flag is reported next to the evidence label and does not change it.
- **Sensitivity analyses:**
  - Blood-gene list removed.
  - Deconvolved contamination fraction added as a covariate.
  - Leave-one-donor-out.
  - Flagged libraries included.
  - Library-level model with a donor term.
  - STAR/featureCounts quantification.
- **Replication** (pre-specified criteria):
  - GSE180097 Br16 and LM2 xenografts, human reads only. Mouse IDs are not recorded for CTC libraries, so the block is model × sampling time (10h / 22h, i.e. the circadian rest and active phases). GSE109761 xenograft blocks are model × experiment prefix in the library title (e.g. Br16_AC, Br16_B, CD_Br16). Model: `~ block + group`.
  - GSE109761 xenografts.
  - GSE180097 patient 2 (one donor; library-level, descriptive).
  - A gene **replicates** if it has the same sign and nominal p < 0.05 in the xenograft human-read analysis. A gene set replicates if its competitive enrichment has the same sign and FDR < 0.1.
- **Gene sets.**
  - Pre-specified hypothesis sets (H1a/H1b and the contamination markers) are tested with a correlation-adjusted competitive test (CAMERA-type variance inflation; Wu & Smyth 2012).
  - Genome-wide GO BP, Reactome and Hallmark analysis (preranked GSEA, gseapy) is exploratory.
- **Evidence labels**, used in every table and figure:
  - **Significant:** FDR < 0.05 in discovery and replicated.
  - **Consistent trend:** FDR < 0.1, or replicated direction with nominal support.
  - **Candidate:** nominal only, or discovery only.
  - Nothing is dropped for missing a threshold; every gene carries its label.

## 5.2 Aim 2 — heterotypic vs homotypic clusters

- **Xenografts.** In CTC–WBC clusters the WBCs are mouse. Human-read DE of CTC–WBC vs homotypic clusters therefore measures how tumour cells respond to WBC contact, free of WBC transcripts.
- **Patients.** The analysis uses the dissociated CTC fractions in GSE109761 (`CTC.cluster.WBC.ctc`, `CTC.single.WBC.ctc`) against homotypic clusters and singles, with a donor term.
- **Positive control.** Cell-cycle and proliferation programmes up in CTC–WBC (Szczerba et al. 2019).
- The midterm GSE295441 heterotypic-vs-homotypic DE is dropped. It produced one gene, ALDH1A1 (log2FC 23.7), a zero-versus-non-zero artefact.

## 5.3 Aim 3 — terminal CTCs, without a confounded DE

No genome-wide terminal-vs-antemortem DE is run as a primary analysis, because cohort, cancer type, capture device, chemistry and post-mortem status all differ together.

- **3a. Identity.** For each library: somatic variant support (alt reads at the authors' variant positions), germline concordance with the patient, epithelial and tissue-of-origin markers.
- **3b. Composition.** The deconvolved tumour, platelet and WBC fractions per library (§4).
- **3c. Programme scores.** The Aim 1 signature and the pre-specified gene sets are scored **within each library** with singscore, a rank-based score that is robust to depth and normalisation. Scores are summarised per patient.
- **3d. Empirical between-study null.** The same score difference is computed between independent antemortem studies processed identically:
  - GSE109761 vs GSE144495 singles (same cancer; different lab, capture and chemistry);
  - GSE109761 vs GSE180097 patient;
  - optionally GSE157743.
  - The terminal-vs-antemortem difference is reported against this distribution, using the 50 bp R1 harmonised quantification. It is "beyond study-to-study variation" only if it exceeds every between-study difference. For context, the number of DE genes produced by the same naive cross-study pipeline is also reported.
- **Small numbers.** With 5 analysable patients, terminal results are descriptive and are reported per patient.

## 5.4 Aim 4 — counts near death

- **Data.** Supplementary Table 7, with visits indexed backwards from death (0 = last premortem visit).
- **Two-part model.**
  1. P(any CTC > 0): a logistic GEE on visits-before-death (exchangeable working correlation within patient).
  2. log(CTC/ml) among positive visits: a Gaussian GEE.
  - The same model is fitted for clusters and for the cluster fraction.
- **Post-mortem values** are analysed as a separate stratum:
  - a paired comparison with the last premortem visit;
  - a vessel-level description (SVC, portal vein, IVC, aorta);
  - control post-mortem positivity (3 of 10) as the background rate.
- **Covariates** (exploratory, with missingness reported): performance status, D-dimer, INR, platelet count, antithrombotic therapy, and draw route (central line vs peripheral). Draw route is confounded with cohort.
- **Limits.** 21 cancer patients and 35 of 46 premortem visits at 0/ml. Results are labelled descriptive. No calendar-time change-point model or time-dependent Cox model is fitted, because neither has a time scale in the public data.

## 5.5 General rules

- Two-sided tests throughout. BH FDR is applied within each pre-specified family: Aim 1 genes, Aim 1 hypothesis sets, Aim 2 genes.
- Random seeds are fixed and the pseudo-cluster draws are saved.
- Effect sizes come with confidence intervals. The p-value floor of rank tests is stated when the number of groups is small; the midterm 4-vs-12 patient test could not go below p = 0.0011.
- Any deviation from this protocol is logged with date and reason in a `deviations.md`.

# 6. Planned outputs

- **Figure 1.** Study design and CONSORT-style library flow per study.
- **Figure 2.** QC and contamination: detected genes, deconvolved fractions, and xenograft validation of the species split.
- **Figure 3.** Aim 1: naive vs pseudo-cluster-controlled volcano plots, replication scatter, and hypothesis-set results with evidence labels.
- **Figure 4.** Aim 2: CTC–WBC contact programme in xenografts and patients.
- **Figure 5.** Aim 3: terminal identity and composition per patient; signature scores against the between-study null.
- **Figure 6.** Aim 4: CTC and cluster trajectories by visits before death, with the two-part model fit and post-mortem stratum.
- **Tables:** QC per library, DE results with evidence labels, gene-set results, deviations log.

# 7. Known limitations (stated in advance)

- Six discovery donors for the primary contrast (seven for the naive one). Only large effects can reach FDR control; replication and evidence labels carry the rest.
- Pseudo-clusters sum separately amplified libraries, which is not the same as amplifying pooled RNA. The pseudo-cluster vs single contrast measures how large this residual is.
- Xenograft replication uses two breast models (Br16, LM2) in immunodeficient mice. It tests tumour-intrinsic programmes, not those that depend on human immune cells.
- The terminal cohort is small, mixed in cancer type, post-mortem and differently captured. It can be described and calibrated, not compared causally.
- The Aim 1 signature is derived in GSE109761, so GSE109761 is not independent in the Aim 3 calibration. Comparisons that do not involve GSE109761 are reported alongside as the cleaner null.
- Death-proximity results rest on ordinal visits with unequal real spacing, in 21 patients. Per-visit dates and per-library vessel labels would have to come from the authors.

# 8. Software

Python 3.11; fastp; FastQC; MultiQC; salmon; STAR (or HISAT2); samtools; bcftools; somalier; pytximport; PyDESeq2; gseapy; statsmodels; scipy; pandas. Versions are pinned in `environment.yml` and logged per run.

# References

1. Newcomer K, et al. Macrovascular tumor infiltration and circulating tumor cell cluster dynamics in patients with cancer approaching the end of life. *Nat Med*. 2025;31:4140–4149.
2. Szczerba BM, et al. Neutrophils escort circulating tumour cells to enable cell cycle progression. *Nature*. 2019;566:553–557.
3. Gkountela S, et al. Circulating tumor cell clustering shapes DNA methylation to enable metastasis seeding. *Cell*. 2019;176:98–112.
4. Diamantopoulou Z, et al. The metastatic spread of breast cancer accelerates during sleep. *Nature*. 2022;607:156–162.
5. Aceto N, et al. Circulating tumor cell clusters are oligoclonal precursors of breast cancer metastasis. *Cell*. 2014;158:1110–1122.
6. Chen S, et al. fastp: an ultra-fast all-in-one FASTQ preprocessor. *Bioinformatics*. 2018;34:i884–i890.
7. Patro R, et al. Salmon provides fast and bias-aware quantification of transcript expression. *Nat Methods*. 2017;14:417–419.
8. Srivastava A, et al. Alignment and mapping methodology influence transcript abundance estimation. *Genome Biol*. 2020;21:239.
9. Soneson C, Love MI, Robinson MD. Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. *F1000Research*. 2015;4:1521.
10. Dobin A, et al. STAR: ultrafast universal RNA-seq aligner. *Bioinformatics*. 2013;29:15–21.
11. Pedersen BS, et al. Somalier: rapid relatedness estimation for cancer and germline studies using efficient genome sketches. *Genome Med*. 2020;12:62.
12. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. *Genome Biol*. 2014;15:550.
13. Muzellec B, et al. PyDESeq2: a python package for bulk RNA-seq differential expression analysis. *Bioinformatics*. 2023;39:btad547.
14. Zhu A, Ibrahim JG, Love MI. Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences. *Bioinformatics*. 2019;35:2084–2092.
15. Squair JW, et al. Confronting false discoveries in single-cell differential expression. *Nat Commun*. 2021;12:5692.
16. Crowell HL, et al. muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. *Nat Commun*. 2020;11:6077.
17. Foroutan M, et al. Single sample scoring of molecular phenotypes. *BMC Bioinformatics*. 2018;19:404.
18. Fang Z, Liu X, Peltz G. GSEApy: a comprehensive package for performing gene set enrichment analysis in Python. *Bioinformatics*. 2023;39:btac757.
19. Liang KY, Zeger SL. Longitudinal data analysis using generalized linear models. *Biometrika*. 1986;73:13–22.
20. Benjamini Y, Hochberg Y. Controlling the false discovery rate. *J R Stat Soc B*. 1995;57:289–300.
21. Wu D, Smyth GK. Camera: a competitive gene set test accounting for inter-gene correlation. *Nucleic Acids Res*. 2012;40:e133.
