"""
moroder_utils.py — shared functions for the MORODER pipeline (notebooks 00–11).

Every notebook imports this module. Rules followed throughout:
  * one configuration file (config.yaml) drives everything;
  * every shell step is skip-if-done (a .done flag written only after success) and logged;
  * cfg["dry_run"] = True prints commands instead of running them;
  * random draws use cfg["seed"] and are saved.
Protocol: MORODER_study_protocol v1.0 (21 Nov 2026). Section numbers below refer to it.
"""
from __future__ import annotations

import gzip, hashlib, json, logging, os, re, shlex, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger("moroder")
if not log.handlers:
    _h = logging.StreamHandler(sys.stdout)
    _h.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(message)s", "%H:%M:%S"))
    log.addHandler(_h)
    log.setLevel(logging.INFO)


# ---------------------------------------------------------------------------
# 1. Configuration and paths
# ---------------------------------------------------------------------------
def load_config(path="config.yaml"):
    import yaml
    path = Path(path).resolve()
    with open(path) as f:
        cfg = yaml.safe_load(f)
    root = Path(os.path.expanduser(cfg["project_dir"])).resolve()
    cfg["root"] = root
    d = {k: root / v for k, v in cfg["dirs"].items()}
    for p in d.values():
        p.mkdir(parents=True, exist_ok=True)
    cfg["d"] = d
    for k in ("runs_csv", "table7_csv", "zenodo_variant_dir"):
        if k in cfg and cfg[k]:
            cfg[k] = (root / cfg[k]) if not os.path.isabs(cfg[k]) else Path(cfg[k])
    return cfg


def read_table(path):
    """Read a library/QC table keeping donor and block IDs as strings (e.g. '010')."""
    return pd.read_csv(path, index_col=0, dtype={"donor": str, "block": str}, low_memory=False)


def save_json(obj, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        json.dump(obj, f, indent=1, default=str)


# ---------------------------------------------------------------------------
# 2. Manifest (protocol §2)
# ---------------------------------------------------------------------------
MANIFEST_COLS = ["series", "gsm", "srr", "study", "title", "donor", "state", "state_detail",
                 "n_cells", "n_ctc", "n_wbc", "origin", "species", "cancer_type", "layout",
                 "read_len", "instrument", "reads", "bases", "bytes"]


def build_manifest(cfg):
    """One row per SRA run to download and process."""
    R = pd.read_csv(cfg["runs_csv"], low_memory=False)
    R = R[R.series.isin(cfg["include_series"])]
    R = R[~R.redundant_copy.astype(bool)]
    for s, origins in (cfg.get("series_origin_filter") or {}).items():
        R = R[(R.series != s) | R.origin.isin(origins)]
    R = R[[c for c in MANIFEST_COLS if c in R.columns]].copy()
    R["layout"] = R["layout"].str.upper()
    return R.reset_index(drop=True)


def gsm_table(manifest):
    """One row per GSM (library) with sample-level annotation."""
    first = manifest.drop_duplicates("gsm").set_index("gsm")
    agg = manifest.groupby("gsm").agg(n_runs=("srr", "size"), reads_sra=("reads", "sum"))
    cols = [c for c in ["series", "title", "donor", "state", "state_detail", "n_cells", "n_ctc",
                        "n_wbc", "origin", "species", "cancer_type", "layout", "read_len",
                        "instrument"] if c in first.columns]
    return first[cols].join(agg)


def add_blocks(S):
    """Blocking variables used in Aims 1–2 (protocol §5.1).
    patients: block = donor. GSE180097: phase = sampling time in the title (1000 -> 10h, 2200 -> 22h;
    DAY/NIGHT for the patient); xenograft block = model x time (mouse IDs are not recorded for CTC
    libraries). GSE109761 xenografts: model x experiment prefix in the title (e.g. Br16_AC, Br16_B, CD_Br16)."""
    S = S.copy()
    S["block"] = S["series"].astype(str) + ":" + S["donor"].astype(str)
    title = S["title"].astype(str)
    is180 = S.series == "GSE180097"
    t = title.str.extract(r"_(1000|2200|DAY|NIGHT)_")[0].map({"1000": "10h", "2200": "22h", "DAY": "day", "NIGHT": "night"})
    S.loc[is180, "phase"] = t[is180]
    x180 = is180 & (S.origin == "xenograft")
    S.loc[x180, "block"] = "GSE180097:" + S.loc[x180, "donor"].astype(str) + ":" + t[x180].fillna("NA")
    x109 = (S.series == "GSE109761") & (S.origin == "xenograft")
    cd = title.str.extract(r"^(CD_[A-Za-z0-9]+?)_\d")[0]
    pre = title.str.extract(r"^([A-Za-z0-9]+_[A-Za-z]+?)\d")[0]
    lab = cd.fillna(pre).fillna(S["donor"].astype(str))
    S.loc[x109, "block"] = "GSE109761:" + lab[x109]
    return S


def analysis_group(S):
    """Map state/state_detail to analysis groups (protocol §5.1–5.2)."""
    det = S["state_detail"].astype(str)
    g = pd.Series("other", index=S.index)
    g[S.state == "single"] = "single"
    g[S.state == "cluster"] = "real_cluster"
    g[det.str.contains(r"WBC\.ctc$|WBC\.ctc\b", regex=True) & ~det.str.contains("ctc.wbc")] = \
        "ctc_fraction_of_ctc_wbc"
    g[det.str.contains("ctc.wbc", regex=False)] = "ctc_wbc_intact"
    g[(S.series == "GSE180097") & (S.state == "cluster_wbc")] = "ctc_wbc_intact"
    # pools of several CTCs/clusters are a different unit and are excluded from cell-level contrasts
    g[S["title"].astype(str).str.contains(r"\bpool of\b", case=False)] = "pool"
    return g


# ---------------------------------------------------------------------------
# 3. ENA lookup and checked download (protocol §3.1)
# ---------------------------------------------------------------------------
ENA_API = "https://www.ebi.ac.uk/ena/portal/api/filereport"


def ena_filereport(accession, fields=("run_accession", "fastq_ftp", "fastq_md5", "fastq_bytes")):
    import requests
    from io import StringIO
    r = requests.get(ENA_API, params={"accession": accession, "result": "read_run",
                                      "fields": ",".join(fields), "format": "tsv"}, timeout=300)
    r.raise_for_status()
    return pd.read_csv(StringIO(r.text), sep="\t", dtype=str)


def ena_urls_for_manifest(manifest, cache_path):
    """Fetch FASTQ URLs and MD5s (one API call per SRA study), cached to disk."""
    cache_path = Path(cache_path)
    if cache_path.exists():
        E = pd.read_csv(cache_path, sep="\t", dtype=str)
    else:
        frames = []
        for study in sorted(manifest.study.dropna().unique()):
            frames.append(ena_filereport(study))
            time.sleep(0.5)
        E = pd.concat(frames, ignore_index=True)
        E.to_csv(cache_path, sep="\t", index=False)
    missing = sorted(set(manifest.srr) - set(E.run_accession))
    if missing:  # runs not under the study accession: query them one by one
        extra = [ena_filereport(s) for s in missing]
        E = pd.concat([E] + extra, ignore_index=True)
        E.to_csv(cache_path, sep="\t", index=False)
    E = E[E.run_accession.isin(manifest.srr)]
    rows = []
    for _, r in E.iterrows():
        for u, m, s in zip(str(r.fastq_ftp).split(";"), str(r.fastq_md5).split(";"),
                           str(r.fastq_bytes).split(";")):
            if not u or u == "nan":
                continue
            rows.append({"srr": r.run_accession, "url": "https://" + u, "md5": m,
                         "bytes": int(s) if s.isdigit() else np.nan, "file": u.rsplit("/", 1)[-1]})
    U = pd.DataFrame(rows)
    # paired runs may also list an unpaired SRRxxx.fastq.gz: keep only _1/_2 for those
    paired = U.groupby("srr").file.apply(lambda f: f.str.contains(r"_[12]\.fastq").any())
    U = U[~(U.srr.map(paired) & ~U.file.str.contains(r"_[12]\.fastq"))]
    return U.reset_index(drop=True)


def md5sum(path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def download_checked(url, dest, md5, retries=4):
    """Resumable HTTPS download with MD5 verification. Returns 'ok' or 'skipped'; raises after
    `retries` failed attempts (a failed checksum is never ignored)."""
    import requests
    dest = Path(dest)
    dest.parent.mkdir(parents=True, exist_ok=True)
    done = dest.with_name(dest.name + ".md5ok")
    if dest.exists() and done.exists():
        return "skipped"
    for attempt in range(1, retries + 1):
        try:
            pos = dest.stat().st_size if dest.exists() else 0
            headers = {"Range": f"bytes={pos}-"} if pos else {}
            with requests.get(url, stream=True, timeout=600, headers=headers) as r:
                if r.status_code != 416:  # 416 = range beyond end: file already complete
                    r.raise_for_status()
                    mode = "ab" if (pos and r.status_code == 206) else "wb"
                    with open(dest, mode) as f:
                        for ch in r.iter_content(1 << 22):
                            f.write(ch)
            got = md5sum(dest)
            if got == md5:
                done.write_text(got)
                return "ok"
            log.warning(f"MD5 mismatch {dest.name} (attempt {attempt}); re-downloading")
            dest.unlink()
        except Exception as e:
            log.warning(f"{dest.name}: {e} (attempt {attempt})")
            time.sleep(10 * attempt)
    raise RuntimeError(f"download failed after {retries} attempts: {url}")


# ---------------------------------------------------------------------------
# 4. Shell runner
# ---------------------------------------------------------------------------
def run(cmd, logfile=None, dry_run=False, done_flag=None, shell=False):
    """Run a command (list or string). Skip if done_flag exists; raise on failure."""
    if done_flag is not None and Path(done_flag).exists():
        return "skipped"
    txt = cmd if isinstance(cmd, str) else " ".join(shlex.quote(str(c)) for c in cmd)
    if dry_run:
        print("[dry-run]", txt)
        return "dry-run"
    if logfile:
        Path(logfile).parent.mkdir(parents=True, exist_ok=True)
    with open(logfile or os.devnull, "a") as lf:
        lf.write(f"\n$ {txt}\n")
        lf.flush()
        p = subprocess.run(txt if shell else [str(c) for c in cmd], shell=shell, stdout=lf,
                           stderr=subprocess.STDOUT)
    if p.returncode != 0:
        raise RuntimeError(f"command failed ({p.returncode}); see {logfile}: {txt[:300]}")
    if done_flag is not None:
        Path(done_flag).parent.mkdir(parents=True, exist_ok=True)
        Path(done_flag).write_text(time.strftime("%Y-%m-%d %H:%M:%S"))
    return "ok"


def parallel(func, items, n_jobs, desc="jobs"):
    """Run func(item) in threads; failures are collected and reported, never hidden."""
    results, failures = {}, {}
    items = list(items)
    with ThreadPoolExecutor(max_workers=n_jobs) as ex:
        futs = {ex.submit(func, it): it for it in items}
        for i, f in enumerate(as_completed(futs), 1):
            it = futs[f]
            try:
                results[it] = f.result()
            except Exception as e:
                failures[it] = str(e)
            if i % 25 == 0 or i == len(futs):
                log.info(f"{desc}: {i}/{len(futs)} done, {len(failures)} failed")
    if failures:
        log.warning(f"{len(failures)} {desc} failed, e.g. {list(failures.items())[:3]}")
    return results, failures


def tool_versions(tools=("fastp", "fastqc", "multiqc", "salmon", "STAR", "featureCounts",
                         "samtools", "bcftools", "somalier")):
    out = {}
    for t in tools:
        exe = shutil.which(t)
        if not exe:
            out[t] = "NOT FOUND"
            continue
        out[t] = "found (version not parsed)"
        for flag in ("--version", "-v", "version"):
            try:
                p = subprocess.run([exe, flag], capture_output=True, text=True, timeout=30)
                s = [l for l in (p.stdout + p.stderr).strip().splitlines() if l.strip()]
                if s:
                    out[t] = s[0][:120]
                    break
            except Exception:
                continue
    return out


# ---------------------------------------------------------------------------
# 5. Read trimming (protocol §3.2–3.3)
# ---------------------------------------------------------------------------
ADAPTER_FASTA = """>Nextera_transposase
CTGTCTCTTATACACATCT
>SmartSeq2_ISPCR
AAGCAGTGGTATCAACGCAGAGT
>SmartSeq2_TSO
AAGCAGTGGTATCAACGCAGAGTACATGGG
"""
TWO_COLOUR = ("NextSeq", "NovaSeq")


def fastq_files(cfg, srr):
    return sorted((cfg["d"]["fastq"] / srr).glob("*.fastq.gz"))


def fastp_cmd(cfg, row):
    """Adapter and quality trimming for one run (a manifest row)."""
    srr = row["srr"]
    fq = fastq_files(cfg, srr)
    out = cfg["d"]["trim"] / srr
    out.mkdir(parents=True, exist_ok=True)
    q = cfg["trim"]
    cmd = ["fastp", "-w", str(q["threads"]), "--adapter_fasta", str(cfg["d"]["refs"] / "adapters.fa"),
           "--trim_poly_x", "--cut_right", "--cut_right_window_size", "4",
           "--cut_right_mean_quality", str(q["quality"]), "-l", str(q["min_len"]),
           "-j", str(out / f"{srr}.fastp.json"), "-h", str(out / f"{srr}.fastp.html")]
    if any(k in str(row.get("instrument", "")) for k in TWO_COLOUR):
        cmd.append("--trim_poly_g")
    if str(row["layout"]).upper() == "PAIRED":
        r1 = [f for f in fq if f.name.endswith("_1.fastq.gz")]
        r2 = [f for f in fq if f.name.endswith("_2.fastq.gz")]
        if len(r1) != 1 or len(r2) != 1:
            raise ValueError(f"{srr}: expected _1/_2 files, found {[f.name for f in fq]}")
        cmd += ["-i", str(r1[0]), "-I", str(r2[0]), "-o", str(out / f"{srr}_1.trim.fq.gz"),
                "-O", str(out / f"{srr}_2.trim.fq.gz"), "--detect_adapter_for_pe"]
    else:
        if len(fq) != 1:
            raise ValueError(f"{srr}: expected one SE file, found {[f.name for f in fq]}")
        cmd += ["-i", str(fq[0]), "-o", str(out / f"{srr}.trim.fq.gz")]
    return cmd, out / f"{srr}.fastp.log", out / ".done"


def trimmed_files(cfg, srr, layout):
    out = cfg["d"]["trim"] / srr
    if str(layout).upper() == "PAIRED":
        return [out / f"{srr}_1.trim.fq.gz", out / f"{srr}_2.trim.fq.gz"]
    return [out / f"{srr}.trim.fq.gz"]


def crop_cmd(cfg, row):
    """Read 1 only, cropped to cfg['crop_len'] bp, for cross-study analyses (§3.3).
    Reads shorter than crop_len are dropped so every read has the same length."""
    srr, L = row["srr"], int(cfg["crop_len"])
    r1 = trimmed_files(cfg, srr, row["layout"])[0]
    out = cfg["d"]["crop"] / srr
    out.mkdir(parents=True, exist_ok=True)
    cmd = ["fastp", "-w", "2", "-i", str(r1), "-o", str(out / f"{srr}.crop{L}.fq.gz"),
           "-A", "-G", "-Q", "--length_required", str(L), "--max_len1", str(L),
           "-j", str(out / f"{srr}.crop.json"), "-h", str(out / f"{srr}.crop.html")]
    return cmd, out / f"{srr}.crop.log", out / ".done"


def read_fastp_json(path):
    j = json.load(open(path))
    s = j["summary"]
    res = {"reads_raw": s["before_filtering"]["total_reads"],
           "reads_trimmed": s["after_filtering"]["total_reads"],
           "q30_after": s["after_filtering"].get("q30_rate"),
           "dup_rate": j.get("duplication", {}).get("rate"),
           "adapter_trimmed_reads": j.get("adapter_cutting", {}).get("adapter_trimmed_reads", 0)}
    res["adapter_frac"] = res["adapter_trimmed_reads"] / max(res["reads_raw"], 1)
    return res


# ---------------------------------------------------------------------------
# 6. References (protocol §3.4–3.5)
# ---------------------------------------------------------------------------
def gencode_urls(cfg):
    h, m = cfg["gencode"]["human"], cfg["gencode"]["mouse"]
    bh = f"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_{h}"
    bm = f"https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_{m}"
    return {
        "hs_tx": f"{bh}/gencode.v{h}.transcripts.fa.gz",
        "hs_genome": f"{bh}/GRCh38.primary_assembly.genome.fa.gz",
        "hs_gtf": f"{bh}/gencode.v{h}.primary_assembly.annotation.gtf.gz",
        "mm_tx": f"{bm}/gencode.v{m}.transcripts.fa.gz",
        "mm_genome": f"{bm}/GRCm39.primary_assembly.genome.fa.gz",
        "mm_gtf": f"{bm}/gencode.v{m}.primary_assembly.annotation.gtf.gz",
    }


def download_plain(url, dest):
    import requests
    dest = Path(dest)
    if dest.exists() and dest.stat().st_size > 0:
        return "skipped"
    tmp = dest.with_name(dest.name + ".part")
    with requests.get(url, stream=True, timeout=1200) as r:
        r.raise_for_status()
        with open(tmp, "wb") as f:
            for ch in r.iter_content(1 << 22):
                f.write(ch)
    tmp.rename(dest)
    return "ok"


def tx2gene_from_gencode_fasta(fasta_gz, species):
    """GENCODE headers: >ENST|ENSG|OTTHUMG|OTTHUMT|tx_name|gene_name|len|biotype|"""
    rows = []
    with gzip.open(fasta_gz, "rt") as f:
        for line in f:
            if line.startswith(">"):
                p = line[1:].strip().split("|")
                rows.append((p[0], p[1].split(".")[0], p[5], p[7] if len(p) > 7 else "", species))
    return pd.DataFrame(rows, columns=["tx_id", "gene_id", "gene_name", "tx_type", "species"])


def genes_from_gtf(gtf_gz, species):
    rows = []
    with gzip.open(gtf_gz, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if len(p) < 9 or p[2] != "gene":
                continue
            a = dict(re.findall(r'(\S+) "([^"]*)"', p[8]))
            rows.append((a["gene_id"].split(".")[0], a.get("gene_name"), a.get("gene_type"), p[0],
                         species))
    return pd.DataFrame(rows, columns=["gene_id", "gene_name", "gene_type", "chrom", "species"])


def decoy_names(genome_gz, out_txt, mode="a"):
    with gzip.open(genome_gz, "rt") as f, open(out_txt, mode) as o:
        for line in f:
            if line.startswith(">"):
                o.write(line[1:].split()[0] + "\n")


# ---------------------------------------------------------------------------
# 7. Salmon (protocol §3.4)
# ---------------------------------------------------------------------------
def salmon_quant_cmd(cfg, gsm, runs, mode="full"):
    """runs: manifest rows of one GSM (all of its QC-passing runs are quantified together).
    mode='full' uses all trimmed reads; mode='crop' uses read 1 cropped to crop_len (SE)."""
    idx = cfg["d"]["refs"] / "salmon_index"
    out = cfg["d"]["salmon"] / mode / gsm
    layouts = set(runs.layout.str.upper())
    if len(layouts) != 1 and mode == "full":
        raise ValueError(f"{gsm}: mixed layouts within one GSM {layouts}")
    cmd = ["salmon", "quant", "-i", str(idx), "-l", "A", "-p", str(cfg["salmon"]["threads"]),
           "--seqBias", "-o", str(out)]
    if mode == "crop":
        L = int(cfg["crop_len"])
        cmd += ["-r"] + [str(cfg["d"]["crop"] / s / f"{s}.crop{L}.fq.gz") for s in runs.srr]
    elif layouts == {"PAIRED"}:
        cmd += ["--gcBias", "-1"] + [str(trimmed_files(cfg, s, "PAIRED")[0]) for s in runs.srr]
        cmd += ["-2"] + [str(trimmed_files(cfg, s, "PAIRED")[1]) for s in runs.srr]
    else:
        cmd += ["-r"] + [str(trimmed_files(cfg, s, "SINGLE")[0]) for s in runs.srr]
    return cmd, out / "salmon.log", out / ".done"


def read_salmon_meta(qdir):
    j = json.load(open(Path(qdir) / "aux_info" / "meta_info.json"))
    lf = Path(qdir) / "lib_format_counts.json"
    lib = json.load(open(lf)) if lf.exists() else {}
    return {"salmon_processed": j.get("num_processed"), "salmon_mapped": j.get("num_mapped"),
            "map_rate": j.get("percent_mapped"),
            "decoy_frac": j.get("num_decoy_fragments", 0) / max(j.get("num_processed", 1), 1),
            "lib_type": lib.get("expected_format")}


# ---------------------------------------------------------------------------
# 8. Import to gene level (tximport logic, protocol §3.4)
# ---------------------------------------------------------------------------
def read_quant(qdir):
    q = pd.read_csv(Path(qdir) / "quant.sf", sep="\t", index_col=0)
    q.index = q.index.str.split("|").str[0]  # in case the index was built without --gencode
    return q


def gene_level(quant_dirs, tx2gene):
    """As tximport: counts = sum NumReads; abundance = sum TPM; length = TPM-weighted mean
    effective length (NaN where the gene has zero abundance in that sample)."""
    t2g = tx2gene.set_index("tx_id")["gene_id"]
    C, A, L = {}, {}, {}
    for s, d in quant_dirs.items():
        q = read_quant(d)
        g = t2g.reindex(q.index)
        if g.isna().mean() > 0.01:
            raise ValueError(f"{s}: {g.isna().mean():.1%} transcripts missing from tx2gene")
        df = pd.DataFrame({"g": g.values, "n": q.NumReads.values, "tpm": q.TPM.values,
                           "tl": (q.TPM * q.EffectiveLength).values})
        agg = df.groupby("g", sort=False)[["n", "tpm", "tl"]].sum()
        C[s], A[s] = agg.n, agg.tpm
        L[s] = (agg.tl / agg.tpm).where(agg.tpm > 0)
    return pd.DataFrame(C).fillna(0.0), pd.DataFrame(A).fillna(0.0), pd.DataFrame(L)


def length_scaled_tpm(counts, tpm, length):
    """tximport countsFromAbundance='lengthScaledTPM' (Soneson et al. 2015): TPM x mean gene
    length across samples, rescaled so each sample keeps its original total count."""
    L = length.reindex_like(tpm)
    mean_len = L.mean(axis=1, skipna=True)
    mean_len = mean_len.fillna(mean_len.median())
    new = tpm.mul(mean_len, axis=0)
    scale = counts.sum(axis=0) / new.sum(axis=0).replace(0, np.nan)
    return new.mul(scale, axis=1).fillna(0.0)


def save_matrix(df, path):
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    df.astype("float32").to_parquet(path)


def load_matrix(path):
    return pd.read_parquet(path).astype("float64")


# ---------------------------------------------------------------------------
# 9. Marker panels and library QC (protocol §3.6)
# ---------------------------------------------------------------------------
PANELS = {
    "epithelial": ["EPCAM", "KRT8", "KRT18", "KRT19", "KRT7", "CDH1", "CLDN4", "CLDN7"],
    "leukocyte": ["PTPRC", "CD3E", "CD2", "LYZ", "S100A8", "S100A9", "CD14", "FCGR3A", "MS4A1",
                  "NKG7", "CSF3R", "FCGR3B"],
    "erythroid": ["HBB", "HBA1", "HBA2", "HBD", "ALAS2", "CA1"],
    "platelet": ["PPBP", "PF4", "ITGA2B", "GP9", "GP1BB", "TUBB1", "CLEC1B", "GP6"],
}
# Pre-specified hypothesis sets (protocol §1, H1a/H1b) and contamination controls.
HYPOTHESIS_SETS = {
    "H1a_cell_cell_junction": ["JUP", "DSP", "DSG2", "DSG3", "DSC2", "DSC3", "PKP1", "PKP2", "PKP3",
                               "CDH1", "CDH3", "CTNNA1", "CTNNB1", "CTNND1", "CLDN1", "CLDN3",
                               "CLDN4", "CLDN7", "OCLN", "TJP1", "F11R", "EPCAM", "CD44", "PERP"],
    "H1b_tumour_procoagulant": ["F3", "ANO6", "PROCR", "SERPINE1", "PLAUR", "PLAU", "F2R", "F2RL1",
                                "TFPI2", "PDPN", "SERPINB2", "THBD"],
    "CTRL_platelet_specific": PANELS["platelet"] + ["SELP", "VWF", "TREML1", "CMTM5", "NRGN"],
    "CTRL_leukocyte": PANELS["leukocyte"],
    "CTRL_erythroid": PANELS["erythroid"],
}


def symbols(ann, ids):
    return ann.drop_duplicates("gene_id").set_index("gene_id").gene_name.reindex(ids)


def human_only(counts, ann):
    sp = ann.drop_duplicates("gene_id").set_index("gene_id").species.reindex(counts.index)
    return counts.loc[(sp == "human").values]


def panel_fractions(counts_h, ann, panels=PANELS):
    """Fraction of a library's human counts in each marker panel."""
    name = symbols(ann, counts_h.index)
    tot = counts_h.sum(axis=0).replace(0, np.nan)
    return pd.DataFrame({f"frac_{k}": counts_h.loc[name.isin(g).values].sum(axis=0) / tot
                         for k, g in panels.items()})


def library_metrics(counts_all, ann):
    """counts_all: gene x sample (human and mouse genes). Per-library QC table."""
    A = ann.drop_duplicates("gene_id").set_index("gene_id")
    sp = A.species.reindex(counts_all.index)
    hs = counts_all.loc[(sp == "human").values]
    mm = counts_all.loc[(sp == "mouse").values]
    chrom = A.chrom.reindex(hs.index)
    name = A.gene_name.reindex(hs.index)
    mito = (chrom.isin(["chrM", "MT"]) | name.str.startswith("MT-", na=False)).values
    tot_all = counts_all.sum(axis=0)
    tot_h = hs.sum(axis=0)
    M = pd.DataFrame({
        "assigned_reads": tot_all,
        "human_reads": tot_h,
        "mouse_frac": mm.sum(axis=0) / tot_all.replace(0, np.nan),
        "detected_genes": (hs >= 1).sum(axis=0),
        "mito_frac": hs.loc[mito].sum(axis=0) / tot_h.replace(0, np.nan),
    })
    return M.join(panel_fractions(hs, ann))


def mad_flags(M, group_cols, k=3.0):
    """Study-specific outliers (§3.6): log10 detected genes < median − k·MAD, or mitochondrial
    fraction > median + k·MAD, within each group."""
    out = []
    for _, df in M.groupby(group_cols, dropna=False):
        x = np.log10(df.detected_genes.clip(lower=1))
        mad = (x - x.median()).abs().median() * 1.4826
        low = (x < x.median() - k * mad) if mad > 0 else pd.Series(False, index=df.index)
        m = df.mito_frac.fillna(0)
        madm = (m - m.median()).abs().median() * 1.4826
        high = (m > m.median() + k * madm) if madm > 0 else pd.Series(False, index=df.index)
        out.append(pd.DataFrame({"flag_low_genes": low, "flag_high_mito": high}))
    return pd.concat(out).reindex(M.index)


# ---------------------------------------------------------------------------
# 10. Contamination model (protocol §4)
# ---------------------------------------------------------------------------
def cpm(counts):
    return counts / counts.sum(axis=0).replace(0, np.nan) * 1e6


def reference_profiles(cpm_ref, labels):
    """Median CPM per reference cell type. labels: Series sample -> cell type."""
    return pd.DataFrame({ct: cpm_ref[list(s.index)].median(axis=1)
                         for ct, s in labels.groupby(labels)})


def select_markers(prof, n=50, min_cpm=50, min_lfc=3.0):
    """Per reference type: genes with CPM >= min_cpm and log2 ratio >= min_lfc to the
    next-highest type; top n by ratio. Uses the references only (no study data)."""
    lp = np.log2(prof + 1)
    markers = {}
    for ct in prof.columns:
        lfc = lp[ct] - lp.drop(columns=ct).max(axis=1)
        ok = (prof[ct] >= min_cpm) & (lfc >= min_lfc)
        markers[ct] = lfc[ok].sort_values(ascending=False).head(n).index.tolist()
    return markers


def nnls_deconvolve(cpm_mix, prof, markers):
    """NNLS of each library on reference profiles over the union of markers. Genes are scaled
    by their reference maximum so highly expressed markers do not dominate. Returns estimated
    RNA fractions (rows sum to 1) and the relative residual norm."""
    from scipy.optimize import nnls
    genes = sorted(set(g for v in markers.values() for g in v) & set(cpm_mix.index))
    P = prof.loc[genes]
    w = 1.0 / P.max(axis=1).replace(0, np.nan)
    Pw = P.mul(w, axis=0).values
    out, res = {}, {}
    for s in cpm_mix.columns:
        y = cpm_mix.loc[genes, s].fillna(0).values * w.values
        coef, rnorm = nnls(Pw, y)
        out[s] = coef / coef.sum() if coef.sum() > 0 else coef
        res[s] = rnorm / (np.linalg.norm(y) + 1e-12)
    F = pd.DataFrame(out, index=prof.columns).T
    F["rel_residual"] = pd.Series(res)
    return F


def marker_scaling_fractions(cpm_mix, prof, markers, types):
    """Primary contamination estimate (protocol §4.1). For each blood type t:
    f_t = (share of the library's reads in t's markers) / (share of t's own reference reads in those markers).
    Tumour fraction = 1 - sum(f_t), clipped to [0, 1]. Needs no tumour fit, so it stays interpretable
    when the tumour profile matches a library poorly."""
    out = {}
    for t in types:
        g = [x for x in markers[t] if x in cpm_mix.index]
        ref_share = prof.loc[g, t].sum() / 1e6
        out[t] = (cpm_mix.loc[g].sum(axis=0) / 1e6) / ref_share if ref_share > 0 else np.nan
    F = pd.DataFrame(out).clip(lower=0)
    F["blood_total"] = F[types].sum(axis=1).clip(upper=1)
    F["tumour"] = 1 - F["blood_total"]
    return F


def blood_exclusion_list(prof_blood, prof_tumour, min_cpm=50, min_lfc=5.0):
    """Genes with log2FC > min_lfc in ANY blood reference vs the tumour reference and
    CPM >= min_cpm in that reference (§4.2)."""
    lt = np.log2(prof_tumour + 1)
    hit = pd.Series(False, index=prof_blood.index)
    for ct in prof_blood.columns:
        hit |= (prof_blood[ct] >= min_cpm) & ((np.log2(prof_blood[ct] + 1) - lt) > min_lfc)
    return hit[hit].index.tolist()


# ---------------------------------------------------------------------------
# 11. Differential expression (protocol §5.1–5.2)
# ---------------------------------------------------------------------------
def filter_genes(counts, min_count=10, min_frac=0.5):
    keep = (counts >= min_count).mean(axis=1) >= min_frac
    return counts.loc[keep]


def run_deseq(counts, meta, design, contrast, shrink=True, n_cpus=4, min_count=10,
              min_frac=0.5, size_factors_fit_type="ratio"):
    """counts: gene x sample. meta: sample-indexed. contrast: [factor, test, ref].
    Returns MLE log2FC (lfc_mle), apeGLM-shrunk log2FC (lfc_shrunk), Wald stat, p, BH padj."""
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    import warnings
    X = filter_genes(counts, min_count, min_frac).round().astype(int).T
    meta = meta.loc[X.index].copy()
    fac, test, ref = contrast
    meta[fac] = pd.Categorical(meta[fac].astype(str), categories=[ref, test])
    if meta[fac].isna().any():
        raise ValueError(f"samples outside {ref}/{test} in {fac}")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        dds = DeseqDataSet(counts=X, metadata=meta, design=design, quiet=True, n_cpus=n_cpus,
                           size_factors_fit_type=size_factors_fit_type)
        dds.deseq2()
        ds = DeseqStats(dds, contrast=[fac, test, ref], quiet=True, n_cpus=n_cpus)
        ds.summary()
        res = ds.results_df.rename(columns={"log2FoldChange": "lfc_mle"}).copy()
        if shrink:
            ds.lfc_shrink(coeff=f"{fac}[T.{test}]")
            res["lfc_shrunk"] = ds.results_df["log2FoldChange"]
    res["n_samples"], res["n_genes_tested"] = X.shape
    return res.sort_values("pvalue")


def vst_like(counts):
    """log2(CPM + 1) of filtered pseudobulk counts — used only to estimate inter-gene
    correlation for the competitive gene-set test."""
    return np.log2(cpm(counts) + 1)


def thin(counts_vec, target, rng):
    """Binomial thinning of a count vector to an expected total of `target` reads."""
    counts_vec = np.asarray(counts_vec)
    tot = counts_vec.sum()
    if tot <= target:
        return counts_vec.copy()
    return rng.binomial(np.round(counts_vec).astype(np.int64), target / tot)


def make_pseudoclusters(counts, meta, block_col, rng, cells_col="n_cells", group_col="group",
                        real="real_cluster", single="single", min_singles=2, depth_match=True):
    """Protocol §5.1. Within each block, one pseudo-cluster per real cluster: the sum of k singles
    from the same block (k = cells in that cluster, at least 2, at most the number of singles),
    sampled without replacement. Each real/pseudo pair is thinned to the smaller depth.
    Returns (counts, meta) with group in {real_cluster, pseudo_cluster}."""
    cols, metas = {}, []
    for b, m in meta.groupby(block_col):
        S = list(m.index[m[group_col] == single])
        Cl = list(m.index[m[group_col] == real])
        if len(S) < min_singles or len(Cl) == 0:
            continue
        kc = pd.to_numeric(m.loc[Cl, cells_col], errors="coerce")
        default_k = int(np.nanmedian(kc)) if kc.notna().any() else 2
        for c in Cl:
            k = kc.get(c)
            k = int(k) if pd.notna(k) else default_k
            k = min(max(k, 2), len(S))
            pick = list(rng.choice(S, size=k, replace=False))
            pc, rc = counts[pick].sum(axis=1).values, counts[c].values
            if depth_match:
                t = min(pc.sum(), rc.sum())
                pc, rc = thin(pc, t, rng), thin(rc, t, rng)
            cols[f"{c}__real"], cols[f"{c}__pseudo"] = rc, pc
            metas += [{"sample": f"{c}__real", block_col: b, "group": "real_cluster", "pair": c,
                       "k": k, "members": c},
                      {"sample": f"{c}__pseudo", block_col: b, "group": "pseudo_cluster",
                       "pair": c, "k": k, "members": ";".join(pick)}]
    return pd.DataFrame(cols, index=counts.index), pd.DataFrame(metas).set_index("sample")


def pseudobulk(counts, meta, by):
    """Sum counts over libraries sharing the values of `by` (list of columns)."""
    keys = meta[by].astype(str).agg("|".join, axis=1)
    pb = counts.T.groupby(keys.values).sum().T
    pm = meta.assign(_k=keys.values).drop_duplicates("_k").set_index("_k")[by].copy()
    pm["n_libraries"] = keys.value_counts()
    return pb, pm.loc[pb.columns]


def aggregate_draws(res_list):
    """Combine B pseudo-cluster draws: median statistics, fraction of draws with FDR < 0.05."""
    allg = sorted(set().union(*[r.index for r in res_list]))
    stack = lambda col: pd.concat([r[col].reindex(allg) for r in res_list], axis=1)
    out = pd.DataFrame(index=allg)
    for col in ["baseMean", "lfc_mle", "lfc_shrunk", "stat", "pvalue", "padj"]:
        if col in res_list[0]:
            out[f"median_{col}"] = stack(col).median(axis=1)
    out["frac_draws_fdr05"] = (stack("padj") < 0.05).mean(axis=1)
    out["frac_draws_tested"] = stack("padj").notna().mean(axis=1)
    out["n_draws"] = len(res_list)
    return out.sort_values("median_pvalue")


def evidence_label(d_padj, d_p, repl_same_sign, repl_p):
    """Protocol §5.1 evidence levels. All arguments are aligned Series."""
    d_padj, d_p = pd.Series(d_padj), pd.Series(d_p)
    rep = pd.Series(repl_same_sign, index=d_padj.index).fillna(False).astype(bool) & \
        (pd.Series(repl_p, index=d_padj.index) < 0.05)
    lab = pd.Series("not supported", index=d_padj.index)
    lab[d_p < 0.05] = "candidate"
    lab[(d_padj < 0.10) | ((d_p < 0.05) & rep)] = "consistent trend"
    lab[(d_padj < 0.05) & rep] = "significant"
    return lab


# ---------------------------------------------------------------------------
# 12. Gene-set tests
# ---------------------------------------------------------------------------
def camera_like(stat, sets, resid=None, min_size=5):
    """Competitive gene-set test with a variance inflation factor for inter-gene correlation
    (Wu & Smyth 2012, CAMERA). stat: gene -> Wald statistic (index = symbols). resid: gene x
    sample residual matrix (same index type) to estimate mean inter-gene correlation in each set;
    if None, correlation is taken as 0."""
    from scipy import stats as st
    from statsmodels.stats.multitest import multipletests
    v = stat.dropna()
    v = v.groupby(level=0).mean()
    rows = []
    for name, genes in sets.items():
        g = v.index.intersection(list(genes))
        m = len(g)
        if m < min_size:
            rows.append((name, m, np.nan, np.nan, np.nan, np.nan))
            continue
        rho = 0.0
        if resid is not None:
            Z = resid.groupby(level=0).mean().reindex(g).dropna()
            Z = Z[Z.std(axis=1) > 0]
            if Z.shape[0] >= 2:
                cm = np.corrcoef(Z.values)
                rho = float(np.nanmean(cm[np.triu_indices_from(cm, 1)]))
        vif = max(1 + (m - 1) * rho, 1e-3)
        se = np.sqrt(v.var() * (vif / m + 1 / (len(v) - m)))
        t = (v[g].mean() - v.drop(g).mean()) / se
        rows.append((name, m, v[g].mean(), rho, t, 2 * st.t.sf(abs(t), df=len(v) - 2)))
    R = pd.DataFrame(rows, columns=["set", "n_genes", "mean_stat", "inter_gene_corr", "t",
                                    "pvalue"])
    ok = R.pvalue.notna()
    R["padj"] = np.nan
    if ok.any():
        R.loc[ok, "padj"] = multipletests(R.loc[ok, "pvalue"], method="fdr_bh")[1]
    R["direction"] = np.where(R.t > 0, "up", "down")
    return R.sort_values("pvalue")


def residuals(expr, meta, covars):
    """Gene x sample residuals of expression after regressing out design covariates."""
    X = pd.get_dummies(meta.loc[expr.columns, covars].astype(str), drop_first=True).astype(float)
    X.insert(0, "const", 1.0)
    B = np.linalg.lstsq(X.values, expr.T.values, rcond=None)[0]
    return pd.DataFrame((expr.T.values - X.values @ B).T, index=expr.index, columns=expr.columns)


def set_test(stat_by_gene_id, pb, pbm, sets, sym, min_count=10, min_frac=0.5, covars=("block", "group")):
    """Correlation-adjusted competitive test for one DE result: inter-gene correlation is estimated
    from residuals of log-CPM pseudobulk expression after removing the design covariates."""
    vs = vst_like(filter_genes(pb, min_count, min_frac))
    r = residuals(vs, pbm, list(covars))
    r.index = sym.reindex(r.index).values
    s = pd.Series(stat_by_gene_id.values, index=sym.reindex(stat_by_gene_id.index).values)
    return camera_like(s, sets, r)


def gsea_prerank(stat_by_symbol, gene_sets, outdir, seed=0, threads=4, permutations=1000):
    """Exploratory genome-wide preranked GSEA (gseapy). gene_sets: Enrichr library names
    (needs internet) or a local .gmt path."""
    import gseapy as gp
    rnk = stat_by_symbol.dropna().groupby(level=0).mean().sort_values(ascending=False)
    pre = gp.prerank(rnk=rnk, gene_sets=gene_sets, outdir=str(outdir), seed=seed,
                     threads=threads, permutation_num=permutations, min_size=10, max_size=500,
                     verbose=False)
    return pre.res2d


# ---------------------------------------------------------------------------
# 13. Single-sample scores (protocol §5.3)
# ---------------------------------------------------------------------------
def singscore(expr, up, down=None):
    """Foroutan et al. 2018 rank score, centred to [-0.5, 0.5] per direction. expr: gene x
    sample. Bidirectional score = up score + down score (down genes ranked in reverse)."""
    R = expr.rank(axis=0, method="average")
    N = expr.shape[0]

    def one(genes, reverse=False):
        g = R.index.intersection(list(genes))
        n = len(g)
        if n == 0:
            return pd.Series(np.nan, index=expr.columns)
        r = (N + 1 - R.loc[g]) if reverse else R.loc[g]
        lo, hi = (n + 1) / 2, (2 * N - n + 1) / 2
        return (r.mean(axis=0) - lo) / (hi - lo) - 0.5

    sc = one(up)
    return sc + one(down, reverse=True) if down is not None else sc


def hedges_g(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return np.nan
    sp = np.sqrt(((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) / (na + nb - 2))
    J = 1 - 3 / (4 * (na + nb) - 9)
    return J * (a.mean() - b.mean()) / sp if sp > 0 else np.nan


# ---------------------------------------------------------------------------
# 14. Aim 4 — two-part model on visit-indexed counts (protocol §5.4)
# ---------------------------------------------------------------------------
def prepare_table7(T7):
    """Adds postmortem flag and visits_before_death (0 = last premortem visit, -1 the one
    before, ...)."""
    T = T7.copy()
    T["postmortem"] = T["Visit"].astype(str).str.contains("Post", case=False)
    T["visit_num"] = pd.to_numeric(T["Visit"].where(~T.postmortem), errors="coerce")
    T["visits_before_death"] = T.visit_num - T.groupby("Patient").visit_num.transform("max")
    return T


def two_part_gee(df, y, time="visits_before_death", group="Patient"):
    """Part 1: logistic GEE for P(y > 0). Part 2: Gaussian GEE for log10(y) among y > 0.
    Exchangeable working correlation within patient; robust (sandwich) SEs."""
    import statsmodels.api as sm
    import statsmodels.formula.api as smf
    import warnings
    d = df[[group, time, y]].dropna().rename(columns={y: "y"}).copy()
    d["pos"] = (d["y"] > 0).astype(int)
    out = {"outcome": y, "n_visits": len(d), "n_patients": d[group].nunique(),
           "n_positive_visits": int(d.pos.sum()),
           "n_patients_ever_positive": int(d.groupby(group).pos.max().sum())}
    cs = sm.cov_struct.Exchangeable
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        if 0 < d.pos.sum() < len(d):
            try:
                m1 = smf.gee(f"pos ~ {time}", group, data=d, family=sm.families.Binomial(),
                             cov_struct=cs()).fit()
                ci = m1.conf_int().loc[time]
                out.update(OR_per_visit=np.exp(m1.params[time]), OR_lo=np.exp(ci[0]),
                           OR_hi=np.exp(ci[1]), p_part1=m1.pvalues[time])
            except Exception as e:
                out["part1_error"] = str(e)[:200]
        dp = d[d.pos == 1].copy()
        dp["log10y"] = np.log10(dp["y"])
        if dp[group].nunique() >= 3 and len(dp) >= 6:
            try:
                m2 = smf.gee(f"log10y ~ {time}", group, data=dp, family=sm.families.Gaussian(),
                             cov_struct=cs()).fit()
                ci = m2.conf_int().loc[time]
                out.update(slope_log10_per_visit=m2.params[time], slope_lo=ci[0], slope_hi=ci[1],
                           p_part2=m2.pvalues[time])
            except Exception as e:
                out["part2_error"] = str(e)[:200]
        else:
            out["part2_note"] = "too few positive visits for part 2"
    return out
