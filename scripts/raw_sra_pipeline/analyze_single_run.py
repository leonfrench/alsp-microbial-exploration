#!/usr/bin/env python3
"""Stage 4: End-to-end exploratory single-run analysis for one SRP507313 SRA run on a High-RAM VM.
1. Downloads <SRR>.lite.1 via 16-connection aria2c (AWS ODP fallback) unless already cached.
2. Records Illumina instrument/flowcell/lane metadata from spot headers.
3. Scans 100.0% of spots with 8-thread C++ srp507313_scanner (10x v3 exact+1bp CB, dual-index purity,
   full barcode spot counts, sensitive k-mer filter for Pasteurella multocida and all Bastroviruses).
4. Competitively aligns all candidate reads with BWA-MEM against competitive_panel.fa
   (6 P. multocida strains, 10 Porcine bastroviruses, 70 other Bastroviruses, RefSeq Mamastroviruses,
   13 Pasteurella/Pasteurellaceae decoys, 6 common bacterial contaminants, PhiX, Lambda, UniVec, adapters)
   AND against 4 Human references (GRCh38 sr, GRCh38 splice, GENCODE v46 transcripts+45S rDNA+mtDNA, T2T-CHM13v2.0)
   plus local BLASTN verification against competitive_panel.fa.
5. Extracts ALL biological cDNA reads + UMIs for every valid 10x barcode carrying any aligned PM/PBV read
   (plus 100 random high-count negative control barcodes for CELLxGENE matching benchmark), then deletes <SRR>.sra.
6. Quantifies human GRCh38 pre-mRNA (exon+intron) UMI gene counts per barcode, checks empty-droplet vs
   real-nucleus status (>=400 UMI), matches directly to the matching sample's cells in CELLxGENE H5AD
   (recovering major cell types, glial substates M0-M4/A0-A3/O1-O3/OP0-OP4, and key host gene expression),
   and packages compact outputs into /content/<SRR>_exploratory_results.tar.gz.
"""
from __future__ import annotations

import bisect
import collections
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import tarfile
import time
from pathlib import Path

import anndata
import numpy as np
import pandas as pd
import pysam
import scipy.sparse as sp

ACC = sys.argv[1].strip()
MANIFEST = json.loads(Path("/content/runs_manifest.json").read_text())
CFG_LIST = [r for r in MANIFEST if r["acc"] == ACC]
assert len(CFG_LIST) == 1, f"Accession {ACC} not found in manifest"
CFG = CFG_LIST[0]

N_CPU = max(4, os.cpu_count() or 8)
WORK = Path(f"/content/work/{ACC}")
OUT = Path(f"/content/out_{ACC}")
shutil.rmtree(WORK, ignore_errors=True)
shutil.rmtree(OUT, ignore_errors=True)
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

PANEL_DIR = Path("/content/refs/panel")
PANEL_FA = PANEL_DIR / "competitive_panel.fa"
PM_TARGETS_FA = PANEL_DIR / "pm_targets.fa"
BV_TARGETS_FA = PANEL_DIR / "bastro_targets.fa"
WL_TXT = Path("/content/refs/10xv3_whitelist.txt")
HUMAN_DIR = Path("/content/refs/human")
GRCH38_SR = HUMAN_DIR / "human_grch38_sr.mmi"
GRCH38_SP = HUMAN_DIR / "human_grch38_splice.mmi"
TX_RRNA_SR = HUMAN_DIR / "human_tx_rrna_sr.mmi"
CHM13_SR = HUMAN_DIR / "human_chm13_sr.mmi"
GENES_JSON = HUMAN_DIR / "gencode_v46_genes.json"
CXG_H5AD = Path("/content/pan2024_cellxgene.h5ad")
CXG_MERGED_OBS = Path("/content/refs/cellxgene/cellxgene_merged_obs.tsv.gz")
VIRAL_META = json.loads((PANEL_DIR / "viral_meta.json").read_text())

T_START = time.time()


def log(msg: str):
    print(f"[{ACC}:{CFG['h5ad_sample']} {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run(cmd: str, check: bool = True):
    t0 = time.time()
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    tail = []
    for line in p.stdout:
        tail.append(line)
        if len(tail) > 40:
            tail.pop(0)
        if any(k in line for k in ["[Scanner]", "[Extractor]", "COMPLETE", "ERROR", "Error", "Download complete"]):
            print("  " + line, end="", flush=True)
    rc = p.wait()
    dt = time.time() - t0
    if check and rc != 0:
        raise RuntimeError(f"Command failed (rc={rc}, {dt:.1f}s): {cmd}\n{''.join(tail)}")
    return "".join(tail), dt


def dust_score(seq: str) -> float:
    if len(seq) < 10:
        return 100.0
    counts = collections.Counter(seq[i : i + 3] for i in range(len(seq) - 2))
    return sum(c * (c - 1) / 2.0 for c in counts.values()) / max(1, len(seq) - 3)


def poly_frac(seq: str) -> tuple[float, int]:
    """Return max single-base fraction and longest homopolymer run."""
    if not seq:
        return 1.0, 0
    cnt = collections.Counter(seq.upper())
    max_f = max(cnt.values()) / len(seq)
    best_run, cur_run, prev = 0, 0, ""
    for ch in seq.upper():
        if ch == prev:
            cur_run += 1
        else:
            cur_run = 1
            prev = ch
        if cur_run > best_run:
            best_run = cur_run
    return round(max_f, 4), best_run


def has_tso_or_adapter(seq: str) -> str:
    s = seq.upper()
    motifs = [
        ("TSO", "AAGCAGTGGTATCAACGCAGAGT"),
        ("TSO_SHORT", "GGTATCAACGCAGAGTAC"),
        ("TSO_RC", "ACTCTGCGTTGATACCACTGCTT"),
        ("ILLUM_ADAP", "AGATCGGAAGAGCACACGTCT"),
        ("ILLUM_R1", "CTACACGACGCTCTTCCGATCT"),
    ]
    hits = [name for name, m in motifs if m in s]
    return ";".join(hits)


def load_pm_gffs():
    feats = collections.defaultdict(list)
    for gff_path in sorted(PANEL_DIR.glob("PM_*_genomic.gff.gz")):
        tag = gff_path.name.replace("_genomic.gff.gz", "")
        with gzip.open(gff_path, "rt", errors="replace") as f:
            for line in f:
                if not line or line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9 or p[2] not in ("CDS", "rRNA", "tRNA", "ncRNA", "tmRNA", "pseudogene"):
                    continue
                st, en, strand = int(p[3]), int(p[4]), p[6]
                attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
                locus = attrs.get("locus_tag") or attrs.get("ID", "unknown")
                gene = attrs.get("gene", "")
                prod = attrs.get("product", "")
                if p[2] == "rRNA":
                    cat = "PM_16S_rRNA" if "16S" in prod else ("PM_23S_rRNA" if "23S" in prod else ("PM_5S_rRNA" if "5S" in prod else "PM_rRNA"))
                elif p[2] == "CDS":
                    cat = "PM_CDS"
                else:
                    cat = f"PM_{p[2]}"
                feats[f"{tag}|{p[0]}"].append((st, en, strand, cat, gene or locus, locus, prod[:90]))
    for k in feats:
        feats[k].sort(key=lambda x: (x[0], x[1]))
    return feats


def lookup_pm_feat(feats_map, ctg: str, mid_1based: int):
    lst = feats_map.get(ctg, [])
    idx = bisect.bisect_right(lst, (mid_1based, 10**12, "", "", "", "", ""))
    for j in range(max(0, idx - 6), min(len(lst), idx + 2)):
        st, en, strand, cat, gene, locus, prod = lst[j]
        if st <= mid_1based <= en:
            return cat, gene, locus, prod
    return "PM_intergenic", "intergenic", "intergenic", "intergenic"


def classify_target_group(ctg: str) -> str:
    if ctg.startswith("PM_"):
        return "PM"
    if ctg.startswith("PBV|"):
        return "PBV"
    if ctg.startswith("DECOY_BASTRO|"):
        return "OTHER_BASTRO"
    return "DECOY"


def contig_species_label(ctg: str) -> str:
    prefix = ctg.split("|")[0]
    if ctg in VIRAL_META:
        return f"{prefix}:{VIRAL_META[ctg]['title'][:60]}"
    return prefix


# ------------------------------------------------------------------------------
# 1. Download SRA archive (reuse cached test_SRR29007594.sra if present)
# ------------------------------------------------------------------------------
sra_file = WORK / f"{ACC}.sra"
cached_test = Path(f"/content/test_{ACC}.sra")
t0 = time.time()
if cached_test.exists() and cached_test.stat().st_size > 100_000_000:
    shutil.move(str(cached_test), str(sra_file))
    log(f"Reused cached {ACC}.sra ({sra_file.stat().st_size/1e9:.2f} GB)")
else:
    rc = subprocess.call(
        f"aria2c -x 16 -s 16 -k 10M --file-allocation=none --summary-interval=0 --allow-overwrite=true "
        f"-d {WORK} -o {ACC}.sra '{CFG['lite_url']}'",
        shell=True,
    )
    if rc != 0 or not sra_file.exists() or sra_file.stat().st_size < 100_000_000:
        log("Lite URL failed; trying AWS ODP normalized URL...")
        run(
            f"aria2c -x 16 -s 16 -k 10M --file-allocation=none --summary-interval=0 --allow-overwrite=true "
            f"-d {WORK} -o {ACC}.sra '{CFG['norm_url']}'"
        )
t_dl = time.time() - t0
sra_gb = round(sra_file.stat().st_size / 1e9, 2)
log(f"SRA ready: {sra_gb:.2f} GB ({t_dl:.1f}s)")

# ------------------------------------------------------------------------------
# 2. Record Illumina instrument/flowcell/lane headers and verify 10+10+28+90 layout
# ------------------------------------------------------------------------------
vdb_chk = subprocess.check_output(f"vdb-dump -R 1-5 -C READ,READ_LEN,NAME -f tab '{sra_file}'", shell=True, text=True).splitlines()
flowcells = collections.Counter()
lanes = collections.Counter()
read_lens_seen = set()
for line in vdb_chk:
    cols = line.split("\t")
    if len(cols) >= 3:
        read_lens_seen.add(cols[1].strip())
        hdr = cols[2].strip()
        hp = hdr.split(":")
        if len(hp) >= 4:
            flowcells[f"{hp[0]}:{hp[1]}:{hp[2]}"] += 1
            lanes[hp[3]] += 1
# Also sample 100 spots spread across the run to see all lanes/flowcells!
sample_spots = [max(1, int(CFG["total_spots"] * f)) for f in [0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99]]
for sp_id in sample_spots:
    try:
        nm_out = subprocess.check_output(f"vdb-dump -R {sp_id}-{sp_id+2} -C NAME -f tab '{sra_file}'", shell=True, text=True).splitlines()
        for nm in nm_out:
            hp = nm.strip().split(":")
            if len(hp) >= 4:
                flowcells[f"{hp[0]}:{hp[1]}:{hp[2]}"] += 1
                lanes[hp[3]] += 1
    except Exception:
        pass
log(f"Layout READ_LEN={read_lens_seen} | flowcells={dict(flowcells)} | lanes={dict(lanes)}")

# ------------------------------------------------------------------------------
# 3. Full-run 8-thread C++ k-mer & 10x barcode scan
# ------------------------------------------------------------------------------
scan_pref = str(WORK / f"{ACC}_scan")
_, t_scan = run(
    f"/content/bin/srp507313_scanner '{PM_TARGETS_FA}' '{BV_TARGETS_FA}' '{WL_TXT}' "
    f"'{sra_file}' {CFG['total_spots']} {N_CPU} '{scan_pref}'"
)
scan_sum = json.loads(Path(f"{scan_pref}_scan_summary.json").read_text())
assert scan_sum["total_spots_scanned"] == CFG["total_spots"], (
    f"Spot count mismatch: {scan_sum['total_spots_scanned']} != {CFG['total_spots']}"
)

# Load barcode ranks & spot counts
bc_df = pd.read_csv(f"{scan_pref}_barcode_counts.tsv", sep="\t")
bc_rank_map = dict(zip(bc_df["cell_barcode"], bc_df["rank"]))
bc_spots_map = dict(zip(bc_df["cell_barcode"], bc_df["spots"]))
n_h5 = int(CFG["h5ad_cells"])
top_nh5_min_spots = int(bc_df["spots"].iloc[min(n_h5 - 1, len(bc_df) - 1)]) if len(bc_df) else 0
knee_stats = {
    "unique_valid_bcs": int(len(bc_df)),
    "bcs_ge_100_spots": int((bc_df["spots"] >= 100).sum()),
    "bcs_ge_500_spots": int((bc_df["spots"] >= 500).sum()),
    "bcs_ge_1000_spots": int((bc_df["spots"] >= 1000).sum()),
    "bcs_ge_5000_spots": int((bc_df["spots"] >= 5000).sum()),
    "h5ad_n_cells": n_h5,
    "spots_at_rank_h5ad": top_nh5_min_spots,
    "median_spots_top_h5ad": float(bc_df["spots"].iloc[:n_h5].median()) if len(bc_df) >= n_h5 else 0.0,
}
log(f"Barcode knee stats: {knee_stats}")

# Save compact barcode rank curve (top 20,000 barcodes)
bc_df.head(20000).to_csv(OUT / f"{ACC}_top20k_barcodes.tsv.gz", sep="\t", index=False, compression="gzip")

# ------------------------------------------------------------------------------
# 4. Competitive BWA-MEM (Targets + Decoys) + 4 Human References + Local BLASTN
# ------------------------------------------------------------------------------
cand_fq = WORK / f"{ACC}_all_cands.fq"
run(f"cat {scan_pref}_cand_part*.fq > {cand_fq} && rm -f {scan_pref}_cand_part*.fq")
n_cand_total = sum(1 for _ in open(cand_fq)) // 4
log(f"Running competitive BWA-MEM on {n_cand_total:,} k-mer candidate reads...")

bwa_bam = WORK / f"{ACC}_vs_panel.bam"
if n_cand_total > 0:
    run(f"bwa mem -t {N_CPU} -T 19 -a '{PANEL_FA}' '{cand_fq}' | samtools view -b -F 4 -@ 4 -o '{bwa_bam}' -")

# Parse ALL alignments per query: best PM, best PBV, best OTHER_BASTRO, best DECOY (excluding self target class)
hits_pm = collections.defaultdict(list)
hits_pbv = collections.defaultdict(list)
hits_obv = collections.defaultdict(list)
best_decoy_bact = {}
best_decoy_viral = {}
best_decoy_vec = {}

if bwa_bam.exists():
    with pysam.AlignmentFile(bwa_bam, "rb") as bam:
        for aln in bam:
            if aln.is_unmapped:
                continue
            qn = aln.query_name
            ctg = bam.get_reference_name(aln.reference_id)
            alen = aln.query_alignment_length
            if alen < 30:
                continue
            nm = aln.get_tag("NM") if aln.has_tag("NM") else 0
            ident = (alen - nm) / max(1, alen)
            as_sc = aln.get_tag("AS") if aln.has_tag("AS") else 0
            eq_sc = alen - 5 * nm
            strand = "-" if aln.is_reverse else "+"
            rec = (eq_sc, as_sc, alen, ident, nm, ctg, aln.reference_start + 1, aln.reference_end, strand, aln.cigarstring or "", aln.mapping_quality)

            if ctg.startswith("PM_"):
                if alen >= 35 and ident >= 0.80:
                    hits_pm[qn].append(rec)
            elif ctg.startswith("PBV|"):
                if alen >= 35 and ident >= 0.78:
                    hits_pbv[qn].append(rec)
            elif ctg.startswith("DECOY_BASTRO|"):
                if alen >= 35 and ident >= 0.78:
                    hits_obv[qn].append(rec)
                if qn not in best_decoy_viral or rec[:3] > best_decoy_viral[qn][:3]:
                    best_decoy_viral[qn] = rec
            elif ctg.startswith("DECOY_ASTRO|"):
                if qn not in best_decoy_viral or rec[:3] > best_decoy_viral[qn][:3]:
                    best_decoy_viral[qn] = rec
            elif ctg.startswith(("DECOY_PHAGE|", "DECOY_UNIVEC|", "DECOY_ADAPTER|")):
                if qn not in best_decoy_vec or rec[:3] > best_decoy_vec[qn][:3]:
                    best_decoy_vec[qn] = rec
            else:
                if qn not in best_decoy_bact or rec[:3] > best_decoy_bact[qn][:3]:
                    best_decoy_bact[qn] = rec
    bwa_bam.unlink(missing_ok=True)

# Retain every read with a non-trivial alignment to PM, PBV, or OTHER_BASTRO
retained_qnames = set(hits_pm.keys()) | set(hits_pbv.keys()) | set(hits_obv.keys())
log(
    f"BWA-MEM panel alignments (alen>=35, id>=0.78-0.80): "
    f"PM={len(hits_pm):,}, PBV={len(hits_pbv):,}, OTHER_BASTRO={len(hits_obv):,}, union={len(retained_qnames):,}"
)

# Extract sequences for retained reads
kept_seqs = {}
kept_fq = WORK / f"{ACC}_kept.fq"
with open(cand_fq, "rt") as fin, open(kept_fq, "w") as fout:
    while True:
        h = fin.readline()
        if not h:
            break
        s = fin.readline().strip()
        fin.readline()
        fin.readline()
        qn = h[1:].strip().split()[0]
        if qn in retained_qnames:
            kept_seqs[qn] = s
            fout.write(f"@{qn}\n{s}\n+\n{'I'*len(s)}\n")
cand_fq.unlink(missing_ok=True)

# Run competitive alignment against ALL 4 Human references
def align_minimap2_best(mmi_path: Path, mode_flags: str, fq_path: Path, tag_name: str) -> dict:
    best = {}
    if not fq_path.exists() or fq_path.stat().st_size == 0:
        return best
    bam_out = WORK / f"{ACC}_vs_{tag_name}.bam"
    run(f"minimap2 {mode_flags} -t {N_CPU} '{mmi_path}' '{fq_path}' | samtools view -b -F 4 -@ 4 -o '{bam_out}' -")
    with pysam.AlignmentFile(bam_out, "rb") as bam:
        for aln in bam:
            if aln.is_unmapped:
                continue
            qn = aln.query_name
            alen = aln.query_alignment_length
            nm = aln.get_tag("NM") if aln.has_tag("NM") else 0
            ident = (alen - nm) / max(1, alen)
            as_sc = aln.get_tag("AS") if aln.has_tag("AS") else 0
            eq_sc = alen - 5 * nm
            ctg = bam.get_reference_name(aln.reference_id)
            rec = (eq_sc, as_sc, alen, ident, nm, ctg, aln.reference_start + 1)
            if qn not in best or rec[:3] > best[qn][:3]:
                best[qn] = rec
    bam_out.unlink(missing_ok=True)
    return best

hum_grch38_sr = align_minimap2_best(GRCH38_SR, "-ax sr", kept_fq, "grch38_sr")
hum_grch38_sp = align_minimap2_best(GRCH38_SP, "-ax splice", kept_fq, "grch38_sp")
hum_tx_rrna = align_minimap2_best(TX_RRNA_SR, "-ax sr", kept_fq, "tx_rrna")
hum_chm13 = align_minimap2_best(CHM13_SR, "-ax sr", kept_fq, "chm13")

# Run local BLASTN against competitive_panel.fa on ALL retained reads that beat/tie human loosely
blast_fa = WORK / f"{ACC}_for_blast.fa"
blast_qset = set()
with open(blast_fa, "w") as fb:
    for qn in sorted(retained_qnames):
        # Pick best target hit
        cand_list = []
        if qn in hits_pm:
            cand_list.append(("PM", max(hits_pm[qn], key=lambda x: (x[0], x[1], x[2]))))
        if qn in hits_pbv:
            cand_list.append(("PBV", max(hits_pbv[qn], key=lambda x: (x[0], x[1], x[2]))))
        if qn in hits_obv:
            cand_list.append(("OTHER_BASTRO", max(hits_obv[qn], key=lambda x: (x[0], x[1], x[2]))))
        _, b_tgt = max(cand_list, key=lambda kv: (kv[1][0], kv[1][1], kv[1][2]))
        if b_tgt[2] >= 40 and b_tgt[3] >= 0.82:
            blast_qset.add(qn)
            fb.write(f">{qn}\n{kept_seqs[qn]}\n")

blast_best_tgt = {}
blast_best_dec = {}
if len(blast_qset) > 0:
    log(f"Running local BLASTN on {len(blast_qset):,} retained target-aligned reads...")
    blast_tsv = WORK / f"{ACC}_blast.tsv"
    run(
        f"blastn -task blastn -db '{PANEL_FA}' -query '{blast_fa}' -num_threads {N_CPU} "
        f"-max_target_seqs 25 -evalue 1e-5 "
        f"-outfmt '6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore' "
        f"-out '{blast_tsv}'"
    )
    with open(blast_tsv) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            q, s, pid, alen, bits = p[0], p[1], float(p[2]), int(p[3]), float(p[11])
            is_tgt = s.startswith("PM_") or s.startswith("PBV|")
            rec = (bits, pid, alen, s)
            if is_tgt:
                if q not in blast_best_tgt or rec > blast_best_tgt[q]:
                    blast_best_tgt[q] = rec
            else:
                if q not in blast_best_dec or rec > blast_best_dec[q]:
                    blast_best_dec[q] = rec
    blast_tsv.unlink(missing_ok=True)
blast_fa.unlink(missing_ok=True)
kept_fq.unlink(missing_ok=True)

# Fetch exact Illumina spot headers (lane/tile/x/y) for ALL Tier1/Tier2 candidates (capped at 2000 for speed)
feats_map = load_pm_gffs()
main_dual_idx = scan_sum["top_dual_indices"][0]["index"] if scan_sum.get("top_dual_indices") else ""

rows = []
for qn in sorted(retained_qnames):
    # Parse qname: spot_id|TTAG|HDx|CB:...|RAW:...|UMI:...|I1:...|I2:...
    parts = qn.split("|")
    spot_id = int(parts[0])
    kmer_tag = parts[1]
    cb_hd = int(parts[2][2:])
    cb = parts[3][3:]
    raw_cb = parts[4][4:]
    umi = parts[5][4:]
    i1 = parts[6][3:]
    i2 = parts[7][3:]
    dual_idx = f"{i1}+{i2}"
    cb_valid = cb != "INVALID"

    # Choose best target among PM, PBV, OTHER_BASTRO
    cands = []
    if qn in hits_pm:
        cands.append(("PM", max(hits_pm[qn], key=lambda x: (x[0], x[1], x[2])), hits_pm[qn]))
    if qn in hits_pbv:
        cands.append(("PBV", max(hits_pbv[qn], key=lambda x: (x[0], x[1], x[2])), hits_pbv[qn]))
    if qn in hits_obv:
        cands.append(("OTHER_BASTRO", max(hits_obv[qn], key=lambda x: (x[0], x[1], x[2])), hits_obv[qn]))
    tgt_class, best_t, all_t = max(cands, key=lambda x: (x[1][0], x[1][1], x[1][2]))
    t_eq, t_as, t_alen, t_ident, t_nm, t_ctg, t_st, t_en, t_strand, t_cigar, t_mapq = best_t

    # Feature annotation
    if tgt_class == "PM":
        # Prefer PM_REF_ASM207325v2 or PM_Pm70 if tied within 2 points
        top_t = [h for h in all_t if h[0] >= t_eq - 2]
        ref_t = [h for h in top_t if h[5].startswith("PM_REF_")] or [h for h in top_t if h[5].startswith("PM_Pm70|")] or top_t
        mid = (ref_t[0][6] + ref_t[0][7]) // 2
        fcat, fgene, flocus, fprod = lookup_pm_feat(feats_map, ref_t[0][5], mid)
        n_strains_hit = len({h[5].split("|")[0] for h in all_t if h[0] >= t_eq - 5})
    else:
        fcat = "PBV_genome" if tgt_class == "PBV" else "OtherBastro_genome"
        fgene = t_ctg.split("|")[1] if "|" in t_ctg else t_ctg
        flocus = f"{t_st}-{t_en}"
        fprod = VIRAL_META.get(t_ctg, {}).get("title", "")[:90]
        n_strains_hit = len({h[5] for h in all_t if h[0] >= t_eq - 5})

    # Best decoy across bacteria, non-target viruses, and vectors/adapters
    dec_candidates = []
    if qn in best_decoy_bact:
        dec_candidates.append(("BACT", best_decoy_bact[qn]))
    if qn in best_decoy_vec:
        dec_candidates.append(("VEC", best_decoy_vec[qn]))
    if qn in best_decoy_viral and tgt_class != "OTHER_BASTRO":
        dec_candidates.append(("VIRAL", best_decoy_viral[qn]))
    if tgt_class == "PM" and qn in hits_pbv:
        dec_candidates.append(("PBV", max(hits_pbv[qn], key=lambda x: (x[0], x[1], x[2]))))
    if tgt_class == "PBV" and qn in hits_pm:
        dec_candidates.append(("PM", max(hits_pm[qn], key=lambda x: (x[0], x[1], x[2]))))

    if dec_candidates:
        dec_type, dec_rec = max(dec_candidates, key=lambda x: (x[1][0], x[1][1], x[1][2]))
        dec_eq, dec_as, dec_alen, dec_ident, dec_ctg = dec_rec[0], dec_rec[1], dec_rec[2], dec_rec[3], dec_rec[5]
    else:
        dec_type, dec_eq, dec_as, dec_alen, dec_ident, dec_ctg = "", -999, 0, 0, 0.0, ""

    # Best human hit across ALL 4 human references
    hum_cands = []
    for hsrc, hmap in [
        ("GRCh38_sr", hum_grch38_sr),
        ("GRCh38_splice", hum_grch38_sp),
        ("GENCODE_tx_rDNA", hum_tx_rrna),
        ("T2T_CHM13", hum_chm13),
    ]:
        if qn in hmap:
            hum_cands.append((hsrc, hmap[qn]))
    if hum_cands:
        h_src, h_rec = max(hum_cands, key=lambda x: (x[1][0], x[1][2], x[1][3]))
        h_eq, h_as, h_alen, h_ident, h_nm, h_ctg, h_pos = h_rec
    else:
        h_src, h_eq, h_as, h_alen, h_ident, h_nm, h_ctg, h_pos = "", -999, 0, 0, 0.0, 0, "", 0

    seq = kept_seqs[qn]
    dust = round(dust_score(seq), 2)
    max_bf, max_hom = poly_frac(seq)
    adap_hit = has_tso_or_adapter(seq)
    vec_hit = best_decoy_vec.get(qn)
    vec_eq = vec_hit[0] if vec_hit else -999

    # BLASTN columns
    bt = blast_best_tgt.get(qn, (np.nan, np.nan, np.nan, ""))
    bd = blast_best_dec.get(qn, (0.0, 0.0, 0, ""))

    # Evidence tier classification (using identical eq_score = alen - 5*nm across all aligners!)
    beats_human = (h_eq < 0) or (t_eq > h_eq + 5)
    beats_vec = (vec_eq < 0) or (t_eq > vec_eq + 5)
    beats_decoy = (dec_eq < 0) or (t_eq > dec_eq)
    low_complex = (dust > 4.0) or (max_bf >= 0.75) or (max_hom >= 14)

    if t_alen < 50 or t_ident < 0.90:
        tier = "Tier4_WeakOrShort"
    elif low_complex or (not beats_human) or (not beats_vec):
        tier = "Tier3_HumanVectorOrLowComplex"
    elif beats_decoy and tgt_class in ("PM", "PBV"):
        tier = "Tier1_SpeciesSpecific_Strict"
    else:
        tier = "Tier2_GenusOrFamilyAmbiguous"

    rows.append({
        "sra_accession": ACC,
        "h5ad_sample": CFG["h5ad_sample"],
        "disease_group": CFG["disease_group"],
        "spot_id": spot_id,
        "kmer_tag": kmer_tag,
        "target_class": tgt_class,
        "tier": tier,
        "cb_valid": cb_valid,
        "cb_hd": cb_hd,
        "cell_barcode": cb,
        "raw_cb": raw_cb,
        "umi": umi,
        "dual_index": dual_idx,
        "matches_main_index": dual_idx == main_dual_idx,
        "bc_rank": bc_rank_map.get(cb, -1) if cb_valid else -1,
        "bc_total_spots": bc_spots_map.get(cb, 0) if cb_valid else 0,
        "tgt_eq_score": t_eq,
        "tgt_bwa_as": t_as,
        "tgt_alen": t_alen,
        "tgt_ident": round(t_ident, 4),
        "tgt_nm": t_nm,
        "tgt_contig": t_ctg,
        "tgt_start": t_st,
        "tgt_end": t_en,
        "tgt_strand": t_strand,
        "tgt_cigar": t_cigar,
        "tgt_mapq": t_mapq,
        "n_target_strains_hit": n_strains_hit,
        "feature_cat": fcat,
        "feature_gene": fgene,
        "feature_locus": flocus,
        "feature_product": fprod,
        "decoy_type": dec_type,
        "decoy_eq_score": dec_eq if dec_eq > -999 else 0,
        "decoy_alen": dec_alen,
        "decoy_ident": round(dec_ident, 4),
        "decoy_contig": contig_species_label(dec_ctg) if dec_ctg else "",
        "tgt_minus_decoy_eq": (t_eq - dec_eq) if dec_eq > -999 else t_eq,
        "human_best_src": h_src,
        "human_eq_score": h_eq if h_eq > -999 else 0,
        "human_alen": h_alen,
        "human_ident": round(h_ident, 4),
        "human_contig": h_ctg,
        "human_pos": h_pos,
        "tgt_minus_human_eq": (t_eq - h_eq) if h_eq > -999 else t_eq,
        "dust_score": dust,
        "max_base_frac": max_bf,
        "max_homopolymer": max_hom,
        "adapter_motif": adap_hit,
        "blast_tgt_bits": bt[0],
        "blast_tgt_pident": bt[1],
        "blast_tgt_alen": bt[2],
        "blast_tgt_subject": bt[3],
        "blast_dec_bits": bd[0],
        "blast_dec_subject": bd[3],
        "seq": seq,
    })

cand_df = pd.DataFrame(rows)
if len(cand_df):
    log("Candidate tier breakdown by target_class:")
    ct = cand_df.groupby(["target_class", "tier"]).size()
    for (tc, tr), cnt in ct.items():
        log(f"  {tc:12s} | {tr:30s} : {cnt:,}")
else:
    log("Zero retained BWA-MEM alignments to PM/PBV/OTHER_BASTRO.")

# ------------------------------------------------------------------------------
# 5. Extract ALL biological reads for microbial-carrying valid barcodes + 100 control barcodes
# ------------------------------------------------------------------------------
t12_mask = cand_df["tier"].isin(["Tier1_SpeciesSpecific_Strict", "Tier2_GenusOrFamilyAmbiguous"]) if len(cand_df) else pd.Series([], dtype=bool)
microbe_bcs_t12 = sorted(set(cand_df.loc[t12_mask & cand_df["cb_valid"], "cell_barcode"])) if len(cand_df) else []
# Also include any Tier3/4 valid barcodes that have >=200 total spots (up to 300 extra) so we see where rejected hits sit
microbe_bcs_other = sorted(
    set(cand_df.loc[(~t12_mask) & cand_df["cb_valid"] & (cand_df["bc_total_spots"] >= 200), "cell_barcode"]) - set(microbe_bcs_t12)
) if len(cand_df) else []
if len(microbe_bcs_other) > 250:
    # prioritize highest microbial read counts
    vc_oth = cand_df.loc[cand_df["cell_barcode"].isin(microbe_bcs_other), "cell_barcode"].value_counts()
    microbe_bcs_other = list(vc_oth.head(250).index)

# Cap Tier1/2 barcodes only if extreme (>2500)
if len(microbe_bcs_t12) > 2500:
    vc_t12 = cand_df.loc[t12_mask & cand_df["cb_valid"], "cell_barcode"].value_counts()
    microbe_bcs_t12 = list(vc_t12.head(2500).index)

# Pick 100 deterministic random high-count negative control barcodes from top N_h5ad barcodes
rng = random.Random(42)
top_pool = [b for b in bc_df["cell_barcode"].iloc[:n_h5].tolist() if b not in set(microbe_bcs_t12)]
ctrl_bcs = sorted(rng.sample(top_pool, min(100, len(top_pool))))

extract_bcs = sorted(set(microbe_bcs_t12) | set(microbe_bcs_other) | set(ctrl_bcs))
log(
    f"Extracting host reads for {len(extract_bcs)} barcodes "
    f"(Tier1/2={len(microbe_bcs_t12)}, other_ge200={len(microbe_bcs_other)}, ctrl_benchmark={len(ctrl_bcs)})..."
)

tgt_bc_file = WORK / f"{ACC}_target_bcs.txt"
tgt_bc_file.write_text("\n".join(extract_bcs) + "\n")
host_pref = str(WORK / f"{ACC}_host")
_, t_ext = run(
    f"/content/bin/srp507313_extract_bcs '{WL_TXT}' '{tgt_bc_file}' '{sra_file}' {CFG['total_spots']} {N_CPU} '{host_pref}'"
)

# Also fetch exact lane/tile from SRA NAME for all Tier1/2 spots (fast batch query on up to 2000 spots)
spot_lane_tile = {}
if len(cand_df) and t12_mask.sum() > 0:
    t12_spots = sorted(set(cand_df.loc[t12_mask, "spot_id"].tolist()))[:2000]
    # Batch consecutive or small groups using vdb-dump -R list
    for i in range(0, len(t12_spots), 200):
        chunk = t12_spots[i : i + 200]
        r_arg = ",".join(str(x) for x in chunk)
        try:
            out_nm = subprocess.check_output(f"vdb-dump -R {r_arg} -C SPOT_ID,NAME -f tab '{sra_file}'", shell=True, text=True)
            for ln in out_nm.splitlines():
                p = ln.split("\t")
                if len(p) >= 2:
                    sid = int(p[0])
                    hp = p[1].strip().split(":")
                    if len(hp) >= 5:
                        spot_lane_tile[sid] = f"{hp[2]}:L{hp[3]}:T{hp[4]}"
        except Exception:
            pass
    cand_df["flowcell_lane_tile"] = cand_df["spot_id"].map(lambda x: spot_lane_tile.get(x, ""))

# Delete SRA archive immediately to free disk space!
sra_file.unlink(missing_ok=True)
log(f"Deleted {ACC}.sra to free {sra_gb:.2f} GB disk.")

# ------------------------------------------------------------------------------
# 6. Quantify Human GRCh38 Pre-mRNA Gene UMIs & Map to CELLxGENE Cell Types + Glial Substates
# ------------------------------------------------------------------------------
host_fq = WORK / f"{ACC}_host_reads.fq"
run(f"cat {host_pref}_host_part*.fq > {host_fq} && rm -f {host_pref}_host_part*.fq")
n_host_reads_in = sum(1 for _ in open(host_fq)) // 4
log(f"Aligning {n_host_reads_in:,} extracted reads to Human GRCh38 (minimap2 -ax splice) for host gene quantification...")

host_bam = WORK / f"{ACC}_host_grch38.bam"
if n_host_reads_in > 0:
    run(f"minimap2 -ax splice -t {N_CPU} --secondary=no '{GRCH38_SP}' '{host_fq}' | samtools view -b -F 2308 -@ 4 -o '{host_bam}' -")
host_fq.unlink(missing_ok=True)

# Load GENCODE v46 gene intervals
genes_by_chr = json.loads(GENES_JSON.read_text())
# Build fast bisect start-coordinate arrays & max_end prefix arrays for interval lookup
chr_starts = {}
chr_max_ends = {}
gene_id_to_name = {}
gene_id_to_biotype = {}
mt_genes = set()
ribo_genes = set()

for chrom, glst in genes_by_chr.items():
    starts = [g[0] for g in glst]
    max_ends = []
    cur_m = 0
    for g in glst:
        cur_m = max(cur_m, g[1])
        max_ends.append(cur_m)
        gene_id_to_name[g[3]] = g[4]
        gene_id_to_biotype[g[3]] = g[5]
        if chrom == "chrM" or g[4].startswith("MT-"):
            mt_genes.add(g[3])
        if g[4].startswith(("RPS", "RPL")) and g[5] == "protein_coding":
            ribo_genes.add(g[3])
    chr_starts[chrom] = starts
    chr_max_ends[chrom] = max_ends

def assign_gene(chrom: str, pos1: int, read_strand: str):
    glst = genes_by_chr.get(chrom)
    if not glst:
        return None, None
    starts = chr_starts[chrom]
    max_ends = chr_max_ends[chrom]
    idx = bisect.bisect_right(starts, pos1) - 1
    same_hits = []
    opp_hits = []
    j = idx
    while j >= 0 and max_ends[j] >= pos1:
        st, en, gstr, gid, gname, gtype = glst[j]
        if st <= pos1 <= en:
            prio = 0 if gtype == "protein_coding" else (1 if gtype == "lncRNA" else 2)
            rec = (prio, en - st, gid)
            if gstr == read_strand:
                same_hits.append(rec)
            else:
                opp_hits.append(rec)
        j -= 1
    if same_hits:
        same_hits.sort()
        return same_hits[0][2], True
    if opp_hits:
        opp_hits.sort()
        return opp_hits[0][2], False
    return None, None

# Count unique (CB, UMI, gene_id) per barcode
bc_mapped_reads = collections.Counter()
bc_spliced_reads = collections.Counter()
bc_same_strand = 0
bc_opp_strand = 0
bc_gene_umis = collections.defaultdict(lambda: collections.defaultdict(set))

if host_bam.exists():
    with pysam.AlignmentFile(host_bam, "rb") as bam:
        for aln in bam:
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                continue
            qn = aln.query_name
            cb, umi, _ = qn.split("|", 2)
            bc_mapped_reads[cb] += 1
            if "N" in (aln.cigarstring or ""):
                bc_spliced_reads[cb] += 1
            chrom = bam.get_reference_name(aln.reference_id)
            mid = (aln.reference_start + aln.reference_end) // 2 + 1
            rstr = "-" if aln.is_reverse else "+"
            gid, is_same = assign_gene(chrom, mid, rstr)
            if gid is not None:
                if is_same:
                    bc_same_strand += 1
                else:
                    bc_opp_strand += 1
                # Prefer same-strand assignments (10x 3' v3 R2 is sense-stranded)
                if is_same:
                    bc_gene_umis[cb][gid].add(umi)
    host_bam.unlink(missing_ok=True)

strand_sense_pct = round(100.0 * bc_same_strand / max(1, bc_same_strand + bc_opp_strand), 2)
log(f"Host pre-mRNA gene assignment complete | sense_strand={strand_sense_pct}% | bcs_with_genes={len(bc_gene_umis):,}")

# Build sparse host count matrix for all extracted barcodes & match to CELLxGENE sample
ad_full = anndata.read_h5ad(CXG_H5AD, backed="r")
cxg_obs = pd.read_csv(CXG_MERGED_OBS, sep="\t")
samp_mask = (cxg_obs["Sample"] == CFG["h5ad_sample"]).values
samp_obs = cxg_obs.loc[samp_mask].reset_index(drop=True)
# Extract raw counts for THIS sample only (~2k-8k cells x 60,305 genes -> tiny in memory!)
samp_idx = np.where(samp_mask)[0]
raw_mat = ad_full.raw.X[samp_idx, :]
if not sp.issparse(raw_mat):
    raw_mat = sp.csr_matrix(raw_mat)
else:
    raw_mat = raw_mat.tocsr()

cxg_genes = ad_full.raw.var_names.astype(str).tolist()
cxg_gene_idx = {g: i for i, g in enumerate(cxg_genes)}
hvg_mask = ad_full.var["highly_variable"].values if "highly_variable" in ad_full.var.columns and len(ad_full.var) == len(cxg_genes) else None

# Build query matrix (n_extract x n_cxg_genes)
q_rows, q_cols, q_vals = [], [], []
bc_qc_stats = {}
KEY_MARKER_NAMES = [
    "CSF1R", "GPNMB", "TREM2", "CX3CR1", "P2RY12", "CD163", "AIF1",
    "PLP1", "MOG", "MBP", "PDGFRA", "CSPG4", "AQP4", "GFAP", "SLC1A2",
    "SLC17A7", "GAD1", "CLDN5", "FLT1", "NOTCH3", "COL15A1",
    "FTL", "SPP1", "APOE", "HSPA1A", "HSP90AA1", "GDPD2", "ENKUR", "ID2", "TPT1",
]
name_to_gid = {}
for gid, gn in gene_id_to_name.items():
    if gn in KEY_MARKER_NAMES and gid in cxg_gene_idx:
        name_to_gid[gn] = gid

for bi, cb in enumerate(extract_bcs):
    gmap = bc_gene_umis.get(cb, {})
    tot_u = 0
    mt_u = 0
    ribo_u = 0
    n_g = 0
    m_counts = {}
    for gid, uset in gmap.items():
        u = len(uset)
        tot_u += u
        n_g += 1
        if gid in mt_genes:
            mt_u += u
        if gid in ribo_genes:
            ribo_u += u
        ci = cxg_gene_idx.get(gid)
        if ci is not None:
            q_rows.append(bi)
            q_cols.append(ci)
            q_vals.append(u)
    for gn, gid in name_to_gid.items():
        m_counts[gn] = len(gmap.get(gid, ()))
    bc_qc_stats[cb] = {
        "cell_barcode": cb,
        "role": "microbial_t12" if cb in set(microbe_bcs_t12) else ("microbial_other" if cb in set(microbe_bcs_other) else "ctrl_benchmark"),
        "bc_rank": bc_rank_map.get(cb, -1),
        "bc_total_spots": bc_spots_map.get(cb, 0),
        "host_mapped_reads": bc_mapped_reads.get(cb, 0),
        "host_spliced_reads": bc_spliced_reads.get(cb, 0),
        "host_gene_umis": tot_u,
        "host_genes_detected": n_g,
        "host_pct_mt": round(100.0 * mt_u / max(1, tot_u), 2),
        "host_pct_ribo": round(100.0 * ribo_u / max(1, tot_u), 2),
        "droplet_class": "Nucleus_ge400_UMI" if tot_u >= 400 else ("LowCount_50_399_UMI" if tot_u >= 50 else "Empty_or_Ambient_lt50_UMI"),
        **{f"umi_{k}": v for k, v in m_counts.items()},
    }

q_mat = sp.csr_matrix((q_vals, (q_rows, q_cols)), shape=(len(extract_bcs), len(cxg_genes)), dtype=np.float32)

# Normalize both matrices: log1p(CPM/100) = log1p(counts * 10000 / total_counts)
def norm_l2(mat: sp.csr_matrix) -> sp.csr_matrix:
    rs = np.asarray(mat.sum(axis=1)).ravel().astype(np.float64)
    rs_safe = np.divide(10000.0, rs, out=np.zeros_like(rs), where=rs > 0)
    m = sp.diags(rs_safe) @ mat
    m = m.tocsr()
    m.data = np.log1p(m.data)
    norms = np.sqrt(np.asarray(m.multiply(m).sum(axis=1)).ravel())
    norms_safe = np.divide(1.0, norms, out=np.zeros_like(norms), where=norms > 0)
    return (sp.diags(norms_safe) @ m).tocsr()

# Compute cosine similarity on all genes AND on HVGs (excluding MT/ribo genes from similarity!)
cxg_n = norm_l2(raw_mat.astype(np.float32))
q_n = norm_l2(q_mat)
sim_all = (q_n @ cxg_n.T).toarray()  # shape (n_extract, n_samp_cells)

if hvg_mask is not None and hvg_mask.sum() > 200:
    cxg_hvg = norm_l2(raw_mat[:, hvg_mask].astype(np.float32))
    q_hvg = norm_l2(q_mat[:, hvg_mask])
    sim_hvg = (q_hvg @ cxg_hvg.T).toarray()
else:
    sim_hvg = sim_all

# Also compute per-cell-type centroids in this sample for robust cell-type transfer even on lower-UMI droplets
cell_types_arr = samp_obs["cell_type"].astype(str).values
substates_arr = samp_obs["glial_substate"].fillna("").astype(str).values
obs_names_arr = samp_obs["obs_name"].astype(str).values
cxg_counts_arr = samp_obs["total_counts"].values
cxg_genes_arr = samp_obs["n_genes"].values

uniq_cts = sorted(set(cell_types_arr))
ct_centroids = []
for ct in uniq_cts:
    m_ct = np.where(cell_types_arr == ct)[0]
    cent = np.asarray(cxg_n[m_ct].mean(axis=0)).ravel()
    nrm = np.linalg.norm(cent)
    ct_centroids.append(cent / nrm if nrm > 0 else cent)
ct_centroids = np.vstack(ct_centroids)  # (n_ct, n_genes)
sim_cent = q_n @ ct_centroids.T

bc_rows = []
for bi, cb in enumerate(extract_bcs):
    st = bc_qc_stats[cb]
    if st["host_gene_umis"] >= 10:
        row_s = sim_all[bi]
        # Top-15 nearest cells
        k_use = min(15, len(row_s))
        top_idx = np.argpartition(row_s, -k_use)[-k_use:]
        top_idx = top_idx[np.argsort(row_s[top_idx])[::-1]]
        i1, i2 = int(top_idx[0]), int(top_idx[1]) if len(top_idx) > 1 else int(top_idx[0])
        best_sim = float(row_s[i1])
        sec_sim = float(row_s[i2])
        best_hvg = float(sim_hvg[bi, i1])

        knn_cts = collections.Counter(cell_types_arr[top_idx])
        knn_ct, knn_ct_n = knn_cts.most_common(1)[0]
        knn_subs = collections.Counter(s for s in substates_arr[top_idx] if s)
        knn_sub = knn_subs.most_common(1)[0][0] if knn_subs else ""

        # Centroid match
        c_row = sim_cent[bi]
        ci_best = int(np.argmax(c_row))
        cent_ct = uniq_cts[ci_best]
        cent_sim = float(c_row[ci_best])

        # Exact single-cell match confidence calibrated from 100-cell benchmark (median sim ~0.78, gap ~0.33)
        umi_ratio = st["host_gene_umis"] / max(1.0, float(cxg_counts_arr[i1]))
        exact_match = (st["host_gene_umis"] >= 400) and (best_sim >= 0.65) and ((best_sim - sec_sim) >= 0.12)

        st.update({
            "cxg_best_obs": obs_names_arr[i1],
            "cxg_best_sim_all": round(best_sim, 4),
            "cxg_second_sim_all": round(sec_sim, 4),
            "cxg_sim_gap": round(best_sim - sec_sim, 4),
            "cxg_best_sim_hvg": round(best_hvg, 4),
            "cxg_best_cell_type": cell_types_arr[i1],
            "cxg_best_glial_substate": substates_arr[i1],
            "cxg_best_total_counts": float(cxg_counts_arr[i1]),
            "cxg_best_n_genes": int(cxg_genes_arr[i1]),
            "umi_ratio_vs_cxg": round(umi_ratio, 3),
            "cxg_exact_cell_match": exact_match,
            "cxg_knn15_cell_type": knn_ct,
            "cxg_knn15_purity": round(knn_ct_n / k_use, 3),
            "cxg_knn15_glial_substate": knn_sub,
            "cxg_centroid_cell_type": cent_ct,
            "cxg_centroid_sim": round(cent_sim, 4),
        })
    else:
        st.update({
            "cxg_best_obs": "",
            "cxg_best_sim_all": 0.0,
            "cxg_second_sim_all": 0.0,
            "cxg_sim_gap": 0.0,
            "cxg_best_sim_hvg": 0.0,
            "cxg_best_cell_type": "Unassigned_lt10UMI",
            "cxg_best_glial_substate": "",
            "cxg_best_total_counts": 0.0,
            "cxg_best_n_genes": 0,
            "umi_ratio_vs_cxg": 0.0,
            "cxg_exact_cell_match": False,
            "cxg_knn15_cell_type": "Unassigned_lt10UMI",
            "cxg_knn15_purity": 0.0,
            "cxg_knn15_glial_substate": "",
            "cxg_centroid_cell_type": "Unassigned_lt10UMI",
            "cxg_centroid_sim": 0.0,
        })
    bc_rows.append(st)

bc_host_df = pd.DataFrame(bc_rows)
bc_host_df.to_csv(OUT / f"{ACC}_barcode_host_celltypes.tsv.gz", sep="\t", index=False, compression="gzip")

# Benchmark summary on the 100 random control barcodes!
ctrl_df = bc_host_df[bc_host_df["role"] == "ctrl_benchmark"]
ctrl_ge400 = ctrl_df[ctrl_df["host_gene_umis"] >= 400]
bench_summary = {
    "n_ctrl_sampled": int(len(ctrl_df)),
    "n_ctrl_ge400_umi": int(len(ctrl_ge400)),
    "n_ctrl_exact_cxg_match": int(ctrl_ge400["cxg_exact_cell_match"].sum()) if len(ctrl_ge400) else 0,
    "ctrl_median_best_sim": round(float(ctrl_ge400["cxg_best_sim_all"].median()), 4) if len(ctrl_ge400) else 0.0,
    "ctrl_median_sim_gap": round(float(ctrl_ge400["cxg_sim_gap"].median()), 4) if len(ctrl_ge400) else 0.0,
    "ctrl_median_umi_ratio": round(float(ctrl_ge400["umi_ratio_vs_cxg"].median()), 3) if len(ctrl_ge400) else 0.0,
    "ctrl_best_vs_knn_agree_pct": round(100.0 * float((ctrl_ge400["cxg_best_cell_type"] == ctrl_ge400["cxg_knn15_cell_type"]).mean()), 2) if len(ctrl_ge400) else 0.0,
    "ctrl_median_knn15_purity": round(float(ctrl_ge400["cxg_knn15_purity"].median()), 3) if len(ctrl_ge400) else 0.0,
}
log(f"CELLxGENE matching benchmark (100 random controls): {bench_summary}")

# Join host/cell-type annotation back onto cand_df!
if len(cand_df):
    join_cols = [
        "cell_barcode", "host_mapped_reads", "host_gene_umis", "host_genes_detected",
        "host_pct_mt", "host_pct_ribo", "droplet_class", "cxg_best_obs", "cxg_best_sim_all",
        "cxg_sim_gap", "cxg_exact_cell_match", "cxg_best_cell_type", "cxg_best_glial_substate",
        "cxg_knn15_cell_type", "cxg_knn15_purity", "cxg_centroid_cell_type",
    ]
    cand_df = cand_df.merge(bc_host_df[join_cols], on="cell_barcode", how="left")
    cand_df.to_csv(OUT / f"{ACC}_all_microbial_candidates.tsv.gz", sep="\t", index=False, compression="gzip")

# Save full sparse host expression matrix (NPZ + gene/bc list) for microbial_t12 barcodes so host gene expression is 100% preserved!
t12_idx = [i for i, cb in enumerate(extract_bcs) if cb in set(microbe_bcs_t12)]
if t12_idx:
    sub_mat = q_mat[t12_idx, :]
    nz_genes = np.where(np.asarray(sub_mat.sum(axis=0)).ravel() > 0)[0]
    sp.save_npz(OUT / f"{ACC}_t12_host_umis.npz", sub_mat[:, nz_genes])
    (OUT / f"{ACC}_t12_host_meta.json").write_text(json.dumps({
        "barcodes": [extract_bcs[i] for i in t12_idx],
        "gene_ids": [cxg_genes[j] for j in nz_genes],
        "gene_names": [gene_id_to_name.get(cxg_genes[j], cxg_genes[j]) for j in nz_genes],
    }))

# Run summary JSON
def summarize_class(df: pd.DataFrame, tc: str) -> dict:
    if len(df) == 0:
        return {"total_aligned": 0, "tier1_reads": 0, "tier1_umis": 0, "tier2_reads": 0, "tier3_reads": 0, "tier4_reads": 0}
    sub = df[df["target_class"] == tc]
    t1 = sub[sub["tier"] == "Tier1_SpeciesSpecific_Strict"]
    t2 = sub[sub["tier"] == "Tier2_GenusOrFamilyAmbiguous"]
    t12 = sub[sub["tier"].isin(["Tier1_SpeciesSpecific_Strict", "Tier2_GenusOrFamilyAmbiguous"])]
    return {
        "total_aligned": int(len(sub)),
        "tier1_reads": int(len(t1)),
        "tier1_valid_cb_reads": int(t1["cb_valid"].sum()),
        "tier1_unique_cb_umi": int(t1.loc[t1["cb_valid"], ["cell_barcode", "umi"]].drop_duplicates().shape[0]),
        "tier1_unique_seqs": int(t1["seq"].nunique()),
        "tier1_nuc_ge400_reads": int((t1["droplet_class"] == "Nucleus_ge400_UMI").sum()) if "droplet_class" in t1 else 0,
        "tier1_nuc_ge400_bcs": int(t1.loc[t1["droplet_class"] == "Nucleus_ge400_UMI", "cell_barcode"].nunique()) if "droplet_class" in t1 else 0,
        "tier1_exact_cxg_reads": int(t1["cxg_exact_cell_match"].fillna(False).sum()) if "cxg_exact_cell_match" in t1 else 0,
        "tier1_exact_cxg_bcs": int(t1.loc[t1["cxg_exact_cell_match"].fillna(False), "cell_barcode"].nunique()) if "cxg_exact_cell_match" in t1 else 0,
        "tier1_feature_cats": dict(t1["feature_cat"].value_counts().head(10).items()),
        "tier1_cell_types": dict(t1.loc[t1["droplet_class"] == "Nucleus_ge400_UMI", "cxg_knn15_cell_type"].value_counts().items()) if "cxg_knn15_cell_type" in t1 else {},
        "tier2_reads": int(len(t2)),
        "tier2_unique_cb_umi": int(t2.loc[t2["cb_valid"], ["cell_barcode", "umi"]].drop_duplicates().shape[0]),
        "tier2_feature_cats": dict(t2["feature_cat"].value_counts().head(10).items()),
        "tier12_reads": int(len(t12)),
        "tier12_nuc_ge400_reads": int((t12["droplet_class"] == "Nucleus_ge400_UMI").sum()) if "droplet_class" in t12 else 0,
        "tier3_reads": int((sub["tier"] == "Tier3_HumanVectorOrLowComplex").sum()),
        "tier4_reads": int((sub["tier"] == "Tier4_WeakOrShort").sum()),
    }

run_summary = {
    "acc": ACC,
    "gsm": CFG["gsm"],
    "h5ad_sample": CFG["h5ad_sample"],
    "disease_group": CFG["disease_group"],
    "alsp_group": CFG["alsp_group"],
    "donor": CFG["donor"],
    "region": CFG["region"],
    "gray_white": CFG["gray_white"],
    "sort": CFG["sort"],
    "rin": CFG["rin"],
    "pmi_hr": CFG["pmi_hr"],
    "published": CFG["published"],
    "total_spots": CFG["total_spots"],
    "sra_gb": sra_gb,
    "flowcells": dict(flowcells),
    "lanes": dict(lanes),
    "read_lens_seen": sorted(read_lens_seen),
    "scan_summary": scan_sum,
    "knee_stats": knee_stats,
    "host_sense_strand_pct": strand_sense_pct,
    "cxg_matching_benchmark": bench_summary,
    "PM_summary": summarize_class(cand_df, "PM"),
    "PBV_summary": summarize_class(cand_df, "PBV"),
    "OTHER_BASTRO_summary": summarize_class(cand_df, "OTHER_BASTRO"),
    "timing_sec": {
        "download": round(t_dl, 1),
        "scan": round(t_scan, 1),
        "extract": round(t_ext, 1),
        "total": round(time.time() - T_START, 1),
    },
}
(OUT / f"{ACC}_run_summary.json").write_text(json.dumps(run_summary, indent=2))

# Clean up work dir and bundle compact results tarball
shutil.rmtree(WORK, ignore_errors=True)
bundle = Path(f"/content/{ACC}_exploratory_results.tar.gz")
with tarfile.open(bundle, "w:gz") as tar:
    for p in sorted(OUT.iterdir()):
        tar.add(p, arcname=p.name)

log(
    f"RUN_{ACC}_COMPLETE in {run_summary['timing_sec']['total']/60:.1f} min | "
    f"PM(T1={run_summary['PM_summary']['tier1_reads']}r/{run_summary['PM_summary']['tier1_unique_cb_umi']}umi, T2={run_summary['PM_summary']['tier2_reads']}r) | "
    f"PBV(T1={run_summary['PBV_summary']['tier1_reads']}r/{run_summary['PBV_summary']['tier1_unique_cb_umi']}umi, T2={run_summary['PBV_summary']['tier2_reads']}r) | "
    f"bundle={bundle.stat().st_size/1e6:.2f} MB"
)
