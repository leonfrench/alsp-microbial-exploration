#!/usr/bin/env python3
"""Run matched empty-droplet axonal mRNA & genome-wide quantification for one SRP507313 run on Colab:
1. Downloads <SRR>.lite.1 via 16-connection aria2c (AWS ODP fallback).
2. Runs 8-thread C++ `empty_match_extract` to select 10 exact spot-count-matched PM-negative empty
   droplets per PM_T1 empty droplet (excluding all PM+ barcodes and all top-N_h5ad nuclear barcodes)
   and extract 100% of biological cDNA reads + UMIs + TSO counts; immediately deletes <SRR>.sra.
3. Aligns all extracted reads to TWO human references:
   (a) GENCODE v46 mature transcriptome (protein_coding + lncRNA + Mt_rRNA + Mt_tRNA, minimap2 -ax sr -N 20)
       -> captures ALL 32 axonal mRNAs cleanly without processed-pseudogene loss!
   (b) GRCh38 primary assembly (minimap2 -ax splice --secondary=no)
       -> captures full pre-mRNA gene UMIs, exonic vs intronic reads, spliced-junction reads ('N' CIGAR),
          and chrM mitochondrial reads/UMIs!
4. Saves per-droplet metrics + 32-gene UMI counts (both transcriptome & genomic) + compact full
   gene-level pseudobulk counts (PM_T1_empty vs Neg_matched_empty) for genome-wide differential testing
   into /content/<SRR>_axonal_results.tar.gz.
"""
from __future__ import annotations

import bisect
import collections
import json
import os
import shutil
import subprocess
import sys
import tarfile
import time
from pathlib import Path

import numpy as np
import pandas as pd
import pysam

ACC = sys.argv[1].strip()
MANIFEST = json.loads(Path("/content/pm_empty_manifest.json").read_text())
CFG = [r for r in MANIFEST if r["acc"] == ACC][0]

AXONAL_GENES = [
    "NEFL", "NEFM", "NEFH", "YBX1", "GAP43", "KIF5A", "KIF1C", "RAB13", "MAPT", "TUBB3",
    "STMN1", "DPYSL2", "ACTB", "CDC42", "RAC1", "SNAP25", "SYN1", "PCLO", "RIMS2",
    "COX6A1", "COX6B1", "COX8A", "COX4I1", "NDUFA3", "NDUFA7", "NDUFB9", "NDUFB11",
    "ATP5ME", "ATP5MF", "RPL41", "TMSB10", "ATOX1",
]
AX_SET = set(AXONAL_GENES)

N_CPU = max(4, os.cpu_count() or 8)
WORK = Path(f"/content/work/{ACC}")
OUT = Path(f"/content/out_ax_{ACC}")
shutil.rmtree(WORK, ignore_errors=True)
shutil.rmtree(OUT, ignore_errors=True)
WORK.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)

WL_TXT = Path("/content/refs/10xv3_whitelist.txt")
HUMAN_DIR = Path("/content/refs/human")
TX_MMI = HUMAN_DIR / "human_tx_pc_lnc.mmi"
TX2G = json.loads((HUMAN_DIR / "tx2gene.json").read_text())
GRCH38_SP = HUMAN_DIR / "human_grch38_splice.mmi"
GENE_EXON = json.loads((HUMAN_DIR / "gencode_v46_genes_exons.json").read_text())

T0 = time.time()


def log(msg: str):
    print(f"[Axon:{ACC}:{CFG['h5ad_sample']} {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run(cmd: str, check: bool = True):
    t0 = time.time()
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    tail = []
    for line in p.stdout:
        tail.append(line)
        if len(tail) > 30:
            tail.pop(0)
        if any(k in line for k in ["[MatchExt]", "ERROR", "Error", "Download complete"]):
            print("  " + line, end="", flush=True)
    rc = p.wait()
    dt = time.time() - t0
    if check and rc != 0:
        raise RuntimeError(f"Failed (rc={rc}, {dt:.1f}s): {cmd}\n{''.join(tail)}")
    return "".join(tail), dt


# 1. Download SRA archive
sra_file = WORK / f"{ACC}.sra"
t_dl0 = time.time()
rc = subprocess.call(
    f"aria2c -x 16 -s 16 -k 10M --file-allocation=none --summary-interval=0 --allow-overwrite=true "
    f"-d {WORK} -o {ACC}.sra '{CFG['lite_url']}'",
    shell=True,
)
if rc != 0 or not sra_file.exists() or sra_file.stat().st_size < 100_000_000:
    log("Lite URL failed; falling back to AWS ODP...")
    run(
        f"aria2c -x 16 -s 16 -k 10M --file-allocation=none --summary-interval=0 --allow-overwrite=true "
        f"-d {WORK} -o {ACC}.sra '{CFG['norm_url']}'"
    )
t_dl = time.time() - t_dl0
log(f"SRA ready ({sra_file.stat().st_size/1e9:.2f} GB) in {t_dl:.1f}s")

# 2. Run 8-thread C++ matcher + extractor (10x exact spot-count-matched negative empty droplets!)
pos_file = WORK / "pos_bcs.txt"
excl_file = WORK / "excl_bcs.txt"
pos_file.write_text("\n".join(x["cb"] for x in CFG["pm_t1_empty_bcs"]) + "\n")
excl_file.write_text("\n".join(CFG["exclude_pm_bcs"]) + "\n")

pref = str(WORK / f"{ACC}_emp")
_, t_ext = run(
    f"/content/bin/empty_match_extract '{WL_TXT}' '{pos_file}' '{excl_file}' "
    f"{int(CFG['h5ad_cells'])} 10 '{sra_file}' {int(CFG['total_spots'])} {N_CPU} '{pref}'"
)
sra_file.unlink(missing_ok=True)
log(f"Deleted {ACC}.sra after extraction ({t_ext:.1f}s).")

reads_fq = WORK / f"{ACC}_all_emp_reads.fq"
run(f"cat {pref}_reads_part*.fq > '{reads_fq}' && rm -f {pref}_reads_part*.fq")
n_reads_ext = sum(1 for _ in open(reads_fq)) // 4
log(f"Extracted {n_reads_ext:,} biological reads for matched empty-droplet cohort.")

bc_tab = pd.read_csv(f"{pref}_matched_barcodes.tsv", sep="\t")
cb_role_map = dict(zip(bc_tab["cell_barcode"], bc_tab["role"]))

# 3a. Align to GENCODE v46 mature transcriptome (protein_coding + lncRNA + Mt)
tx_bam = WORK / f"{ACC}_vs_tx.bam"
if n_reads_ext > 0:
    run(f"minimap2 -ax sr -N 20 -t {N_CPU} '{TX_MMI}' '{reads_fq}' | samtools view -b -F 2052 -@ 4 -o '{tx_bam}' -")

# Group alignments by query_name (streamed in query order as output by minimap2!)
tx_reads_sense = collections.Counter()
tx_reads_anti = collections.Counter()
tx_gene_umis = collections.defaultdict(lambda: collections.defaultdict(set))  # cb -> gene_name -> set(umi)

def flush_tx_query(qn: str, hits: list):
    if not qn or not hits:
        return
    cb, umi, _ = qn.split("|", 2)
    # Keep best-scoring hits (within 2 AS points of max AS), preferring sense strand (+) on transcripts
    sense_hits = [h for h in hits if not h[1]]
    if sense_hits:
        tx_reads_sense[cb] += 1
        best_as = max(h[0] for h in sense_hits)
        top_genes = {h[2] for h in sense_hits if h[0] >= best_as - 2}
        # Prefer protein_coding if mixed with lncRNA/misc
        if len(top_genes) > 1:
            pc_genes = {h[2] for h in sense_hits if h[0] >= best_as - 2 and h[3] == "protein_coding"}
            if pc_genes:
                top_genes = pc_genes
        if len(top_genes) == 1:
            gname = next(iter(top_genes))
            tx_gene_umis[cb][gname].add(umi)
    else:
        tx_reads_anti[cb] += 1

if tx_bam.exists():
    cur_q, cur_hits = "", []
    with pysam.AlignmentFile(tx_bam, "rb") as bam:
        for aln in bam:
            if aln.is_unmapped:
                continue
            qn = aln.query_name
            if qn != cur_q:
                flush_tx_query(cur_q, cur_hits)
                cur_q, cur_hits = qn, []
            alen = aln.query_alignment_length
            nm = aln.get_tag("NM") if aln.has_tag("NM") else 0
            if alen < 30 or (alen - nm) / max(1, alen) < 0.85:
                continue
            as_sc = aln.get_tag("AS") if aln.has_tag("AS") else 0
            tx_id = bam.get_reference_name(aln.reference_id)
            info = TX2G.get(tx_id)
            if info:
                cur_hits.append((as_sc, aln.is_reverse, info[1], info[2]))
        flush_tx_query(cur_q, cur_hits)
    tx_bam.unlink(missing_ok=True)

log(
    f"Transcriptome alignment done | sense={sum(tx_reads_sense.values()):,} "
    f"({100*sum(tx_reads_sense.values())/max(1,sum(tx_reads_sense.values())+sum(tx_reads_anti.values())):.1f}%)"
)

# 3b. Align to GRCh38 primary assembly (-ax splice --secondary=no) for pre-mRNA, exon/intron, spliced-junction, and chrM
gen_bam = WORK / f"{ACC}_vs_grch38.bam"
if n_reads_ext > 0:
    run(f"minimap2 -ax splice -t {N_CPU} --secondary=no '{GRCH38_SP}' '{reads_fq}' | samtools view -b -F 2308 -@ 4 -o '{gen_bam}' -")
reads_fq.unlink(missing_ok=True)

genes_by_chr = GENE_EXON["genes"]
exons_by_cs = GENE_EXON["exons"]
gene_exons_map = GENE_EXON.get("gene_exons", {})
chr_starts, chr_max_ends = {}, {}
exon_starts = {k: [iv[0] for iv in v] for k, v in exons_by_cs.items()}
gene_exon_starts = {g: [iv[0] for iv in v] for g, v in gene_exons_map.items()}
for chrom, glst in genes_by_chr.items():
    chr_starts[chrom] = [g[0] for g in glst]
    me, cm = [], 0
    for g in glst:
        cm = max(cm, g[1])
        me.append(cm)
    chr_max_ends[chrom] = me

def overlap_bp(blocks: list[tuple[int, int]], ivs: list[list[int]], starts: list[int]) -> int:
    """Compute exact 1-based closed overlap bp between pysam 0-based half-open blocks and sorted merged intervals."""
    if not ivs or not blocks:
        return 0
    tot = 0
    n_iv = len(ivs)
    for b0, b1 in blocks:
        s1, e1 = b0 + 1, b1
        idx = bisect.bisect_right(starts, s1) - 1
        if idx < 0:
            idx = 0
        while idx < n_iv and ivs[idx][0] <= e1:
            if ivs[idx][1] >= s1:
                tot += min(e1, ivs[idx][1]) - max(s1, ivs[idx][0]) + 1
            idx += 1
    return tot

def is_exonic_blocks(chrom: str, strand: str, blocks: list[tuple[int, int]]) -> bool:
    key = f"{chrom}|{strand}"
    ivs = exons_by_cs.get(key)
    if not ivs or not blocks:
        return False
    aln_bp = sum(e - s for s, e in blocks)
    ex_bp = overlap_bp(blocks, ivs, exon_starts[key])
    return ex_bp * 2 >= max(1, aln_bp)

def assign_gene_blocks(chrom: str, blocks: list[tuple[int, int]], rstr: str):
    glst = genes_by_chr.get(chrom)
    if not glst or not blocks:
        return None, None
    # Sample midpoint of the longest aligned block (guaranteed inside an aligned exon/base, never inside an intron!)
    best_b = max(blocks, key=lambda b: b[1] - b[0])
    pos1 = (best_b[0] + best_b[1]) // 2 + 1
    starts = chr_starts[chrom]
    max_ends = chr_max_ends[chrom]
    idx = bisect.bisect_right(starts, pos1) - 1
    same_h, opp_h = [], []
    j = idx
    while j >= 0 and max_ends[j] >= pos1:
        st, en, gstr, gid, gname, gtype = glst[j]
        if st <= pos1 <= en:
            prio = 0 if gtype == "protein_coding" else (1 if gtype == "lncRNA" else 2)
            # Prefer a gene whose EXONS overlap the aligned blocks over one that only overlaps via an intron!
            gkey = f"{chrom}|{gname}"
            g_ex = gene_exons_map.get(gkey)
            g_ex_bp = overlap_bp(blocks, g_ex, gene_exon_starts[gkey]) if g_ex else 0
            rec = (0 if g_ex_bp > 0 else 1, -g_ex_bp, prio, en - st, gname, gtype)
            if gstr == rstr:
                same_h.append(rec)
            else:
                opp_h.append(rec)
        j -= 1
    if same_h:
        same_h.sort()
        return same_h[0][4], True
    if opp_h:
        opp_h.sort()
        return opp_h[0][4], False
    return None, None

gen_mapped = collections.Counter()
gen_spliced = collections.Counter()
gen_exonic = collections.Counter()
gen_intronic = collections.Counter()
gen_intergenic = collections.Counter()
gen_chrm_reads = collections.Counter()
gen_gene_umis = collections.defaultdict(lambda: collections.defaultdict(set))
gen_chrm_umis = collections.defaultdict(set)

if gen_bam.exists():
    with pysam.AlignmentFile(gen_bam, "rb") as bam:
        for aln in bam:
            if aln.is_unmapped or aln.is_secondary or aln.is_supplementary:
                continue
            cb, umi, _ = aln.query_name.split("|", 2)
            chrom = bam.get_reference_name(aln.reference_id)
            blocks = aln.get_blocks()
            if not blocks:
                continue
            gen_mapped[cb] += 1
            if "N" in (aln.cigarstring or ""):
                gen_spliced[cb] += 1
            if chrom == "chrM":
                gen_chrm_reads[cb] += 1
                gen_chrm_umis[cb].add(umi)
            rstr = "-" if aln.is_reverse else "+"
            gname, is_same = assign_gene_blocks(chrom, blocks, rstr)
            if gname is not None and is_same:
                gen_gene_umis[cb][gname].add(umi)
                if is_exonic_blocks(chrom, rstr, blocks):
                    gen_exonic[cb] += 1
                else:
                    gen_intronic[cb] += 1
            else:
                gen_intergenic[cb] += 1
    gen_bam.unlink(missing_ok=True)

# 4. Build per-droplet table (metrics + all 32 axonal genes from BOTH transcriptome and genomic pre-mRNA)
#    AND build genome-wide per-gene summary across PM_T1_empty vs Neg_matched_empty!
droplet_rows = []
gw_tx_pos_umis = collections.Counter()
gw_tx_neg_umis = collections.Counter()
gw_tx_pos_bcs = collections.Counter()
gw_tx_neg_bcs = collections.Counter()
gw_gen_pos_umis = collections.Counter()
gw_gen_neg_umis = collections.Counter()
gw_gen_pos_bcs = collections.Counter()
gw_gen_neg_bcs = collections.Counter()

for _, r in bc_tab.iterrows():
    cb = r["cell_barcode"]
    role = r["role"]
    is_pos = role == "PM_T1_empty"
    tmap = tx_gene_umis.get(cb, {})
    gmap = gen_gene_umis.get(cb, {})

    tx_tot_u = sum(len(u) for u in tmap.values())
    tx_mt_u = sum(len(u) for g, u in tmap.items() if g.startswith("MT-"))
    tx_ribo_u = sum(len(u) for g, u in tmap.items() if g.startswith(("RPS", "RPL")))
    gen_tot_u = sum(len(u) for u in gmap.values())
    gen_mt_u = sum(len(u) for g, u in gmap.items() if g.startswith("MT-"))
    gen_ribo_u = sum(len(u) for g, u in gmap.items() if g.startswith(("RPS", "RPL")))

    for g, uset in tmap.items():
        u = len(uset)
        if is_pos:
            gw_tx_pos_umis[g] += u
            gw_tx_pos_bcs[g] += 1
        else:
            gw_tx_neg_umis[g] += u
            gw_tx_neg_bcs[g] += 1
    for g, uset in gmap.items():
        u = len(uset)
        if is_pos:
            gw_gen_pos_umis[g] += u
            gw_gen_pos_bcs[g] += 1
        else:
            gw_gen_neg_umis[g] += u
            gw_gen_neg_bcs[g] += 1

    tx_ax_counts = {g: len(tmap.get(g, ())) for g in AXONAL_GENES}
    gen_ax_counts = {g: len(gmap.get(g, ())) for g in AXONAL_GENES}

    row = {
        "sra_accession": ACC,
        "h5ad_sample": CFG["h5ad_sample"],
        "disease_group": CFG["disease_group"],
        "alsp_group": CFG["alsp_group"],
        "stratum_id": int(r["stratum_id"]),
        "role": role,
        "cell_barcode": cb,
        "bc_total_spots": int(r["bc_total_spots"]),
        "bc_rank": int(r["bc_rank"]),
        "tso_reads": int(r["tso_reads"]),
        "tso_frac": round(int(r["tso_reads"]) / max(1, int(r["bc_total_spots"])), 4),
        "tx_sense_reads": tx_reads_sense.get(cb, 0),
        "tx_anti_reads": tx_reads_anti.get(cb, 0),
        "tx_tot_umis": tx_tot_u,
        "tx_n_genes": len(tmap),
        "tx_mt_umis": tx_mt_u,
        "tx_ribo_umis": tx_ribo_u,
        "tx_ax32_umis": sum(tx_ax_counts.values()),
        "tx_ax32_ngenes": sum(1 for v in tx_ax_counts.values() if v > 0),
        "gen_mapped_reads": gen_mapped.get(cb, 0),
        "gen_spliced_reads": gen_spliced.get(cb, 0),
        "gen_exonic_reads": gen_exonic.get(cb, 0),
        "gen_intronic_reads": gen_intronic.get(cb, 0),
        "gen_intergenic_reads": gen_intergenic.get(cb, 0),
        "gen_chrm_reads": gen_chrm_reads.get(cb, 0),
        "gen_chrm_umis": len(gen_chrm_umis.get(cb, ())),
        "gen_tot_umis": gen_tot_u,
        "gen_n_genes": len(gmap),
        "gen_mt_umis": gen_mt_u,
        "gen_ribo_umis": gen_ribo_u,
        "gen_ax32_umis": sum(gen_ax_counts.values()),
        "gen_ax32_ngenes": sum(1 for v in gen_ax_counts.values() if v > 0),
        **{f"tx_{g}": tx_ax_counts[g] for g in AXONAL_GENES},
        **{f"gen_{g}": gen_ax_counts[g] for g in AXONAL_GENES},
    }
    droplet_rows.append(row)

ddf = pd.DataFrame(droplet_rows)
ddf.to_csv(OUT / f"{ACC}_matched_empty_droplets.tsv.gz", sep="\t", index=False, compression="gzip")

# Save genome-wide per-gene counts for this run
all_tx_g = sorted(set(gw_tx_pos_umis.keys()) | set(gw_tx_neg_umis.keys()))
gw_tx_df = pd.DataFrame([
    {
        "sra_accession": ACC, "alsp_group": CFG["alsp_group"], "gene": g,
        "pos_umis": gw_tx_pos_umis[g], "neg_umis": gw_tx_neg_umis[g],
        "pos_bcs": gw_tx_pos_bcs[g], "neg_bcs": gw_tx_neg_bcs[g],
    }
    for g in all_tx_g
])
gw_tx_df.to_csv(OUT / f"{ACC}_gw_tx_gene_counts.tsv.gz", sep="\t", index=False, compression="gzip")

all_gen_g = sorted(set(gw_gen_pos_umis.keys()) | set(gw_gen_neg_umis.keys()))
gw_gen_df = pd.DataFrame([
    {
        "sra_accession": ACC, "alsp_group": CFG["alsp_group"], "gene": g,
        "pos_umis": gw_gen_pos_umis[g], "neg_umis": gw_gen_neg_umis[g],
        "pos_bcs": gw_gen_pos_bcs[g], "neg_bcs": gw_gen_neg_bcs[g],
    }
    for g in all_gen_g
])
gw_gen_df.to_csv(OUT / f"{ACC}_gw_gen_gene_counts.tsv.gz", sep="\t", index=False, compression="gzip")

pos_sub = ddf[ddf["role"] == "PM_T1_empty"]
neg_sub = ddf[ddf["role"] == "Neg_matched_empty"]
summary = {
    "acc": ACC,
    "h5ad_sample": CFG["h5ad_sample"],
    "alsp_group": CFG["alsp_group"],
    "n_pos": int(len(pos_sub)),
    "n_neg": int(len(neg_sub)),
    "pos_med_spots": float(pos_sub["bc_total_spots"].median()),
    "neg_med_spots": float(neg_sub["bc_total_spots"].median()),
    "pos_tx_ax32_pct_bcs": round(100.0 * float((pos_sub["tx_ax32_umis"] > 0).mean()), 2),
    "neg_tx_ax32_pct_bcs": round(100.0 * float((neg_sub["tx_ax32_umis"] > 0).mean()), 2),
    "pos_tx_ax32_cp10k": round(10000.0 * float(pos_sub["tx_ax32_umis"].sum()) / max(1, float(pos_sub["tx_tot_umis"].sum())), 2),
    "neg_tx_ax32_cp10k": round(10000.0 * float(neg_sub["tx_ax32_umis"].sum()) / max(1, float(neg_sub["tx_tot_umis"].sum())), 2),
    "pos_gen_ax32_pct_bcs": round(100.0 * float((pos_sub["gen_ax32_umis"] > 0).mean()), 2),
    "neg_gen_ax32_pct_bcs": round(100.0 * float((neg_sub["gen_ax32_umis"] > 0).mean()), 2),
    "pos_gen_ax32_cp10k": round(10000.0 * float(pos_sub["gen_ax32_umis"].sum()) / max(1, float(pos_sub["gen_tot_umis"].sum())), 2),
    "neg_gen_ax32_cp10k": round(10000.0 * float(neg_sub["gen_ax32_umis"].sum()) / max(1, float(neg_sub["gen_tot_umis"].sum())), 2),
    "pos_spliced_pct": round(100.0 * float(pos_sub["gen_spliced_reads"].sum()) / max(1, float(pos_sub["gen_mapped_reads"].sum())), 2),
    "neg_spliced_pct": round(100.0 * float(neg_sub["gen_spliced_reads"].sum()) / max(1, float(neg_sub["gen_mapped_reads"].sum())), 2),
    "pos_exonic_pct": round(100.0 * float(pos_sub["gen_exonic_reads"].sum()) / max(1, float(pos_sub["gen_exonic_reads"].sum() + pos_sub["gen_intronic_reads"].sum())), 2),
    "neg_exonic_pct": round(100.0 * float(neg_sub["gen_exonic_reads"].sum()) / max(1, float(neg_sub["gen_exonic_reads"].sum() + neg_sub["gen_intronic_reads"].sum())), 2),
    "pos_mt_pct": round(100.0 * float(pos_sub["gen_mt_umis"].sum()) / max(1, float(pos_sub["gen_tot_umis"].sum())), 2),
    "neg_mt_pct": round(100.0 * float(neg_sub["gen_mt_umis"].sum()) / max(1, float(neg_sub["gen_tot_umis"].sum())), 2),
    "elapsed_sec": round(time.time() - T0, 1),
}
(OUT / f"{ACC}_axonal_summary.json").write_text(json.dumps(summary, indent=2))

shutil.rmtree(WORK, ignore_errors=True)
bundle = Path(f"/content/{ACC}_axonal_results.tar.gz")
with tarfile.open(bundle, "w:gz") as tar:
    for p in sorted(OUT.iterdir()):
        tar.add(p, arcname=p.name)

log(
    f"AXON_{ACC}_COMPLETE in {summary['elapsed_sec']/60:.1f} min | "
    f"tx_ax32: pos={summary['pos_tx_ax32_pct_bcs']}% ({summary['pos_tx_ax32_cp10k']} CP10K) vs neg={summary['neg_tx_ax32_pct_bcs']}% ({summary['neg_tx_ax32_cp10k']} CP10K) | "
    f"spliced: pos={summary['pos_spliced_pct']}% vs neg={summary['neg_spliced_pct']}% | "
    f"MT: pos={summary['pos_mt_pct']}% vs neg={summary['neg_mt_pct']}%"
)
