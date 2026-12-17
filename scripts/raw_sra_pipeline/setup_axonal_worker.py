#!/usr/bin/env python3
"""Setup script for matched empty-droplet axonal mRNA test on a fresh High-RAM Colab VM (~3.5 min):
1. Installs aria2, pigz, samtools, minimap2, sra-toolkit, build-essential, and Python libs.
2. Downloads 10x 3' v3.1 whitelist (3M-february-2018.txt.gz).
3. Builds TWO GENCODE v46 human references:
   - Mature transcriptome index (protein_coding + lncRNA + Mt_rRNA + Mt_tRNA; eliminates processed_pseudogene
     stealing for short axonal/OxPhos/ribosomal mRNAs like RPL41, TMSB10, ACTB, COX*, NDUF*, ATP5*, YBX1, TUBB3)
     plus tx2gene.json (verifying all 32 requested axonal genes).
   - GRCh38 primary assembly spliced index (minimap2 -x splice) + GENCODE v46 gene & exon interval JSON
     (separating exonic, spliced-junction, intronic, intergenic, and chrM mitochondrial reads).
4. Compiles 8-thread C++17 `empty_match_extract` that counts all 10x whitelist barcodes in Pass 1,
   selects 10x exact spot-count-matched PM-negative empty droplets per PM_T1 empty droplet (excluding all
   PM+ barcodes and all top-N_h5ad nuclear barcodes), and extracts 100% of biological cDNA reads + UMIs
   + per-barcode TSO read counts in Pass 2.
"""
from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
import time
from pathlib import Path

for d in ["/content/bin", "/content/refs/human", "/content/work"]:
    os.makedirs(d, exist_ok=True)
os.environ["PATH"] = "/content/bin:" + os.environ["PATH"]

N_CPU = max(4, os.cpu_count() or 8)
T0 = time.time()

AXONAL_GENES = [
    "NEFL", "NEFM", "NEFH", "YBX1", "GAP43", "KIF5A", "KIF1C", "RAB13", "MAPT", "TUBB3",
    "STMN1", "DPYSL2", "ACTB", "CDC42", "RAC1", "SNAP25", "SYN1", "PCLO", "RIMS2",
    "COX6A1", "COX6B1", "COX8A", "COX4I1", "NDUFA3", "NDUFA7", "NDUFB9", "NDUFB11",
    "ATP5ME", "ATP5MF", "RPL41", "TMSB10", "ATOX1",
]


def log(msg: str):
    print(f"[AxonSetup {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run(cmd: str, check: bool = True):
    log(f"RUN: {cmd[:180]}")
    t0 = time.time()
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    tail = []
    for line in p.stdout:
        tail.append(line)
        if len(tail) > 30:
            tail.pop(0)
        if any(k in line for k in ["ERROR", "Error", "M::main", "Download complete"]):
            print("  " + line, end="", flush=True)
    rc = p.wait()
    dt = time.time() - t0
    if check and rc != 0:
        raise RuntimeError(f"Failed (rc={rc}, {dt:.1f}s): {cmd}\n{''.join(tail)}")
    log(f"DONE ({dt:.1f}s)")
    return "".join(tail), dt


def is_valid_gzip(p: Path) -> bool:
    return p.exists() and p.stat().st_size > 32 and p.read_bytes()[:2] == b"\x1f\x8b"


# 1. Install CLI tools & Python libs
if not shutil.which("minimap2") or not shutil.which("vdb-dump") or not shutil.which("aria2c") or not shutil.which("samtools"):
    run(
        "DEBIAN_FRONTEND=noninteractive apt-get update -qq && "
        "DEBIAN_FRONTEND=noninteractive apt-get install -y -qq "
        "aria2 pigz samtools minimap2 sra-toolkit build-essential"
    )
try:
    import numpy, pandas, pysam, scipy  # noqa: F401
except ImportError:
    run("pip install -q numpy pandas scipy pysam")

# 2. 10x 3' v3.1 whitelist
wl_txt = Path("/content/refs/10xv3_whitelist.txt")
if not wl_txt.exists() or wl_txt.stat().st_size < 50_000_000:
    wl_gz = Path("/content/3M-february-2018.txt.gz")
    if not is_valid_gzip(wl_gz):
        run("curl -fsSL 'https://github.com/f0t1h/3M-february-2018/raw/master/3M-february-2018.txt.gz' -o /content/3M-february-2018.txt.gz")
    run(f"pigz -dc {wl_gz} > {wl_txt}")
    wl_gz.unlink(missing_ok=True)

HUMAN_DIR = Path("/content/refs/human")

# 3. Download & parse GENCODE v46 GTF first so we identify and exclude readthrough transcripts/genes
#    (e.g., ATP5MF-PTCD1, MC1R readthroughs) that otherwise collide with canonical axonal genes!
gene_exon_json = HUMAN_DIR / "gencode_v46_genes_exons.json"
rt_ids_json = HUMAN_DIR / "gencode_v46_readthrough_ids.json"
keep_biotypes = {"protein_coding", "lncRNA", "Mt_rRNA", "Mt_tRNA", "rRNA", "misc_RNA", "snRNA", "snoRNA"}
if not gene_exon_json.exists() or not rt_ids_json.exists():
    gtf_gz = HUMAN_DIR / "gencode.v46.annotation.gtf.gz"
    if not is_valid_gzip(gtf_gz):
        run(
            "aria2c -x 16 -s 16 -k 5M --file-allocation=none --summary-interval=0 --allow-overwrite=true "
            f"-d {HUMAN_DIR} -o {gtf_gz.name} "
            "'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.annotation.gtf.gz'"
        )
    log("Parsing GENCODE v46 GTF (excluding readthrough genes/transcripts)...")
    genes_by_chr = {}
    raw_exons_by_chr = {}
    per_gene_exons = {}
    rt_tx_ids = set()
    rt_gene_ids = set()
    with gzip.open(gtf_gz, "rt", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) < 9:
                continue
            ftype = p[2]
            if ftype not in ("gene", "transcript", "exon"):
                continue
            chrom, st, en, strand, attr = p[0], int(p[3]), int(p[4]), p[6], p[8]
            is_rt = ('"readthrough_gene"' in attr) or ('"readthrough_transcript"' in attr)
            gid, tid, gname, gtype = "", "", "", ""
            for field in attr.split(";"):
                field = field.strip()
                if field.startswith('gene_id "'):
                    gid = field[9:].split('"')[0].split(".")[0]
                elif field.startswith('transcript_id "'):
                    tid = field[15:].split('"')[0]
                elif field.startswith('gene_name "'):
                    gname = field[11:].split('"')[0]
                elif field.startswith('gene_type "'):
                    gtype = field[11:].split('"')[0]
            if not gid:
                continue
            if is_rt or gid in rt_gene_ids or (tid and tid in rt_tx_ids):
                if ftype == "gene":
                    rt_gene_ids.add(gid)
                elif ftype == "transcript" and tid:
                    rt_tx_ids.add(tid)
                continue
            if ftype == "gene":
                genes_by_chr.setdefault(chrom, []).append([st, en, strand, gid, gname, gtype])
            elif ftype == "exon":
                if gtype in keep_biotypes or gname in AXONAL_GENES:
                    raw_exons_by_chr.setdefault((chrom, strand), []).append((st, en))
                    per_gene_exons.setdefault(f"{chrom}|{gname}", []).append((st, en))
    for c in genes_by_chr:
        genes_by_chr[c].sort(key=lambda x: (x[0], x[1]))
    # Merge overlapping exon intervals per (chrom, strand) for fast O(log N) exonic vs intronic classification
    exons_merged = {}
    for (c, strd), ivs in raw_exons_by_chr.items():
        ivs.sort()
        merged = []
        for s, e in ivs:
            if not merged or s > merged[-1][1] + 1:
                merged.append([s, e])
            elif e > merged[-1][1]:
                merged[-1][1] = e
        exons_merged[f"{c}|{strd}"] = merged
    # Also store merged exons for each gene (for exon-aware disambiguation of overlapping same-strand genes)
    gene_exons_merged = {}
    for gname, ivs in per_gene_exons.items():
        ivs.sort()
        merged = []
        for s, e in ivs:
            if not merged or s > merged[-1][1] + 1:
                merged.append([s, e])
            elif e > merged[-1][1]:
                merged[-1][1] = e
        gene_exons_merged[gname] = merged
    gene_exon_json.write_text(json.dumps({"genes": genes_by_chr, "exons": exons_merged, "gene_exons": gene_exons_merged}))
    rt_ids_json.write_text(json.dumps({"rt_tx": sorted(rt_tx_ids), "rt_gene": sorted(rt_gene_ids)}))
    gtf_gz.unlink(missing_ok=True)
    log(
        f"Saved {sum(len(v) for v in genes_by_chr.values()):,} non-readthrough genes, "
        f"{sum(len(v) for v in exons_merged.values()):,} merged exon blocks "
        f"(excluded {len(rt_gene_ids):,} readthrough genes / {len(rt_tx_ids):,} readthrough transcripts)."
    )

# 4. GENCODE v46 filtered mature transcriptome (protein_coding + lncRNA + Mt + non-readthrough)
tx_mmi = HUMAN_DIR / "human_tx_pc_lnc.mmi"
tx2g_json = HUMAN_DIR / "tx2gene.json"
if not tx_mmi.exists() or not tx2g_json.exists():
    rt_data = json.loads(rt_ids_json.read_text())
    rt_tx_set = set(rt_data["rt_tx"])
    rt_gene_set = set(rt_data["rt_gene"])
    tx_gz = HUMAN_DIR / "gencode.v46.transcripts.fa.gz"
    if not is_valid_gzip(tx_gz):
        run(
            "aria2c -x 16 -s 16 -k 5M --file-allocation=none --summary-interval=0 --allow-overwrite=true "
            f"-d {HUMAN_DIR} -o {tx_gz.name} "
            "'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.transcripts.fa.gz'"
        )
    tx_filt = HUMAN_DIR / "gencode_v46_pc_lnc.fa"
    tx2g = {}
    ax_found = set()
    kept_tx, skipped_tx, skipped_rt = 0, 0, 0
    with gzip.open(tx_gz, "rt", errors="replace") as fin, open(tx_filt, "w") as fout:
        write_cur = False
        for line in fin:
            if line.startswith(">"):
                p = line[1:].strip().split("|")
                tx_id = p[0]
                gid = p[1].split(".")[0] if len(p) > 1 else ""
                gname = p[5] if len(p) > 5 else ""
                biotype = p[7] if len(p) > 7 else ""
                if (tx_id in rt_tx_set or gid in rt_gene_set) and gname not in AXONAL_GENES:
                    write_cur = False
                    skipped_rt += 1
                elif biotype in keep_biotypes or gname in AXONAL_GENES:
                    write_cur = True
                    kept_tx += 1
                    tx2g[tx_id] = [gid, gname, biotype]
                    if gname in AXONAL_GENES:
                        ax_found.add(gname)
                    fout.write(f">{tx_id}\n")
                else:
                    write_cur = False
                    skipped_tx += 1
            elif write_cur:
                fout.write(line)
    tx2g_json.write_text(json.dumps(tx2g))
    log(
        f"Filtered transcriptome: kept {kept_tx:,} transcripts "
        f"(skipped {skipped_tx:,} pseudogenes/other, {skipped_rt:,} readthroughs); "
        f"axonal genes found={len(ax_found)}/32 (missing={sorted(set(AXONAL_GENES)-ax_found)})"
    )
    run(f"minimap2 -x sr -k 15 -w 5 -t {N_CPU} -d {tx_mmi} {tx_filt}")
    tx_filt.unlink(missing_ok=True)
    tx_gz.unlink(missing_ok=True)

# 5. GRCh38 primary assembly spliced index
grch38_sp_mmi = HUMAN_DIR / "human_grch38_splice.mmi"
if not grch38_sp_mmi.exists():
    grch38_gz = HUMAN_DIR / "GRCh38.primary_assembly.genome.fa.gz"
    if not is_valid_gzip(grch38_gz):
        run(
            "aria2c -x 16 -s 16 -k 10M --file-allocation=none --summary-interval=0 --allow-overwrite=true "
            f"-d {HUMAN_DIR} -o {grch38_gz.name} "
            "'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/GRCh38.primary_assembly.genome.fa.gz'"
        )
    run(f"minimap2 -x splice -k 14 -w 5 -t {N_CPU} -d {grch38_sp_mmi} {grch38_gz}")
    grch38_gz.unlink(missing_ok=True)

# 5. Compile 8-thread C++17 empty-droplet matcher + extractor
MATCH_EXT_CPP = r'''
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <fstream>
#include <iostream>
#include <thread>
#include <atomic>
#include <algorithm>
#include <random>
#include <chrono>

static inline int base_val(unsigned char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static uint64_t* wl_bits = nullptr;
static inline void wl_set(uint32_t k) { wl_bits[k >> 6] |= (1ULL << (k & 63)); }
static inline bool wl_get(uint32_t k) { return (wl_bits[k >> 6] >> (k & 63)) & 1ULL; }

static inline std::string decode_16(uint32_t k) {
    static const char B[4] = {'A','C','G','T'};
    std::string s(16, 'A');
    for (int i = 15; i >= 0; --i) { s[i] = B[k & 3U]; k >>= 2; }
    return s;
}

static inline bool encode_16(const std::string& s, uint32_t& out) {
    if (s.size() < 16) return false;
    uint32_t code = 0;
    for (int i = 0; i < 16; ++i) {
        int b = base_val((unsigned char)s[i]);
        if (b < 0) return false;
        code = (code << 2) | (uint32_t)b;
    }
    out = code;
    return true;
}

static inline int decode_cb(const char* s, uint32_t& out_code) {
    uint32_t code = 0;
    int n_pos = -1, n_cnt = 0;
    for (int i = 0; i < 16; ++i) {
        int b = base_val((unsigned char)s[i]);
        if (b < 0) { n_cnt++; n_pos = i; code <<= 2; }
        else { code = (code << 2) | (uint32_t)b; }
    }
    if (n_cnt > 1) return 9;
    if (n_cnt == 0) {
        if (wl_get(code)) { out_code = code; return 0; }
        int hits = 0; uint32_t matched = 0;
        for (int i = 0; i < 16; ++i) {
            int shift = (15 - i) * 2;
            uint32_t orig = (code >> shift) & 3U;
            uint32_t cleared = code & ~(3U << shift);
            for (uint32_t alt = 0; alt < 4; ++alt) {
                if (alt == orig) continue;
                uint32_t cand = cleared | (alt << shift);
                if (wl_get(cand)) { hits++; matched = cand; if (hits > 1) return 2; }
            }
        }
        if (hits == 1) { out_code = matched; return 1; }
        return 9;
    } else {
        int shift = (15 - n_pos) * 2;
        uint32_t cleared = code & ~(3U << shift);
        int hits = 0; uint32_t matched = 0;
        for (uint32_t alt = 0; alt < 4; ++alt) {
            uint32_t cand = cleared | (alt << shift);
            if (wl_get(cand)) { hits++; matched = cand; if (hits > 1) return 2; }
        }
        if (hits == 1) { out_code = matched; return 1; }
        return 9;
    }
}

int main(int argc, char** argv) {
    if (argc < 10) {
        std::cerr << "Usage: empty_match_extract <wl.txt> <pos_bcs.txt> <excl_bcs.txt> <n_h5ad> <k_match> <sra_file> <total_spots> <n_threads> <out_prefix>\n";
        return 1;
    }
    std::string wl_file = argv[1];
    std::string pos_file = argv[2];
    std::string excl_file = argv[3];
    size_t n_h5ad = std::stoull(argv[4]);
    int k_match = std::stoi(argv[5]);
    std::string sra_file = argv[6];
    long long total_spots = std::stoll(argv[7]);
    int n_threads = std::stoi(argv[8]);
    std::string out_pref = argv[9];

    auto t0 = std::chrono::steady_clock::now();
    wl_bits = (uint64_t*)calloc(1ULL << 26, sizeof(uint64_t));
    {
        std::ifstream f(wl_file);
        std::string line; uint32_t c;
        while (std::getline(f, line)) if (encode_16(line, c)) wl_set(c);
    }

    std::vector<uint32_t> pos_bcs;
    std::unordered_set<uint32_t> pos_set, excl_set;
    {
        std::ifstream f(pos_file);
        std::string line; uint32_t c;
        while (std::getline(f, line)) if (encode_16(line, c)) { pos_bcs.push_back(c); pos_set.insert(c); excl_set.insert(c); }
    }
    {
        std::ifstream f(excl_file);
        std::string line; uint32_t c;
        while (std::getline(f, line)) if (encode_16(line, c)) excl_set.insert(c);
    }

    // Pass 1: count spots per valid 10x barcode across 100% of spots
    std::vector<std::unordered_map<uint32_t, uint32_t>> thr_counts(n_threads);
    std::vector<std::thread> threads;
    long long chunk = (total_spots + n_threads - 1) / n_threads;
    for (int tid = 0; tid < n_threads; ++tid) {
        long long st = tid * chunk + 1;
        long long en = std::min(total_spots, (tid + 1) * chunk);
        if (st > en) continue;
        threads.emplace_back([&, tid, st, en]() {
            std::string cmd = "vdb-dump -R " + std::to_string(st) + "-" + std::to_string(en) + " -C READ -f tab '" + sra_file + "'";
            FILE* fp = popen(cmd.c_str(), "r");
            if (!fp) std::exit(3);
            auto& m = thr_counts[tid];
            m.reserve(1 << 19);
            char buf[4096];
            while (fgets(buf, sizeof(buf), fp)) {
                size_t len = strlen(buf);
                while (len > 0 && (buf[len - 1] == '\n' || buf[len - 1] == '\r')) buf[--len] = '\0';
                if (len < 138) continue;
                uint32_t code = 0;
                if (decode_cb(buf + 20, code) <= 1) m[code]++;
            }
            if (pclose(fp) != 0) std::exit(4);
        });
    }
    for (auto& th : threads) th.join();
    threads.clear();

    std::unordered_map<uint32_t, uint32_t> merged;
    merged.reserve(1 << 21);
    for (auto& m : thr_counts) { for (auto& kv : m) merged[kv.first] += kv.second; m.clear(); }

    std::vector<std::pair<uint32_t, uint32_t>> ranked(merged.begin(), merged.end());
    std::sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b){ return a.second > b.second; });
    std::unordered_map<uint32_t, size_t> rank_map;
    rank_map.reserve(ranked.size());
    for (size_t i = 0; i < ranked.size(); ++i) rank_map[ranked[i].first] = i + 1;

    // Build pool of eligible PM-negative empty/non-nuclear barcodes (rank > n_h5ad and not in excl_set)
    std::vector<std::pair<uint32_t, uint32_t>> pool; // (spots, cb_code)
    pool.reserve(ranked.size());
    for (size_t i = n_h5ad; i < ranked.size(); ++i) {
        if (!excl_set.count(ranked[i].first)) pool.emplace_back(ranked[i].second, ranked[i].first);
    }
    // Sort pool by (spots asc, random tie-break) so we can binary-search closest spot counts!
    std::mt19937 rng(20261201);
    std::shuffle(pool.begin(), pool.end(), rng);
    std::stable_sort(pool.begin(), pool.end(), [](const auto& a, const auto& b){ return a.first < b.first; });

    // Match each PM_T1 empty barcode to k_match unique closest-spot negative barcodes (without replacement!)
    std::unordered_set<uint32_t> used_neg;
    std::unordered_set<uint32_t> target_set;
    struct SelectedBC { int stratum; std::string role; uint32_t code; uint32_t spots; size_t rank; };
    std::vector<SelectedBC> selected;

    for (size_t idx = 0; idx < pos_bcs.size(); ++idx) {
        uint32_t pc = pos_bcs[idx];
        uint32_t ps = merged.count(pc) ? merged[pc] : 0;
        size_t pr = rank_map.count(pc) ? rank_map[pc] : 0;
        int sid = (int)idx + 1;
        selected.push_back({sid, "PM_T1_empty", pc, ps, pr});
        target_set.insert(pc);

        // Find position in sorted pool nearest to ps
        auto it = std::lower_bound(pool.begin(), pool.end(), std::make_pair(ps, 0U));
        long long center = (long long)(it - pool.begin());
        long long L = center - 1, R = center;
        int picked = 0;
        while (picked < k_match && (L >= 0 || R < (long long)pool.size())) {
            bool take_L = false;
            if (L < 0) take_L = false;
            else if (R >= (long long)pool.size()) take_L = true;
            else {
                long long dL = std::llabs((long long)pool[L].first - (long long)ps);
                long long dR = std::llabs((long long)pool[R].first - (long long)ps);
                take_L = (dL <= dR);
            }
            long long pick_i = take_L ? L-- : R++;
            uint32_t nc = pool[pick_i].second;
            if (used_neg.count(nc)) continue;
            used_neg.insert(nc);
            target_set.insert(nc);
            selected.push_back({sid, "Neg_matched_empty", nc, pool[pick_i].first, rank_map[nc]});
            picked++;
        }
    }
    double t1 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[MatchExt] Pass 1 done in " << t1 << "s | pos=" << pos_bcs.size()
              << " | matched_neg=" << used_neg.size() << " | total_target_bcs=" << target_set.size() << "\n";

    // Pass 2: extract 100% of biological reads + count per-barcode TSO reads for target_set
    std::vector<std::unordered_map<uint32_t, uint32_t>> thr_tso(n_threads);
    std::atomic<long long> extracted{0};
    for (int tid = 0; tid < n_threads; ++tid) {
        long long st = tid * chunk + 1;
        long long en = std::min(total_spots, (tid + 1) * chunk);
        if (st > en) continue;
        threads.emplace_back([&, tid, st, en]() {
            std::string cmd = "vdb-dump -R " + std::to_string(st) + "-" + std::to_string(en) + " -C READ -f tab '" + sra_file + "'";
            FILE* fp = popen(cmd.c_str(), "r");
            if (!fp) std::exit(3);
            std::ofstream f_out(out_pref + "_reads_part" + std::to_string(tid) + ".fq");
            auto& tmap = thr_tso[tid];
            char buf[4096];
            long long spot_id = st, loc_ex = 0;
            while (fgets(buf, sizeof(buf), fp)) {
                size_t len = strlen(buf);
                while (len > 0 && (buf[len - 1] == '\n' || buf[len - 1] == '\r')) buf[--len] = '\0';
                if (len < 138) { spot_id++; continue; }
                uint32_t code = 0;
                if (decode_cb(buf + 20, code) <= 1 && target_set.count(code)) {
                    if (strstr(buf + 48, "GGTATCAACGCAGAGTAC") != nullptr || strstr(buf + 48, "GTACTCTGCGTTGATACC") != nullptr) {
                        tmap[code]++;
                    }
                    std::string cb = decode_16(code);
                    std::string umi(buf + 36, 12);
                    f_out << "@" << cb << "|" << umi << "|" << spot_id << "\n";
                    f_out.write(buf + 48, len - 48);
                    f_out << "\n+\n";
                    for (size_t q = 0; q < len - 48; ++q) f_out.put('I');
                    f_out << "\n";
                    loc_ex++;
                }
                spot_id++;
            }
            if (pclose(fp) != 0) std::exit(4);
            extracted += loc_ex;
        });
    }
    for (auto& th : threads) th.join();

    std::unordered_map<uint32_t, uint32_t> merged_tso;
    for (auto& m : thr_tso) for (auto& kv : m) merged_tso[kv.first] += kv.second;

    {
        std::ofstream f_tab(out_pref + "_matched_barcodes.tsv");
        f_tab << "stratum_id\trole\tcell_barcode\tbc_total_spots\tbc_rank\ttso_reads\n";
        for (const auto& s : selected) {
            uint32_t tr = merged_tso.count(s.code) ? merged_tso[s.code] : 0;
            f_tab << s.stratum << "\t" << s.role << "\t" << decode_16(s.code) << "\t" << s.spots << "\t" << s.rank << "\t" << tr << "\n";
        }
    }
    double t2 = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[MatchExt] COMPLETE in " << t2 << "s | extracted_reads=" << extracted.load() << "\n";
    return 0;
}
'''

Path("/content/bin/empty_match_extract.cpp").write_text(MATCH_EXT_CPP)
run("g++ -O3 -std=c++17 -pthread /content/bin/empty_match_extract.cpp -o /content/bin/empty_match_extract")
log(f"AXON_SETUP_COMPLETE in {(time.time()-T0)/60:.1f} min")
