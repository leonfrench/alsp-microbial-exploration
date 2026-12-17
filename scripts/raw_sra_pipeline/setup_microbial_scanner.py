#!/usr/bin/env python3
"""Stage 3: One-time setup on a fresh Colab High-RAM CPU VM (~4-5 min):
1. Installs required bioinformatics CLI tools & Python packages if not present.
2. Downloads 10x 3' v3.1 barcode whitelist (3M-february-2018.txt.gz).
3. Builds comprehensive microbial/viral competitive alignment panel (BWA-MEM + BLASTN):
   - 6 diverse complete Pasteurella multocida RefSeq genomes + GFF3 annotations
   - All 10 Porcine bastrovirus NCBI NuCore sequences + 70 other Bastrovirus sequences
   - RefSeq Mamastrovirus / Porcine astrovirus genomes
   - 13 Pasteurella / Pasteurellaceae specificity decoys + 6 common lab/oral/skin bacteria
   - PhiX174, Lambda phage, NCBI UniVec_Core, and 10x/Illumina adapter/TSO oligos
4. Builds complete Human specificity & host-expression references:
   - GENCODE v46 GRCh38 primary assembly (minimap2 sr + splice indices) + GTF gene intervals
   - GENCODE v46 human transcripts + 45S rDNA (U13369.1) minimap2 sr index
   - T2T-CHM13v2.0 complete human assembly minimap2 sr index
5. Compiles two 8-thread C++17 tools:
   - /content/bin/srp507313_scanner: scans 100% of spots, 10x v3 exact+1bp CB decoding,
     dual-index purity tracking, barcode read counts, and sensitive k-mer pre-filtering
     for Pasteurella multocida (19-mer + 17-mer) and Bastrovirus (15-mer / 17-mer).
   - /content/bin/srp507313_extract_bcs: extracts all biological cDNA reads + UMIs for
     specified 10x cell barcodes so host pre-mRNA expression can be quantified directly.
6. Builds merged CELLxGENE cell-type + glial-substate reference index from the 5 H5ADs.
"""
from __future__ import annotations

import gzip
import json
import os
import shutil
import subprocess
import time
import urllib.parse
import urllib.request
from pathlib import Path

for d in [
    "/content/bin",
    "/content/refs/panel",
    "/content/refs/human",
    "/content/refs/cellxgene",
    "/content/work",
]:
    os.makedirs(d, exist_ok=True)
os.environ["PATH"] = "/content/bin:" + os.environ["PATH"]

N_CPU = max(4, os.cpu_count() or 8)
T0 = time.time()


def log(msg: str):
    print(f"[Setup {time.strftime('%H:%M:%S')}] {msg}", flush=True)


def run(cmd: str, check: bool = True):
    log(f"RUN: {cmd[:180]}")
    t0 = time.time()
    p = subprocess.Popen(cmd, shell=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
    tail = []
    for line in p.stdout:
        tail.append(line)
        if len(tail) > 40:
            tail.pop(0)
        if any(k in line for k in ["ERROR", "Error", "Building", "M::", "loaded", "Adding sequences", "Download complete"]):
            print("  " + line, end="", flush=True)
    rc = p.wait()
    dt = time.time() - t0
    if check and rc != 0:
        raise RuntimeError(f"Command failed (rc={rc}, {dt:.1f}s): {cmd}\n{''.join(tail)}")
    log(f"DONE ({dt:.1f}s)")
    return "".join(tail), dt


def fetch_text(url: str, retries: int = 4) -> str:
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "SRP507313-explore/1.0"})
            with urllib.request.urlopen(req, timeout=90) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception as e:
            if attempt == retries - 1:
                raise
            time.sleep(2 * (attempt + 1))
    raise RuntimeError("Unreachable")


def is_valid_gzip(p: Path) -> bool:
    return p.exists() and p.stat().st_size > 32 and p.read_bytes()[:2] == b"\x1f\x8b"


# 1. Install CLI tools & Python packages
if not shutil.which("bwa") or not shutil.which("minimap2") or not shutil.which("blastn") or not shutil.which("vdb-dump") or not shutil.which("aria2c"):
    run(
        "DEBIAN_FRONTEND=noninteractive apt-get update -qq && "
        "DEBIAN_FRONTEND=noninteractive apt-get install -y -qq "
        "aria2 pigz samtools bwa minimap2 ncbi-blast+ sra-toolkit build-essential bedtools"
    )
try:
    import anndata, h5py, numpy, pandas, pysam, scipy  # noqa: F401
except ImportError:
    run("pip install -q anndata h5py pandas numpy scipy pysam")

# 2. Download 10x 3' v3.1 whitelist
wl_gz = Path("/content/3M-february-2018.txt.gz")
wl_txt = Path("/content/refs/10xv3_whitelist.txt")
if not wl_txt.exists() or wl_txt.stat().st_size < 50_000_000:
    if not wl_gz.exists() or wl_gz.stat().st_size < 1_000_000:
        run("curl -fsSL 'https://github.com/f0t1h/3M-february-2018/raw/master/3M-february-2018.txt.gz' -o /content/3M-february-2018.txt.gz")
    if wl_gz.read_bytes()[:2] == b"\x1f\x8b":
        run(f"pigz -dc {wl_gz} > {wl_txt}")
    else:
        shutil.copy(wl_gz, wl_txt)
log(f"10x whitelist ready: {wl_txt.stat().st_size / 1e6:.1f} MB")

# 3. Download Pasteurella multocida + Pasteurellaceae/contaminant decoys + Bastrovirus/Astrovirus + UniVec/PhiX
PANEL_DIR = Path("/content/refs/panel")

PM_GENOMES = [
    ("PM_REF_ASM207325v2", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/002/073/255/GCF_002073255.2_ASM207325v2/GCF_002073255.2_ASM207325v2"),
    ("PM_Pm70", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/006/825/GCF_000006825.1_ASM682v1/GCF_000006825.1_ASM682v1"),
    ("PM_36950", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/234/745/GCF_000234745.1_ASM23474v1/GCF_000234745.1_ASM23474v1"),
    ("PM_HN06", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/255/915/GCF_000255915.1_ASM25591v1/GCF_000255915.1_ASM25591v1"),
    ("PM_ATCC43137", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/754/275/GCF_000754275.1_ASM75427v1/GCF_000754275.1_ASM75427v1"),
    ("PM_ASM167044v2", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/001/670/445/GCF_001670445.2_ASM167044v2/GCF_001670445.2_ASM167044v2"),
]

DECOY_BACT = [
    ("DECOY_P_canis", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/062/099/288/GCF_062099288.1_ASM62099288v1/GCF_062099288.1_ASM62099288v1"),
    ("DECOY_P_oralis", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/042/681/465/GCF_042681465.1_ASM4268146v1/GCF_042681465.1_ASM4268146v1"),
    ("DECOY_P_bettyae", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/050/446/425/GCF_050446425.1_ASM5044642v1/GCF_050446425.1_ASM5044642v1"),
    ("DECOY_P_pantherarum", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/049/672/235/GCF_049672235.1_ASM4967223v1/GCF_049672235.1_ASM4967223v1"),
    ("DECOY_P_testudinis", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/052/828/485/GCF_052828485.1_ASM5282848v1/GCF_052828485.1_ASM5282848v1"),
    ("DECOY_P_skyensis", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/030/765/025/GCF_030765025.1_ASM3076502v1/GCF_030765025.1_ASM3076502v1"),
    ("DECOY_H_influenzae", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/020/736/045/GCF_020736045.1_ASM2073604v1/GCF_020736045.1_ASM2073604v1"),
    ("DECOY_P_parainfluenzae", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/016/127/215/GCF_016127215.1_ASM1612721v1/GCF_016127215.1_ASM1612721v1"),
    ("DECOY_M_haemolytica", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/002/285/575/GCF_002285575.1_ASM228557v1/GCF_002285575.1_ASM228557v1"),
    ("DECOY_A_pleuropneumoniae", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/003/290/385/GCF_003290385.1_ASM329038v1/GCF_003290385.1_ASM329038v1"),
    ("DECOY_A_actinomycetemcomitans", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/023/518/055/GCF_023518055.1_ASM2351805v1/GCF_023518055.1_ASM2351805v1"),
    ("DECOY_R_pneumotropicus", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/730/685/GCF_000730685.1_ASM73068v1/GCF_000730685.1_ASM73068v1"),
    ("DECOY_G_parasuis", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/017/352/235/GCF_017352235.1_ASM1735223v1/GCF_017352235.1_ASM1735223v1"),
    ("DECOY_E_coli_K12", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/005/845/GCF_000005845.2_ASM584v2/GCF_000005845.2_ASM584v2"),
    ("DECOY_C_acnes", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/006/739/385/GCF_006739385.1_ASM673938v1/GCF_006739385.1_ASM673938v1"),
    ("DECOY_S_epidermidis", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/006/094/375/GCF_006094375.1_ASM609437v1/GCF_006094375.1_ASM609437v1"),
    ("DECOY_P_aeruginosa", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/006/765/GCF_000006765.1_ASM676v1/GCF_000006765.1_ASM676v1"),
    ("DECOY_P_gingivalis", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/010/505/GCF_000010505.1_ASM1050v1/GCF_000010505.1_ASM1050v1"),
    ("DECOY_P_endodontalis", "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/020/097/375/GCF_020097375.1_ASM2009737v1/GCF_020097375.1_ASM2009737v1"),
]

for tag, base_url in PM_GENOMES + DECOY_BACT:
    fna = PANEL_DIR / f"{tag}_genomic.fna.gz"
    if not is_valid_gzip(fna):
        run(f"curl -fsSL '{base_url}_genomic.fna.gz' -o '{fna}'")
    if tag.startswith("PM_"):
        gff = PANEL_DIR / f"{tag}_genomic.gff.gz"
        if not is_valid_gzip(gff):
            run(f"curl -fsSL '{base_url}_genomic.gff.gz' -o '{gff}'")

# Fetch ALL Porcine bastrovirus + all other Bastrovirus + RefSeq Mamastrovirus + PhiX174 + Lambda + Human 45S rDNA
def efetch_fasta(ids: list[str], dest: Path):
    if dest.exists() and dest.stat().st_size > 100:
        return
    chunks = []
    for i in range(0, len(ids), 40):
        batch = ids[i : i + 40]
        time.sleep(0.4)
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id={','.join(batch)}&rettype=fasta&retmode=text"
        chunks.append(fetch_text(url))
    dest.write_text("\n".join(chunks))

def esearch_nuccore(term: str, retmax: int = 120) -> list[str]:
    time.sleep(0.4)
    q = urllib.parse.urlencode({"db": "nuccore", "term": term, "retmax": retmax, "retmode": "json"})
    es = json.loads(fetch_text(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?{q}"))
    return es["esearchresult"]["idlist"]

pbv_ids = esearch_nuccore('"Porcine bastrovirus"[Organism] OR "porcine bastrovirus"[Title]', 50)
all_bastro_ids = esearch_nuccore('bastrovirus[All Fields] AND 300:15000[SLEN]', 150)
astro_ids = esearch_nuccore('("Porcine astrovirus"[Organism] OR "Mamastrovirus"[Organism]) AND srcdb_refseq[PROP]', 60)
log(f"Viral sequences resolved: PBV={len(pbv_ids)}, All_Bastro={len(all_bastro_ids)}, RefSeq_Mamastro={len(astro_ids)}")

pbv_fa_raw = PANEL_DIR / "pbv_raw.fa"
other_bastro_fa_raw = PANEL_DIR / "other_bastro_raw.fa"
astro_fa_raw = PANEL_DIR / "astro_raw.fa"
ctrl_vec_fa_raw = PANEL_DIR / "ctrl_vec_raw.fa"
univec_fa = PANEL_DIR / "UniVec_Core.fa"

pbv_set = set(pbv_ids)
other_bastro_ids = [x for x in all_bastro_ids if x not in pbv_set]
efetch_fasta(pbv_ids, pbv_fa_raw)
if other_bastro_ids:
    efetch_fasta(other_bastro_ids, other_bastro_fa_raw)
else:
    other_bastro_fa_raw.write_text("")
efetch_fasta(astro_ids, astro_fa_raw)
efetch_fasta(["NC_001422.1", "NC_001416.1"], ctrl_vec_fa_raw)  # PhiX174 + Lambda

if not univec_fa.exists() or univec_fa.stat().st_size < 10_000:
    run(f"curl -fsSL 'https://ftp.ncbi.nlm.nih.gov/pub/UniVec/UniVec_Core' -o '{univec_fa}'")

# Also fetch Human 45S complete rDNA repeat (U13369.1 + KY962518.1) and human mtDNA (NC_012920.1)
human_rrna_fa = Path("/content/refs/human/human_rrna_mt.fa")
efetch_fasta(["U13369.1", "KY962518.1", "NC_012920.1"], human_rrna_fa)

# Parse FASTA helper and assemble target + full competitive panel
def iter_fasta(path: Path):
    if not path.exists():
        return
    hdr, seq = None, []
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", errors="replace") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None and seq:
                    yield hdr, "".join(seq).upper()
                hdr = line[1:]
                seq = []
            else:
                seq.append(line)
        if hdr is not None and seq:
            yield hdr, "".join(seq).upper()

pm_targets_fa = PANEL_DIR / "pm_targets.fa"
bastro_targets_fa = PANEL_DIR / "bastro_targets.fa"
panel_fa = PANEL_DIR / "competitive_panel.fa"
viral_meta = {}

if not panel_fa.exists():
    with open(pm_targets_fa, "w") as f_pm, open(bastro_targets_fa, "w") as f_bv, open(panel_fa, "w") as f_all:
        # 1. P. multocida 6 strains
        for tag, _ in PM_GENOMES:
            for hdr, seq in iter_fasta(PANEL_DIR / f"{tag}_genomic.fna.gz"):
                acc = hdr.split()[0]
                name = f"{tag}|{acc}"
                f_pm.write(f">{name}\n{seq}\n")
                f_all.write(f">{name}\n{seq}\n")
        # 2. Porcine bastrovirus (target)
        for hdr, seq in iter_fasta(pbv_fa_raw):
            acc = hdr.split()[0]
            name = f"PBV|{acc}"
            viral_meta[name] = {"group": "PBV", "title": hdr, "len": len(seq)}
            f_bv.write(f">{name}\n{seq}\n")
            f_all.write(f">{name}\n{seq}\n")
        # 3. Other bastroviruses (scanned in bastro_targets_fa too so divergent strains aren't missed, labeled DECOY_BASTRO)
        for hdr, seq in iter_fasta(other_bastro_fa_raw):
            acc = hdr.split()[0]
            low = hdr.lower()
            grp = "PBV" if ("porcine" in low or "sus scrofa" in low or "pig" in low or "swine" in low) else "DECOY_BASTRO"
            name = f"{grp}|{acc}"
            viral_meta[name] = {"group": grp, "title": hdr, "len": len(seq)}
            f_bv.write(f">{name}\n{seq}\n")
            f_all.write(f">{name}\n{seq}\n")
        # 4. Astrovirus decoys
        for hdr, seq in iter_fasta(astro_fa_raw):
            acc = hdr.split()[0]
            name = f"DECOY_ASTRO|{acc}"
            viral_meta[name] = {"group": "DECOY_ASTRO", "title": hdr, "len": len(seq)}
            f_all.write(f">{name}\n{seq}\n")
        # 5. Bacterial decoys
        for tag, _ in DECOY_BACT:
            for hdr, seq in iter_fasta(PANEL_DIR / f"{tag}_genomic.fna.gz"):
                acc = hdr.split()[0]
                name = f"{tag}|{acc}"
                f_all.write(f">{name}\n{seq}\n")
        # 6. PhiX, Lambda, UniVec, 10x TSO/adapters
        for hdr, seq in iter_fasta(ctrl_vec_fa_raw):
            acc = hdr.split()[0]
            f_all.write(f">DECOY_PHAGE|{acc}\n{seq}\n")
        for idx_v, (hdr, seq) in enumerate(iter_fasta(univec_fa)):
            acc = hdr.split()[0].replace(":", "_")
            f_all.write(f">DECOY_UNIVEC|{acc}_{idx_v}\n{seq}\n")
        # 10x v3 TSO + Read1/Read2 adapters
        oligos = [
            ("TENX_TSO", "AAGCAGTGGTATCAACGCAGAGTACATGGG"),
            ("TENX_R1", "CTACACGACGCTCTTCCGATCT"),
            ("TENX_R2", "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC"),
            ("NEX_T5", "TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG"),
            ("NEX_T7", "GTCTCGTGGGCTCGGAGATGTGTATAAGAGACAG"),
        ]
        for oname, oseq in oligos:
            f_all.write(f">DECOY_ADAPTER|{oname}\n{oseq}\n")
    (PANEL_DIR / "viral_meta.json").write_text(json.dumps(viral_meta, indent=2))
    log(f"Built competitive_panel.fa ({panel_fa.stat().st_size/1e6:.1f} MB), pm_targets.fa ({pm_targets_fa.stat().st_size/1e6:.1f} MB), bastro_targets.fa ({bastro_targets_fa.stat().st_size/1e3:.1f} KB)")

if not (PANEL_DIR / "competitive_panel.fa.bwt").exists():
    run(f"bwa index {panel_fa}")
if not (PANEL_DIR / "competitive_panel.fa.nin").exists():
    run(f"makeblastdb -in {panel_fa} -dbtype nucl -out {panel_fa}")

# 4. Human references: GRCh38 (sr + splice + GTF), GENCODE transcripts + 45S rDNA, and T2T-CHM13v2.0
HUMAN_DIR = Path("/content/refs/human")
grch38_gz = HUMAN_DIR / "GRCh38.primary_assembly.genome.fa.gz"
grch38_sr_mmi = HUMAN_DIR / "human_grch38_sr.mmi"
grch38_sp_mmi = HUMAN_DIR / "human_grch38_splice.mmi"
gtf_gz = HUMAN_DIR / "gencode.v46.annotation.gtf.gz"
gene_bed_json = HUMAN_DIR / "gencode_v46_genes.json"
tx_gz = HUMAN_DIR / "gencode.v46.transcripts.fa.gz"
tx_rrna_mmi = HUMAN_DIR / "human_tx_rrna_sr.mmi"
chm13_gz = HUMAN_DIR / "T2T_CHM13v2.0.fa.gz"
chm13_mmi = HUMAN_DIR / "human_chm13_sr.mmi"

if not grch38_sr_mmi.exists() or not grch38_sp_mmi.exists():
    if not is_valid_gzip(grch38_gz):
        run(
            "aria2c -x 16 -s 16 -k 10M --file-allocation=none --summary-interval=0 --allow-overwrite=true "
            f"-d {HUMAN_DIR} -o {grch38_gz.name} "
            "'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/GRCh38.primary_assembly.genome.fa.gz'"
        )
    if not grch38_sr_mmi.exists():
        run(f"minimap2 -x sr -k 15 -w 8 -t {N_CPU} -d {grch38_sr_mmi} {grch38_gz}")
    if not grch38_sp_mmi.exists():
        run(f"minimap2 -x splice -k 14 -w 5 -t {N_CPU} -d {grch38_sp_mmi} {grch38_gz}")
    grch38_gz.unlink(missing_ok=True)

if not gene_bed_json.exists():
    if not is_valid_gzip(gtf_gz):
        run(
            "aria2c -x 16 -s 16 -k 5M --file-allocation=none --summary-interval=0 --allow-overwrite=true "
            f"-d {HUMAN_DIR} -o {gtf_gz.name} "
            "'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.annotation.gtf.gz'"
        )
    log("Parsing GENCODE v46 gene intervals for pre-mRNA host quantification...")
    genes_by_chr = {}
    with gzip.open(gtf_gz, "rt", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            p = line.split("\t")
            if len(p) < 9 or p[2] != "gene":
                continue
            chrom, st, en, strand, attr = p[0], int(p[3]), int(p[4]), p[6], p[8]
            gid, gname, gtype = "", "", ""
            for field in attr.split(";"):
                field = field.strip()
                if field.startswith('gene_id "'):
                    gid = field[9:].split('"')[0].split(".")[0]
                elif field.startswith('gene_name "'):
                    gname = field[11:].split('"')[0]
                elif field.startswith('gene_type "'):
                    gtype = field[11:].split('"')[0]
            if gid:
                genes_by_chr.setdefault(chrom, []).append([st, en, strand, gid, gname, gtype])
    for c in genes_by_chr:
        genes_by_chr[c].sort(key=lambda x: (x[0], x[1]))
    gene_bed_json.write_text(json.dumps(genes_by_chr))
    gtf_gz.unlink(missing_ok=True)
    log(f"Saved GENCODE v46 gene intervals across {len(genes_by_chr)} contigs ({sum(len(v) for v in genes_by_chr.values()):,} genes).")

if not tx_rrna_mmi.exists():
    if not is_valid_gzip(tx_gz):
        run(
            "aria2c -x 16 -s 16 -k 5M --file-allocation=none --summary-interval=0 --allow-overwrite=true "
            f"-d {HUMAN_DIR} -o {tx_gz.name} "
            "'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_46/gencode.v46.transcripts.fa.gz'"
        )
    comb_tx = HUMAN_DIR / "human_tx_rrna.fa"
    run(f"pigz -dc {tx_gz} > {comb_tx} && cat {human_rrna_fa} >> {comb_tx}")
    run(f"minimap2 -x sr -k 15 -w 8 -t {N_CPU} -d {tx_rrna_mmi} {comb_tx}")
    comb_tx.unlink(missing_ok=True)
    tx_gz.unlink(missing_ok=True)

if not chm13_mmi.exists():
    if not is_valid_gzip(chm13_gz):
        run(
            "aria2c -x 16 -s 16 -k 10M --file-allocation=none --summary-interval=0 --allow-overwrite=true "
            f"-d {HUMAN_DIR} -o {chm13_gz.name} "
            "'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/009/914/755/GCF_009914755.1_T2T-CHM13v2.0/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna.gz'"
        )
    run(f"minimap2 -x sr -k 15 -w 8 -t {N_CPU} -d {chm13_mmi} {chm13_gz}")
    chm13_gz.unlink(missing_ok=True)

# 5. Build merged CELLxGENE metadata (full dataset + 4 glial substate H5ADs)
CXG_DIR = Path("/content/refs/cellxgene")
merged_obs_path = CXG_DIR / "cellxgene_merged_obs.tsv.gz"
full_h5ad = Path("/content/pan2024_cellxgene.h5ad")
if not full_h5ad.exists():
    run("aria2c -x 16 -s 16 --summary-interval=0 -d /content -o pan2024_cellxgene.h5ad 'https://datasets.cellxgene.cziscience.com/f298459d-ac2a-405b-abb5-9421e5334d2d.h5ad'")
if not merged_obs_path.exists():
    import anndata, pandas as pd
    ad_full = anndata.read_h5ad(full_h5ad, backed="r")
    obs = ad_full.obs.copy()
    obs.insert(0, "obs_name", ad_full.obs_names.astype(str))
    obs["glial_substate"] = ""
    cxg_sub_cfg = [
        ("microglia", "https://datasets.cellxgene.cziscience.com/183c4a39-3a63-4d9f-9f34-45b7f5573a6d.h5ad", "8_PCs_Leiden_0.3", "M"),
        ("opcs", "https://datasets.cellxgene.cziscience.com/9a6c52d0-4d3f-48cd-a7ba-73ae37c8c42d.h5ad", "8_PCs_Leiden_0.2", "OP"),
        ("astrocytes", "https://datasets.cellxgene.cziscience.com/7778e9dd-6c23-4f03-ae96-67dd416a553e.h5ad", "11_PCs_Leiden_0.3", "A"),
        ("oligodendrocytes", "https://datasets.cellxgene.cziscience.com/eb7f7869-eb13-4b2c-8448-40e54b02fd12.h5ad", "8_PCs_Leiden_0.3", "O"),
    ]
    sub_map = {}
    for name, url, col, prefix in cxg_sub_cfg:
        p = Path(f"/content/cxg_{name}.h5ad")
        if not p.exists():
            run(f"aria2c -x 8 -s 8 --summary-interval=0 -d /content -o cxg_{name}.h5ad '{url}'")
        ad_s = anndata.read_h5ad(p, backed="r")
        for idx_name, val in zip(ad_s.obs_names.astype(str), ad_s.obs[col].astype(str)):
            sub_map[idx_name] = f"{prefix}{val}"
    obs["glial_substate"] = obs["obs_name"].map(lambda x: sub_map.get(x, ""))
    obs.to_csv(merged_obs_path, sep="\t", index=False, compression="gzip")
    log(f"Saved merged CELLxGENE obs ({len(obs):,} cells, {(obs['glial_substate']!='').sum():,} with glial substate labels).")

# 6. Compile 8-thread C++17 scanner & targeted barcode extractor
SCANNER_CPP = r'''
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <fstream>
#include <iostream>
#include <thread>
#include <atomic>
#include <chrono>
#include <algorithm>

static inline int base_val(unsigned char c) {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default: return -1;
    }
}

static inline uint64_t mix64(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

// 10x 16bp whitelist bitset: 4^16 bits = 512 MB
static uint64_t* wl_bits = nullptr;
static inline void wl_set(uint32_t k) { wl_bits[k >> 6] |= (1ULL << (k & 63)); }
static inline bool wl_get(uint32_t k) { return (wl_bits[k >> 6] >> (k & 63)) & 1ULL; }

// Fast O(1) 12-mer adapter bitset (2 MB) to mask TSO / Illumina adapter 12-mers from target k-mer indices
static uint8_t* adap12_bits = nullptr;
static void init_adapter_12mers() {
    adap12_bits = (uint8_t*)calloc(1ULL << 21, 1); // 2^24 bits = 2 MB
    static const char* ADAPS[] = {
        "AAGCAGTGGTATCAACGCAGAGTACATGGG",
        "CCCATGTACTCTGCGTTGATACCACTGCTT",
        "AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC",
        "GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT",
        "CTACACGACGCTCTTCCGATCT",
        "AGATCGGAAGAGCGTCGTGTAG"
    };
    const uint32_t M12 = (1U << 24) - 1U;
    for (const char* a : ADAPS) {
        uint32_t f = 0; int v = 0;
        for (size_t i = 0; a[i]; ++i) {
            int b = base_val((unsigned char)a[i]);
            if (b < 0) { v = 0; f = 0; continue; }
            f = ((f << 2) | (uint32_t)b) & M12;
            if (++v >= 12) adap12_bits[f >> 3] |= (uint8_t)(1U << (f & 7));
        }
    }
}

static inline bool contains_adapter_12mer(const char* s, int k) {
    const uint32_t M12 = (1U << 24) - 1U;
    uint32_t f = 0;
    for (int i = 0; i < k; ++i) {
        int b = base_val((unsigned char)s[i]);
        if (b < 0) return true;
        f = ((f << 2) | (uint32_t)b) & M12;
        if (i >= 11 && ((adap12_bits[f >> 3] >> (f & 7)) & 1U)) return true;
    }
    return false;
}

// Low-complexity k-mer filter: skip poly-A/T/G/C, homopolymers >= 7, low base diversity (< 3 bases), >= 70% single base, or adapter/TSO
static inline bool is_complex_kmer(const char* s, int k) {
    int cnt[4] = {0, 0, 0, 0};
    int cur_run = 1, max_run = 1;
    int prev = -1;
    for (int i = 0; i < k; ++i) {
        int b = base_val((unsigned char)s[i]);
        if (b < 0) return false;
        cnt[b]++;
        if (b == prev) { cur_run++; if (cur_run > max_run) max_run = cur_run; }
        else { cur_run = 1; prev = b; }
    }
    if (max_run >= 7) return false;
    int n_bases = (cnt[0] > 0) + (cnt[1] > 0) + (cnt[2] > 0) + (cnt[3] > 0);
    if (n_bases < 3) return false;
    int max_c = std::max({cnt[0], cnt[1], cnt[2], cnt[3]});
    if (max_c * 10 >= k * 7) return false;
    // Also reject pure dinucleotide repeats (e.g. ATATATATAT...)
    int di_match = 0;
    for (int i = 2; i < k; ++i) if (s[i] == s[i - 2]) di_match++;
    if (di_match >= k - 3) return false;
    if (contains_adapter_12mer(s, k)) return false;
    return true;
}

// P. multocida: exact 17-mer bitset (2 GB) + 21-mer Bloom (512 MB)
static uint64_t* pm_bit17 = nullptr;
static uint64_t* pm_bloom21 = nullptr;
static inline void pm_set17(uint64_t k) { pm_bit17[k >> 6] |= (1ULL << (k & 63)); }
static inline bool pm_get17(uint64_t k) { return (pm_bit17[k >> 6] >> (k & 63)) & 1ULL; }
static inline void pm_add21(uint64_t k) {
    uint64_t h1 = mix64(k) & 0xFFFFFFFFULL;
    uint64_t h2 = mix64(k ^ 0x9e3779b97f4a7c15ULL) & 0xFFFFFFFFULL;
    uint64_t h3 = mix64(k ^ 0x517cc1b727220a95ULL) & 0xFFFFFFFFULL;
    pm_bloom21[h1 >> 6] |= (1ULL << (h1 & 63));
    pm_bloom21[h2 >> 6] |= (1ULL << (h2 & 63));
    pm_bloom21[h3 >> 6] |= (1ULL << (h3 & 63));
}
static inline bool pm_test21(uint64_t k) {
    uint64_t h1 = mix64(k) & 0xFFFFFFFFULL;
    if (!((pm_bloom21[h1 >> 6] >> (h1 & 63)) & 1ULL)) return false;
    uint64_t h2 = mix64(k ^ 0x9e3779b97f4a7c15ULL) & 0xFFFFFFFFULL;
    if (!((pm_bloom21[h2 >> 6] >> (h2 & 63)) & 1ULL)) return false;
    uint64_t h3 = mix64(k ^ 0x517cc1b727220a95ULL) & 0xFFFFFFFFULL;
    return ((pm_bloom21[h3 >> 6] >> (h3 & 63)) & 1ULL);
}

// Bastrovirus (all 80 seqs ~400 KB): exact 15-mer bitset (128 MB) + 17-mer Bloom (256 MB) + 19-mer Bloom (256 MB)
static uint64_t* bv_bit15 = nullptr;
static uint64_t* bv_bloom17 = nullptr;
static uint64_t* bv_bloom19 = nullptr;
static inline void bv_set15(uint32_t k) { bv_bit15[k >> 6] |= (1ULL << (k & 63)); }
static inline bool bv_get15(uint32_t k) { return (bv_bit15[k >> 6] >> (k & 63)) & 1ULL; }
static inline void bv_add17(uint64_t k) {
    uint64_t h1 = mix64(k) & 0x7FFFFFFFULL;
    uint64_t h2 = mix64(k ^ 0x9e3779b97f4a7c15ULL) & 0x7FFFFFFFULL;
    uint64_t h3 = mix64(k ^ 0x517cc1b727220a95ULL) & 0x7FFFFFFFULL;
    bv_bloom17[h1 >> 6] |= (1ULL << (h1 & 63));
    bv_bloom17[h2 >> 6] |= (1ULL << (h2 & 63));
    bv_bloom17[h3 >> 6] |= (1ULL << (h3 & 63));
}
static inline bool bv_test17(uint64_t k) {
    uint64_t h1 = mix64(k) & 0x7FFFFFFFULL;
    if (!((bv_bloom17[h1 >> 6] >> (h1 & 63)) & 1ULL)) return false;
    uint64_t h2 = mix64(k ^ 0x9e3779b97f4a7c15ULL) & 0x7FFFFFFFULL;
    if (!((bv_bloom17[h2 >> 6] >> (h2 & 63)) & 1ULL)) return false;
    uint64_t h3 = mix64(k ^ 0x517cc1b727220a95ULL) & 0x7FFFFFFFULL;
    return ((bv_bloom17[h3 >> 6] >> (h3 & 63)) & 1ULL);
}
static inline void bv_add19(uint64_t k) {
    uint64_t h1 = mix64(k) & 0x7FFFFFFFULL;
    uint64_t h2 = mix64(k ^ 0x9e3779b97f4a7c15ULL) & 0x7FFFFFFFULL;
    uint64_t h3 = mix64(k ^ 0x517cc1b727220a95ULL) & 0x7FFFFFFFULL;
    bv_bloom19[h1 >> 6] |= (1ULL << (h1 & 63));
    bv_bloom19[h2 >> 6] |= (1ULL << (h2 & 63));
    bv_bloom19[h3 >> 6] |= (1ULL << (h3 & 63));
}
static inline bool bv_test19(uint64_t k) {
    uint64_t h1 = mix64(k) & 0x7FFFFFFFULL;
    if (!((bv_bloom19[h1 >> 6] >> (h1 & 63)) & 1ULL)) return false;
    uint64_t h2 = mix64(k ^ 0x9e3779b97f4a7c15ULL) & 0x7FFFFFFFULL;
    if (!((bv_bloom19[h2 >> 6] >> (h2 & 63)) & 1ULL)) return false;
    uint64_t h3 = mix64(k ^ 0x517cc1b727220a95ULL) & 0x7FFFFFFFULL;
    return ((bv_bloom19[h3 >> 6] >> (h3 & 63)) & 1ULL);
}

static void index_pm(const std::string& seq) {
    const uint64_t M17 = (1ULL << 34) - 1ULL;
    const uint64_t M21 = (1ULL << 42) - 1ULL;
    uint64_t f17 = 0, r17 = 0, f21 = 0, r21 = 0;
    int v = 0;
    const char* data = seq.data();
    for (size_t i = 0; i < seq.size(); ++i) {
        int b = base_val((unsigned char)data[i]);
        if (b < 0) { v = 0; f17 = r17 = f21 = r21 = 0; continue; }
        uint64_t cb = 3ULL - (uint64_t)b;
        f17 = ((f17 << 2) | (uint64_t)b) & M17;
        r17 = (r17 >> 2) | (cb << 32);
        f21 = ((f21 << 2) | (uint64_t)b) & M21;
        r21 = (r21 >> 2) | (cb << 40);
        v++;
        if (v >= 17 && is_complex_kmer(data + i - 16, 17)) { pm_set17(f17); pm_set17(r17); }
        if (v >= 21 && is_complex_kmer(data + i - 20, 21)) { pm_add21(f21); pm_add21(r21); }
    }
}

static void index_bv(const std::string& seq) {
    const uint32_t M15 = (1U << 30) - 1U;
    const uint64_t M17 = (1ULL << 34) - 1ULL;
    const uint64_t M19 = (1ULL << 38) - 1ULL;
    uint32_t f15 = 0, r15 = 0;
    uint64_t f17 = 0, r17 = 0, f19 = 0, r19 = 0;
    int v = 0;
    const char* data = seq.data();
    for (size_t i = 0; i < seq.size(); ++i) {
        int b = base_val((unsigned char)data[i]);
        if (b < 0) { v = 0; f15 = r15 = 0; f17 = r17 = f19 = r19 = 0; continue; }
        uint32_t cb = 3U - (uint32_t)b;
        f15 = ((f15 << 2) | (uint32_t)b) & M15;
        r15 = (r15 >> 2) | (cb << 28);
        f17 = ((f17 << 2) | (uint64_t)b) & M17;
        r17 = (r17 >> 2) | ((uint64_t)cb << 32);
        f19 = ((f19 << 2) | (uint64_t)b) & M19;
        r19 = (r19 >> 2) | ((uint64_t)cb << 36);
        v++;
        if (v >= 15 && is_complex_kmer(data + i - 14, 15)) { bv_set15(f15); bv_set15(r15); }
        if (v >= 17 && is_complex_kmer(data + i - 16, 17)) { bv_add17(f17); bv_add17(r17); }
        if (v >= 19 && is_complex_kmer(data + i - 18, 19)) { bv_add19(f19); bv_add19(r19); }
    }
}

static void load_fasta(const std::string& path, void (*fn)(const std::string&)) {
    std::ifstream f(path);
    std::string line, seq;
    while (std::getline(f, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line[0] == '>') {
            if (!seq.empty()) { fn(seq); seq.clear(); }
        } else {
            seq += line;
        }
    }
    if (!seq.empty()) fn(seq);
}

static inline std::string decode_16(uint32_t k) {
    static const char B[4] = {'A','C','G','T'};
    std::string s(16, 'A');
    for (int i = 15; i >= 0; --i) { s[i] = B[k & 3U]; k >>= 2; }
    return s;
}

// Decode 16bp CB: returns (valid_code, hd): hd=0 exact, hd=1 unique 1-bp match, hd=2 multi/unmatched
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
        // 1-bp Hamming search (48 neighbors)
        int hits = 0;
        uint32_t matched = 0;
        for (int i = 0; i < 16; ++i) {
            int shift = (15 - i) * 2;
            uint32_t orig = (code >> shift) & 3U;
            uint32_t cleared = code & ~(3U << shift);
            for (uint32_t alt = 0; alt < 4; ++alt) {
                if (alt == orig) continue;
                uint32_t cand = cleared | (alt << shift);
                if (wl_get(cand)) {
                    hits++;
                    matched = cand;
                    if (hits > 1) return 2; // ambiguous 1-bp
                }
            }
        }
        if (hits == 1) { out_code = matched; return 1; }
        return 9;
    } else {
        // exactly 1 N base -> try 4 bases at n_pos
        int shift = (15 - n_pos) * 2;
        uint32_t cleared = code & ~(3U << shift);
        int hits = 0;
        uint32_t matched = 0;
        for (uint32_t alt = 0; alt < 4; ++alt) {
            uint32_t cand = cleared | (alt << shift);
            if (wl_get(cand)) { hits++; matched = cand; if (hits > 1) return 2; }
        }
        if (hits == 1) { out_code = matched; return 1; }
        return 9;
    }
}

// Returns bitmask: bit 0 = PM candidate, bit 1 = Bastrovirus candidate
static inline int scan_cdna(const char* s, int len) {
    if (len < 40) return 0;
    int cnt[5] = {0,0,0,0,0};
    for (int i = 0; i < len; ++i) {
        int b = base_val((unsigned char)s[i]);
        cnt[b < 0 ? 4 : b]++;
    }
    int thr = (len * 4) / 5;
    if (cnt[0] >= thr || cnt[1] >= thr || cnt[2] >= thr || cnt[3] >= thr || cnt[4] > len / 3) return 0;

    const uint32_t M15 = (1U << 30) - 1U;
    const uint64_t M17 = (1ULL << 34) - 1ULL;
    const uint64_t M19 = (1ULL << 38) - 1ULL;
    const uint64_t M21 = (1ULL << 42) - 1ULL;
    uint32_t f15 = 0;
    uint64_t f17 = 0, f19 = 0, f21 = 0;
    int v = 0;
    int pm17 = 0, pm21 = 0, bv15 = 0, bv17 = 0, bv19 = 0;
    for (int i = 0; i < len; ++i) {
        int b = base_val((unsigned char)s[i]);
        if (b < 0) { v = 0; f15 = 0; f17 = 0; f19 = 0; f21 = 0; continue; }
        f15 = ((f15 << 2) | (uint32_t)b) & M15;
        f17 = ((f17 << 2) | (uint64_t)b) & M17;
        f19 = ((f19 << 2) | (uint64_t)b) & M19;
        f21 = ((f21 << 2) | (uint64_t)b) & M21;
        v++;
        if (v >= 15 && bv_get15(f15)) bv15++;
        if (v >= 17) {
            if (pm_get17(f17)) pm17++;
            if (bv_test17(f17)) bv17++;
        }
        if (v >= 19 && bv_test19(f19)) bv19++;
        if (v >= 21 && pm_test21(f21)) pm21++;
    }
    int mask = 0;
    if (pm21 >= 3 && pm17 >= 8) mask |= 1;
    if (bv19 >= 2 || (bv17 >= 5 && bv15 >= 10)) mask |= 2;
    return mask;
}

int main(int argc, char** argv) {
    if (argc < 8) {
        std::cerr << "Usage: srp507313_scanner <pm.fa> <bastro.fa> <wl.txt> <sra_file> <total_spots> <n_threads> <out_prefix>\n";
        return 1;
    }
    std::string pm_fa = argv[1];
    std::string bv_fa = argv[2];
    std::string wl_file = argv[3];
    std::string sra_file = argv[4];
    long long total_spots = std::stoll(argv[5]);
    int n_threads = std::stoi(argv[6]);
    std::string out_pref = argv[7];

    auto t0 = std::chrono::steady_clock::now();

    init_adapter_12mers();
    // Allocate bitsets
    wl_bits = (uint64_t*)calloc(1ULL << 26, sizeof(uint64_t));      // 512 MB
    pm_bit17 = (uint64_t*)calloc(1ULL << 28, sizeof(uint64_t));     // 2048 MB
    pm_bloom21 = (uint64_t*)calloc(1ULL << 26, sizeof(uint64_t));   // 512 MB
    bv_bit15 = (uint64_t*)calloc(1ULL << 24, sizeof(uint64_t));     // 128 MB
    bv_bloom17 = (uint64_t*)calloc(1ULL << 25, sizeof(uint64_t));   // 256 MB
    bv_bloom19 = (uint64_t*)calloc(1ULL << 25, sizeof(uint64_t));   // 256 MB
    if (!wl_bits || !pm_bit17 || !pm_bloom21 || !bv_bit15 || !bv_bloom17 || !bv_bloom19) {
        std::cerr << "Memory allocation failed\n"; return 2;
    }

    // Load 10x whitelist
    {
        std::ifstream f(wl_file);
        std::string line;
        long long n_wl = 0;
        while (std::getline(f, line)) {
            if (line.size() < 16) continue;
            uint32_t code = 0;
            bool ok = true;
            for (int i = 0; i < 16; ++i) {
                int b = base_val((unsigned char)line[i]);
                if (b < 0) { ok = false; break; }
                code = (code << 2) | (uint32_t)b;
            }
            if (ok) { wl_set(code); n_wl++; }
        }
        std::cerr << "[Scanner] Loaded " << n_wl << " whitelist barcodes.\n";
    }
    load_fasta(pm_fa, index_pm);
    load_fasta(bv_fa, index_bv);
    double t_idx = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    std::cerr << "[Scanner] Indexed PM + Bastrovirus in " << t_idx << "s. Launching " << n_threads << " threads over " << total_spots << " spots...\n";

    std::atomic<long long> g_spots{0}, g_cb_exact{0}, g_cb_hd1{0}, g_cb_invalid{0}, g_tso_reads{0}, g_pm_cand{0}, g_bv_cand{0}, g_both_cand{0};
    std::vector<std::unordered_map<uint32_t, uint32_t>> thr_cb_counts(n_threads);
    std::vector<std::unordered_map<std::string, uint64_t>> thr_idx_counts(n_threads);
    std::vector<std::thread> threads;

    long long chunk = (total_spots + n_threads - 1) / n_threads;
    for (int tid = 0; tid < n_threads; ++tid) {
        long long st = tid * chunk + 1;
        long long en = std::min(total_spots, (tid + 1) * chunk);
        if (st > en) continue;
        threads.emplace_back([&, tid, st, en]() {
            std::string cmd = "vdb-dump -R " + std::to_string(st) + "-" + std::to_string(en) + " -C READ -f tab '" + sra_file + "'";
            FILE* fp = popen(cmd.c_str(), "r");
            if (!fp) { std::cerr << "popen failed for thread " << tid << "\n"; std::exit(3); }
            std::ofstream f_out(out_pref + "_cand_part" + std::to_string(tid) + ".fq");
            auto& cb_map = thr_cb_counts[tid];
            auto& idx_map = thr_idx_counts[tid];
            cb_map.reserve(1 << 19);

            char buf[4096];
            long long spot_id = st;
            long long loc_spots = 0, loc_ex = 0, loc_h1 = 0, loc_inv = 0, loc_tso = 0, loc_pm = 0, loc_bv = 0, loc_both = 0;
            while (fgets(buf, sizeof(buf), fp)) {
                size_t len = strlen(buf);
                while (len > 0 && (buf[len - 1] == '\n' || buf[len - 1] == '\r')) buf[--len] = '\0';
                if (len < 138) { spot_id++; continue; }
                loc_spots++;
                // Track 10x TSO read-through (exact core 18-mer GGTATCAACGCAGAGTAC in biological read)
                if (strstr(buf + 48, "GGTATCAACGCAGAGTAC") != nullptr || strstr(buf + 48, "GTACTCTGCGTTGATACC") != nullptr) {
                    loc_tso++;
                }
                // Track dual index every 128th spot for fast purity profile
                if ((loc_spots & 127) == 0) {
                    std::string di(buf, 10);
                    di.push_back('+');
                    di.append(buf + 10, 10);
                    idx_map[di]++;
                }
                uint32_t cb_code = 0;
                int hd = decode_cb(buf + 20, cb_code);
                if (hd == 0) { loc_ex++; cb_map[cb_code]++; }
                else if (hd == 1) { loc_h1++; cb_map[cb_code]++; }
                else { loc_inv++; }

                int mask = scan_cdna(buf + 48, (int)(len - 48));
                if (mask) {
                    if (mask == 1) loc_pm++;
                    else if (mask == 2) loc_bv++;
                    else { loc_pm++; loc_bv++; loc_both++; }
                    std::string i1(buf, 10), i2(buf + 10, 10), raw_cb(buf + 20, 16), umi(buf + 36, 12);
                    std::string corr_cb = (hd <= 1) ? decode_16(cb_code) : "INVALID";
                    const char* ttag = (mask == 3) ? "BOTH" : ((mask == 1) ? "PM" : "PBV");
                    f_out << "@" << spot_id << "|" << ttag << "|HD" << hd << "|CB:" << corr_cb
                          << "|RAW:" << raw_cb << "|UMI:" << umi << "|I1:" << i1 << "|I2:" << i2 << "\n";
                    f_out.write(buf + 48, len - 48);
                    f_out << "\n+\n";
                    for (size_t q = 0; q < len - 48; ++q) f_out.put('I');
                    f_out << "\n";
                }
                spot_id++;
            }
            int rc = pclose(fp);
            if (rc != 0) { std::cerr << "vdb-dump rc=" << rc << " on thread " << tid << "\n"; std::exit(4); }
            g_spots += loc_spots;
            g_cb_exact += loc_ex;
            g_cb_hd1 += loc_h1;
            g_cb_invalid += loc_inv;
            g_tso_reads += loc_tso;
            g_pm_cand += loc_pm;
            g_bv_cand += loc_bv;
            g_both_cand += loc_both;
        });
    }
    for (auto& th : threads) th.join();

    // Merge barcode counts & dual index counts
    std::unordered_map<uint32_t, uint32_t> merged_cb;
    merged_cb.reserve(1 << 21);
    for (auto& m : thr_cb_counts) {
        for (auto& kv : m) merged_cb[kv.first] += kv.second;
        m.clear();
    }
    std::vector<std::pair<uint32_t, uint32_t>> cb_vec(merged_cb.begin(), merged_cb.end());
    std::sort(cb_vec.begin(), cb_vec.end(), [](const auto& a, const auto& b){ return a.second > b.second; });
    {
        std::ofstream f_cb(out_pref + "_barcode_counts.tsv");
        f_cb << "rank\tcell_barcode\tspots\n";
        for (size_t i = 0; i < cb_vec.size(); ++i) {
            f_cb << (i + 1) << "\t" << decode_16(cb_vec[i].first) << "\t" << cb_vec[i].second << "\n";
        }
    }

    std::unordered_map<std::string, uint64_t> merged_idx;
    for (auto& m : thr_idx_counts) for (auto& kv : m) merged_idx[kv.first] += kv.second;
    std::vector<std::pair<std::string, uint64_t>> idx_vec(merged_idx.begin(), merged_idx.end());
    std::sort(idx_vec.begin(), idx_vec.end(), [](const auto& a, const auto& b){ return a.second > b.second; });

    double t_all = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    {
        std::ofstream f_js(out_pref + "_scan_summary.json");
        f_js << "{\n"
             << "  \"total_spots_scanned\": " << g_spots.load() << ",\n"
             << "  \"cb_exact\": " << g_cb_exact.load() << ",\n"
             << "  \"cb_hd1\": " << g_cb_hd1.load() << ",\n"
             << "  \"cb_invalid\": " << g_cb_invalid.load() << ",\n"
             << "  \"tso_reads\": " << g_tso_reads.load() << ",\n"
             << "  \"unique_valid_bcs\": " << cb_vec.size() << ",\n"
             << "  \"pm_kmer_candidates\": " << g_pm_cand.load() << ",\n"
             << "  \"bv_kmer_candidates\": " << g_bv_cand.load() << ",\n"
             << "  \"both_kmer_candidates\": " << g_both_cand.load() << ",\n"
             << "  \"top_dual_indices\": [";
        for (size_t i = 0; i < std::min<size_t>(10, idx_vec.size()); ++i) {
            if (i > 0) f_js << ", ";
            f_js << "{\"index\": \"" << idx_vec[i].first << "\", \"sampled_count\": " << idx_vec[i].second << "}";
        }
        f_js << "],\n"
             << "  \"elapsed_sec\": " << t_all << "\n}\n";
    }
    std::cerr << "[Scanner] COMPLETE in " << t_all << "s | spots=" << g_spots.load()
              << " | valid_cb=" << (g_cb_exact.load() + g_cb_hd1.load())
              << " | tso_reads=" << g_tso_reads.load()
              << " | pm_cand=" << g_pm_cand.load() << " | bv_cand=" << g_bv_cand.load() << "\n";
    return 0;
}
'''

EXTRACT_CPP = r'''
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_set>
#include <fstream>
#include <iostream>
#include <thread>
#include <atomic>
#include <algorithm>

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
    if (argc < 7) {
        std::cerr << "Usage: srp507313_extract_bcs <wl.txt> <target_bcs.txt> <sra_file> <total_spots> <n_threads> <out_prefix>\n";
        return 1;
    }
    std::string wl_file = argv[1];
    std::string tgt_file = argv[2];
    std::string sra_file = argv[3];
    long long total_spots = std::stoll(argv[4]);
    int n_threads = std::stoi(argv[5]);
    std::string out_pref = argv[6];

    wl_bits = (uint64_t*)calloc(1ULL << 26, sizeof(uint64_t));
    {
        std::ifstream f(wl_file);
        std::string line;
        while (std::getline(f, line)) {
            if (line.size() < 16) continue;
            uint32_t code = 0; bool ok = true;
            for (int i = 0; i < 16; ++i) {
                int b = base_val((unsigned char)line[i]);
                if (b < 0) { ok = false; break; }
                code = (code << 2) | (uint32_t)b;
            }
            if (ok) wl_set(code);
        }
    }
    std::unordered_set<uint32_t> targets;
    {
        std::ifstream f(tgt_file);
        std::string line;
        while (std::getline(f, line)) {
            if (line.size() < 16) continue;
            uint32_t code = 0; bool ok = true;
            for (int i = 0; i < 16; ++i) {
                int b = base_val((unsigned char)line[i]);
                if (b < 0) { ok = false; break; }
                code = (code << 2) | (uint32_t)b;
            }
            if (ok) targets.insert(code);
        }
    }
    std::cerr << "[Extractor] Targeting " << targets.size() << " barcodes across " << total_spots << " spots...\n";
    if (targets.empty()) return 0;

    std::atomic<long long> extracted{0};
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
            std::ofstream f_out(out_pref + "_host_part" + std::to_string(tid) + ".fq");
            char buf[4096];
            long long spot_id = st, loc_ex = 0;
            while (fgets(buf, sizeof(buf), fp)) {
                size_t len = strlen(buf);
                while (len > 0 && (buf[len - 1] == '\n' || buf[len - 1] == '\r')) buf[--len] = '\0';
                if (len < 138) { spot_id++; continue; }
                uint32_t cb_code = 0;
                int hd = decode_cb(buf + 20, cb_code);
                if (hd <= 1 && targets.count(cb_code)) {
                    std::string cb = decode_16(cb_code);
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
            pclose(fp);
            extracted += loc_ex;
        });
    }
    for (auto& th : threads) th.join();
    std::cerr << "[Extractor] Extracted " << extracted.load() << " biological reads for " << targets.size() << " barcodes.\n";
    return 0;
}
'''

scanner_bin = Path("/content/bin/srp507313_scanner")
extract_bin = Path("/content/bin/srp507313_extract_bcs")
Path("/content/bin/srp507313_scanner.cpp").write_text(SCANNER_CPP)
run("g++ -O3 -std=c++17 -pthread /content/bin/srp507313_scanner.cpp -o /content/bin/srp507313_scanner")
if not extract_bin.exists():
    Path("/content/bin/srp507313_extract_bcs.cpp").write_text(EXTRACT_CPP)
    run("g++ -O3 -std=c++17 -pthread /content/bin/srp507313_extract_bcs.cpp -o /content/bin/srp507313_extract_bcs")

print(subprocess.check_output("free -h; df -h /content", shell=True, text=True), flush=True)
log(f"STAGE3_SETUP_COMPLETE in {(time.time()-T0)/60:.1f} min")
