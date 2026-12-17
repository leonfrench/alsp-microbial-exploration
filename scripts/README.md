# Reproducibility Guide

This repository provides two reproducibility paths:

## 1. Fast Local Reproduction (<15 seconds, no raw SRA download)

All derived per-run summaries, NCBI core_nt BLAST verifications, CELLxGENE cell-type tables, and the 5,038-droplet matched empty-droplet dataset (458 Pasteurella multocida-positive vs 4,580 10x spot-count-matched negative empty droplets) are included in `data/`.

Requirements: Python 3.10+ (`numpy`, `pandas`, `scipy`) and R 4.2+ (`ggplot2`, `cowplot`).

```bash
# Reproduce all primary statistics and matched permutation tests
python3 scripts/01_reproduce_tables_and_stats.py

# Reproduce Figure 1 and Figure 2 vector PDFs
Rscript scripts/02_plot_fig1_overview.R
Rscript scripts/03_plot_fig2_mapt_zoom.R
```

On macOS, convert vector PDFs to high-resolution PNGs with `sips -s format png -Z 3200 figures/fig1_srp507313_overview.pdf --out figures/fig1_srp507313_overview.png` (or on Linux with `pdftoppm -png -r 300`).

## 2. Full Raw-SRA Exploratory Reanalysis from NCBI SRA (SRP507313, 1.69 billion spots)

The `scripts/raw_sra_pipeline/` directory contains the Linux/Colab High-RAM scripts used to process all 12 runs of SRP507313 (~56 GB SRA Lite downloads, ~50 GB RAM recommended):

1. `setup_microbial_scanner.py` — Downloads the 10x v3 whitelist, 6 complete *Pasteurella multocida* RefSeq genomes, 107 Bastrovirus + 38 Mamastrovirus sequences, 19 bacterial/Pasteurellaceae specificity decoys, GRCh38, GENCODE v46 transcriptome/rDNA/mtDNA, and T2T-CHM13v2.0, and compiles the 8-thread C++17 adapter-masked scanner.
2. `analyze_single_run.py <SRR>` — Scans 100% of spots in one SRA run, performs competitive BWA-MEM + multi-reference minimap2 tiering, reconstructs single-cell GRCh38 pre-mRNA host UMI profiles for microbial-positive and benchmark barcodes, and maps them to CELLxGENE annotations.
3. `setup_axonal_worker.py` — Builds the pseudogene- and readthrough-filtered GENCODE v46 mature transcriptome index (151,694 transcripts; 32/32 axonal genes verified), GRCh38 spliced index, merged exon intervals, and compiles the 8-thread C++17 `empty_match_extract` 1:10 spot-count matcher.
4. `run_axonal_empty_test.py <SRR>` — Extracts 100% of biological cDNA reads for all PM Tier-1 empty droplets and 10 exact spot-count-matched PM-negative empty droplets per stratum, aligning identically to both the mature transcriptome and GRCh38 spliced genome.
