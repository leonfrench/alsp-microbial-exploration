# Exploratory Microbial and Single-Droplet Analysis of SRP507313 (Pan et al., 2024 *CSF1R*-RD / ALSP snRNA-seq)

## Summary

Preliminary metagenomic screening with **NCBI STAT** and **CZ-ID (now SeqtoID)** flagged *Pasteurella multocida* and porcine bastrovirus classifications as enriched in the *CSF1R*-related disorder (ALSP) case study from **Pan et al. (*Acta Neuropathologica Communications*, 2024; 12:139; SRA: `SRP507313` / `PRJNA1111017` / `GSE267301`)**. Here we present an exploratory, full-depth, read-level computational reanalysis across 100% of sequencing spots in all 12 SRA runs (1,689,225,454 spots), preserving host single-nucleus gene expression, mapping 10x Chromium v3.1 barcodes onto the published CELLxGENE cell-type atlas, and testing whether *P. multocida*-positive empty droplets carry enriched axonal mRNA signatures. Although the *P. multocida* signal is restricted to this single case and sample batch, we share these exploratory results in case they provide additional insight into the pathology of this case.

**Key findings:**

1. ***Pasteurella multocida* is enriched in the ALSP donor's samples in both NCBI STAT and CZ-ID/SeqtoID, but is concentrated in empty droplets and confounded by batch and RNA quality.** *P. multocida* is a common pet and livestock commensal that also appears across public datasets such as The Cancer Genome Atlas (TCGA; Ge et al., 2025). In `SRP507313`, **95.1%** of valid-barcode *P. multocida* reads sit in empty or low-count droplets (0/2,018 microglia), low counts also appear in all 7 control libraries, and all 5 ALSP samples come from a single donor and flowcell lane with lower RIN (*ρ* = −0.811 with RIN).
2. **The *P. multocida* signal does not replicate in Du et al. (*Nature Immunology*, 2025; `SRP577974`).** Across 28 snRNA-seq libraries (6 ALSP vs 3 control donors), *P. multocida* was detected at only trace background levels (3 vs 3 CZ-ID NT reads, *p* = 0.833; 1/6 vs 0/3 donors in STAT, *p* = 0.667; *q* = 1.0), indicating that the signal is limited to the single Pan et al. case and sample batch.
3. **Empty droplets with *P. multocida* show no overall 32-gene axonal mRNA enrichment, with a slight nominal uptick for *MAPT* in ALSP.** Across 458 *P. multocida*-positive vs 4,580 spot-matched negative empty droplets, the 32-gene axonal panel was null (OR = 1.08, *p* = 0.40). *MAPT* showed a small nominal increase in ALSP mature-transcriptome counts (8 vs 33 UMIs; OR = 2.43, *p* = 0.039), but did not survive multiple testing (BH-FDR = 1.00), vanished in genomic pre-mRNA (OR = 0.84, *p* = 1.00), reversed in Controls/AD (0 vs 17 UMIs), and lacked co-expressed axonal markers.
4. **Porcine bastrovirus is a false positive.** Although initially enriched in the ALSP samples in both CZ-ID/SeqtoID (mean 3.82 vs 0.29 RPM, 13.1-fold; Mann–Whitney *p* = 0.0025) and NCBI STAT (mean 7.98 vs 3.07 CPM, 2.6-fold; *p* = 0.0051), all 1,776 BWA-MEM alignments hit an untrimmed 30 bp 10x/SMARTer template-switching oligonucleotide (TSO) at the 5′ end of GenBank `MK387176.1` (0 coding-region reads across 1.69 billion spots), driven by higher TSO read-through in low-RIN libraries (*ρ* = −0.888, *p* = 0.00011).

> **Interpretation note:** This is an exclusively *in silico* exploratory analysis of public sequencing data. Sequence detection alone — particularly when concentrated in empty droplets and confounded by single-donor, RNA-integrity, and batch structure — is **not** evidence of CNS infection or disease causation.

---

## 1. Study Design and Methods

### 1.1 Cohort and Sequencing Architecture
`SRP507313` comprises 12 10x Chromium Single Cell 3′ v3.1 snRNA-seq libraries sequenced on an Illumina NovaSeq 6000 (`A00261`, 138 bp 4-read spots: 10 bp I1, 10 bp I2, 16 bp cell barcode, 12 bp UMI, 90 bp sense-stranded cDNA R2):
- **ALSP (5 runs, 1 donor):** Prefrontal white matter (`SRR29007591`), prefrontal gray matter (`SRR29007592`), parietal white matter (`SRR29007593`), occipital white matter (`SRR29007594`), and medial temporal white matter (`SRR29007595`); all 24 hr PMI, DAPI or DAPI/NeuN⁻ FANS, sequenced on flowcell `HVW3TDSX5` Lane 1.
- **Controls and AD (7 runs, 7 donors):** Five non-neurological controls (`SRR30562940`–`SRR30562944`) and two Braak stage IV / CERAD C1 Alzheimer disease controls (`SRR30562939`, `SRR30562945`) matching the ALSP donor's comorbid age-related AD neuropathologic change; PMI 3.75–19.5 hr, Pax6/NeuN⁻ FANS, sequenced on `HF3THDSX5` Lane 2 (`n` = 6) and `HK7M7DSX5` Lane 3 (`n` = 1).

### 1.2 Full-Depth Exploratory Microbial Screen and CELLxGENE Barcode Transfer
A custom 8-thread C++17 scanner (`scripts/raw_sra_pipeline/setup_microbial_scanner.py`) decoded all 16 bp cell barcodes against the 10x v3 whitelist (exact + unique 1-bp Hamming match; 93.3%–96.7% valid CB recovery), tallied library-wide 10x template-switching oligonucleotide (TSO) read-through (`GGTATCAACGCAGAGTAC` or reverse complement in R2), and applied adapter- and complexity-masked k-mer pre-filtering against 6 complete *P. multocida* RefSeq genomes and 107 Bastrovirus sequences (14 porcine + 93 other). Candidate reads were competitively aligned via BWA-MEM against target genomes, 13 Pasteurellaceae specificity decoys, 6 common oral/skin/lab bacteria, 38 Mamastrovirus/Porcine astrovirus genomes, and UniVec/PhiX/adapter controls, and against 4 human references via `minimap2` (GRCh38 `-ax sr`, GRCh38 `-ax splice`, GENCODE v46 transcriptome + 45S rDNA + mtDNA, and T2T-CHM13v2.0). Strict species-specific **Tier 1** reads required aligned length ≥50 bp, identity ≥90%, DUST ≤4.0, and edit-distance-equivalent score strictly superior to every human, vector, and non-*P. multocida* bacterial decoy; 55 representative sequences were independently verified via NCBI `core_nt` QBLAST.

Because the deposited GEO/CELLxGENE H5AD files omit raw 16 bp cell barcodes, single-cell GRCh38 pre-mRNA UMI profiles were reconstructed for every Tier 1/2 barcode plus 1,127 benchmark control nuclei and matched by cosine similarity (`log1p(CP10K)`) to sample-matched raw counts in the published CELLxGENE atlas (`f298459d-ac2a-405b-abb5-9421e5334d2d.h5ad`, 61,747 nuclei + 4 glial-substate H5ADs; validated at 96.1% top-1/kNN-15 cell-type agreement and 1.000 median kNN purity).

### 1.3 Spot-Count-Matched Empty-Droplet Axonal mRNA Test
To test whether *P. multocida*-positive empty droplets capture axonal spheroid or cytoplasmic mRNA debris without run, tissue, or depth confounding, each of the 458 PM Tier-1 empty/low-count (<400 host UMI) barcodes (313 ALSP, 145 Controls/AD) was matched 1:10 without replacement within the same run on exact closest total barcode spots to PM-negative non-nuclear barcodes (rank > H5AD cell count, excluding all PM candidate barcodes), yielding 5,038 droplets. All biological cDNA reads were quantified identically against (a) a GENCODE v46 mature transcriptome filtered to exclude 100,216 pseudogenes and 2,160 readthrough transcripts (32/32 axonal genes verified present) and (b) GRCh38 spliced genomic alignment (`minimap2 -ax splice --secondary=no`) with block-aware exon/intron classification. Enrichment was evaluated by run-stratified Cochran–Mantel–Haenszel (CMH) tests, host-UMI-bin sensitivity stratification, and exact 20,000-draw within-stratum matched permutations.

---

## 2. Results

### 2.1 *Pasteurella multocida* Overview, Compartment Depletion, and Covariate Confounding

![Figure 1: Exploratory microbial and compartment analysis across all 12 SRP507313 runs](figures/fig1_srp507313_overview.png)
*Figure 1. (A) Strict Tier-1 P. multocida RPM across all 12 runs compared with prior CZ-ID/SeqtoID RPM and NCBI STAT CPM. (B) Extreme depletion of P. multocida reads in intact human nuclei (95.1% non-nuclear vs 23.0% baseline non-nuclear spot share; 0/2,018 microglia). (C) Inverse correlation between P. multocida RPM and tissue RIN overall (ρ = −0.811) and within Controls/AD alone (ρ = −0.821). (D) Library 10x TSO read-through vs tissue RIN explaining the spurious MK387176.1 porcine bastrovirus calls.*

| SRR | Sample | Group | RIN | PMI (h) | Flowcell (Lane) | TSO % | STAT CPM | CZ-ID RPM | Tier-1 Reads (RPM) | Empty (<50) / Low (50–399) / Nuc (≥400) | PBV Non-TSO |
|---|---|---|---:|---:|---|---:|---:|---:|---:|---|---:|
| SRR29007591 | ALSP PF wm | ALSP | 4.5 | 24.0 | HVW3TDSX5 (L1) | 37.5% | 0.805 | 2.721 | 279 (2.39) | 197 / 40 / 35 (18 exact) | 0 |
| SRR29007592 | ALSP PF gm | ALSP | 4.6 | 24.0 | HVW3TDSX5 (L1) | 34.4% | 0.810 | 3.346 | 451 (3.41) | 385 / 19 / 3 (3 exact) | 0 |
| SRR29007593 | ALSP PAR wm | ALSP | 6.2 | 24.0 | HVW3TDSX5 (L1) | 16.2% | 0.372 | 0.767 | 66 (0.77) | 54 / 0 / 0 (0 exact) | 0 |
| SRR29007594 | ALSP OCC wm | ALSP | 4.1 | 24.0 | HVW3TDSX5 (L1) | 36.1% | 0.838 | 2.698 | 75 (2.62) | 74 / 0 / 0 (0 exact) | 0 |
| SRR29007595 | ALSP MTL wm | ALSP | 4.3 | 24.0 | HVW3TDSX5 (L1) | 28.0% | 1.094 | 3.290 | 330 (2.87) | 195 / 111 / 10 (8 exact) | 0 |
| SRR30562939 | AD 2 | AD | 6.1 | 10.0 | HF3THDSX5 (L2) | 9.7% | 0.000 | 0.256 | 41 (0.27) | 16 / 18 / 6 (6 exact) | 0 |
| SRR30562940 | Control 3 | Control | 5.7 | 3.8 | HF3THDSX5 (L2) | 12.8% | 0.000 | 0.242 | 35 (0.27) | 2 / 25 / 7 (7 exact) | 0 |
| SRR30562941 | Control 2 | Control | 5.3 | 13.0 | HF3THDSX5 (L2) | 20.8% | 0.000 | 0.546 | 98 (0.58) | 36 / 48 / 3 (0 exact) | 0 |
| SRR30562942 | Control 4 | Control | 5.0 | 15.2 | HF3THDSX5 (L2) | 36.0% | 0.000 | 1.034 | 121 (0.82) | 67 / 43 / 8 (8 exact) | 0 |
| SRR30562943 | Control 5 | Control | 6.7 | 15.0 | HK7M7DSX5 (L3) | 8.9% | 0.000 | 0.094 | 15 (0.06) | 0 / 13 / 0 (0 exact) | 0 |
| SRR30562944 | Control 1 | Control | 5.4 | 11.0 | HF3THDSX5 (L2) | 21.3% | 0.000 | 0.107 | 16 (0.09) | 7 / 8 / 0 (0 exact) | 0 |
| SRR30562945 | AD 1 | AD | 5.2 | 19.5 | HF3THDSX5 (L2) | 17.4% | 0.000 | 0.245 | 51 (0.27) | 10 / 40 / 0 (0 exact) | 0 |

*Note: Compartment counts reflect the 1,480 valid-barcode Tier-1 reads (98 additional Tier-1 reads carried invalid 10x barcodes; total = 1,578 reads / 516 unique `[run, CB, UMI]` molecules).*

- **Authenticity and genomic distribution:** Tier-1 reads span all twelve 200 kb bins of the 2.26 Mb *P. multocida* chromosome (1,372 CDS, 168 intergenic, 20 pseudogene, 16 rRNA, 2 tRNA) with 64.5% sense orientation (vs 94.1%–96.3% sense for human pre-mRNA), pointing toward fragmented/degraded bacterial nucleic acid. Independent `core_nt` QBLAST verified 44/46 tested sequences (95.7%) as strictly *P. multocida* (+106 to +167 bit margins over non-*P. multocida* taxa), with identical top-hit strains appearing in both ALSP and control libraries. No foreign dual indices (0/1,578) or cross-run `(CB, UMI)` sharing (0/516) were observed, ruling out simple single-flowcell index hopping.
- **Nuclear depletion and cell-type neutrality:** Only 4.9% (72/1,480) of valid-CB Tier-1 reads occurred in ≥400 UMI droplets, including just **24 exact CELLxGENE-matched published nuclei** (13/19,164 in ALSP [0.68/1k]; 11/42,583 in Controls/AD [0.26/1k]; every nucleus carried exactly 1 UMI). Cell-type frequencies matched baseline expectations across all 8 cell types (all binomial *p* ≥ 0.21; **0/2,018 microglia**, including 0/334 M2 pro-inflammatory and 0/324 M3 GPNMB⁺ ALSP microglia).
- **Batch and quality confounding:** Across all 12 runs, *P. multocida* RPM correlated strongly with empty-droplet spot fraction (*ρ* = +0.846, *p* = 0.00052), low RIN (*ρ* = −0.811, *p* = 0.00136), PMI (*ρ* = +0.812, *p* = 0.00133), and TSO% (*ρ* = +0.755, *p* = 0.00451). Crucially, within the 7 non-ALSP controls alone, *P. multocida* RPM still tracked low RIN (*ρ* = −0.821, *p* = 0.023) and empty-droplet fraction (*ρ* = +0.786, *p* = 0.036), and the lowest-RIN control (Control 4, RIN 5.0, 0.825 RPM) exceeded the highest-RIN ALSP sample (ALSP PAR wm, RIN 6.2, 0.767 RPM).

### 2.2 Porcine Bastrovirus Refuted (Reference-Oligo False Positive)
In initial taxonomic screening, porcine bastrovirus appeared strongly enriched in the ALSP case across both CZ-ID/SeqtoID (ALSP mean 3.82 vs Controls/AD 0.29 RPM [13.1-fold], median 3.46 vs 0.34 RPM, range 1.33–7.80 vs 0.09–0.50 RPM; 1,044 vs 151 reads; two-sided Mann–Whitney *p* = 0.0025) and NCBI STAT (ALSP mean 7.98 vs Controls/AD 3.07 CPM [2.6-fold], median 7.43 vs 2.94 CPM; 4,018 vs 3,599 counts; Mann–Whitney *p* = 0.0051). Direct sequence inspection, however, confirmed that GenBank `MK387176.1` (Porcine bastrovirus isolate PBastV_USA 2017-1) retains an untrimmed 30 bp Clontech SMARTer / 10x TSO (`AAGCAGTGGTATCAACGCAGAGTACATGGG`) at nt 8–37. Across all 1.69 billion spots in `SRP507313`, 1,776/1,776 alignments to porcine bastrovirus mapped exclusively to `MK387176.1` nt 1–54 (0 non-TSO alignments across all 14 porcine bastrovirus reference sequences). Because lower tissue RIN increases 10x TSO read-through (*ρ* = −0.888, *p* = 0.00011; ALSP mean 30.4% vs Controls/AD 18.1%), this database artifact fully explains the apparent viral enrichment in the lower-RIN ALSP samples.

### 2.3 Matched Empty-Droplet Axonal mRNA Test and *MAPT* Zoom-In

Across the 5,038 matched empty droplets (458 PM+ vs 4,580 spot-matched PM−; exact median 289.0 vs 289.0 spots, mature tx UMIs 47.0 vs 48.0, *p* = 0.43), the 32-gene axonal mRNA panel (`NEFL, NEFM, NEFH, YBX1, GAP43, KIF5A, KIF1C, RAB13, MAPT, TUBB3, STMN1, DPYSL2, ACTB, CDC42, RAC1, SNAP25, SYN1, PCLO, RIMS2, COX6A1, COX6B1, COX8A, COX4I1, NDUFA3, NDUFA7, NDUFB9, NDUFB11, ATP5ME, ATP5MF, RPL41, TMSB10, ATOX1`) showed no overall enrichment:

| Cohort (Alignment) | PM+ Positive % | Neg Positive % | Droplet CMH OR (*p*) | PM+ CP10K | Neg CP10K | UMI CMH OR (95% CI, *p*) | Matched Perm *p* |
|---|---:|---:|---|---:|---:|---|---:|
| All 12 runs (Mature tx) | 23.8% | 20.7% | 1.25 (0.102) | 55.83 | 51.91 | 1.08 (0.91–1.28, 0.400) | 0.599 |
| All 12 runs (Genomic pre-mRNA) | 10.3% | 11.0% | 0.91 (0.638) | 30.04 | 32.10 | 0.94 (0.72–1.23, 0.695) | 0.508 |
| ALSP 5 runs (Mature tx) | 11.5% | 9.9% | 1.18 (0.434) | 24.91 | 22.77 | 1.10 (0.80–1.53, 0.616) | 0.807 |
| ALSP 5 runs (Genomic pre-mRNA) | 2.6% | 3.4% | 0.74 (0.519) | 6.94 | 10.50 | 0.66 (0.32–1.36, 0.327) | 0.148 |
| Controls/AD 7 runs (Mature tx) | 50.3% | 43.9% | 1.30 (0.159) | 106.79 | 99.84 | 1.07 (0.88–1.31, 0.530) | 0.173 |

Cytoplasmic/axonal-debris structural signatures were likewise null at the droplet level: spliced exon-exon junctions (2.75% vs 2.87%, perm *p* = 0.869; ALSP 1.62% vs 1.60%, *p* = 0.401), exonic fraction (median 35.7% vs 34.9%, *p* = 0.960), ribosomal `RPS/RPL` fraction (1.28% vs 1.28%, *p* = 0.911), and mitochondrial `MT` fraction (median 2.25% vs 2.38%, *p* = 0.970; ALSP median 2.70% vs 2.86%, *p* = 0.734). There was no bacterial dose-response (*P. multocida* reads vs axonal-32 CP10K Spearman *ρ* = −0.104 overall, *ρ* = −0.085 in ALSP), and 0/32 individual genes survived BH-FDR < 0.05 in any cohort.

![Figure 2: Zoom-in on MAPT across ALSP PM-positive and matched PM-negative empty droplets](figures/fig2_mapt_alsp_zoom.png)
*Figure 2. (A) Per-run and pooled MAPT CP10K in mature transcriptome vs genomic pre-mRNA alignments. (B) 20,000-draw exact within-stratum matched permutation nulls in ALSP. (C) All 32 axonal genes in ALSP mature transcriptome showing MAPT as the sole nominal hit (1/32 expected by chance; BH-FDR = 1.00). (D) Droplet-level profile of all 9 MAPT+ ALSP PM+ empty droplets. (E) Nuclear MAPT expression by cell type in ALSP, peaking in oligodendrocytes rather than neurons.*

Zooming in on ***MAPT* in ALSP** clarifies both why it surfaced and its statistical boundaries:
- In ALSP mature-transcriptome counts, PM+ empty droplets had **8 *MAPT* UMIs across 7/313 droplets (4.98 CP10K)** vs **33 UMIs across 33/3,130 matched PM− droplets (2.04 CP10K)** (CMH OR = 2.43, nominal *p* = 0.039; exact matched permutation *p* = 0.032), concentrated in prefrontal white matter (4 vs 10 UMIs), prefrontal gray matter (3 vs 14), and parietal white matter (1 vs 1).
- However, this uptick is fragile and uncorroborated across orthogonal checks: BH-FDR across 32 genes is **1.00**; droplet-level positivity is non-significant (*p* = 0.086–0.113); removing one 2-UMI barcode (`SRR29007591:TTAGGCACAGCCCACA`, carrying 1 PM read) reduces UMI Fisher *p* from 0.028 to **0.159**; GRCh38 genomic pre-mRNA *MAPT* is completely null (2 vs 24 UMIs, OR = 0.84, *p* = 1.00); Controls/AD reverse completely (0/145 vs 17/1,450 UMIs, *p* = 0.41); 6/7 *MAPT*⁺ PM+ droplets carry zero other axonal-32 genes; and in ALSP real nuclei, *MAPT* expression is highest in **oligodendrocytes** (9.5 CP10K) rather than glutamatergic neurons (1.7 CP10K). Pan et al. do not highlight *MAPT* transcriptionally, though they note comorbid Braak stage IV phospho-tau (AT8) pathology in this 73-year-old donor.

---

## 3. Limitations and Alternative Explanations

1. **Single-case, single-batch confounding:** All 5 ALSP libraries represent one autopsy donor (24 hr PMI) processed and sequenced in one batch (`HVW3TDSX5` Lane 1, DAPI sort, lower RIN), whereas the 7 controls come from 7 separate donors sorted by Pax6/NeuN⁻ on earlier flowcells (`HF3THDSX5`/`HK7M7DSX5`). No statistical comparison across these 5 blocks can separate ALSP biology from donor/autopsy/PMI/RIN/batch effects.
2. **Unresolved source of the ambient signal:** Reagents, sample handling, and postmortem material are possible sources of the *P. multocida* reads. Their concentration in empty or low-count droplets and association with lower RIN are consistent with an ambient signal. Its source remains unresolved.
3. **Cross-study non-replication:** In the independent multi-donor *CSF1R*-ALSP cohort of Du et al. (*Nature Immunology*, 2025; `SRP577974` / `GSE295854`; 28 libraries with both CZ-ID and STAT exports across 6 ALSP and 3 control donors; `SRR33089516` absent from both exports), neither *P. multocida* (CZ-ID NT: 3 vs 3 reads, 0.0025 vs 0.0037 RPM, one-sided *p* = 0.833; STAT: 1/6 ALSP vs 0/3 control donors, one-sided *p* = 0.667; targeted *q* = 1.0) nor porcine bastrovirus (0/28 CZ-ID NT; 2 STAT counts in 1 library; *q* = 1.0) replicated across donor-level nonparametric or DESeq2 screens, indicating that the signal is not a general feature of *CSF1R*-RD/ALSP snRNA-seq datasets.
4. **snRNA-seq sensitivity ceiling:** Nuclear isolation strips intact cytoplasm and extracellular bacteria, and empty droplets have low host molecule depth (median 34 genomic / 47 mature UMIs), ruling out moderate-to-large axonal mRNA co-enrichment (All-run 95% CI upper bound OR = 1.28; ALSP = 1.53) while leaving very subtle effects beyond retrospective resolution.

---

## 4. Reproducing These Results

All statistics and both publication figures can be reproduced locally in under 15 seconds directly from the compact derived tables in `data/` (no raw SRA downloads required):

```bash
git clone https://github.com/leonfrench/alsp-microbial-exploration.git
cd alsp-microbial-exploration
pip install -r requirements.txt

# 1. Verify all core statistics, correlations, CMH tests, and 20,000-draw matched permutations
python3 scripts/01_reproduce_tables_and_stats.py

# 2. Regenerate Figure 1 and Figure 2 (requires R with ggplot2 and cowplot)
Rscript scripts/02_plot_fig1_overview.R
Rscript scripts/03_plot_fig2_mapt_zoom.R
```

See [`scripts/README.md`](scripts/README.md) for instructions on running the full raw-SRA scanning and matched empty-droplet extraction pipeline (`scripts/raw_sra_pipeline/`) from NCBI SRA (`SRP507313`).

### Repository Contents

```text
.
├── README.md                                  # This report
├── LICENSE                                    # MIT License
├── requirements.txt                           # Python dependencies
├── data/                                      # Compact verified summary & matched-droplet tables
│   ├── srp507313_12run_master_summary.tsv     # 12-run microbial, RIN/PMI/TSO, and STAT/CZ-ID table
│   ├── core_nt_qblast_verification.tsv        # 55-sequence NCBI core_nt QBLAST verification
│   ├── celltype_nuclear_enrichment.tsv        # CELLxGENE cell-type mapping for 24 exact PM+ nuclei
│   ├── all12_matched_empty_droplets.tsv.gz    # 5,038 matched empty droplets (458 PM+ vs 4,580 Neg)
│   ├── axonal_module_enrichment.tsv           # 32-gene axonal module & sub-module CMH/perm tests
│   ├── per_gene_32_axonal_tests.tsv           # Individual tests for all 32 axonal genes (tx & gen)
│   ├── structural_and_qc_signatures.tsv       # Splicing, exonic, MT, ribosomal, and matching QC
│   ├── mapt_zoom_panels/                      # Precomputed tables for Figure 2
│   └── du2025_srp577974_replication/          # Du et al. (2025) CZ-ID & STAT candidate tables (28 runs)
├── figures/
│   ├── fig1_srp507313_overview.png / .pdf     # Figure 1
│   └── fig2_mapt_alsp_zoom.png / .pdf         # Figure 2
└── scripts/
    ├── README.md                              # Local vs raw-SRA reproduction instructions
    ├── 01_reproduce_tables_and_stats.py       # Reproduces all primary report statistics
    ├── 02_plot_fig1_overview.R                # Generates Figure 1
    ├── 03_plot_fig2_mapt_zoom.R               # Generates Figure 2
    └── raw_sra_pipeline/                      # Full C++17 / minimap2 / BWA-MEM SRA pipeline scripts
```

---

## Acknowledgments, Competing Interests, and Disclaimer

Computational workflows, statistical verification scripts, and report synthesis were developed with significant assistance from **Google Antigravity** (with cloud execution on Google Colab). The author gratefully thanks **Google** for acceptance into the **Gemini for Science** program, which provided the model token allocation supporting this exploratory reanalysis, as well as the authors of Pan et al. (2024) and Du et al. (2025) for making their datasets publicly available.

**Competing interests:** L.F. serves as a scientific advisor for and holds stock options in Lighthouse Pharma, and has received consulting fees from PeopleBio Co. and GC Therapeutics Inc.

**Disclaimer:** The analyses, interpretations, and views expressed in this repository are solely those of the author acting in an independent personal capacity and do not reflect the views, policies, or positions of the author's employer, Google, or any affiliated institution.

---

## References

- **Pan, J., Fores-Martos, J., Delpirou Nouh, C., et al. (2024).** Deciphering glial contributions to *CSF1R*-related disorder via single-nuclear transcriptomic profiling: a case study. *Acta Neuropathologica Communications*, 12:139. https://doi.org/10.1186/s40478-024-01853-5 (`SRP507313` / `GSE267301`; CELLxGENE collection `7c4552fd-8a6d-4da3-9854-2dfa8baca8bf`).
- **Du, S., Zhou, Y., Li, D., et al. (2025).** Mutations in the human *CSF1R* gene impact microglia's maintenance of brain white matter integrity. *Nature Immunology*, 26, 1198–1211. https://doi.org/10.1038/s41590-025-02195-7 (`SRP577974` / `PRJNA1249385` / `GSE295854`).
- **Ge, Y., Lu, J., Puiu, D., Revsine, M., & Salzberg, S. L. (2025).** Comprehensive analysis of microbial content in whole-genome sequencing samples from The Cancer Genome Atlas project. *Science Translational Medicine*, 17(814):eads6335. https://doi.org/10.1126/scitranslmed.ads6335
