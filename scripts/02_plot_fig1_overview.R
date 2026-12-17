#!/usr/bin/env Rscript
# Reproduce Figure 1: SRP507313 microbial overview, compartment depletion,
# RIN/batch confounding, and porcine bastrovirus TSO reference artifact.

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(grid)
})

# Resolve repo root relative to this script (portable across machines)
args_all <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(script_arg) > 0) dirname(normalizePath(sub("^--file=", "", script_arg[1]))) else getwd()
repo_root <- normalizePath(file.path(script_dir, ".."))

data_dir <- file.path(repo_root, "data")
fig_dir <- file.path(repo_root, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

ms <- read.delim(file.path(data_dir, "srp507313_12run_master_summary.tsv"), stringsAsFactors = FALSE)

col_alsp <- "#C84B31"
col_ctl  <- "#3B6E9C"
col_ad   <- "#6C8EAD"
col_czid <- "#1E293B"
col_stat <- "#D97706"

base_theme <- theme_minimal(base_size = 9.5) +
  theme(
    plot.title = element_text(face = "bold", size = 10.2, hjust = 0, margin = margin(b = 3)),
    plot.subtitle = element_text(size = 8.3, color = "#475569", hjust = 0, margin = margin(b = 6)),
    axis.title = element_text(size = 9.0, color = "#1E293B"),
    axis.text = element_text(size = 8.2, color = "#1E293B"),
    panel.grid.minor = element_blank(),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 8.1),
    legend.key.size = unit(0.35, "cm"),
    plot.margin = margin(6, 10, 6, 6)
  )

# ==============================================================================
# PANEL A: Per-run P. multocida Tier 1 RPM vs CZ-ID/SeqtoID RPM & NCBI STAT CPM
# ==============================================================================
ms$grp_clean <- ifelse(ms$disease_group == "ALSP", "ALSP (1 donor, FC 705 L1)",
                ifelse(ms$disease_group == "AD", "AD control (FC 617 L2)", "Healthy control (FC 617/644)"))
ms$grp_clean <- factor(ms$grp_clean, levels = c("ALSP (1 donor, FC 705 L1)", "AD control (FC 617 L2)", "Healthy control (FC 617/644)"))

# Order ALSP runs (by RPM desc) then Controls/AD (by RPM desc)
ms_alsp <- ms[ms$alsp_group == "ALSP", ]
ms_alsp <- ms_alsp[order(-ms_alsp$pm_t1_rpm), ]
ms_ctl  <- ms[ms$alsp_group != "ALSP", ]
ms_ctl  <- ms_ctl[order(-ms_ctl$pm_t1_rpm), ]
ms_ord  <- rbind(ms_alsp, ms_ctl)
ms_ord$run_lbl <- sprintf("%s (RIN %.1f)", ms_ord$h5ad_sample, ms_ord$rin)
ms_ord$run_lbl <- factor(ms_ord$run_lbl, levels = rev(ms_ord$run_lbl))

pts_cz <- data.frame(run_lbl = ms_ord$run_lbl, val = ms_ord$prior_czid_rpm, src = "CZ-ID / SeqtoID RPM")
pts_st <- data.frame(run_lbl = ms_ord$run_lbl, val = ms_ord$prior_stat_cpm, src = "NCBI STAT CPM")

r_cz <- cor(ms$pm_t1_rpm, ms$prior_czid_rpm)

p_a <- ggplot(ms_ord, aes(x = pm_t1_rpm, y = run_lbl, fill = grp_clean)) +
  geom_col(width = 0.68, alpha = 0.88, color = "white", linewidth = 0.25) +
  geom_point(
    data = pts_cz, aes(x = val, y = run_lbl, shape = src),
    inherit.aes = FALSE, size = 2.4, color = "#0F172A", fill = "#0F172A", stroke = 0.6
  ) +
  geom_point(
    data = pts_st, aes(x = val, y = run_lbl, shape = src),
    inherit.aes = FALSE, size = 2.6, color = "#0F172A", fill = "#FBBF24", stroke = 0.75
  ) +
  geom_hline(yintercept = 7.5, linetype = "dashed", color = "#475569", linewidth = 0.45) +
  annotate(
    "label", x = 3.55, y = 2.3, hjust = 1, vjust = 0.5, size = 2.5,
    fill = "#FFFDF9", color = "#1E293B", label.size = 0.25, label.padding = unit(0.22, "lines"),
    label = sprintf("Tier 1 vs CZ-ID/SeqtoID:\nPearson r = %.4f\nAll 7 controls have 15-121\nverified P. multocida reads\n(STAT reported 0 in controls)", r_cz)
  ) +
  scale_fill_manual(values = c(
    "ALSP (1 donor, FC 705 L1)" = col_alsp,
    "AD control (FC 617 L2)" = col_ad,
    "Healthy control (FC 617/644)" = col_ctl
  )) +
  scale_shape_manual(
    values = c("CZ-ID / SeqtoID RPM" = 21, "NCBI STAT CPM" = 24),
    guide = guide_legend(
      nrow = 1, order = 2,
      override.aes = list(fill = c("#0F172A", "#FBBF24"), color = "#0F172A", size = 2.6)
    )
  ) +
  scale_x_continuous(limits = c(0, 3.75), breaks = seq(0, 3.5, 0.5), expand = c(0, 0)) +
  labs(
    title = "P. multocida Abundance Across All 12 Runs",
    subtitle = "Strict Tier-1 screen (bars) vs prior CZ-ID/SeqtoID & NCBI STAT; ALSP runs share 1 donor & 1 flowcell lane",
    x = "Reads per million spots (RPM / CPM)", y = NULL
  ) +
  base_theme +
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(color = "#E2E8F0", linetype = "dotted"),
    legend.box = "vertical",
    legend.margin = margin(t = -3),
    legend.spacing.y = unit(0.05, "cm")
  ) +
  guides(fill = guide_legend(nrow = 2, order = 1))

# ==============================================================================
# PANEL B: Compartment Depletion — All Valid Spots vs P. multocida Tier-1 Reads
# ==============================================================================
pm_empty <- sum(ms$pm_t1_empty_lt50)
pm_low   <- sum(ms$pm_t1_low50_399)
pm_nuc   <- sum(ms$pm_t1_nuc_ge400)
pm_val   <- pm_empty + pm_low + pm_nuc

# PM-read-weighted baseline nuclear spot share across the same runs (77.0% nuclear vs 23.0% non-nuclear)
pm_val_per_run <- ms$pm_t1_empty_lt50 + ms$pm_t1_low50_399 + ms$pm_t1_nuc_ge400
pct_nuc_bg <- 100 * sum(pm_val_per_run * ms$frac_valid_spots_in_top_h5ad) / sum(pm_val_per_run)
pct_non_bg <- 100 - pct_nuc_bg

comp_df <- data.frame(
  bar = factor(
    c("Baseline valid spots\n(PM-weighted runs)", "Baseline valid spots\n(PM-weighted runs)",
      "P. multocida Tier 1\n(1,480 valid-CB reads)", "P. multocida Tier 1\n(1,480 valid-CB reads)", "P. multocida Tier 1\n(1,480 valid-CB reads)"),
    levels = c("Baseline valid spots\n(PM-weighted runs)", "P. multocida Tier 1\n(1,480 valid-CB reads)")
  ),
  compartment = factor(
    c("Real human nuclei (>=400 UMI / H5AD)", "Empty / non-nuclear (<50 UMI or non-H5AD)",
      "Real human nuclei (>=400 UMI / H5AD)", "Low-count debris (50-399 UMI)", "Empty / non-nuclear (<50 UMI or non-H5AD)"),
    levels = c("Empty / non-nuclear (<50 UMI or non-H5AD)", "Low-count debris (50-399 UMI)", "Real human nuclei (>=400 UMI / H5AD)")
  ),
  pct = c(pct_nuc_bg, pct_non_bg, 100 * pm_nuc / pm_val, 100 * pm_low / pm_val, 100 * pm_empty / pm_val),
  lbl = c(
    sprintf("%.1f%%", pct_nuc_bg), sprintf("%.1f%%", pct_non_bg),
    sprintf("%.1f%% (72)", 100 * pm_nuc / pm_val),
    sprintf("%.1f%% (365)", 100 * pm_low / pm_val),
    sprintf("%.1f%% (1,043)", 100 * pm_empty / pm_val)
  )
)

p_b <- ggplot(comp_df, aes(x = bar, y = pct, fill = compartment)) +
  geom_col(width = 0.56, color = "white", linewidth = 0.4) +
  geom_text(
    aes(label = ifelse(pct >= 6, lbl, "")),
    position = position_stack(vjust = 0.5), size = 2.75, fontface = "bold", color = "white"
  ) +
  annotate(
    "text", x = 2, y = 2.4, label = "4.9% (72; 24 exact)",
    size = 2.35, fontface = "bold", color = "white"
  ) +
  annotate(
    "label", x = 1.5, y = 109.5, hjust = 0.5, vjust = 0.5, size = 2.45,
    fill = "#FFF3F0", color = "#9B2226", label.size = 0.25, label.padding = unit(0.22, "lines"),
    label = "95.1% in empty/low-count droplets (~70x empty-vs-nuclear concentration; p < 1e-300)\n0 / 2,018 published microglia carry a Tier-1 P. multocida read"
  ) +
  scale_fill_manual(values = c(
    "Empty / non-nuclear (<50 UMI or non-H5AD)" = "#C84B31",
    "Low-count debris (50-399 UMI)" = "#E09F3E",
    "Real human nuclei (>=400 UMI / H5AD)" = "#2D6A4F"
  )) +
  scale_y_continuous(limits = c(0, 121), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(
    title = "Extreme Depletion of P. multocida in Real Nuclei",
    subtitle = "P. multocida reads partition overwhelmingly into empty/ambient GEM droplets",
    x = NULL, y = "Percentage of valid-barcode reads (%)"
  ) +
  base_theme +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color = "#E2E8F0", linetype = "dotted"),
    legend.margin = margin(t = -3)
  ) +
  guides(fill = guide_legend(ncol = 1))

# ==============================================================================
# PANEL C: P. multocida Tier 1 RPM vs Tissue RIN (Confounding Within Controls Too)
# ==============================================================================
rho_all_rin <- cor.test(ms$pm_t1_rpm, ms$rin, method = "spearman", exact = FALSE)
ctl_sub <- ms[ms$alsp_group != "ALSP", ]
rho_ctl_rin <- cor.test(ctl_sub$pm_t1_rpm, ctl_sub$rin, method = "spearman", exact = FALSE)

ms$pt_lbl <- ifelse(ms$h5ad_sample %in% c("ALSP PAR wm", "ALSP PF gm", "ALSP OCC wm", "Control 4", "Control 5"),
                    ms$h5ad_sample, "")
ms$dx_c <- ifelse(ms$h5ad_sample == "ALSP PAR wm", -0.06,
           ifelse(ms$h5ad_sample == "Control 4", 0.08,
           ifelse(ms$h5ad_sample == "Control 5", -0.07,
           ifelse(ms$h5ad_sample == "ALSP OCC wm", -0.04, 0.08))))
ms$dy_c <- ifelse(ms$h5ad_sample == "ALSP PAR wm", 0.22,
           ifelse(ms$h5ad_sample == "Control 4", 0.16,
           ifelse(ms$h5ad_sample == "Control 5", 0.18,
           ifelse(ms$h5ad_sample == "ALSP OCC wm", -0.34, 0.12))))
ms$hj_c <- ifelse(ms$h5ad_sample %in% c("ALSP PAR wm", "Control 5"), 1, 0)

p_c <- ggplot(ms, aes(x = rin, y = pm_t1_rpm, color = grp_clean, shape = grp_clean)) +
  geom_smooth(data = ctl_sub, aes(x = rin, y = pm_t1_rpm), inherit.aes = FALSE,
              method = "lm", se = FALSE, linetype = "dashed", color = col_ctl, linewidth = 0.65, alpha = 0.8) +
  geom_point(size = 3.2, alpha = 0.92, stroke = 0.7) +
  geom_text(
    data = subset(ms, pt_lbl != ""),
    aes(x = rin + dx_c, y = pm_t1_rpm + dy_c, label = pt_lbl, hjust = hj_c),
    size = 2.55, show.legend = FALSE, fontface = "bold"
  ) +
  annotate(
    "label", x = 6.75, y = 3.55, hjust = 1, vjust = 1, size = 2.45,
    fill = "#FFFDF9", color = "#1E293B", label.size = 0.25, label.padding = unit(0.22, "lines"),
    label = sprintf(
      "All 12 runs: rho = %.3f (p = %.4f)\nControls/AD only (n=7): rho = %.3f (p = %.3f)\nControl 4 (RIN 5.0) > ALSP PAR wm (RIN 6.2)",
      rho_all_rin$estimate, rho_all_rin$p.value, rho_ctl_rin$estimate, rho_ctl_rin$p.value
    )
  ) +
  scale_color_manual(values = c(
    "ALSP (1 donor, FC 705 L1)" = col_alsp,
    "AD control (FC 617 L2)" = col_ad,
    "Healthy control (FC 617/644)" = col_ctl
  )) +
  scale_shape_manual(values = c(
    "ALSP (1 donor, FC 705 L1)" = 16,
    "AD control (FC 617 L2)" = 17,
    "Healthy control (FC 617/644)" = 15
  )) +
  scale_x_continuous(limits = c(3.9, 6.9), breaks = seq(4.0, 6.5, 0.5)) +
  scale_y_continuous(limits = c(-0.08, 3.85), breaks = seq(0, 3.5, 0.5)) +
  labs(
    title = "P. multocida Tracks Low Tissue RIN & Batch",
    subtitle = "Inverse RIN correlation holds even inside the 7 non-ALSP controls alone (dashed line)",
    x = "Tissue RNA Integrity Number (RIN)", y = "P. multocida Tier-1 RPM"
  ) +
  base_theme +
  theme(
    panel.grid.major = element_line(color = "#E2E8F0", linetype = "dotted"),
    legend.margin = margin(t = -3)
  ) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

# ==============================================================================
# PANEL D: Porcine Bastrovirus False Positive — 10x TSO Read-Through vs RIN
# ==============================================================================
rho_tso <- cor.test(ms$tso_pct, ms$rin, method = "spearman", exact = FALSE)
ms$pt_lbl_d <- ifelse(ms$h5ad_sample %in% c("ALSP PF wm", "ALSP PAR wm", "Control 4", "Control 5"),
                      ms$h5ad_sample, "")
ms$dx_d <- ifelse(ms$h5ad_sample == "Control 5", -0.08,
           ifelse(ms$h5ad_sample == "ALSP PAR wm", 0.02, 0.08))
ms$dy_d <- ifelse(ms$h5ad_sample == "ALSP PF wm", 2.0,
           ifelse(ms$h5ad_sample == "Control 4", 2.2,
           ifelse(ms$h5ad_sample == "ALSP PAR wm", 2.6, 2.2)))
ms$hj_d <- ifelse(ms$h5ad_sample == "Control 5", 1,
           ifelse(ms$h5ad_sample == "ALSP PAR wm", 0.5, 0))

p_d <- ggplot(ms, aes(x = rin, y = tso_pct, color = grp_clean, shape = grp_clean)) +
  geom_smooth(aes(x = rin, y = tso_pct), inherit.aes = FALSE,
              method = "lm", se = TRUE, color = "#475569", fill = "#E2E8F0", linewidth = 0.7) +
  geom_point(size = 3.2, alpha = 0.92, stroke = 0.7) +
  geom_text(
    data = subset(ms, pt_lbl_d != ""),
    aes(x = rin + dx_d, y = tso_pct + dy_d, label = pt_lbl_d, hjust = hj_d),
    size = 2.55, show.legend = FALSE, fontface = "bold"
  ) +
  annotate(
    "label", x = 6.80, y = 41.5, hjust = 1, vjust = 1, size = 2.45,
    fill = "#F8FAFC", color = "#0F172A", label.size = 0.25, label.padding = unit(0.24, "lines"),
    label = sprintf(
      "TSO%% vs RIN: rho = %.3f (p = %.5f)\n1,776 / 1,776 PBV alignments hit only\nMK387176.1 nt 1-54 (untrimmed 30 bp TSO\nat nt 8-37); 0 non-TSO viral reads in 1.69B spots",
      rho_tso$estimate, rho_tso$p.value
    )
  ) +
  scale_color_manual(values = c(
    "ALSP (1 donor, FC 705 L1)" = col_alsp,
    "AD control (FC 617 L2)" = col_ad,
    "Healthy control (FC 617/644)" = col_ctl
  )) +
  scale_shape_manual(values = c(
    "ALSP (1 donor, FC 705 L1)" = 16,
    "AD control (FC 617 L2)" = 17,
    "Healthy control (FC 617/644)" = 15
  )) +
  scale_x_continuous(limits = c(3.9, 6.9), breaks = seq(4.0, 6.5, 0.5)) +
  scale_y_continuous(limits = c(4, 43), breaks = seq(5, 40, 5)) +
  labs(
    title = "Porcine Bastrovirus Refuted: Untrimmed TSO Artifact",
    subtitle = "Low RIN inflates 10x TSO read-through, generating spurious hits to GenBank MK387176.1",
    x = "Tissue RNA Integrity Number (RIN)", y = "Library 10x TSO read-through (%)"
  ) +
  base_theme +
  theme(
    panel.grid.major = element_line(color = "#E2E8F0", linetype = "dotted"),
    legend.margin = margin(t = -3)
  ) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2))

# ==============================================================================
# ASSEMBLE 2x2 FIGURE 1
# ==============================================================================
top_row <- plot_grid(p_a, p_b, nrow = 1, rel_widths = c(1.25, 0.95), labels = c("A", "B"), label_size = 13, label_fontface = "bold")
bot_row <- plot_grid(p_c, p_d, nrow = 1, rel_widths = c(1.0, 1.0), labels = c("C", "D"), label_size = 13, label_fontface = "bold")

header <- ggdraw() +
  draw_label(
    "Exploratory Microbial Analysis of SRP507313 (Pan et al., Acta Neuropathologica Communications 2024)",
    fontface = "bold", size = 13.0, x = 0.015, y = 0.72, hjust = 0, color = "#0F172A"
  ) +
  draw_label(
    "Full-depth exploratory screen of 1.69 billion spots across 12 snRNA-seq libraries: P. multocida reads are sequence-authentic yet 95.1% non-nuclear and tightly RIN/batch-confounded; porcine bastrovirus is a 100% TSO artifact.",
    size = 8.3, x = 0.015, y = 0.25, hjust = 0, color = "#475569"
  )

fig1 <- plot_grid(header, top_row, bot_row, ncol = 1, rel_heights = c(0.11, 1.05, 0.98)) +
  theme(plot.background = element_rect(fill = "white", color = NA))

pdf(file.path(fig_dir, "fig1_srp507313_overview.pdf"), width = 14.5, height = 10.2, bg = "white")
print(fig1)
dev.off()
cat("Saved Figure 1 PDF to", file.path(fig_dir, "fig1_srp507313_overview.pdf"), "\n")
