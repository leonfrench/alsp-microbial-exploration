#!/usr/bin/env Rscript
# Reproduce Figure 2: Zoom-in on MAPT in ALSP P. multocida-positive vs
# 10x spot-count-matched PM-negative empty droplets.

suppressPackageStartupMessages({
  library(ggplot2)
  library(cowplot)
  library(grid)
})

args_all <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args_all, value = TRUE)
script_dir <- if (length(script_arg) > 0) dirname(normalizePath(sub("^--file=", "", script_arg[1]))) else getwd()
repo_root <- normalizePath(file.path(script_dir, ".."))

data_dir <- file.path(repo_root, "data", "mapt_zoom_panels")
fig_dir <- file.path(repo_root, "figures")
dir.create(fig_dir, showWarnings = FALSE, recursive = TRUE)

pa <- read.delim(file.path(data_dir, "panel_a_rates.tsv"), stringsAsFactors = FALSE)
pb <- read.delim(file.path(data_dir, "panel_b_perms.tsv"), stringsAsFactors = FALSE)
pb_sum <- read.delim(file.path(data_dir, "panel_b_summary.tsv"), stringsAsFactors = FALSE)
pc <- read.delim(file.path(data_dir, "panel_c_ax32.tsv"), stringsAsFactors = FALSE)
pd <- read.delim(file.path(data_dir, "panel_d_droplets.tsv"), stringsAsFactors = FALSE)
pe <- read.delim(file.path(data_dir, "panel_e_nuclei.tsv"), stringsAsFactors = FALSE)

col_pm <- "#C84B31"
col_neg <- "#4A6FA5"
col_gen_pm <- "#D97706"

base_theme <- theme_minimal(base_size = 9.5) +
  theme(
    plot.title = element_text(face = "bold", size = 10.2, hjust = 0, margin = margin(b = 4)),
    plot.subtitle = element_text(size = 8.4, color = "#475569", hjust = 0, margin = margin(b = 5)),
    axis.title = element_text(size = 9, color = "#1E293B"),
    axis.text = element_text(size = 8.2, color = "#1E293B"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.grid.major.x = element_line(color = "#E2E8F0", linetype = "dotted"),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 8.2),
    legend.key.size = unit(0.35, "cm"),
    plot.margin = margin(6, 8, 6, 6)
  )

# Panel A
grp_levels <- rev(unique(pa$group_label[order(pa$order)]))
pa$group_label <- factor(pa$group_label, levels = grp_levels)
pa$role <- factor(pa$role, levels = c("10x matched PM-", "PM+ empty"))
pa$mode_label <- factor(pa$mode_label, levels = c("Mature transcriptome (tx MAPT)", "Genomic pre-mRNA (gen MAPT)"))

xmax_a <- 17.5
pa$cp10k_cap <- pmin(pa$cp10k, xmax_a)
pa$ci_hi_cap <- pmin(pa$ci_hi, xmax_a)
pa$is_capped <- pa$cp10k > xmax_a
pa$umi_lbl <- ifelse(pa$is_capped, sprintf("%d UMI (%.1f) ->", pa$umis, pa$cp10k), sprintf("%d", pa$umis))
pa$lbl_x <- ifelse(pa$is_capped, xmax_a - 0.35, pmin(ifelse(pa$umis > 0, pa$ci_hi_cap, 0) + 0.35, xmax_a + 0.3))
pa$lbl_col <- ifelse(pa$is_capped, "white", ifelse(pa$role == "PM+ empty", "#9B2226", "#334E68"))

annot_a <- data.frame(
  mode_label = factor(c("Mature transcriptome (tx MAPT)", "Mature transcriptome (tx MAPT)", "Genomic pre-mRNA (gen MAPT)"),
                      levels = levels(pa$mode_label)),
  x = c(11.6, 11.6, 9.5),
  y = c(2.0, 1.0, 2.0),
  label = c("OR=2.43, p=0.039\nFDR=1.00", "0 vs 17 UMIs\np=0.41 (reversed)", "OR=0.84, p=1.00\n(no enrichment)")
)

pa_uncapped <- subset(pa, !is_capped)
pa_capped <- subset(pa, is_capped)

p_a <- ggplot(pa, aes(x = cp10k_cap, y = group_label, fill = role)) +
  geom_col(position = position_dodge(width = 0.72), width = 0.66, color = "white", linewidth = 0.25) +
  geom_errorbarh(
    data = subset(pa, umis > 0),
    aes(xmin = ci_lo, xmax = ci_hi_cap, group = role),
    position = position_dodge(width = 0.72), height = 0.22, linewidth = 0.45, color = "#1E293B"
  ) +
  geom_text(
    data = pa_uncapped,
    aes(x = lbl_x, label = umi_lbl, group = role),
    position = position_dodge(width = 0.72), hjust = 0, size = 2.65, fontface = "bold",
    color = pa_uncapped$lbl_col
  ) +
  geom_label(
    data = pa_capped,
    aes(x = xmax_a - 0.3, y = as.numeric(group_label) + 0.18, label = umi_lbl),
    inherit.aes = FALSE, hjust = 1, size = 2.45, fontface = "bold",
    fill = col_pm, color = "white", label.size = 0, label.padding = unit(0.12, "lines")
  ) +
  geom_hline(yintercept = 2.5, linetype = "dashed", color = "#475569", linewidth = 0.45) +
  geom_hline(yintercept = 1.5, linetype = "dotted", color = "#94A3B8", linewidth = 0.45) +
  geom_label(
    data = annot_a, aes(x = x, y = y, label = label), inherit.aes = FALSE,
    size = 2.35, hjust = 0, vjust = 0.5, fill = "#FFFDF9", color = "#1E293B",
    label.padding = unit(0.18, "lines"), label.size = 0.25
  ) +
  facet_wrap(~ mode_label, nrow = 1) +
  scale_fill_manual(values = c("10x matched PM-" = col_neg, "PM+ empty" = col_pm),
                    breaks = c("PM+ empty", "10x matched PM-")) +
  scale_x_continuous(limits = c(0, xmax_a + 3.2), breaks = seq(0, 16, 4), expand = c(0, 0)) +
  labs(
    title = "MAPT CP10K across ALSP regions and Controls/AD (exact UMI counts labeled)",
    subtitle = "Nominal ALSP tx MAPT uptick is driven by PF wm/gm, vanishes in genomic pre-mRNA, and reverses in Controls/AD",
    x = "MAPT expression (CP10K with 95% Poisson CI)", y = NULL
  ) +
  base_theme +
  theme(
    strip.background = element_rect(fill = "#F1F5F9", color = NA),
    strip.text = element_text(face = "bold", size = 8.6, color = "#0F172A"),
    panel.spacing = unit(0.7, "lines"),
    legend.margin = margin(t = -4)
  )

# Panel B
pb$mode_label <- factor(pb$mode_label, levels = c("ALSP Mature tx MAPT (8 vs 33 UMIs)", "ALSP Genomic gen MAPT (2 vs 24 UMIs)"))
pb_sum$mode_label <- factor(pb_sum$mode_label, levels = levels(pb$mode_label))
pb_sum$lbl <- c(
  "Obs = +4.7 UMIs\nPerm p = 0.032\nDroplet p = 0.086\nDrop 1 bc: p = 0.159",
  "Obs = -0.4 UMIs\nPerm p = 1.000\n(No genomic signal)"
)
pb_sum$col_l <- c(col_pm, col_gen_pm)

p_b <- ggplot(pb, aes(x = perm_val)) +
  geom_histogram(aes(y = after_stat(density)), binwidth = 0.65, fill = "#CBD5E1", color = "#94A3B8", linewidth = 0.25) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "#475569", linewidth = 0.5) +
  geom_vline(data = pb_sum, aes(xintercept = obs_val), color = pb_sum$col_l, linewidth = 1.05) +
  geom_label(
    data = pb_sum, aes(x = Inf, y = Inf, label = lbl), inherit.aes = FALSE,
    hjust = 1.04, vjust = 1.08, size = 2.45, fill = "#FFFDF9", color = "#1E293B",
    label.padding = unit(0.22, "lines"), label.size = 0.25
  ) +
  facet_wrap(~ mode_label, ncol = 1, scales = "free_y") +
  labs(
    title = "Exact 1:10 Matched Permutation Null (ALSP)",
    subtitle = "20,000 within-stratum permutations (313 PM+ vs 3,130 Neg)",
    x = "Sum of [PM+ UMI - mean(10 Neg UMI)]", y = "Null density"
  ) +
  base_theme +
  theme(
    strip.background = element_rect(fill = "#F1F5F9", color = NA),
    strip.text = element_text(face = "bold", size = 8.4, color = "#0F172A"),
    panel.grid.major.y = element_line(color = "#E2E8F0", linetype = "dotted")
  )

# Panel C
pc$cat <- factor(pc$cat, levels = c("MAPT (FDR=1.00)", "Other ax32 (PM+ > 0)", "PM+ = 0 UMIs (n=15)"))
lbl_genes <- subset(pc, gene %in% c("MAPT", "KIF1C", "DPYSL2", "NDUFA7", "NDUFA3"))
lbl_genes$dx <- c(0.0, 0.14, 0.14, -0.05, 0.08)[match(lbl_genes$gene, c("MAPT", "KIF1C", "DPYSL2", "NDUFA7", "NDUFA3"))]
lbl_genes$dy <- c(0.18, 0.08, 0.08, 0.16, -0.15)[match(lbl_genes$gene, c("MAPT", "KIF1C", "DPYSL2", "NDUFA7", "NDUFA3"))]
lbl_genes$hj <- c(0.5, 0, 0, 0.5, 0)[match(lbl_genes$gene, c("MAPT", "KIF1C", "DPYSL2", "NDUFA7", "NDUFA3"))]

p_c <- ggplot(pc, aes(x = log2_rr, y = nlog10p, color = cat, shape = cat, size = cat)) +
  geom_vline(xintercept = 0, linetype = "dotted", color = "#64748B", linewidth = 0.45) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "#B45309", linewidth = 0.5) +
  geom_hline(yintercept = -log10(0.05 / 32), linetype = "dotdash", color = "#9B2226", linewidth = 0.5) +
  geom_point(alpha = 0.9, stroke = 0.6) +
  geom_text(
    data = lbl_genes,
    aes(x = log2_rr + dx, y = nlog10p + dy, label = gene, hjust = hj),
    inherit.aes = FALSE,
    size = ifelse(lbl_genes$gene == "MAPT", 3.0, 2.55),
    fontface = ifelse(lbl_genes$gene == "MAPT", "bold", "plain"),
    color = ifelse(lbl_genes$gene == "MAPT", "#9B2226", "#334155")
  ) +
  annotate("text", x = -2.85, y = -log10(0.05) + 0.08, label = "Nominal p=0.05", hjust = 0, size = 2.4, color = "#B45309") +
  annotate("text", x = -2.85, y = -log10(0.05 / 32) + 0.08, label = "Bonf. p=0.05/32", hjust = 0, size = 2.4, color = "#9B2226") +
  scale_color_manual(values = c("MAPT (FDR=1.00)" = col_pm, "Other ax32 (PM+ > 0)" = "#475569", "PM+ = 0 UMIs (n=15)" = "#94A3B8")) +
  scale_shape_manual(values = c("MAPT (FDR=1.00)" = 16, "Other ax32 (PM+ > 0)" = 16, "PM+ = 0 UMIs (n=15)" = 15)) +
  scale_size_manual(values = c("MAPT (FDR=1.00)" = 3.8, "Other ax32 (PM+ > 0)" = 2.3, "PM+ = 0 UMIs (n=15)" = 2.0)) +
  coord_cartesian(xlim = c(-2.95, 3.65), ylim = c(-0.08, 3.15)) +
  labs(
    title = "All 32 Axonal Genes in ALSP (tx)",
    subtitle = "1/32 crosses nominal p<0.05 (expected by chance)",
    x = "log2 Rate Ratio (PM+/Neg, +0.5)", y = "-log10 (CMH p-value)"
  ) +
  base_theme +
  theme(
    panel.grid.major.y = element_line(color = "#E2E8F0", linetype = "dotted"),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 7.4),
    legend.margin = margin(t = -4)
  ) +
  guides(color = guide_legend(nrow = 2), shape = guide_legend(nrow = 2), size = guide_legend(nrow = 2))

# Panel D
col_labs <- c("tx\nMAPT", "gen\nMAPT", "Other 31\naxonal", "PM T1\nreads (UMI)", "Host tx\nUMIs", "Spliced\nreads %", "MT\nUMI %", "Ambient\nkNN type")
row_levs <- rev(pd$droplet_label)

tiles <- list()
k <- 1
for (i in seq_len(nrow(pd))) {
  r <- pd[i, ]
  vals_txt <- c(
    as.character(r$tx_MAPT), as.character(r$gen_MAPT), r$other_ax31_txt, r$pm_txt,
    as.character(r$tx_tot_umis), sprintf("%.1f%%", r$spliced_pct), sprintf("%.1f%%", r$mt_pct), r$knn_ct
  )
  fills <- c(
    if (r$tx_MAPT >= 2) "#B91C1C" else if (r$tx_MAPT == 1) "#FCA5A5" else "#F8FAFC",
    if (r$gen_MAPT >= 1) "#FCD34D" else "#F8FAFC",
    if (r$other_ax31 >= 1) "#93C5FD" else "#F8FAFC",
    if (r$pm_reads >= 3) "#DBEAFE" else "#F8FAFC",
    if (r$tx_tot_umis >= 150) "#E2E8F0" else "#F8FAFC",
    if (r$spliced_pct >= 4) "#E0F2FE" else "#F8FAFC",
    if (r$mt_pct >= 30) "#B91C1C" else if (r$mt_pct >= 5) "#FEE2E2" else "#F8FAFC",
    if (grepl("Oligo", r$knn_ct)) "#DCFCE7" else if (grepl("neuron", r$knn_ct)) "#DBEAFE" else "#FEF3C7"
  )
  tcols <- c(
    if (r$tx_MAPT >= 2) "white" else "#1E293B",
    "#1E293B", "#1E293B", "#1E293B", "#1E293B", "#1E293B",
    if (r$mt_pct >= 30) "white" else "#1E293B", "#1E293B"
  )
  faces <- c(
    if (r$tx_MAPT > 0) "bold" else "plain",
    if (r$gen_MAPT > 0) "bold" else "plain",
    if (r$other_ax31 > 0) "bold" else "plain",
    "plain", "plain", "plain",
    if (r$mt_pct >= 30) "bold" else "plain", "plain"
  )
  for (j in seq_along(col_labs)) {
    tiles[[k]] <- data.frame(
      droplet = r$droplet_label, col = col_labs[j], txt = vals_txt[j],
      fill = fills[j], tcol = tcols[j], face = faces[j], stringsAsFactors = FALSE
    )
    k <- k + 1
  }
}
td <- do.call(rbind, tiles)
td$droplet <- factor(td$droplet, levels = row_levs)
td$col <- factor(td$col, levels = col_labs)

p_d <- ggplot(td, aes(x = col, y = droplet)) +
  geom_tile(fill = td$fill, color = "#CBD5E1", linewidth = 0.45, width = 0.96, height = 0.90) +
  geom_text(aes(label = txt), color = td$tcol, fontface = td$face, size = 2.75) +
  geom_hline(yintercept = 2.5, linetype = "dashed", color = "#0F172A", linewidth = 0.65) +
  scale_x_discrete(position = "top") +
  labs(
    title = "Droplet-Level Profile of All 9 MAPT+ ALSP PM+ Empty Droplets (Top 7: tx_MAPT+; Bottom 2: gen_MAPT-only)",
    subtitle = "0/7 tx_MAPT+ droplets have gen_MAPT; 6/7 have zero other axonal-32 genes; all 9 carry only 1 unique PM UMI; mostly glial/ambient",
    x = NULL, y = NULL
  ) +
  theme_minimal(base_size = 9.5) +
  theme(
    plot.title = element_text(face = "bold", size = 10.0, hjust = 0, margin = margin(b = 3)),
    plot.subtitle = element_text(size = 8.2, color = "#475569", hjust = 0, margin = margin(b = 8)),
    axis.text.x.top = element_text(face = "bold", size = 8.1, color = "#0F172A", lineheight = 0.95),
    axis.text.y = element_text(family = "mono", size = 8.0, color = "#1E293B"),
    panel.grid = element_blank(),
    plot.margin = margin(6, 10, 6, 6)
  )

# Panel E
pe$ct <- factor(pe$ct, levels = rev(pe$ct))
pe$lbl <- sprintf("%.1f  (%d/%d nuc)", pe$cp10k, pe$pos_nuc, pe$n_nuc)
ct_cols <- c(
  "Oligodendrocyte" = "#2D6A4F", "Astrocyte" = "#D97706",
  "Inhib. interneuron" = "#3B82F6", "Glut. neuron" = "#6366F1", "OPC" = "#94A3B8"
)

p_e <- ggplot(pe, aes(x = cp10k, y = ct, fill = ct)) +
  geom_col(width = 0.62, color = "white", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.22, linewidth = 0.5, color = "#1E293B") +
  geom_text(aes(x = ci_hi + 0.45, label = lbl), hjust = 0, size = 2.65, color = "#1E293B") +
  scale_fill_manual(values = ct_cols, guide = "none") +
  scale_x_continuous(limits = c(0, 21.5), breaks = seq(0, 16, 4), expand = c(0, 0)) +
  labs(
    title = "ALSP Nuclear MAPT by Cell Type",
    subtitle = "MAPT is highest in oligodendrocytes, not neurons",
    x = "Nuclear MAPT CP10K (95% Poisson CI)", y = NULL
  ) +
  base_theme +
  theme(plot.margin = margin(6, 8, 6, 10))

top_row <- plot_grid(p_a, p_b, p_c, nrow = 1, rel_widths = c(1.55, 0.95, 0.92), labels = c("A", "B", "C"), label_size = 13, label_fontface = "bold")
bot_row <- plot_grid(p_d, p_e, nrow = 1, rel_widths = c(2.05, 1.05), labels = c("D", "E"), label_size = 13, label_fontface = "bold")

header <- ggdraw() +
  draw_label(
    "Zoom-In on MAPT in Pasteurella multocida-Positive Empty Droplets (SRP507313 / Pan et al. 2024)",
    fontface = "bold", size = 13.5, x = 0.015, y = 0.72, hjust = 0, color = "#0F172A"
  ) +
  draw_label(
    "Nominal ALSP mature-tx MAPT uptick (8 vs 33 UMIs; OR=2.43, p=0.039, BH-FDR=1.00) does not replicate in genomic pre-mRNA, reverses in Controls/AD (0 vs 17), lacks co-expressed axonal genes, and drops to p=0.16 on removing 1 droplet.",
    size = 8.6, x = 0.015, y = 0.25, hjust = 0, color = "#475569"
  )

final_plot <- plot_grid(header, top_row, bot_row, ncol = 1, rel_heights = c(0.11, 1.02, 0.94)) +
  theme(plot.background = element_rect(fill = "white", color = NA))

pdf(file.path(fig_dir, "fig2_mapt_alsp_zoom.pdf"), width = 16.5, height = 10.6, bg = "white")
print(final_plot)
dev.off()
cat("Saved Figure 2 PDF to", file.path(fig_dir, "fig2_mapt_alsp_zoom.pdf"), "\n")
