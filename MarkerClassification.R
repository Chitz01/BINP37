# ==============================================================================
# MARKER CLASSIFICATION & DOWNSTREAM ANALYSIS
# Extends the ridge-plot section above.
#
# Three marker categories are handled differently:
#
#   (A) NORMAL       — 19_PE, 15_APC, 17_PE
#       Hard min/max intensity cut-offs are applied directly.
#
#   (B) BIMODAL      — 5_PE
#       Average across files if >1 source, locate the second-peak
#       maximum via kernel density, then Z-score (log1p-based) and plot.
#
#   (C) SKEWED       — everything else
#       Average across files if >1 source, log1p-transform,
#       Z-score standardise, and plot.
#
# For (B) and (C) the Z-score plot replaces the raw intensity plot as
# the primary diagnostic.  Cutoffs derived later should be applied in
# Z-score space (or back-transformed to intensity space as needed).
# ==============================================================================

library(scales)
library(tibble)

# ----------------------------------------------------------
# 0. Marker classification
# ----------------------------------------------------------
normal_markers  <- c("19_PE", "15_APC", "17_PE")
bimodal_markers <- c("5_PE")
skewed_markers  <- setdiff(
  as.character(present_markers),
  c(normal_markers, bimodal_markers)
)

cat("\n===== Marker classification =====\n")
cat("Normal  :", paste(normal_markers [normal_markers  %in% present_markers], collapse = ", "), "\n")
cat("Bimodal :", paste(bimodal_markers[bimodal_markers %in% present_markers], collapse = ", "), "\n")
cat("Skewed  :", paste(skewed_markers,  collapse = ", "), "\n\n")

# ----------------------------------------------------------
# 1. Normal markers: gate plots + filtered CSV export
#
#  Columns in CSV (spreadsheet letter = column position):
#    A = Image           col 0
#    B = Object ID       col 1  (unique cell identifier)
#    E = Classification  col 4
#    H = Centroid X um   col 7
#    I = Centroid Y um   col 8
#    + the Cell:...mean column for that marker (renamed)
# ----------------------------------------------------------
normal_cutoffs <- list(
  "19_PE"  = c(18,  30),
  "15_APC" = c(20,  30),
  "17_PE"  = c(50, 150)
)

normal_dir <- file.path(data_dir, "normal_markers")
if (!dir.exists(normal_dir)) dir.create(normal_dir)

cat("--- NORMAL markers: intensity gate plots + filtered CSV ---\n")

for (mk in normal_markers) {
  
  if (!(mk %in% present_markers)) {
    cat("  [SKIP]", mk, "-- not found in data\n"); next
  }
  
  df_mk  <- combined %>% filter(marker == mk)
  cuts   <- normal_cutoffs[[mk]]
  lo     <- cuts[1]; hi <- cuts[2]
  mk_col <- marker_color[as.character(mk)]
  
  df_mk  <- df_mk %>% mutate(gated = value >= lo & value <= hi)
  pct_in <- round(100 * mean(df_mk$gated), 1)
  
  # ---- Plot -----------------------------------------------
  p_norm <- ggplot(df_mk, aes(x = value, fill = gated, colour = gated)) +
    geom_density(alpha = 0.45, linewidth = 0.8) +
    geom_vline(xintercept = c(lo, hi),
               linetype = "dashed", colour = "grey20", linewidth = 0.7) +
    annotate("rect",
             xmin = lo, xmax = hi, ymin = -Inf, ymax = Inf,
             fill = mk_col, alpha = 0.08) +
    annotate("text",
             x = mean(c(lo, hi)), y = Inf,
             label = paste0(pct_in, "% in gate"),
             vjust = 1.5, size = 3.5, colour = "grey25") +
    scale_fill_manual(
      values = c("TRUE" = mk_col, "FALSE" = "grey60"),
      labels = c("TRUE" = "In gate", "FALSE" = "Out"),
      name   = NULL) +
    scale_colour_manual(
      values = c("TRUE" = mk_col, "FALSE" = "grey60"),
      guide  = "none") +
    labs(
      title    = paste("Normal distribution -- intensity gate:", mk),
      subtitle = paste0("Gate: [", lo, " -- ", hi, "]   |   ",
                        pct_in, "% of cells retained"),
      x = "Intensity (Cell: mean)", y = "Density",
      caption = "Dashed lines = gate boundaries"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title    = element_text(face = "bold", size = 14, colour = mk_col),
      plot.subtitle = element_text(size = 9,   colour = "grey30"),
      plot.caption  = element_text(size = 7.5, colour = "grey50", face = "italic"),
      panel.grid.minor = element_blank()
    )
  
  print(p_norm)
  
  safe_name <- gsub("[^A-Za-z0-9_.-]", "_", mk)
  ggsave(file.path(normal_dir, paste0("normal_gate_", safe_name, ".pdf")),
         p_norm, width = 8, height = 5, device = "pdf")
  cat("  Plot saved: normal_gate_", safe_name, ".pdf",
      " [gate:", lo, "--", hi, "|", pct_in, "% in]\n", sep = "")
}

# ----------------------------------------------------------
# 2. Helper: pool / average + log1p + Z-score
#
#  FIX 1: previous code used group_by(cell_id) but 'cell_id'
#  does not exist. Each row in 'combined' is one cell from
#  one file. For multi-source markers we average by row
#  position within each file (cells are in the same order
#  across files for the same marker), then Z-score.
# ----------------------------------------------------------
compute_zscore <- function(mk) {
  df_mk   <- combined %>% filter(marker == mk)
  n_files <- n_distinct(df_mk$file)
  
  if (n_files > 1) {
    # Average value at each row position across files
    avg_vals <- df_mk %>%
      group_by(file) %>%
      mutate(row_in_file = row_number()) %>%
      ungroup() %>%
      group_by(row_in_file) %>%
      summarise(value_mean = mean(value, na.rm = TRUE), .groups = "drop") %>%
      pull(value_mean)
  } else {
    avg_vals <- df_mk$value
  }
  
  log_v  <- log1p(avg_vals)
  mu_log <- mean(log_v, na.rm = TRUE)
  sd_log <- sd(log_v,   na.rm = TRUE)
  
  list(
    value     = avg_vals,
    log_value = log_v,
    zscore    = (log_v - mu_log) / sd_log,
    mu_log    = mu_log,
    sd_log    = sd_log,
    n_cells   = length(avg_vals),
    n_files   = n_files
  )
}

# ----------------------------------------------------------
# 3. Skewed markers: log1p -> Z-score -> plot with cutoffs
#
#  Per-marker Z-score cutoffs:
#    (-2,  +2) : 1_APC, 13_FITC, 16_APC, 19_APC, 8_APC, 11_APC
#    (-1.5,+2) : 3_FITC, 5_FITC, 9_FITC, 10_FITC, 8_FITC,
#                11_PE, 6_FITC, 15_PE, 11_FITC
#    (-1,  +1) : 4_PE
#    (-1,  +2) : 21_APC
#    (-1.5,+1.5): 14_APC
# ----------------------------------------------------------
skewed_cutoffs <- list(
  "1_APC"   = c(-2,   2),
  "13_FITC" = c(-2,   2),
  "16_APC"  = c(-2,   2),
  "19_APC"  = c(-2,   2),
  "8_APC"   = c(-2,   2),
  "11_APC"  = c(-2,   2),
  "3_FITC"  = c(-1.5, 2),
  "5_FITC"  = c(-1.5, 2),
  "9_FITC"  = c(-1.5, 2),
  "10_FITC" = c(-1.5, 2),
  "8_FITC"  = c(-1.5, 2),
  "11_PE"   = c(-1.5, 2),
  "6_FITC"  = c(-1.5, 2),
  "15_PE"   = c(-1.5, 2),
  "11_FITC" = c(-1.5, 2),
  "4_PE"    = c(-1,   1),
  "21_APC"  = c(-1,   2),
  "14_APC"  = c(-1.5, 1.5)
)

skewed_dir <- file.path(data_dir, "skewed_markers")
if (!dir.exists(skewed_dir)) dir.create(skewed_dir)

zscore_list    <- list()
zscore_summary <- list()

cat("\n--- SKEWED markers: log1p -> Z-score with cutoffs ---\n")

for (mk in skewed_markers) {
  
  if (!(mk %in% present_markers)) {
    cat("  [SKIP]", mk, "\n"); next
  }
  
  res    <- compute_zscore(mk)
  zscore_list[[mk]] <- res
  mk_col <- marker_color[as.character(mk)]
  
  cuts   <- skewed_cutoffs[[mk]]
  lo_z   <- cuts[1]; hi_z <- cuts[2]
  
  # Cells inside the Z-score cutoff window
  pct_in <- round(100 * mean(res$zscore >= lo_z &
                               res$zscore <= hi_z, na.rm = TRUE), 1)
  
  mu_z <- round(mean(res$zscore, na.rm = TRUE), 4)
  sd_z <- round(sd(  res$zscore, na.rm = TRUE), 4)
  
  # Display limits: use cutoffs + 20% padding so tails visible
  x_range <- hi_z - lo_z
  x_pad   <- x_range * 0.20
  x_lims  <- c(lo_z - x_pad, hi_z + x_pad)
  
  # Nice breaks spanning the display window
  x_breaks <- seq(floor(x_lims[1]), ceiling(x_lims[2]), by = 0.5)
  
  p_skew <- ggplot(data.frame(zscore = res$zscore), aes(x = zscore)) +
    # Shaded region between cutoffs
    annotate("rect",
             xmin = lo_z, xmax = hi_z, ymin = -Inf, ymax = Inf,
             fill = mk_col, alpha = 0.08) +
    geom_density(fill = mk_col, colour = mk_col,
                 alpha = 0.40, linewidth = 0.8) +
    geom_histogram(aes(y = after_stat(density)),
                   fill = mk_col, colour = NA, alpha = 0.15, bins = 80) +
    # Cutoff lines
    geom_vline(xintercept = c(lo_z, hi_z),
               linetype = "dashed", colour = "grey20", linewidth = 0.7) +
    # Z = 0 reference
    geom_vline(xintercept = 0,
               linetype = "dotted", colour = "grey50", linewidth = 0.5) +
    annotate("text", x = lo_z, y = Inf,
             label = paste0("Z=", lo_z),
             hjust = 1.08, vjust = 1.8, size = 3.2, colour = "grey20") +
    annotate("text", x = hi_z, y = Inf,
             label = paste0("Z=+", hi_z),
             hjust = -0.08, vjust = 1.8, size = 3.2, colour = "grey20") +
    annotate("text",
             x = mean(c(lo_z, hi_z)), y = Inf,
             label = paste0(pct_in, "% in gate"),
             hjust = 0.5, vjust = 3.5, size = 3.2, colour = "grey25") +
    scale_x_continuous(limits = x_lims, breaks = x_breaks) +
    labs(
      title    = paste("Skewed (log1p Z-score):", mk),
      subtitle = paste0(
        "Files: ", res$n_files, "   |   n cells: ", res$n_cells,
        "   |   mean Z = ", mu_z, "   |   SD Z = ", sd_z,
        "\nCutoff: [", lo_z, ", +", hi_z, "]   |   ",
        pct_in, "% of cells retained",
        if (res$n_files > 1)
          "\n(Intensities averaged across files before transform)" else ""
      ),
      x = "Z-score  [log1p(intensity)]", y = "Density",
      caption = "Dashed lines = Z-score cutoffs. Shaded = retained cells. Dotted = Z=0."
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title    = element_text(face = "bold", size = 14, colour = mk_col),
      plot.subtitle = element_text(size = 8.5, colour = "grey30",
                                   lineheight = 1.4),
      plot.caption  = element_text(size = 7.5, colour = "grey50",
                                   face = "italic"),
      panel.grid.minor = element_blank(),
      axis.text.x      = element_text(size = 8)
    )
  
  print(p_skew)
  
  safe_name <- gsub("[^A-Za-z0-9_.-]", "_", mk)
  ggsave(file.path(skewed_dir, paste0("skewed_zscore_", safe_name, ".pdf")),
         p_skew, width = 8, height = 5, device = "pdf")
  cat("  Saved: skewed_zscore_", safe_name, ".pdf",
      "  cutoff [", lo_z, ", +", hi_z, "]",
      "  ", pct_in, "% in\n", sep = "")
  
  zscore_summary[[mk]] <- data.frame(
    marker    = mk, type = "skewed",
    n_cells   = res$n_cells, n_sources = res$n_files,
    cutoff_lo = lo_z, cutoff_hi = hi_z,
    pct_in    = pct_in,
    raw_mean  = round(mean(res$value, na.rm = TRUE), 3),
    raw_sd    = round(sd(  res$value, na.rm = TRUE), 3),
    log_mean  = round(res$mu_log, 4), log_sd = round(res$sd_log, 4),
    z_mean    = mu_z, z_sd = sd_z
  )
}

# ----------------------------------------------------------
# 4. Bimodal marker: 5_PE   cutoff = (-0.8, +2)
# ----------------------------------------------------------
bimodal_cutoffs <- list(
  "5_PE" = c(-0.8, 2)
)

bimodal_dir <- file.path(data_dir, "bimodal_markers")
if (!dir.exists(bimodal_dir)) dir.create(bimodal_dir)

cat("\n--- BIMODAL marker (5_PE): peak detection + Z-score cutoff ---\n")

for (mk in bimodal_markers) {
  
  if (!(mk %in% present_markers)) {
    cat("  [SKIP]", mk, "\n"); next
  }
  
  res    <- compute_zscore(mk)
  zscore_list[[mk]] <- res
  mk_col <- marker_color[as.character(mk)]
  
  cuts  <- bimodal_cutoffs[[mk]]
  lo_z  <- cuts[1]; hi_z <- cuts[2]
  pct_in <- round(100 * mean(res$zscore >= lo_z &
                               res$zscore <= hi_z, na.rm = TRUE), 1)
  
  # Peak detection on Z-score space
  bw_val  <- bw.SJ(res$zscore)
  dens    <- density(res$zscore, bw = bw_val, n = 2048)
  dens_df <- data.frame(x = dens$x, y = dens$y)
  
  is_peak <- c(FALSE,
               dens$y[-c(1,2)] > dens$y[-c(1, length(dens$y))] &
                 dens$y[-c(1,2)] > dens$y[-c(length(dens$y)-1,
                                             length(dens$y))],
               FALSE)
  peaks <- dens_df[is_peak, ] %>% arrange(desc(y))
  
  if (nrow(peaks) < 2) {
    cat("  WARNING: fewer than 2 peaks -- widening bandwidth\n")
    dens    <- density(res$zscore, bw = bw_val * 3, n = 2048)
    dens_df <- data.frame(x = dens$x, y = dens$y)
    is_peak <- c(FALSE,
                 dens$y[-c(1,2)] > dens$y[-c(1, length(dens$y))] &
                   dens$y[-c(1,2)] > dens$y[-c(length(dens$y)-1,
                                               length(dens$y))],
                 FALSE)
    peaks <- dens_df[is_peak, ] %>% arrange(desc(y))
  }
  
  peaks_sorted <- peaks %>%
    slice_head(n = min(2, nrow(peaks))) %>% arrange(x)
  
  peak1_x <- peaks_sorted$x[1]; peak1_y <- peaks_sorted$y[1]
  peak2_x <- if (nrow(peaks_sorted) >= 2) peaks_sorted$x[2] else NA_real_
  peak2_y <- if (nrow(peaks_sorted) >= 2) peaks_sorted$y[2] else NA_real_
  
  # Back-transform peaks to raw intensity
  peak1_raw <- round(expm1(peak1_x * res$sd_log + res$mu_log), 1)
  peak2_raw <- if (!is.na(peak2_x))
    round(expm1(peak2_x * res$sd_log + res$mu_log), 1) else NA
  
  cat("  Peak 1 (dim)    Z =", round(peak1_x, 3), "  raw ~", peak1_raw, "\n")
  if (!is.na(peak2_x))
    cat("  Peak 2 (bright) Z =", round(peak2_x, 3), "  raw ~", peak2_raw, "\n")
  cat("  Cutoff [", lo_z, ", +", hi_z, "]  -->", pct_in, "% retained\n")
  
  x_range <- hi_z - lo_z
  x_pad   <- x_range * 0.20
  x_lims  <- c(lo_z - x_pad, hi_z + x_pad)
  x_breaks <- seq(floor(x_lims[1]), ceiling(x_lims[2]), by = 0.5)
  
  p_bi <- ggplot(data.frame(zscore = res$zscore), aes(x = zscore)) +
    # Shaded cutoff region
    annotate("rect",
             xmin = lo_z, xmax = hi_z, ymin = -Inf, ymax = Inf,
             fill = mk_col, alpha = 0.08) +
    geom_density(bw = bw_val, fill = mk_col, colour = mk_col,
                 alpha = 0.35, linewidth = 0.8) +
    geom_histogram(aes(y = after_stat(density)),
                   fill = mk_col, colour = NA, alpha = 0.12, bins = 100) +
    # Cutoff lines
    geom_vline(xintercept = c(lo_z, hi_z),
               linetype = "dashed", colour = "grey20", linewidth = 0.7) +
    annotate("text", x = lo_z, y = Inf,
             label = paste0("Z=", lo_z),
             hjust = 1.08, vjust = 1.8, size = 3.2, colour = "grey20") +
    annotate("text", x = hi_z, y = Inf,
             label = paste0("Z=+", hi_z),
             hjust = -0.08, vjust = 1.8, size = 3.2, colour = "grey20") +
    annotate("text",
             x = mean(c(lo_z, hi_z)), y = Inf,
             label = paste0(pct_in, "% in gate"),
             hjust = 0.5, vjust = 3.5, size = 3.2, colour = "grey25") +
    # Peak 1
    geom_vline(xintercept = peak1_x, linetype = "dotdash",
               colour = "steelblue3", linewidth = 0.8) +
    annotate("text", x = peak1_x, y = peak1_y,
             label = paste0("Peak 1 (dim)\nZ=", round(peak1_x, 2),
                            "\nraw~", peak1_raw),
             hjust = 1.08, vjust = 0.5,
             size = 3.2, colour = "steelblue4", fontface = "bold") +
    # Peak 2
    {if (!is.na(peak2_x)) list(
      geom_vline(xintercept = peak2_x, linetype = "dotdash",
                 colour = "firebrick3", linewidth = 0.8),
      annotate("text", x = peak2_x, y = peak2_y,
               label = paste0("Peak 2 (bright)\nZ=", round(peak2_x, 2),
                              "\nraw~", peak2_raw),
               hjust = -0.08, vjust = 0.5,
               size = 3.2, colour = "firebrick4", fontface = "bold")
    )} +
    # Z = 0 reference
    geom_vline(xintercept = 0, linetype = "dotted",
               colour = "grey50", linewidth = 0.5) +
    annotate("text", x = 0, y = Inf, label = "Z=0",
             hjust = -0.15, vjust = 1.8, size = 2.8, colour = "grey50") +
    scale_x_continuous(limits = x_lims, breaks = x_breaks) +
    labs(
      title    = paste("Bimodal (log1p Z-score):", mk),
      subtitle = paste0(
        "Files: ", res$n_files, "   |   n cells: ", res$n_cells,
        if (res$n_files > 1)
          "\n(Intensities averaged across files before transform)" else "",
        "\nPeak 1 (dim):    Z=", round(peak1_x, 2), "  raw~", peak1_raw,
        if (!is.na(peak2_x))
          paste0("   |   Peak 2 (bright): Z=", round(peak2_x, 2),
                 "  raw~", peak2_raw)
        else "   |   Second peak not detected",
        "\nCutoff: [", lo_z, ", +", hi_z, "]   |   ", pct_in, "% retained"
      ),
      x = "Z-score  [log1p(intensity)]", y = "Density",
      caption = paste0(
        "Blue = dim population. Red = bright population. ",
        "Dashed = cutoffs. Shaded = retained cells. ",
        "bw.SJ = ", round(bw_val, 4)
      )
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title    = element_text(face = "bold", size = 14, colour = mk_col),
      plot.subtitle = element_text(size = 8.5, colour = "grey30",
                                   lineheight = 1.4),
      plot.caption  = element_text(size = 7.5, colour = "grey50",
                                   face = "italic"),
      panel.grid.minor = element_blank(),
      axis.text.x      = element_text(size = 8)
    )
  
  print(p_bi)
  safe_name <- gsub("[^A-Za-z0-9_.-]", "_", mk)
  ggsave(file.path(bimodal_dir, paste0("bimodal_zscore_", safe_name, ".pdf")),
         p_bi, width = 8, height = 5, device = "pdf")
  cat("  Saved: bimodal_zscore_", safe_name, ".pdf\n", sep = "")
  
  zscore_summary[[mk]] <- data.frame(
    marker    = mk, type = "bimodal",
    n_cells   = res$n_cells, n_sources = res$n_files,
    cutoff_lo = lo_z, cutoff_hi = hi_z,
    pct_in    = pct_in,
    raw_mean  = round(mean(res$value, na.rm = TRUE), 3),
    raw_sd    = round(sd(  res$value, na.rm = TRUE), 3),
    log_mean  = round(res$mu_log, 4), log_sd = round(res$sd_log, 4),
    z_mean    = round(mean(res$zscore, na.rm = TRUE), 4),
    z_sd      = round(sd(  res$zscore, na.rm = TRUE), 4)
  )
}

# ----------------------------------------------------------
# 5. Summary CSV
# ----------------------------------------------------------
zscore_df <- bind_rows(zscore_summary)
cat("\n===== Z-score summary =====\n")
print(as.data.frame(zscore_df), row.names = FALSE)
write.csv(zscore_df, file.path(data_dir, "zscore_summary.csv"),
          row.names = FALSE)
cat("\nSummary saved: zscore_summary.csv\n")

cat("\n===== Analysis complete =====\n")
cat("normal_markers/  -- gate plots for 19_PE, 15_APC, 17_PE\n")
cat("skewed_markers/  -- log1p Z-score plots with per-marker cutoffs\n")
cat("bimodal_markers/ -- bimodal Z-score plot for 5_PE\n")
cat("zscore_summary.csv\n")
