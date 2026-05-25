# ============================================================
# Marker Intensity Distribution Plot
# Reads all CompXROI1.txt files, extracts "Cell: ... mean"
# columns (excluding DAPI), labels them by marker (e.g. 1_APC),
# and plots overlapping density distributions per marker.
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)

# ----------------------------------------------------------
# 1. Locate files
# ----------------------------------------------------------
# Set this to the folder containing your CompXROI1.txt files
data_dir <- "/Users/chetanav/Documents/LU/SEM2/BINP37/Q/measurements/"  

files <- list.files(
  path       = data_dir,
  pattern    = "^Comp\\d+ROI1.txt$",
  full.names = TRUE
)

if (length(files) == 0) {
  stop("No CompXROIX.txt files found in: ", data_dir,
       "\nPlease set data_dir to the folder containing your files.")
}

cat("Found", length(files), "file(s):\n")
cat(paste(" -", basename(files)), sep = "\n")
cat("\n")

# ----------------------------------------------------------
# 2. Helper: parse marker label from column header
#    Input:  "Cell: - C-001_S-000_S_APC_R-01_W-A01_ROI-01_A-Kristi.tif #1 mean"
#    Output: "1_APC"
# ----------------------------------------------------------
parse_marker <- function(col_name) {
  # Extract C-NNN number  (e.g. 001 -> 1, 021 -> 21)
  num   <- str_match(col_name, "C-(\\d+)_")[, 2]
  num   <- as.integer(num)            # removes leading zeros
  # Extract fluorochrome (APC / FITC / PE)
  fluor <- str_match(col_name, "_S_(APC|FITC|PE)_")[, 2]
  if (is.na(num) || is.na(fluor)) return(NA_character_)
  paste0(num, "_", fluor)
}

# ----------------------------------------------------------
# 3. Read all files and collect Cell:…mean columns
# ----------------------------------------------------------
all_data <- list()

for (fpath in files) {
  fname <- basename(fpath)
  cat("Reading:", fname, "\n")
  
  # read.delim handles tab-separated; check.names = FALSE keeps column names
  df <- tryCatch(
    read.delim(fpath, check.names = FALSE, stringsAsFactors = FALSE),
    error = function(e) { warning("Could not read ", fname, ": ", e$message); NULL }
  )
  if (is.null(df)) next
  
  # Find "Cell: … mean" columns, excluding DAPI
  mean_cols <- names(df)[
    grepl("^Cell:.*#1 mean$", names(df), ignore.case = TRUE) &
      !grepl("DAPI", names(df), ignore.case = TRUE)
  ]
  
  if (length(mean_cols) == 0) {
    warning("No matching Cell:…mean columns in ", fname, " – skipping.")
    next
  }
  
  for (col in mean_cols) {
    marker <- parse_marker(col)
    if (is.na(marker)) {
      warning("Could not parse marker from: ", col, " – skipping.")
      next
    }
    vals <- suppressWarnings(as.numeric(df[[col]]))
    vals <- vals[!is.na(vals)]
    if (length(vals) == 0) next
    
    all_data[[length(all_data) + 1]] <- data.frame(
      file   = fname,
      marker = marker,
      value  = vals,
      stringsAsFactors = FALSE
    )
  }
}

if (length(all_data) == 0) stop("No data extracted. Check file paths and column names.")

combined <- bind_rows(all_data)
cat("\nTotal rows extracted:", nrow(combined), "\n")

cat("Markers found:", paste(sort(unique(combined$marker)), collapse = ", "), "\n\n")

# ----------------------------------------------------------
# 4. Order markers as requested
# ----------------------------------------------------------
marker_order <- c(
  "1_APC",  "3_FITC",  "5_FITC",  "9_FITC",  "5_PE",   "10_FITC",
  "13_FITC","4_PE",   "16_APC",  "21_APC",  "8_FITC", "11_PE",
  "19_PE",  "15_APC", "14_APC",  "17_PE",   "6_FITC", "15_PE",
  "19_APC", "8_APC",  "11_FITC", "11_APC"
)

# Keep only markers that are present in the data AND in the requested list
present_markers <- intersect(marker_order, unique(combined$marker))
extra_markers   <- setdiff(unique(combined$marker), marker_order)
if (length(extra_markers) > 0) {
  cat("Additional markers found (not in requested list, will still be plotted):\n",
      paste(extra_markers, collapse = ", "), "\n\n")
  present_markers <- c(present_markers, sort(extra_markers))
}

combined$marker <- factor(combined$marker, levels = present_markers)

# ----------------------------------------------------------
# 5. Assign colours by fluorochrome
# ----------------------------------------------------------
fluor_colors <- c(
  "APC"  = "#E04040",   # red
  "FITC" = "#40B040",   # green
  "PE"   = "#E09020"    # orange
)

# Map each marker to its fluorochrome colour
marker_fluor <- str_extract(as.character(present_markers), "APC|FITC|PE")
names(marker_fluor) <- present_markers
marker_color <- fluor_colors[marker_fluor]
names(marker_color) <- present_markers

# ----------------------------------------------------------
# 6. Plot: ridge-style density per marker (one panel per marker)
# ----------------------------------------------------------
# We use a faceted density plot so each marker gets its own panel,
# making it easy to compare shapes across the panel grid.

p <- ggplot(combined, aes(x = value, fill = marker, colour = marker)) +
  geom_density(alpha = 0.55, linewidth = 0.7) +
  facet_wrap(~ marker, scales = "free", ncol = 4) +
  scale_fill_manual(values = marker_color, guide = "none") +
  scale_colour_manual(values = marker_color, guide = "none") +
  scale_x_continuous(labels = scales::comma) +
  labs(
    title    = "Cell Intensity Distributions by Marker",
    subtitle = paste("Pooled across", length(files), "file(s)"),
    x        = "Intensity (Cell: mean)",
    y        = "Density"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title      = element_text(face = "bold", size = 14),
    strip.text      = element_text(face = "bold", size = 10),
    strip.background= element_rect(fill = "#EEF2F7"),
    panel.grid.minor= element_blank(),
    axis.text.x     = element_text(angle = 30, hjust = 1, size = 8)
  )

# ----------------------------------------------------------
# 7. Also create an overlay plot (all markers on one axis, same scale)
# ----------------------------------------------------------
p_overlay <- ggplot(combined, aes(x = value, colour = marker)) +
  geom_density(linewidth = 0.8) +
  scale_colour_manual(values = marker_color) +
  scale_x_continuous(labels = scales::comma) +
  labs(
    title    = "Cell Intensity Distributions - All Markers Overlaid",
    subtitle = paste("Pooled across", length(files), "file(s)"),
    x        = "Intensity (Cell: mean)",
    y        = "Density",
    colour   = "Marker"
  ) +
  theme_bw(base_size = 11) +
  theme(
    plot.title  = element_text(face = "bold", size = 14),
    legend.position = "right"
  )
cat("Displaying facet plot in Plots pane...\n")
print(p)           # facet grid → appears in Plots pane

cat("Displaying overlay plot in Plots pane...\n")
print(p_overlay)   # overlay    → appears in Plots pane

# ----------------------------------------------------------
# 8. Save plots
# ----------------------------------------------------------
n_markers <- length(present_markers)
ncols     <- 4
nrows     <- ceiling(n_markers / ncols)

out_facet   <- "marker_distributions_facet.pdf"
out_overlay <- "marker_distributions_overlay.pdf"

ggsave(out_facet,   p,         width = ncols * 3.5, height = nrows * 2.8, device = "pdf")
ggsave(out_overlay, p_overlay, width = 10,          height = 6,           device = "pdf")

cat("Saved:\n  ", out_facet, "\n  ", out_overlay, "\n")

# ----------------------------------------------------------
# 9. Quick summary table
# ----------------------------------------------------------
summary_tbl <- combined %>%
  group_by(marker) %>%
  summarise(
    n        = n(),
    mean     = round(mean(value, na.rm = TRUE), 2),
    median   = round(median(value, na.rm = TRUE), 2),
    sd       = round(sd(value, na.rm = TRUE), 2),
    min      = round(min(value, na.rm = TRUE), 2),
    max      = round(max(value, na.rm = TRUE), 2),
    .groups  = "drop"
  )

cat("\nSummary statistics:\n")
print(as.data.frame(summary_tbl), row.names = FALSE)

write.csv(summary_tbl, "marker_summary_stats.csv", row.names = FALSE)
cat("\nSummary CSV saved: marker_summary_stats.csv\n")


# ----------------------------------------------------------
# 10. Individual plot per marker — printed to Plots pane
#     AND saved to ./individual_markers/
#
#  HOW MULTIPLE FILES ARE HANDLED:
#  Some markers appear in more than one CompXROI1.txt file
#  (e.g. 16_APC appears in Comp2, Comp6, Comp8, Comp10).
#  The plot shows BOTH:
#    (a) a thin coloured density curve per file  — so you can
#        see whether the files agree or differ
#    (b) a thick black density curve for the pooled data
#        (all cells from all files combined, NOT averaged)
#  The summary stats in the subtitle are also for the pool.
#  If a marker comes from only one file the per-file and
#  pooled curves will be identical.

#  Even though group = file was set correctly, the density
#  curves for different Comp files for the same marker are
#  biologically nearly identical (same tissue, same stain).
#  Overlaying them on the same axis causes them to sit
#  exactly on top of each other and look like one line.
#
#  FIX: Use ggridges::geom_density_ridges() which stacks
#  each file's density curve in its own horizontal row on
#  the Y-axis. Even perfectly overlapping distributions
#  become clearly separate because they occupy different
#  vertical positions. N curves = N files, guaranteed.
# ----------------------------------------------------------
# Install ggridges if not already present
#if (!requireNamespace("ggridges", quietly = TRUE)) {
#  install.packages("ggridges")
#}
library(ggridges)

indiv_dir <- file.path(data_dir, "individual_markers")
if (!dir.exists(indiv_dir)) dir.create(indiv_dir)

cat("\nDisplaying & saving individual marker plots (ridge layout)...\n")
cat("Saving to folder:", indiv_dir, "\n\n")

for (mk in present_markers) {
  
  df_mk <- combined %>% filter(marker == mk)
  if (nrow(df_mk) == 0) next
  
  mk_color   <- marker_color[as.character(mk)]
  files_here <- sort(unique(df_mk$file))          # sorted for consistent row order
  n_files    <- length(files_here)
  
  # Strip .txt suffix from file names for cleaner Y-axis labels
  df_mk <- df_mk %>%
    mutate(file_label = gsub("\\.txt$", "", file),
           file_label = factor(file_label, levels = gsub("\\.txt$", "", files_here)))
  
  # Per-file stats for subtitle
  per_file_stats <- df_mk %>%
    group_by(file_label) %>%
    summarise(
      n         = n(),
      file_mean = round(mean(value, na.rm = TRUE), 1),
      file_sd   = round(sd(value,   na.rm = TRUE), 1),
      .groups   = "drop"
    )
  
  # Build subtitle: one line of stats per file
  stats_lines <- paste0(
    per_file_stats$file_label,
    "  n=", per_file_stats$n,
    "  mean=", per_file_stats$file_mean,
    "  SD=",   per_file_stats$file_sd,
    collapse = "\n"
  )
  
  # Plot height scales with number of files so ridges never get squashed
  plot_height <- max(4.5, n_files * 1.4 + 2)
  
  x_low  <- quantile(df_mk$value, 0.001, na.rm = TRUE)  # trim bottom 0.1%
  x_high <- quantile(df_mk$value, 0.999, na.rm = TRUE)  # trim top 0.1%
  x_pad  <- (x_high - x_low) * 0.05                     # 5% padding each side
  x_lims <- c(max(0, x_low - x_pad), x_high + x_pad)    # never go below 0
  
  p_indiv <- ggplot(df_mk,
                    aes(x      = value,
                        y      = file_label,    # Y axis = one row per file
                        fill   = file_label,
                        colour = file_label)) +
    
    # CORE: one ridge density per file -- n_files ridges guaranteed
    ggridges::geom_density_ridges(
      alpha         = 0.45,
      linewidth     = 0.8,
      scale         = 0.9,       # slight gap between ridges so they don't overlap
      rel_min_height = 0.005     # trim near-zero tails
    ) +
    
    # Vertical line at each file's own mean
    geom_segment(
      data = per_file_stats,
      aes(x     = file_mean,
          xend  = file_mean,
          y     = as.numeric(file_label),
          yend  = as.numeric(file_label) + 0.9,
          colour = file_label),
      linetype  = "dashed",
      linewidth = 0.6,
      inherit.aes = FALSE
    ) +
    
    scale_x_continuous(limits = c(0, 500), labels = scales::comma) +
    # scale_x_continuous(limits = x_lims, labels = scales::comma) +
    # Use the marker's fluorochrome colour family, one shade per file
    scale_fill_brewer(  palette = "Set2", guide = "none") +
    scale_colour_brewer(palette = "Set2", guide = "none") +
    
    labs(
      title    = paste("Intensity Distribution:", mk),
      subtitle = stats_lines,
      x        = "Intensity (Cell: mean)",
      y        = "File",
      caption  = paste0(
        n_files, " file(s) shown -- each row is one Comp file. ",
        "Dashed line = per-file mean. ",
        "Distributions are NOT pooled."
      )
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title    = element_text(face = "bold", size = 14, colour = mk_color),
      plot.subtitle = element_text(size = 8,  colour = "grey30",
                                   lineheight = 1.4, family = "mono"),
      plot.caption  = element_text(size = 7.5, colour = "grey50", face = "italic"),
      panel.grid.minor  = element_blank(),
      axis.text.y   = element_text(face = "bold", size = 10)
    )
  
  # Print to RStudio Plots pane
  print(p_indiv)
  
  # Save to disk -- height grows with number of files
  safe_name <- gsub("[^A-Za-z0-9_.-]", "_", as.character(mk))
  out_path  <- file.path(indiv_dir, paste0("marker_", safe_name, ".pdf"))
  ggsave(out_path, p_indiv, width = 8, height = plot_height, device = "pdf")
  cat("  Printed & saved:", basename(out_path),
      paste0("  [", n_files, " ridge(s)]"), "\n")
}

cat("\nDone. All", length(present_markers),
    "individual marker plots printed to Plots pane and saved to disk.\n")
cat("Use the  < >  arrows in the RStudio Plots pane to browse them.\n")

