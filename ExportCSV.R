# ============================================================
# EXPORT FILTERED CSV FOR EACH OF THE 22 MARKERS
#
# For each marker this script:
#   1. Reads the source Comp file(s) for that marker
#   2. Extracts columns A,B,E,H,I + the marker mean column
#   3. Applies the intensity cutoff (raw for normal markers,
#      Z-score cutoff on log1p-transformed values for skewed
#      and bimodal markers) to remove outlier cells
#   4. Cleans the Classification (col E) string by removing
#      the biological name of this marker when the cell falls
#      outside the cutoff — so the classification only lists
#      markers that are actually active in that cell
#   5. Saves one CSV per marker to output_csvs/ folder
#
# Run AFTER plot_marker_distributions.R so that 'combined',
# 'present_markers', 'marker_color', 'data_dir', 'files'
# exist in the environment.
# ============================================================

library(dplyr)
library(stringr)

# ----------------------------------------------------------
# 1. Marker code -> biological name mapping
# ----------------------------------------------------------
code_to_name <- c(
  "1_APC"   = "LAMP3",
  "3_FITC"  = "CCR7",
  "5_FITC"  = "IDO1",
  "9_FITC"  = "CXCL9",
  "5_PE"    = "SPP1",
  "10_FITC" = "CD8a",
  "13_FITC" = "PanCk",
  "4_PE"    = "XCR1",
  "16_APC"  = "CD11c",
  "21_APC"  = "CLEC9A",
  "8_FITC"  = "CXCL10",
  "11_PE"   = "CD163",
  "19_PE"   = "GZMB",
  "15_APC"  = "FOXP3",
  "14_APC"  = "MX1",
  "17_PE"   = "CD4",
  "6_FITC"  = "CD123",
  "15_PE"   = "CD19",
  "19_APC"  = "TIM3",
  "8_APC"   = "IFNA2",
  "11_FITC" = "CD300E",
  "11_APC"  = "CD1a"
)

# ----------------------------------------------------------
# 2. Cutoff definitions per marker
#    Type "normal"  -> cutoff applied to raw intensity
#    Type "skewed"  -> cutoff applied to Z-score of log1p
#    Type "bimodal" -> cutoff applied to Z-score of log1p
# ----------------------------------------------------------
marker_cutoffs <- list(
  # Normal markers: raw intensity cutoffs
  "19_PE"   = list(type = "normal",  lo = 18,   hi = 30),
  "15_APC"  = list(type = "normal",  lo = 20,   hi = 30),
  "17_PE"   = list(type = "normal",  lo = 50,   hi = 150),
  # Skewed markers: Z-score cutoffs
  "1_APC"   = list(type = "skewed",  lo = -2,   hi = 2),
  "13_FITC" = list(type = "skewed",  lo = -2,   hi = 2),
  "16_APC"  = list(type = "skewed",  lo = -2,   hi = 2),
  "19_APC"  = list(type = "skewed",  lo = -2,   hi = 2),
  "8_APC"   = list(type = "skewed",  lo = -2,   hi = 2),
  "11_APC"  = list(type = "skewed",  lo = -2,   hi = 2),
  "3_FITC"  = list(type = "skewed",  lo = -1.5, hi = 2),
  "5_FITC"  = list(type = "skewed",  lo = -1.5, hi = 2),
  "9_FITC"  = list(type = "skewed",  lo = -1.5, hi = 2),
  "10_FITC" = list(type = "skewed",  lo = -1.5, hi = 2),
  "8_FITC"  = list(type = "skewed",  lo = -1.5, hi = 2),
  "11_PE"   = list(type = "skewed",  lo = -1.5, hi = 2),
  "6_FITC"  = list(type = "skewed",  lo = -1.5, hi = 2),
  "15_PE"   = list(type = "skewed",  lo = -1.5, hi = 2),
  "11_FITC" = list(type = "skewed",  lo = -1.5, hi = 2),
  "4_PE"    = list(type = "skewed",  lo = -1,   hi = 1),
  "21_APC"  = list(type = "skewed",  lo = -1,   hi = 2),
  "14_APC"  = list(type = "skewed",  lo = -1.5, hi = 1.5),
  # Bimodal marker: Z-score cutoff
  "5_PE"    = list(type = "bimodal", lo = -0.8, hi = 2)
)

# ----------------------------------------------------------
# 3. Helper: compute log1p Z-score for a vector of values
# ----------------------------------------------------------
to_zscore <- function(vals) {
  log_v  <- log1p(vals)
  mu     <- mean(log_v, na.rm = TRUE)
  sigma  <- sd(log_v,   na.rm = TRUE)
  (log_v - mu) / sigma
}

# ----------------------------------------------------------
# 4. Helper: clean Classification string
#    Removes the biological name of this marker (case-
#    insensitive) from the colon-separated list when the
#    cell is outside the cutoff. Returns the cleaned string.
#    If all names are removed, returns "Unclassified".
# ----------------------------------------------------------
clean_classification <- function(class_vec, bio_name, keep_flag) {
  # keep_flag: logical vector, TRUE = cell passed cutoff
  mapply(function(cls, keep) {
    if (keep) return(cls)   # cell passed -- leave classification intact
    # Cell failed -- remove this marker's name from the string
    parts   <- str_trim(str_split(cls, ":")[[1]])
    parts   <- parts[!str_detect(parts,
                                 regex(paste0("^", bio_name, "$"),
                                       ignore_case = TRUE))]
    if (length(parts) == 0) return("Unclassified")
    paste(parts, collapse = ": ")
  }, class_vec, keep_flag, SIMPLIFY = TRUE, USE.NAMES = FALSE)
}

# ----------------------------------------------------------
# 5. Base columns to keep (spreadsheet letters A,B,E,H,I)
# ----------------------------------------------------------
base_cols <- c(
  "Image",           # A
  "Object ID",       # B
  "Classification",  # E
  "Centroid X \u00b5m",  # H
  "Centroid Y \u00b5m"   # I
)

# Output folder
out_dir <- file.path(data_dir, "output_csvs")
if (!dir.exists(out_dir)) dir.create(out_dir)

cat("\n===== Exporting filtered CSVs for all 22 markers =====\n")
cat("Output folder:", out_dir, "\n\n")

# ----------------------------------------------------------
# 6. Main loop over all 22 markers
# ----------------------------------------------------------
all_markers <- names(marker_cutoffs)

for (mk in all_markers) {
  
  bio_name <- code_to_name[mk]
  cut_def  <- marker_cutoffs[[mk]]
  lo       <- cut_def$lo
  hi       <- cut_def$hi
  cut_type <- cut_def$type
  
  cat(sprintf("Processing %-10s  %-8s  [%s, %s]  bio='%s'\n",
              mk, cut_type, lo, hi, bio_name))
  
  # -- Find which source file(s) contain this marker -------
  src_files <- combined %>%
    filter(marker == mk) %>%
    pull(file) %>%
    unique()
  
  if (length(src_files) == 0) {
    cat("  [SKIP] no data found\n"); next
  }
  
  # -- Read raw data from each source file -----------------
  file_frames <- list()
  
  for (src_fname in src_files) {
    
    src_path <- files[basename(files) == src_fname]
    if (length(src_path) == 0) {
      warning("Cannot locate: ", src_fname); next
    }
    
    raw_df <- read.delim(src_path, check.names = FALSE,
                         stringsAsFactors = FALSE)
    
    # Find the exact mean column for this marker in this file
    mean_col <- names(raw_df)[
      grepl("^Cell:.*#1 mean$", names(raw_df), ignore.case = TRUE) &
        !grepl("DAPI", names(raw_df)) &
        sapply(names(raw_df), function(cn) {
          num   <- suppressWarnings(
            as.integer(str_match(cn, "C-(\\d+)_")[, 2]))
          fluor <- str_match(cn, "_S_(APC|FITC|PE)_")[, 2]
          !is.na(num) && !is.na(fluor) &&
            paste0(num, "_", fluor) == mk
        })
    ]
    
    if (length(mean_col) == 0) {
      warning(mk, " column not found in ", src_fname); next
    }
    mean_col <- mean_col[1]
    
    # Select only needed columns
    cols_present <- intersect(c(base_cols, mean_col), names(raw_df))
    sub_df <- raw_df[, cols_present, drop = FALSE] %>%
      rename(intensity_mean = !!mean_col) %>%
      mutate(
        intensity_mean = suppressWarnings(as.numeric(intensity_mean)),
        source_file    = src_fname
      ) %>%
      filter(!is.na(intensity_mean))
    
    file_frames[[src_fname]] <- sub_df
  }
  
  if (length(file_frames) == 0) {
    cat("  [SKIP] no readable data\n"); next
  }
  
  # -- If multiple files, average intensity by Object ID ---
  # Files for the same marker can have different row counts
  # so row-position averaging is wrong. Instead we stack all
  # files, group by Object ID (the unique cell identifier),
  # average the intensity across files for each cell, then
  # join the metadata back from any one file.
  if (length(file_frames) > 1) {
    stacked <- bind_rows(file_frames)
    
    avg_intensity <- stacked %>%
      group_by(`Object ID`) %>%
      summarise(intensity_mean = mean(intensity_mean, na.rm = TRUE),
                .groups = "drop")
    
    # Get metadata from the union of all cells across files
    # (use distinct to avoid duplicate rows from same cell)
    meta_cols <- setdiff(names(stacked),
                         c("intensity_mean", "source_file"))
    metadata  <- stacked %>%
      select(all_of(meta_cols)) %>%
      distinct(`Object ID`, .keep_all = TRUE)
    
    merged_df <- metadata %>%
      left_join(avg_intensity, by = "Object ID")
    
  } else {
    merged_df <- file_frames[[1]] %>%
      select(-source_file)
  }
  
  # -- Apply cutoff ----------------------------------------
  if (cut_type == "normal") {
    # Raw intensity cutoff
    keep <- merged_df$intensity_mean >= lo &
      merged_df$intensity_mean <= hi
  } else {
    # log1p Z-score cutoff (skewed and bimodal)
    zscores <- to_zscore(merged_df$intensity_mean)
    keep    <- zscores >= lo & zscores <= hi
  }
  
  pct_kept <- round(100 * mean(keep, na.rm = TRUE), 1)
  
  # -- Clean Classification column -------------------------
  # Remove this marker's biological name from the
  # Classification string for cells that FAILED the cutoff
  merged_df <- merged_df %>%
    mutate(Classification = clean_classification(
      Classification, bio_name, keep
    ))
  
  # -- Keep only cells within cutoff -----------------------
  out_df <- merged_df[keep, , drop = FALSE]
  
  # -- Rename columns to letter labels ---------------------
  out_df <- out_df %>%
    rename_with(~ case_when(
      . == "Image"                        ~ "A_Image",
      . == "Object ID"                    ~ "B_ObjectID",
      . == "Classification"               ~ "E_Classification",
      . == "Centroid X \u00b5m"           ~ "H_CentroidX_um",
      . == "Centroid Y \u00b5m"           ~ "I_CentroidY_um",
      . == "intensity_mean"               ~ paste0(mk, "_mean"),
      TRUE ~ .
    ))
  
  # -- Save CSV --------------------------------------------
  safe_name <- gsub("[^A-Za-z0-9_.-]", "_", mk)
  csv_path  <- file.path(out_dir, paste0(safe_name, "_", bio_name, ".csv"))
  write.csv(out_df, csv_path, row.names = FALSE)
  
  cat(sprintf("  Saved: %-30s  %d cells kept (%.1f%%)  %d removed\n",
              basename(csv_path),
              nrow(out_df), pct_kept,
              sum(!keep)))
}

cat("\n===== Done =====\n")
cat(length(all_markers), "marker CSV files saved to:", out_dir, "\n")


# ============================================================
# BUILD FINAL EXCEL FILES — ONE PER ROI
#
# Run AFTER export_marker_csvs.R has generated all per-marker
# CSVs in data_dir/output_csvs/
#
# Architecture of each output Excel file:
#   Col 1  : Cell ID        (B_ObjectID)
#   Col 2  : Classification (E_Classification, cleaned)
#   Col 3+ : One column per marker that the cell is positive
#             for — showing RAW mean intensity
#             (NA = cell not positive for that marker)
#   Col N-1: X coordinate   (H_CentroidX_um)
#   Col N  : Y coordinate   (I_CentroidY_um)
#
# Filtering logic:
#   - A cell is "positive" for a marker if it appears in
#     that marker's CSV (i.e. it passed the cutoff)
#   - Keep cells positive for exactly 1, 2, or 3 markers
#   - Discard cells positive for 0 markers (no signal)
#   - Discard cells positive for ALL 22 markers (biologically
#     impossible — indicates noise or misclassification)
# ============================================================

library(dplyr)
library(readr)
library(openxlsx)
library(stringr)
library(openxlsx)

# ----------------------------------------------------------
# Marker code -> biological name (same as export script)
# ----------------------------------------------------------
code_to_name <- c(
  "1_APC"="LAMP3","3_FITC"="CCR7","5_FITC"="IDO1","9_FITC"="CXCL9",
  "5_PE"="SPP1","10_FITC"="CD8a","13_FITC"="PanCk","4_PE"="XCR1",
  "16_APC"="CD11c","21_APC"="CLEC9A","8_FITC"="CXCL10","11_PE"="CD163",
  "19_PE"="GZMB","15_APC"="FOXP3","14_APC"="MX1","17_PE"="CD4",
  "6_FITC"="CD123","15_PE"="CD19","19_APC"="TIM3","8_APC"="IFNA2",
  "11_FITC"="CD300E","11_APC"="CD1a"
)
all_22_markers <- names(code_to_name)   # 22 marker codes in order

# ----------------------------------------------------------
# 1. Load all per-marker CSVs from output_csvs/
# ----------------------------------------------------------
csv_dir <- file.path(data_dir, "output_csvs")

csv_files <- list.files(csv_dir, pattern = "\\.csv$", full.names = TRUE)
if (length(csv_files) == 0) {
  stop("No CSV files found in: ", csv_dir,
       "\nRun export_marker_csvs.R first.")
}
cat("Found", length(csv_files), "marker CSV files.\n\n")

# Read each CSV and tag with its marker code
marker_dfs <- list()

for (cf in csv_files) {
  fname <- basename(cf)
  # Extract marker code from filename e.g. "1_APC_LAMP3.csv" -> "1_APC"
  mk <- str_match(fname, "^([0-9]+_[A-Z]+)_")[, 2]
  if (is.na(mk)) {
    warning("Cannot parse marker code from: ", fname); next
  }
  
  df <- read_csv(cf, show_col_types = FALSE)
  
  # Rename the marker mean column to just the marker code for clarity
  mean_col <- names(df)[grepl("_mean$", names(df))]
  if (length(mean_col) == 1) {
    df <- df %>% rename(!!mk := !!mean_col)
  }
  
  marker_dfs[[mk]] <- df
  cat("  Loaded:", fname, "->", nrow(df), "cells for marker", mk, "\n")
}

cat("\n")

# ----------------------------------------------------------
# 2. Identify all ROIs across all CSVs
# ----------------------------------------------------------
# A_Image values look like "Composite1ROI1.tif"
# Extract ROI number: CompositeXROIY -> Y

all_images <- unique(unlist(lapply(marker_dfs, function(df) {
  unique(df$A_Image)
})))

# Extract ROI number from image name
get_roi <- function(img) {
  m <- str_match(img, "ROI(\\d+)")
  if (!is.na(m[,2])) return(as.integer(m[,2])) else return(NA_integer_)
}

roi_numbers <- sort(unique(na.omit(sapply(all_images, get_roi))))
cat("ROIs detected:", paste(roi_numbers, collapse = ", "), "\n\n")

# Output folder for final Excel files
excel_dir <- file.path(data_dir, "final_excel")
if (!dir.exists(excel_dir)) dir.create(excel_dir)

# ----------------------------------------------------------
# 3. Build one Excel file per ROI
# ----------------------------------------------------------
for (roi_num in roi_numbers) {
  
  cat(sprintf("===== Building ROI %d =====\n", roi_num))
  
  # Filter each marker df to this ROI only
  roi_marker_dfs <- lapply(marker_dfs, function(df) {
    df %>% filter(sapply(A_Image, get_roi) == roi_num)
  })
  
  # Remove markers that have no cells in this ROI
  roi_marker_dfs <- Filter(function(df) nrow(df) > 0, roi_marker_dfs)
  
  if (length(roi_marker_dfs) == 0) {
    cat("  No data for ROI", roi_num, "-- skipping\n\n"); next
  }
  
  cat("  Markers present in this ROI:", 
      paste(names(roi_marker_dfs), collapse = ", "), "\n")
  
  # --------------------------------------------------------
  # 3a. Build master cell table for this ROI
  #     Start from the union of all Object IDs
  # --------------------------------------------------------
  
  # Get all unique cells in this ROI (full outer join by Object ID)
  # Start with metadata from the first available marker
  first_df <- roi_marker_dfs[[1]]
  
  master <- first_df %>%
    select(B_ObjectID, E_Classification,
           H_CentroidX_um, I_CentroidY_um) %>%
    distinct(B_ObjectID, .keep_all = TRUE)
  
  # Add remaining cells from other markers not in first df
  for (mk in names(roi_marker_dfs)[-1]) {
    new_cells <- roi_marker_dfs[[mk]] %>%
      select(B_ObjectID, E_Classification,
             H_CentroidX_um, I_CentroidY_um) %>%
      distinct(B_ObjectID, .keep_all = TRUE) %>%
      filter(!B_ObjectID %in% master$B_ObjectID)
    
    if (nrow(new_cells) > 0) {
      master <- bind_rows(master, new_cells)
    }
  }
  
  cat("  Total unique cells:", nrow(master), "\n")
  
  # --------------------------------------------------------
  # 3b. Join each marker's intensity as a column
  #     NA = cell did not pass cutoff for that marker
  # --------------------------------------------------------
  for (mk in names(roi_marker_dfs)) {
    intensity_col <- roi_marker_dfs[[mk]] %>%
      select(B_ObjectID, !!mk)
    
    master <- master %>%
      left_join(intensity_col, by = "B_ObjectID")
  }
  
  # --------------------------------------------------------
  # 3c. Count how many markers each cell is positive for
  #     (positive = non-NA intensity, i.e. passed cutoff)
  # --------------------------------------------------------
  marker_cols_present <- intersect(all_22_markers, names(master))
  
  master <- master %>%
    mutate(
      n_positive = rowSums(!is.na(across(all_of(marker_cols_present))))
    )
  
  cat("  Positivity distribution:\n")
  pos_tbl <- table(master$n_positive)
  for (n in names(pos_tbl)) {
    cat(sprintf("    positive for %s marker(s): %d cells\n",
                n, pos_tbl[[n]]))
  }
  
  # --------------------------------------------------------
  # 3d. Filter: keep cells positive for 1, 2, or 3 markers
  #     Discard: 0 (no signal) and ALL markers (noise)
  # --------------------------------------------------------
  n_all <- length(marker_cols_present)   # max possible = markers in this ROI
  
  final_df <- master %>%
    filter(n_positive >= 1, n_positive <= 3)
  
  cat("  After filter (1-3 markers positive):", nrow(final_df), "cells\n")
  cat("  Discarded (0 positive):",
      sum(master$n_positive == 0), "cells\n")
  cat("  Discarded (all positive, n >=", n_all, "):",
      sum(master$n_positive >= n_all), "cells\n\n")
  
  if (nrow(final_df) == 0) {
    cat("  No cells remaining after filter -- skipping\n\n"); next
  }
  
  # --------------------------------------------------------
  # 3e. Build final output columns in correct order:
  #     Cell ID | Classification | marker cols | X | Y
  #     Only include marker columns that have at least one
  #     non-NA value (i.e. at least one positive cell)
  # --------------------------------------------------------
  
  # ---- Rebuild Classification from actual non-NA markers ----
  # The original E_Classification string came from QuPath and
  # lists ALL markers QuPath assigned to the cell, regardless
  # of whether they passed the intensity cutoff gates here.
  # We now replace it with a string built purely from which
  # marker intensity columns are non-NA for each cell — i.e.
  # only markers that actually passed their cutoff gate.
  # Format matches the original: "LAMP3: CCR7: IDO1" etc.
  # If no markers are non-NA (shouldn't happen after the
  # n_positive >= 1 filter above) we write "Unclassified".
  
  final_df <- final_df %>%
    mutate(E_Classification = apply(
      select(., all_of(marker_cols_present)),
      MARGIN = 1,
      FUN = function(row) {
        # which marker codes are non-NA for this cell?
        active_codes <- marker_cols_present[!is.na(row[marker_cols_present])]
        if (length(active_codes) == 0) return("Unclassified")
        # convert codes to biological names, collapse with ": "
        paste(code_to_name[active_codes], collapse = ": ")
      }
    ))
  
  out_df <- final_df %>%
    select(-n_positive) %>%          # drop before renaming
    select(
      Cell_ID        = B_ObjectID,
      Classification = E_Classification,
      all_of(marker_cols_present),   # marker cols still have code names here
      X_um           = H_CentroidX_um,
      Y_um           = I_CentroidY_um
    ) %>%
    rename_with(
      .fn   = ~ paste0(code_to_name[.], " (", ., ")"),
      .cols = all_of(marker_cols_present)   # only rename marker cols
    )
  
  # --------------------------------------------------------
  # 3f. Save as formatted Excel
  # --------------------------------------------------------
  #install.packages("openxlsx")
  
  wb <- createWorkbook()
  addWorksheet(wb, paste0("ROI_", roi_num))
  
  # Header style: bold, light blue background
  header_style <- createStyle(
    fontName      = "Arial",
    fontSize      = 10,
    textDecoration = "bold",
    fgFill        = "#BDDAF0",
    halign        = "center",
    border        = "Bottom",
    borderColour  = "#2F75B6",
    wrapText      = TRUE
  )
  
  # Cell ID column style
  id_style <- createStyle(
    fontName = "Arial", fontSize = 9,
    fontColour = "#595959"
  )
  
  # Marker intensity columns style (numeric, 4 decimal places)
  num_style <- createStyle(
    fontName     = "Arial",
    fontSize     = 9,
    numFmt       = "0.0000",
    halign       = "right"
  )
  
  # Classification and coordinate style
  text_style <- createStyle(
    fontName = "Arial", fontSize = 9
  )
  
  # Write data
  writeData(wb, paste0("ROI_", roi_num), out_df,
            startRow = 1, startCol = 1,
            headerStyle = header_style,
            borders = "columns",
            borderColour = "#D9D9D9")
  
  # Apply styles to columns
  n_cols <- ncol(out_df)
  n_rows <- nrow(out_df)
  
  # Cell ID (col 1)
  addStyle(wb, paste0("ROI_", roi_num),
           style = id_style, rows = 2:(n_rows+1), cols = 1,
           gridExpand = TRUE)
  
  # Classification (col 2)
  addStyle(wb, paste0("ROI_", roi_num),
           style = text_style, rows = 2:(n_rows+1), cols = 2,
           gridExpand = TRUE)
  
  # Marker columns (cols 3 to n_cols-2)
  if (n_cols > 4) {
    addStyle(wb, paste0("ROI_", roi_num),
             style = num_style,
             rows = 2:(n_rows+1),
             cols = 3:(n_cols-2),
             gridExpand = TRUE)
  }
  
  # X and Y coordinate columns (last 2)
  addStyle(wb, paste0("ROI_", roi_num),
           style = num_style,
           rows = 2:(n_rows+1),
           cols = (n_cols-1):n_cols,
           gridExpand = TRUE)
  
  # Column widths
  setColWidths(wb, paste0("ROI_", roi_num),
               cols = 1,        widths = 38)   # Cell ID (UUID)
  setColWidths(wb, paste0("ROI_", roi_num),
               cols = 2,        widths = 35)   # Classification
  if (n_cols > 4) {
    setColWidths(wb, paste0("ROI_", roi_num),
                 cols = 3:(n_cols-2), widths = 18)  # Marker cols
  }
  setColWidths(wb, paste0("ROI_", roi_num),
               cols = (n_cols-1):n_cols, widths = 14)  # X, Y
  
  # Freeze the header row
  freezePane(wb, paste0("ROI_", roi_num), firstRow = TRUE)
  
  # Add a summary sheet
  addWorksheet(wb, "Summary")
  
  summary_data <- data.frame(
    Item  = c("ROI", "Total cells (1-3 markers positive)",
              "Cells positive for 1 marker",
              "Cells positive for 2 markers",
              "Cells positive for 3 markers",
              "Cells discarded (0 markers)",
              "Cells discarded (all markers)",
              "Markers included"),
    Value = c(
      roi_num,
      nrow(final_df),
      sum(final_df$n_positive == 1, na.rm = TRUE),
      sum(final_df$n_positive == 2, na.rm = TRUE),
      sum(final_df$n_positive == 3, na.rm = TRUE),
      sum(master$n_positive == 0),
      sum(master$n_positive >= n_all),
      paste(marker_cols_present, collapse = ", ")
    )
  )
  
  writeData(wb, "Summary", summary_data,
            headerStyle = header_style)
  setColWidths(wb, "Summary", cols = 1:2, widths = c(35, 60))
  
  # Save
  out_path <- file.path(excel_dir,
                        sprintf("ROI_%02d_final.xlsx", roi_num))
  saveWorkbook(wb, out_path, overwrite = TRUE)
  cat(sprintf("  Saved: %s\n\n", basename(out_path)))
}

cat("===== All ROI Excel files saved to:", excel_dir, "=====\n")
