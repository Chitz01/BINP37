# BINP37
# Reproducible Computational Workflow for MACSima Multiplex Immunofluorescence Spatial Proteomics Analysis in Tonsillar Cancer

A reproducible bioinformatics pipeline for multiplex immunofluorescence spatial proteomics analysis of tonsillar cancer tissues, integrating Fiji, QuPath, and R.

## Project Information

| Field | Details |
|---|---|
| **Course** | BINP37 – Research Project in Bioinformatics |
| **Credits** | 15 ECTS |
| **Student** | Chetana Varada |
| **Supervisor** | Malin Lindstedt |
| **Co-supervisor** | Kristi Ajazi |
| **Department** | Immunotechnology, Lund University |
| **Supervisor Email** | malin.lindsted@immun.lth.se |

## Table of Contents

- [Background](#background)
- [Dataset](#dataset)
- [Requirements](#requirements)
- [Repository Structure](#repository-structure)
- [Workflow Overview](#workflow-overview)
- [Usage](#usage)
- [Output Files](#output-files)
- [Results Summary](#results-summary)
- [Reproducibility](#reproducibility)
- [References](#references)
- [License](#license)

## Background

The tumor microenvironment (TME) of tonsillar cancer contains diverse immune cell populations whose spatial organization influences prognosis and immunotherapy response. Multiplex immunofluorescence platforms such as MACSima enable simultaneous protein detection in intact tissue sections, but no standardized computational workflow exists for analyzing such data.

This project developed a reproducible end-to-end pipeline covering:

- Image preprocessing and composite generation **(Fiji)**
- Nuclear segmentation and fluorescence intensity extraction **(QuPath)**
- Quality control, distribution aware normalization, and marker specific gating **(R — `qc.R`)**
- ROI level multi-marker cell reconstruction and tissue level consolidation **(R)**
- Unsupervised immune cell phenotyping via UMAP, hierarchical clustering, and pairwise distance dendrograms **(R)**

The workflow was applied to **nine ROIs** across **four tissue samples**:

| ROI Group | ROIs | Tissue |
|---|---|---|
| ROI1 | roi1 | Tonsillar cancer (TC70) |
| ROI_TC68 | roi2, roi3, roi4, roi5 | Tonsillar cancer (TC68) |
| ROI_CTRL | roi6, roi7 | Control tonsil |
| ROI_TC65 | roi8, roi9 | Tonsillar cancer (TC65) |

## Dataset

Each ROI contains eight composite measurement files (`Comp1ROI<N>.txt` – `Comp10ROI<N>.txt`) exported from QuPath, covering combinations of the following markers:

| Channel Code | Marker | Biological Identity |
|---|---|---|
| 1_APC | LAMP3 | Mature / migratory DC marker |
| 3_FITC | CCR7 | DC / lymphocyte homing receptor |
| 4_PE | XCR1 | cDC1 identity |
| 5_FITC | IDO1 | Immunosuppressive enzyme |
| 5_PE | SPP1 | Macrophage survival factor (osteopontin) |
| 6_FITC | CD123 | pDC / transitional DC marker |
| 8_APC | IFNA2 | Type I interferon / ISG signature |
| 8_FITC | CXCL10 | IFN-γ-induced chemokine |
| 9_FITC | CXCL9 | IFN-γ-induced chemokine |
| 10_FITC | CD8a | Cytotoxic T cell marker |
| 11_APC | CD1a | Langerhans / immature DC marker |
| 11_FITC | CD300E | Myeloid activation receptor |
| 11_PE | CD163 | Macrophage scavenger receptor |
| 13_FITC | PanCK | Epithelial / tumour marker |
| 14_APC | MX1 | Interferon-stimulated gene (ISG) |
| 15_APC | FOXP3 | Regulatory T cell marker |
| 15_PE | CD19 | B cell marker |
| 16_APC | CD11c | Dendritic cell / myeloid marker |
| 17_PE | CD4 | T helper cell marker |
| 19_APC | TIM3 | T cell exhaustion marker |
| 19_PE | GZMB | Cytotoxic / NK cell marker |
| 21_APC | CLEC9A | cDC1 identity |

DAPI was included in all composites for nuclear segmentation and is excluded from downstream analysis.

## Requirements

### Software

| Tool | Version | Purpose |
|---|---|---|
| [Fiji / ImageJ](https://fiji.sc/) | ≥ 2.9 | Image preprocessing and composite generation |
| [QuPath](https://qupath.github.io/) | 0.7.0 | Cell detection and intensity extraction |
| [R](https://www.r-project.org/) | ≥ 4.2 | QC, normalization, gating, clustering (`qc.R`) |
| RStudio | 2025.09.2+418 | IDE for R analysis |

### R Packages

```r
install.packages(c(
  "ggplot2",        # visualization
  "ggridges",       # ridge density plots
  "dplyr",          # data manipulation
  "tidyr",          # data reshaping
  "readr",          # file I/O
  "openxlsx",       # Excel export (final_excel/)
  "umap",           # UMAP dimensionality reduction
  "ComplexHeatmap", # clustered heatmaps
  "dendextend",     # dendrogram visualization
  "ks"              # Sheather-Jones KDE for bimodal gating
  "reshape2",     # dendrogram visualization
  "Seurat",       # clustering (v5.1.0)
))
# Bioconductor
BiocManager::install("SpatialExperiment")
```

## Repository Structure

```
BINP37/
├── README.md                          # This file
├── qc.R                               # Main R analysis script
│
├── Q/
│   ├── measurement/                   # Per-ROI QC and analysis outputs
│   │   ├── roi1/                      # Additional tonsillar sample
│   │   │   ├── Comp[1-10]ROI1.txt*    # QuPath measurement exports
│   │   │   ├── marker_distributions_facet.pdf
│   │   │   ├── marker_distributions_overlay.pdf
│   │   │   ├── marker_summary_stats.csv
│   │   │   ├── zscore_long.csv
│   │   │   ├── zscore_summary.csv
│   │   │   ├── individual_markers/    # Per-marker density PDFs
│   │   │   │   └── marker_<ID>.pdf    # e.g. marker_14_APC.pdf (MX1)
│   │   │   ├── normal_markers/        # Gating plots for normal-distributed markers
│   │   │   │   └── normal_gate_<ID>.pdf
│   │   │   ├── skewed_markers/        # Z-score gating plots for skewed markers
│   │   │   │   └── skewed_zscore_<ID>.pdf
│   │   │   └── output_csvs_roi1/      # Filtered per marker intensity CSVs
│   │   │       ├── 10_FITC_CD8a.csv
│   │   │       ├── 11_FITC_CD300E.csv
│   │   │       ├── 11_PE_CD163.csv
│   │   │       ├── 13_FITC_PanCk.csv
│   │   │       ├── 14_APC_MX1.csv
│   │   │       ├── 15_PE_CD19.csv
│   │   │       ├── 16_APC_CD11c.csv
│   │   │       ├── 17_PE_CD4.csv
│   │   │       ├── 19_APC_TIM3.csv
│   │   │       ├── 21_APC_CLEC9A.csv
│   │   │       ├── 4_PE_XCR1.csv
│   │   │       ├── 8_APC_IFNA2.csv
│   │   │       ├── 8_FITC_CXCL10.csv
│   │   │       ├── 9_FITC_CXCL9.csv
│   │   │       └── ...               # All 23 marker CSVs
│   │   │
│   │   ├── roi2/ – roi9/              # ROIs 2–9 (same structure as roi1)
│   │   │   ├── Comp[1-10]ROI<N>.txt  # QuPath exports (naming: Comp1ROI2.txt etc.)
│   │   │   ├── DensityPlots/          # Per-marker density PDFs
│   │   │   ├── individual_markers/
│   │   │   ├── normal_markers/
│   │   │   ├── skewed_markers/
│   │   │   ├── bimodal_markers/       # KDE peak detection plots (where applicable)
│   │   │   │   └── bimodal_zscore_<ID>.pdf
│   │   │   ├── explore_zscores/       # Z-score exploration plots per marker
│   │   │   │   └── explore_<ID>_<name>.pdf
│   │   │   ├── output_csvs/           # Filtered per-marker intensity CSVs
│   │   │   │   └── <channel>_<marker>.csv
│   │   │   ├── final_excel/           # Integrated multi-marker cell table
│   │   │   │   └── ROI_0<N>_final.xlsx
│   │   │   ├── marker_distributions_facet.pdf
│   │   │   ├── marker_distributions_overlay.pdf
│   │   │   ├── marker_summary_stats.csv
│   │   │   └── zscore_summary.csv
│   │
│   └── plots/                         # Final analysis figures per ROI group
│       ├── roi1/
│       │   ├── final_umap.png         # UMAP of immune cell populations
│       │   ├── final_heatmap.png      # Cluster marker expression heatmap
│       │   ├── Pairwise_Dist_ROI1.png # Pairwise distance dendrogram
│       │   └── spatial_umap_ROI1.png  # Spatially resolved UMAP
│       ├── roi65/                     # ROI_TC65 (roi8 + roi9)
│       │   ├── dimplot_final.png
│       │   ├── dimplot_legend_final.png
│       │   ├── DimPlot_num.png
│       │   ├── heatmap.png
│       │   └── pair_dist.png
│       ├── roi68/                     # ROI_TC68 (roi2–roi5)
│       │   ├── dimplot_final.png
│       │   ├── dimplot_SeuClus.png
│       │   ├── heatmap.png
│       │   └── Pair_dist_final.png
│       └── roiCTRL/                   # ROI_CTRL (roi6 + roi7)
│           ├── dimplot_final.png
│           ├── dimplot_legend_final.png
│           ├── DimPlot_num.png
│           ├── heatmap.png
│           └── pair_dist.png
```

> **Note:** Raw QuPath composite measurement files (`Comp<N>ROI<N>.txt`) are present for roi2 to roi9 but not committed for roi1 due to size. The processed outputs (`output_csvs/`, `final_excel/`) are included for all ROIs.

## Usage

### Step 1 — Image Preprocessing (Fiji)

1. Open Fiji and import individual marker TIFF images per composite.
2. Verify image dimensions match the DAPI channel (`Image → Adjust → Canvas Size` if needed).
3. Generate composites: `Image → Color → Merge Channels`
   - Assign DAPI to the **blue** channel consistently.
   - Enable **Create Composite** before merging.
4. Export all composites as TIFF.

### Step 2 — Cell Detection and Feature Extraction (QuPath v0.7.0)

1. Create a QuPath project and import composite TIFFs as **Fluorescence**.
2. Duplicate channels (except DAPI): `Classify → Training Images → Create Duplicate Channels`.
3. Annotate positive/background regions per marker and train object classifiers.
4. Run DAPI-based cell detection with these standardized parameters:

| Parameter | Value |
|---|---|
| Pixel size | 0.5 µm |
| Background radius | 20 µm |
| Sigma | 1.0 µm |
| Min cell area | 5 µm² |
| Max cell area | 250 µm² |
| Threshold | 20 |
| Cell expansion | 2 µm |

5. Extract intensity features: `Analyze → Calculate Features → Add Intensity Features`.
6. Apply composite classifiers per tissue type.
7. Export detection measurements → saved as `Q/measurement/roi<N>/Comp<X>ROI<N>.txt`.

### Step 3–8 — Full R Analysis (`qc.R`)

All downstream steps (QC, normalization, gating, ROI integration, consolidation, UMAP, heatmap, dendrograms) are implemented in the single script `qc.R` at the repository root.

```r
# Set your working directory to the repo root, then:
source("qc.R")
```
Step 8: qc.R — Clustering & Visualization
- Scale matrix, run UMAP
- Seurat: SNN graph + Louvain clustering
- Hierarchical heatmap (ComplexHeatmap)
- Pairwise distance dendrograms (stats + ggplot2 + reshape2)
- Save plots → Q/plots/roi*/

Input files are read from `Q/measurement/roi<N>/Comp<X>ROI<N>.txt`.
All outputs are written automatically to their respective subdirectories under `Q/measurement/roi<N>/` and `Q/plots/`.

## Output Files

### Per-ROI outputs (`Q/measurement/roi<N>/`)

| File / Folder | Description |
|---|---|
| `marker_distributions_facet.pdf` | Faceted density plots for all markers |
| `marker_distributions_overlay.pdf` | Overlay density plot across all markers |
| `marker_summary_stats.csv` | Per-marker statistics (mean, median, SD, min, max) |
| `zscore_summary.csv` | Z-score normalization parameters per marker |
| `zscore_long.csv` | Long-format Z-score dataset (roi1 only) |
| `individual_markers/marker_<ID>.pdf` | Per-marker raw intensity density plot |
| `normal_markers/normal_gate_<ID>.pdf` | Gating visualization for normal-distributed markers |
| `skewed_markers/skewed_zscore_<ID>.pdf` | Z-score gating plot for skewed markers |
| `bimodal_markers/bimodal_zscore_<ID>.pdf` | KDE peak detection plot for bimodal markers |
| `explore_zscores/explore_<ID>_<name>.pdf` | Z-score exploration plot per marker |
| `output_csvs[_roi1]/<ch>_<name>.csv` | Filtered intensity CSV per marker (e.g. `14_APC_MX1.csv`) |
| `final_excel/ROI_0<N>_final.xlsx` | Integrated multi-marker cell table with spatial coordinates |

### Final analysis figures (`Q/plots/`)

| File | ROI Group | Description |
|---|---|---|
| `roi1/final_umap.png` | ROI1 | UMAP of immune cell populations |
| `roi1/final_heatmap.png` | ROI1 | Cluster mean marker expression heatmap |
| `roi1/Pairwise_Dist_ROI1.png` | ROI1 | Pairwise distance dendrogram |
| `roi1/spatial_umap_ROI1.png` | ROI1 | Spatially resolved UMAP |
| `roi65/dimplot_final.png` | ROI_TC65 | UMAP with population labels |
| `roi65/heatmap.png` | ROI_TC65 | Cluster expression heatmap |
| `roi65/pair_dist.png` | ROI_TC65 | Pairwise distance dendrogram |
| `roi68/dimplot_final.png` | ROI_TC68 | UMAP with population labels |
| `roi68/heatmap.png` | ROI_TC68 | Cluster expression heatmap |
| `roi68/Pair_dist_final.png` | ROI_TC68 | Pairwise distance dendrogram |
| `roiCTRL/dimplot_final.png` | ROI_CTRL | UMAP with population labels |
| `roiCTRL/heatmap.png` | ROI_CTRL | Cluster expression heatmap |
| `roiCTRL/pair_dist.png` | ROI_CTRL | Pairwise distance dendrogram |

## Results Summary

Unsupervised UMAP analysis across TC70 and TC65 tissue samples identified **eight distinct immune-cell populations**:

**For ROI1 (TC70):**

- Exhausted CD4+ T cells (TIM3, CD4)
- Exhausted CD8+ T cells (TIM3, CD8a)
- Exhausted T cells mixed (TIM3, CD4, CD8a)
- Cytotoxic CD8+ T cells (GZMB, CD8a)
- Tumour infiltrating immune cells (PanCK, CD4, CD8a)
- cDC1s (CLEC9A, CD11c, XCR1)
- Tumour infiltrating cDC1s (CLEC9A, PanCK, CD11c)
- CD163+ macrophages (IFNA2, CD163, CD11c)

**For ROI_TC65:**

- CD19+ cells (CD8, CD11c, CD19)
- Exhausted CD4+ T cells (TIM3, CD4)
- CD123+ pDC1s (CD123)
- MX1+ cDC1s (MX1, CLEC9A)
- cDC1s (CLEC9A, XCR1)
- CD163+ CXCL9+ macrophages (CD163, CXCL9)
- Tumour infiltrating CD4+ T cells (PanCK)
- Tumour infiltrating cDC1s (CLEC9A, PanCK)


## Reproducibility

All code is version-controlled and available at:

**GitHub:** [https://github.com/Chitz01/BINP37](https://github.com/Chitz01/BINP37)

To reproduce the full analysis from raw QuPath exports:

```bash
git clone https://github.com/Chitz01/BINP37.git
cd BINP37
```

Then in R:
```r
source("qc.R")
```

Raw measurement files (`Comp<N>ROI<N>.txt`) for roi2–roi9 are included in the repository. To reproduce roi1 from scratch, run cell detection in QuPath as described in [Step 2](#step-2--cell-detection-and-feature-extraction-qupath-v070) and place outputs in `Q/measurement/roi1/`.

To record your R session for full reproducibility:
```r
sessionInfo()
```

## References

1. Ferris RL. Immunology and immunotherapy of head and neck cancer. J Clin Oncol. 2015;33(29):3293–3304. doi:10.1200/JCO.2015.61.1509
2. Mantovani A, Sica A, Sozzani S, Allavena P, Vecchi A, Locati M. The chemokine system in diverse forms of macrophage activation and polarization. Trends Immunol. 2004;25(12):677–686. doi:10.1016/j.it.2004.09.015
3. Goltsev Y, Samusik N, Kennedy-Darling J, et al. Deep profiling of mouse splenic architecture with CODEX multiplexed imaging. Cell. 2018;174(4):968–981.e15. doi:10.1016/j.cell.2018.07.010
4. Gut G,  Herrmann MD, Pelkmans L. Multiplexed protein maps link subcellular organization to cellular states. Science. 2018;361(6401):eaar7042. doi:10.1126/science.aar7042
5. Schindelin J, Arganda-Carreras I, Frise E, et al. Fiji: an open-source platform for biological-image analysis. Nat Methods. 2012;9(7):676–682. doi:10.1038/nmeth.2019
6. Bankhead P, Loughrey MB, Fernández JA, et al. QuPath: Open source software for digital pathology image analysis. Sci Rep. 2017;7:16878. doi:10.1038/s41598-017-17204-5
<<<<<<< HEAD
7. Wickham H. ggplot2: Elegant Graphics for Data Analysis. New York: Springer-Verlag; 2016.
=======
7. Wickham H. ggplot2: Elegant Graphics for Data Analysis. New York: Springer-Verlag; 2016
>>>>>>> 8f79e47 (Update Report and README with new changes)
8. McInnes L, Healy J, Melville J. UMAP: Uniform manifold approximation and projection for dimension reduction. arXiv. 2018. arXiv:1802.03426.
9. Gu Z, Eils R, Schlesner M. Complex heatmaps reveal patterns and correlations in multidimensional genomic data. Bioinformatics. 2016;32(18):2847–2849. doi:10.1093/bioinformatics/btw313
10. Schneider WM, Chevillotte MD, Rice CM. Interferon-stimulated genes: a complex web of host defenses. Annu Rev Immunol. 2014;32:513–545. doi:10.1146/annurev-immunol-032713-120231
11. Wack A, Terczyńska-Dyla E, Hartmann R. Guarding the frontiers: the biology of type III interferons. Nat Immunol. 2015;16(8):802–809. doi:10.1038/ni.3212
12. Tokunaga R, Zhang W, Naseem M, et al. CXCL9, CXCL10, CXCL11/CXCR3 axis for immune activation – a target for novel cancer therapy. Cancer Treat Rev. 2018;63:40–47. doi:10.1016/j.ctrv.2017.11.007
13. Rodriques SG, Stickels RR, Goeva A, et al. Slide-seq: A scalable technology for measuring genome-wide expression at high spatial resolution. Science. 2019;363(6434):1463–1467. doi:10.1126/science.aaw1219
14. Aebi M, Fäh J, Hurt N, et al. cDNA structures and regulation of two interferon-induced human Mx proteins. Mol Cell Biol. 1989;9(11):5062–5072. doi:10.1128/MCB.9.11.5062 
15. Sheather SJ, Jones MC. A reliable data-based bandwidth selection method for kernel density estimation. J R Stat Soc Series B Stat Methodol. 1991;53(3):683–690. doi:10.1111/j.2517-6161.1991.tb01857.x
<<<<<<< HEAD
=======

>>>>>>> 8f79e47 (Update Report and README with new changes)
