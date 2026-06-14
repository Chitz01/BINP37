#MACSIMA ROIs 
rm(list = ls())
#ROI1

library("SPIAT")
library("alphahull")
library("FNN")
library("dplyr")
library("ggplot2")
library(sp)
library(SummarizedExperiment)
library(Biobase)
library(Seurat)
library(GenomeInfoDb)
library( IRanges)
library(S4Vectors)
library(Matrix)
library(S4Vectors)
library(ggrepel)
library(BiocGenerics)
library(readxl)
library(data.table) 
library(readr)
library(stats4)
library(geosphere)
library(MatrixGenerics)
library(matrixStats)
library(MatrixGenerics)
library(SummarizedExperiment)
library(SingleCellExperiment)
library(utils)
library(stringr) #needed!


#df <- read_delim("C:/Users/Kristi/OneDrive - Lund University/Skrivbordet/My_papers/Xenium_biology_paper/MACSima/ROIs excel files -Chetana/Copy of ROI_01_final.xlsx", delim = ";", escape_double = FALSE, trim_ws = TRUE)
#df <- read_excel("C:/Users/Kristi/OneDrive - Lund University/Skrivbordet/My_papers/Xenium_biology_paper/MACSima/ROIs excel files -Chetana/Copy of ROI_01_final.xlsx")

#THIS FILE UPLOAD FORCES THE COLUMNS THAT START WITH A na TO BE READ AS THE FIRST ONCES, OTHERWISE THE NUMBER WILL BE TRANSFORMED IN "TRUE" OR "NA"

df <- read_excel(
  "/Users/chetanav/Documents/LU/SEM2/BINP37/Q/final_excel/ROI_01_final.xlsx",
  col_types = c(
    "text",    # Cell_ID
    "text",    # Classification
    rep("numeric", 22), # marker columns
    "numeric", # X_um
    "numeric"  # Y_um
  )
)


#Label cells
df$Name <- paste0("Cell_", seq_len(nrow(df)))

#Check unique rownames /cell types
unique(df$Classification)

#Keep only rows with one, two, three markers
#NOT NEEDED HERE , ALREADY DONE
#df <- df %>%
 # filter(str_count(Classification, ":") %in% c(0, 1, 2))

#Check again unique rownames /cell types
unique(df$Classification)
unique(df$Phenotype)
#create a new column called phenotype where the markers will be substituted with the annotation
df$Phenotype <- df$Classification

df <- df %>%
  mutate(
    Phenotype = as.character(Phenotype),
    Phenotype = recode(
      Phenotype,
      "LAMP3: SPP1" = "LAMP3+ DCs_SPP1+ macrophages region",
      "LAMP3: IDO1: CXCL9" = "LAMP3+IDO1+ DCs_CXCL9+ macrophages region",
      "LAMP3" = "LAMP3+ DCs",
      "LAMP3: IDO1: SPP1" = "LAMP3+IDO1+ DCs_SPP1 macrophages region",
      "LAMP3: CXCL9: SPP1" = "LAMP3+DCs_CXCL9+_SPP1+ macrophages region",
      "LAMP3: CCR7: CXCL9" = "LAMP3+DCs_CXCL9+ macrophages region",
      "LAMP3: CXCL9" = "LAMP3+DCs_CXCL9+ macrophages region",
      "LAMP3: CCR7: IDO1" = "LAMP3+IDO1+ DCs",
      "LAMP3: IDO1" = "LAMP3+IDO1+ DCs",
      "LAMP3: CCR7" = "LAMP3+ DCs",
      "LAMP3: CCR7: SPP1" = "LAMP3+ DCs_SPP1+ macrophages region",
      "CD8a: PanCk: CLEC9A" = "CD8+ T cells_PanCk+ Tumour cells_cDC1s region",
      "CD8a: XCR1: CLEC9A" = "CD8+ T cells_cDC1s region",
      "CD8a: PanCk: CD11c" = "CD8+ T cells_PanCk+ Tumour cells_cDC1s region",
      "CD8a: CD11c: CLEC9A" = "CD8+ T cells_cDC1s region",
      "CD8a: XCR1: CD11c" = "CD8+ T cells_cDC1s region",
      "CD8a: PanCk: XCR1" = "CD8+ T cells_PanCk+ Tumour cells_cDC1s region",
      "CD8a: CLEC9A" = "CD8+ T cells_cDC1s region",
      "CD8a: XCR1" = "CD8+ T cells_cDC1s region",
      "CD8a: PanCk" = "CD8+ T cells_PanCk+ Tumour cells region",
      "CD8a: CD11c" = "CD8+ T cells_cDC1s region",
      "CD8a: PanCk: CD163" = "CD8+ T cells_PanCk+ Tumour cells_CD163+  macrophages",
      "CXCL9: CD8a: CXCL10" = "CD8+ T cells_CXCL9+CXCL10+ macrophages region",
      "CD8a: CD163" = "CD8+ T cells_CD163+ macrophages region",
      "CD8a: CXCL10" = "CD8+ T cells_CXCL10+ macrophages region",
      "CD8a: PanCk: CXCL10" = "CD8+ T cells_PanCk+ Tumour cells_CXCL10+ macrophages region",
      "CD8a: CXCL10: CD163" = "CD8+ T cells_CXCL10+_CD163+ macrophages region",
      "CXCL9: CD8a: CD163" = "CD8+ T cells_CXCL9+_CD163+ macrophages region",
      "CXCL9: CD8a: PanCk" = "CD8+ T cells_PanCk+ Tumour cells_CXCL9+ macrophages region",
      "CXCL9: CD8a" = "CD8+ T cells_CXCL9+ macrophages region",
      "CD8a: GZMB: CD4" =" GZMB+CD8+ T cells_CD4+ T cells region",
      "CD8a: GZMB: MX1" = "GZMB+MX1+CD8+ T cells",
      "CD8a: FOXP3: CD4"= "CD8+ T cells_FOXP3+CD4+ T cells",
      "CD8a: CD4" ="CD8+ T cells_CD4+ T cells region",
      "CD8a"= "CD8+ T cells",
      "CD8a: FOXP3: MX1"= "CD8+MX1+FOXP3+ T cells",
      "CD8a: MX1" ="CD8A+MX1+ T cells",
      "CD8a: FOXP3"="CD8+FOXP3+ T cells",
      "CD8a: GZMB: FOXP3"="GZMB+CD8+ T cells_FOXP3+CD4+ T cells",
      "CD8a: CD11c: CD19"= "CD8+ T cells_DCs_B cells_region",
      "CD8a: CD11c: CD123" ="CD8+ T cells_pDCs_region",
      "CD8a: CD123: CD19"="CD8+ T cells_pDCs_B cells_region",
      "CD8a: CD19"="CD8+ T cells_B cells_region",
      "CD8a: CD123"="CD8+ T cells_pDCs_region",
      "CD8a: PanCk: TIM3"="CD8+ T cells_PanCk Tumour cells_TIM3+CD4+ T cells region",
      "CD8a: PanCk: CD4"="CD8+ T cells_PanCk Tumour cells_CD4+ T cells region",
      "CD8a: CD4: TIM3"="CD8+ T cells_PanCk Tumour cells_TIM3+CD4+ T cells region",
      "CD8a: TIM3"="CD8+ T cells_TIM3+CD4+ T cells region",
      "CD1a"= "CD1A+MoDCs_like cells",
      "CD300E: CD1a"="CD300E+ macrophages_CD1A+MoDCs_like cells region",
      "CD11c: CD163: CD1a"="CD163+ macrophages_CD1A+MoDCs_like cells region",
      "CD163: IFNA2: CD1a"="CD163+ macrophages_IFNA2+ cells_CD1A+MoDCs_like cells region",
      "CXCL9: CD300E: CD1a"="CXCL9+_CD300E+ macrophages_CD1A+MoDCs_like cells region",
      "CD11c: IFNA2: CD1a" ="IFNA2+ cells_CD1A+MoDCs_like cells region",
      "CD163: CD1a"= "CD163+ macrophages_CD1A+MoDCs_like cells region",
      "CXCL9: CD163: CD1a"="CXCL9+_CD163+ macrophages_CD1A+MoDCs_like cells region",
      "CD11c: CD300E: CD1a"="CD11c+_CD300E+ macrophages_CD1A+MoDCs_like cells region",
      "CD11c: CD1a"="CD1A+MoDCs_like cells" ,
      "CD163: CD300E: CD1a"="CD163+CD300E+_macrophages_CD1A+MoDCs_like cells region",
      "IFNA2: CD300E: CD1a"="CD300E+ macrophages_IFNA2+ cells_CD1A+MoDCs_like cells region",
      "CXCL9: CD1a"="CXCL9+ macrophages_CD1A+MoDCs_like cells region",
      "CXCL9: IFNA2: CD1a"="CXCL9+ macrophages_IFNA2+ cells_CD1A+MoDCs_like cells region",
      "CD300E" ="CD300E+ macrophages",
      "CXCL9: CD300E"="CXCL9+_CD300E+ macrophages regions",
      "CXCL9: CD163: CD300E"="CXCL9+_CD163+CD300E+ macrophages",
      "CD163: CD300E"="CD163+CD300E+ macrophages",
      "CD11c: CD163: CD300E"="CD163+CD300E+ macrophages",
      "CXCL9: IFNA2: CD300E"="CXCL9+_CD300E+ macrophages_IFNA2+ cells region",
      "CXCL9: CD11c: CD300E"="CXCL9+_CD300E+ macrophages regions",
      "CD11c: IFNA2: CD300E"="CD300E+ macrophages_IFNA2+ cells region",
      "CD11c: CD300E"="CD300E+ macrophages",
      "PanCk: CD163"="PanCk Tumour cells_CD163+ macrophages",
      "CD163"="CD163+ macrophages",
      "PanCk: CXCL10: CD163"="PanCk Tumour cells_CD163+_CXCL10+ macrophages region",
      "CXCL9: CXCL10: CD163"="CD163+_CXCL10+CXCL9+ macrophages region",
      "CXCL10: CD163"="CD163+_CXCL10+ macrophages region",
      "CXCL9: PanCk: CD163"="PanCk Tumour cells_CD163+_CXCL9+ macrophages region",
      "CXCL9: CD163"="CD163+_CXCL9+ macrophages region",
      "CD11c: CD163: IFNA2"="CD11c+CD163+_IFNA2+ cells region",
      "CD11c: CD163"="CD11c+CD163+ macrophages",
      "CD163: IFNA2"="CD163+_IFNA2+ cells region",
      "CXCL9: CD163: IFNA2"="CXCL9+_CD163+ macrophages_IFNA2+ cells region",
      "CXCL9: CD11c: CD163"="CD163+_CXCL9+ macrophages region",
      "PanCk: CD11c: CLEC9A"="PanCk Tumour cells_cDC1s region",
      "PanCk: CLEC9A"="PanCk Tumour cells_cDC1s region",
      "PanCk: XCR1: CLEC9A"="PanCk Tumour cells_cDC1s region",
      "PanCk: XCR1: CD11c"="PanCk Tumour cells_cDC1s region",
      "PanCk"="PanCk Tumour cells",
      "PanCk: XCR1"="PanCk Tumour cells_cDC1s region",
      "PanCk: CD11c"="PanCk Tumour cells_cDC1s region",
      "CXCL9: PanCk: CXCL10"="PanCk Tumour cells_CXCL10+CXCL9+ macrophages region",
      "CXCL9: PanCk"="PanCk Tumour cells_CXCL9+ macrophages region",
      "PanCk: CXCL10"="PanCk Tumour cells_CXCL10+ macrophages region",
      "PanCk: CD4: TIM3"="PanCk Tumour cells_TIM3+CD4+ T cells region",
      "PanCk: CD4"="PanCk Tumour cells_CD4+ T cells region",
      "PanCk: TIM3"="PanCk Tumour cells_CD4+ T cells region",
      "CD11c: CLEC9A: MX1"="cDC1s_MX1+ cells region",
      "CLEC9A: MX1"="cDC1s_MX1+ cells region",
      "CLEC9A: MX1: IFNA2"="cDC1s_MX1+ cells_IFNA2+ cells region",
      "XCR1: CLEC9A: MX1"="cDC1s_MX1+ cells region",
      "CD11c: MX1: IFNA2"="cDC1s_MX1+ cells_IFNA2+ cells region",
      "XCR1: MX1: IFNA2"="cDC1s_MX1+ cells_IFNA2+ cells region",
      "XCR1: CD11c: MX1"="cDC1s_MX1+ cells_IFNA2+ cells region",
      "MX1: IFNA2"="MX1+ cells_IFNA2+ cells region",
      "XCR1: MX1"="cDC1s_MX1+ cells region",
      "CD11c: MX1"="cDC1s_MX1+ cells region",
      "MX1"="MX1+ cells region",
      "FOXP3: MX1"="FOXP3+CD4+ T cells_MX1+ cells region",
      "MX1: CD4"="FOXP3+CD4+ T cells_MX1+ cells region",
      "FOXP3: MX1: CD4"="FOXP3+CD4+ T cells_MX1+ cells region",
      "GZMB: MX1: CD4"="GZMB+cells_CD4+ T cells_MX1+ cells region",
      "GZMB: FOXP3: MX1"="GZMB+cells_FOXP3+CD4+ T cells_MX1+ cells region",
      "FOXP3"="FOXP3+CD4+ cells",
      "FOXP3: CD4"="FOXP3+CD4+ cells",
      "GZMB: FOXP3: CD4"="GZMB+cells_FOXP3+CD4+ cells region",
      "GZMB: FOXP3"="GZMB+cells_FOXP3+CD4+ cells region",
      "CD11c: CD19"="GZMB+cells_FOXP3+CD4+ cells region",
      "CD11c: CD123: CD19"="DC5_CD19+ B cells region",
      "CD19"="CD19+ B cells",
      "CD123: CD19"="DC5_CD19+ B cells region",
      "CD11c: CLEC9A: IFNA2"="cDC1s_IFNA2+ cells region",
      "CD11c: CLEC9A"="cDC1s",
      "XCR1: CD11c: IFNA2"="cDC1s_IFNA2+ cells region",
      "CD11c: IFNA2"="cDC1s_IFNA2+ cells region",
      "XCR1: CD11c: CLEC9A"="cDC1s_IFNA2+ cells region",
      "XCR1: CD11c"="cDC1s",
      "CD11c"="CD11c+ cells",
      "CD11c: CD123"="DC5s",
      "CXCL9: CD11c: IFNA2"="Others",
      "CD4"="CD4+ T cells",
      "GZMB: CD4"="Others",
      "CD4: TIM3"="TIM3+CD4+ T cells",
      "TIM3"="TIM3+CD4+ T cells",
      "GZMB"="Others",
      "CLEC9A"="cDC1s",
      "XCR1: CLEC9A: IFNA2"="cDC1s_IFNA2+ cells region",
      "CLEC9A: IFNA2"="cDC1s_IFNA2+ cells region",
      "XCR1: CLEC9A"="cDC1s",
      "CCR7: IDO1: CXCL9"="CCR7+IDO1+ DCs_CXCL9+ macrophages region",
      "CCR7: IDO1"="CCR7+IDO1+ DCs",
      "CCR7: IDO1: SPP1"="CCR7+IDO1+ DCs_SPP1+ macrophages region",
      "CCR7: CXCL9: SPP1"="CCR7+ DCs_SPP1+_CXCL9+ macrophages region",
      "CCR7: CXCL9"="CCR7+ DCs_CXCL9+ macrophages region",
      "CCR7: SPP1"="CCR7+ DCs_SPP1+ macrophages region",
      "CCR7"="CCR7+ DCs",
      "XCR1"="cDC1s",
      "XCR1: IFNA2"="cDC1s_IFNA2+ cells region",
      "XCR1: CLEC9A: IFNA2"="cDC1s_IFNA2+ cells region",
      "IDO1"="IDO1+ cells",
      "IDO1: SPP1"="IDO1+_SPP1+ macrophages region",
      "IDO1: CXCL9: SPP1"="IDO1+_CXCL9+_SPP1+ macrophages region",
      "IDO1: CXCL9"="IDO1+_CXCL9+ macrophages region",
      "SPP1"="SPP1+ macrophages",
      "CXCL9: SPP1"="CXCL9+_SPP1+ macrophages region",
      "CD123"="DC5s",
      "CXCL9: IFNA2"="Others",
      "IFNA2"="IFNA2+ cells",
      "CXCL9: CXCL10"="CXCL9+CXCL10+ macrophages",
      "CXCL10"="CXCL10+ macrophages",
      "CXCL9"="CXCL9+ macrophages",
      "CD163: IFNA2: CD300E"= "Others",
      "CD8a: GZMB"="CD8+ T cells",
      "CD8a: MX1: CD4"="Others",
      "CXCL9: CD11c"="CXCL9+ macrophages",
      "CXCL9: CD11c: CD1a"="CXCL9+ macrophages_CD1a+MoDCs_like cells",
      "GZMB: MX1"="CD8a+MX1+ T cells",
      "IFNA2: CD1a"="CD1a+MoDCs_like cells",
      "IFNA2: CD300E"="Others",
      "CCR7: CXCL10"="CCR7+ DCs_CXCL10+ macrophages region",
      "CCR7: IDO1: CXCL10"="CCR7+ DCs_CXCL10+ macrophages region",
      "CCR7: SPP1: CXCL10"="CCR7+ DCs_SPP1+ macrophages region",
      "IDO1: CXCL10"="CXCL10+ macrophages",
      "IDO1: SPP1: CXCL10"="SPP1+_CXCL10+ macrophages region",
      "LAMP3: CCR7: CXCL10"="LAMP3+ DCs_CXCL10+ macrophages region",
      "LAMP3: CXCL10"="LAMP3+ DCs_CXCL10+ macrophages region",
      "LAMP3: IDO1: CXCL10"="LAMP3+ DCs_CXCL10+ macrophages region",
      "LAMP3: SPP1: CXCL10"="LAMP3+ DCs_SPP1+_CXCL10+ macrophages region",
      "SPP1: CXCL10"="SPP1+_CXCL10+ macrophages region"
   
    )
  )

# Find any Classification values that were NOT remapped
# (recode leaves them unchanged if no match is found)
unmapped <- df %>%
  filter(Classification == Phenotype) %>%   # still identical = no recode match
  pull(Classification) %>%
  unique() %>%
  sort()

if (length(unmapped) == 0) {
  cat("All Classification values have a Phenotype mapping -- OK\n")
} else {
  cat("WARNING:", length(unmapped), "Classification value(s) have NO Phenotype mapping:\n")
  cat(paste(" -", unmapped), sep = "\n")
  cat("\nAdd these to the recode() block to fix them.\n")
}

# --------------------------------------------------
# Create CT (Cell Type) and CR (Cell Region) columns
# --------------------------------------------------

df <- df %>%
  mutate(
    CT = ifelse(
      str_detect(Phenotype, regex("region", ignore_case = TRUE)),
      NA_character_,
      Phenotype
    ),
    CR = ifelse(
      str_detect(Phenotype, regex("region", ignore_case = TRUE)),
      Phenotype,
      NA_character_
    )
  )

# Check
table(is.na(df$CT))
table(is.na(df$CR))

# --------------------------------------------------
# Separate dataframes
# --------------------------------------------------

df_CT <- df %>%
  filter(!is.na(CT))

df_CR <- df %>%
  filter(!is.na(CR))


#NOT USING CT BUT USING CR SO NOT REQD
# --------------------------------------------------
# Keep only CTs of interest
# --------------------------------------------------

ct_markers_keep <- c(
  "CD1A+MoDCs_like cells",
  "IFNA2+ cells",
  "cDC1s",
  "CD8+ T cells",
  "GZMB+cells",
  "MX1+ cells",
  "FOXP3+CD4+ cells",
  "CD4+ T cells",
  "SPP1+ macrophages",
  "CD163+ macrophages",
  "CCR7+ DCs",
  "IDO1+ cells",
  "LAMP3+ DCs"
)

df_CT <- df_CT %>%
  filter(CT %in% ct_markers_keep)

# Check counts
table(df_CT$CT)

df_CT <- df_CT %>%
  filter(!CT %in% c(
    "CCR7+ DCs",
    "IFNA2+ cells",
    "IDO1+ cells"
  ))


table(df_CT$CT)


# Optional: save
write.csv(df_CT, "df_CT_ROI1.csv", row.names = FALSE)
write.csv(df_CR, "df_CR_ROI1.csv", row.names = FALSE)


colnames(df_CR)[3:24] <- paste0("mean_", colnames(df_CR)[3:24])

#check the numbers per group, if some combinations are missing, add them below , row 115
df_table_roi1<-as.data.frame(table(df$Phenotype))

numbers<- as.data.frame(table(df$Phenotype))

write.csv(df, file = "C:/Users/Kristi/OneDrive - Lund University/Skrivbordet/My_papers/Xenium_biology_paper/MACSima/R scripts/df_ROI1.csv")

write.csv(df_table_roi1, file = "C:/Users/Kristi/OneDrive - Lund University/Skrivbordet/My_papers/Xenium_biology_paper/MACSima/R scripts/df_table_ROI1.csv")


#CREATE SPIAT and seurat spatial-like object

# 1. Select only columns with "mean" intensities
marker_cols <- grep("mean_", colnames(df_CR), value = TRUE)

# 2. Build intensity matrix: rows = markers, columns = cells
int_matrix <- as.matrix(df_CR[, marker_cols])   # rows = cells, columns = markers
int_matrix <- t(int_matrix)  # transpose so rows = markers, columns = cells
int_matrix <- apply(int_matrix, 2, as.numeric)  # convert to numeric

# 3. Set rownames = marker names, colnames = cell names
rownames(int_matrix) <- sub("mean_", "", marker_cols)
colnames(int_matrix) <- df_CR$Name  # cell IDs

unique(df_CR)

##not this one: it changes the format : int_matrix <- int_matrix[, colSums(is.na(int_matrix)) == 0]

#substitute the NA with 0 , in this way the spiat formatting works
int_matrix[is.na(int_matrix)] <- 0

# 4. Phenotypes as matrix
phenotypes <- as.matrix(df_CR$CR)
unique(phenotypes)
rownames(phenotypes) <- df_CR$Name  # Important: cell IDs as rownames
colnames(phenotypes) <- "Phenotype"
colnames(df_CR)

# 5. Coordinates
##x <- as.numeric(df$`Centroid X Âµm`)
##y <- as.numeric(df$`Centroid Y Âµm`)

x <- as.numeric(df_CR$`X_um`)
y <- as.numeric(df_CR$`Y_um`)

# 6. Create SPIAT object
general_format_image <- format_image_to_spe(
  format = "general",
  intensity_matrix = int_matrix,
  phenotypes = phenotypes,
  coord_x = x,
  coord_y = y
)

# 7. Check
assay(general_format_image)

#check nr 2

assay(general_format_image)

colData(general_format_image)[1:5, ]

spatialCoords(general_format_image)[1:5, ]

unique(general_format_image$Phenotype)

class(general_format_image)

dim(general_format_image) #22 markers, 22492 cells


#save 
getwd()
saveRDS(general_format_image, file ="/Users/chetanav/Documents/LU/SEM2/BINP37/Q/Spiat_Output/general_format_image_roi1.rds")

##create seurat object
seurat_obj <- CreateSeuratObject(
  counts = int_matrix,   # markers × cells
  assay = "protein",     # this is NOT RNA, so be explicit
  project = "QuPath_IF"
)

# Phenotype
seurat_obj$Phenotype <- df_CR$CR

# Spatial coordinates
seurat_obj$Centroid_X_um <- as.numeric(df_CR$`X_um`)
seurat_obj$Centroid_Y_um <- as.numeric(df_CR$`Y_um`)

head(seurat_obj@meta.data)

seurat_obj

Assays(seurat_obj)

head(GetAssayData(seurat_obj, layer = "data"))

coords <- data.frame(
  row.names = df_CR$Name,
  spatial_1 = as.numeric(df_CR$`X_um`),
  spatial_2 = as.numeric(df_CR$`Y_um`)
)


seurat_obj[["spatial_"]] <- CreateDimReducObject(
  embeddings = as.matrix(coords),
  key = "spatial_",
  assay = DefaultAssay(seurat_obj)
)

head(Embeddings(seurat_obj, "spatial_"))


#check Cell ids match
head(colnames(int_matrix)) #they should be column names 
length(colnames(int_matrix))

head(rownames(phenotypes))#here they should be row names
length(rownames(phenotypes))

head(rownames(coords))#here they should be row names
length(rownames(coords))

identical(
  colnames(int_matrix),
  rownames(phenotypes)  #must be true
)

identical(
  colnames(int_matrix),
  rownames(coords) # must be true
)

getwd()
saveRDS(seurat_obj, file ="/Users/chetanav/Documents/LU/SEM2/BINP37/Q/Seurat_Output/seurat_obj_cr_roi1.rds")


#Normalize marker intensities
seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize")

#Find variable markers (optional but OK)
#seurat_obj <- FindVariableFeatures(seurat_obj)

#Scale
seurat_obj <- ScaleData(seurat_obj)

#PCA
seurat_obj <- RunPCA(seurat_obj, npcs = 10, features = rownames(seurat_obj))

ElbowPlot(seurat_obj)

#Neighbors + clustering
seurat_obj <- FindNeighbors(seurat_obj, dims = 1:10)

seurat_obj <- FindClusters(seurat_obj, resolution = 0.4)

#Visualization
seurat_obj<- RunUMAP(seurat_obj, dims = 1:10)

table(seurat_obj@meta.data$seurat_clusters)

#--------------
# FILTERING CR
#--------------
# Count cells per cluster
cluster_counts <- table(seurat_obj$seurat_clusters)

# Keep clusters with >= 200 cells
keep_clusters <- names(cluster_counts[cluster_counts >= 200])

keep_clusters

seurat_obj_CR_filtered <- subset(
  seurat_obj,
  idents = keep_clusters
)

table(seurat_obj_CR_filtered@meta.data$seurat_clusters)

Idents(seurat_obj_CR_filtered) <- "seurat_clusters"

DimPlot(seurat_obj_CR_filtered, reduction = "umap",label=TRUE)

clusters_to_remove <- c("11", "17", "10", "23", "21", "20", "16", "14", "12", "15")
seurat_obj_CR_filtered <- subset(
  seurat_obj_CR_filtered,
  subset = !seurat_clusters %in% clusters_to_remove
)
DimPlot(seurat_obj_CR_filtered, reduction = "umap",label=TRUE)





#Normalize marker intensities
seurat_obj <- NormalizeData(seurat_obj_CR_filtered, normalization.method = "LogNormalize")

#Find variable markers (optional but OK)
#seurat_obj <- FindVariableFeatures(seurat_obj)

#Scale
seurat_obj_CR_filtered <- ScaleData(seurat_obj_CR_filtered)

#PCA
seurat_obj_CR_filtered <- RunPCA(seurat_obj_CR_filtered, npcs = 10, features = rownames(seurat_obj_CR_filtered))

ElbowPlot(seurat_obj_CR_filtered)

#Neighbors + clustering
seurat_obj_CR_filtered <- FindNeighbors(seurat_obj_CR_filtered, dims = 1:10)

seurat_obj_CR_filtered <- FindClusters(seurat_obj_CR_filtered, resolution = 0.4)

#Visualization
seurat_obj_CR_filtered<- RunUMAP(seurat_obj_CR_filtered, dims = 1:10)

table(seurat_obj_CR_filtered@meta.data$seurat_clusters)

DimPlot(
  seurat_obj_CR_filtered,
  reduction = "umap",
  group.by = "seurat_clusters",
  label = TRUE
)





markers <- FindAllMarkers(
  seurat_obj_CR_filtered,
  only.pos = TRUE,        # only markers higher in the cluster
  min.pct = 0.25,         # marker expressed in ≥25% of cells
  logfc.threshold = 0.25  # effect size threshold
)


top_markers <- markers %>%
  group_by(cluster) %>%
  slice_max(avg_log2FC, n = 5)

top_markers

DoHeatmap(
  seurat_obj_CR_filtered,
  features = unique(top_markers$gene)
)


# clusters of roi1
clusters = c("0", "2", "3", "4", "6", "8", "18", "19", "22")

seurat_obj_CR_final <- subset(seurat_obj_CR_filtered, idents=clusters)

#Normalize
seurat_obj <- NormalizeData(seurat_obj, normalization.method = "LogNormalize")

#Find variable markers (optional but OK)
#seurat_obj <- FindVariableFeatures(seurat_obj)

#Scale
seurat_obj <- ScaleData(seurat_obj_CR_final)

#PCA
seurat_obj <- RunPCA(seurat_obj_CR_final, npcs = 10, features = rownames(seurat_obj_CR_final))

ElbowPlot(seurat_obj_CR_final)

#Neighbors + clustering
seurat_obj_CR_final <- FindNeighbors(seurat_obj_CR_final, dims = 1:10)

seurat_obj_CR_final <- FindClusters(seurat_obj_CR_final, resolution = 0.4)

#Visualization
seurat_obj_CR_final<- RunUMAP(seurat_obj_CR_final, dims = 1:10)







list(seurat_obj_CR_final@active.ident)

new_cluster_id <- c("Exhausted CD4+ T cells",
                    "Exhausted T cells",
                    "Exhausted CD4+ T cells",
                    "CD19+ CD11c+ cells", 
                    "Tumour infiltrating immune cells",
                    "Tumour infiltrating immune cells",
                    "Exhausted CD8+ T cells",
                    "Tumour infiltrating cDC1s",
                    "Exhausted CD8+ T cells",
                    "Tumour infiltrating cDC1s",
                    "cDC1s",
                    "Cytotoxic CD8+ T cells",
                    "Exhausted T cells",
                    "CD163+ macrophages")
names(new_cluster_id) <- levels(seurat_obj_CR_final)

seurat_obj_CR_final <- RenameIdents(seurat_obj_CR_final, new_cluster_id)

#Revert to original plot
#Idents(seurat_obj_CR_final) <- "seurat_clusters"
  
DimPlot(seurat_obj_CR_final, reduction = "umap",label=TRUE,repel = TRUE)
DimPlot(seurat_obj_CR_final, reduction = "umap",repel = TRUE)

DimPlot(seurat_obj_CR_final, reduction = "spatial_")
saveRDS(seurat_obj_CR_final,file="/Users/chetanav/Documents/LU/SEM2/BINP37/Q/Seurat_Output/seurat_obj_cr_final_roi1.rds")

df_CR_Final <- data.frame(
  cell_id = rownames(seurat_obj_CR_final@meta.data),
  x = seurat_obj_CR_final@meta.data$Centroid_X_um,
  y = seurat_obj_CR_final@meta.data$Centroid_Y_um,
  annotation = Idents(seurat_obj_CR_final)
)

# Step 1: Create a summary of cluster centroids
cluster_summary_centroids <- df_CR_Final %>%
  group_by(annotation) %>%
  summarise(
    centroid_x = mean(x, na.rm = TRUE),
    centroid_y = mean(y, na.rm = TRUE)
  )

# Step 2: Calculate pairwise distances between clusters
distance_matrix_centroids <- dist(cluster_summary_centroids[, c("centroid_x", "centroid_y")])

#create a hierarchic clustering
hc <- hclust(distance_matrix_centroids)

#plot dendogram
plot(hc, main = "Dendrogram of Cluster Pairwise Distances ", xlab = "Clusters", sub = "", cex = 0.9)

#plot with the names of the clusters
subcluster_names <- cluster_summary_centroids$annotation
plot(hc, main = "Dendrogram of Cluster Pairwise Distances ROI01",
     xlab = "Clusters", sub = "", cex = 0.9, labels = subcluster_names)



DimPlot(
  subset(seurat_obj_CR_final, idents = c("Cytotoxic CD8+ T cells", "cDC1s")),
  reduction = "spatial_"
  
)






#number of cells in each cluster
table(seurat_obj_CR_final@meta.data$seurat_clusters)

# to identify which has cd8 cluster
cd8_table <- table(
  seurat_obj$seurat_clusters,
  seurat_obj$Phenotype
)

cd8_table[, "CD8+ T cells"]

# proportions within each cluster
prop.table(
  table(seurat_obj$seurat_clusters, seurat_obj$Phenotype),
  margin = 1
)

#will not use phenotype
#visual way to check that
DimPlot(
  seurat_obj,
  reduction = "umap",
  group.by = "Phenotype"
)


DimPlot(
  seurat_obj_CR_final,
  reduction = "spatial_",
  group.by = "seurat_clusters",
)


VlnPlot(
  seurat_obj,
  features = c("SPP1 (5-PE)","CD11c (16-APC)"),
  stack = TRUE
)

#link clusters to phenotypes 
table(seurat_obj_TLS$seurat_clusters,
      seurat_obj_TLS$Phenotype)

library(ggplot2)
library(reshape2)

# Create table
cluster_table <- table(seurat_obj$seurat_clusters,
                       seurat_obj$Phenotype)

# Convert to data frame for ggplot
df_plot <- as.data.frame(cluster_table)
colnames(df_plot) <- c("Cluster", "Phenotype", "Count")


ggplot(df_plot, aes(x = Cluster, y = Count, fill = Phenotype)) +
  geom_bar(stat = "identity") +
  theme_minimal() +
  labs(title = "Phenotype composition per cluster", y = "Cell count") 


##cross-k spiat analysis 

df_cross <- calculate_cross_functions(general_format_image, method = "Kcross", 
                                      cell_types_of_interest = c("CD8+ T cells","CD163+ macrophages"), 
                                      feature_colname ="Phenotype",
                                      dist = 30)


