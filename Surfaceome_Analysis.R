# SURFACEOME DATA EXPLORATION AND DIFFERENTIAL EXPRESSION ANALYSIS

# Loading libraries

library(tidyverse)
library(readxl)
library(writexl)
library(dplyr)
library(ggplot2)
library(DEP)
library(SummarizedExperiment)
library(openxlsx)

## INITIAL DATA EXPLORATION ----------------------------------------------------

# Generating Protein Lists for Venn Diagram Analysis ---------------------------

# Importing data
data <- read.delim("~/Desktop/data/4pHGG_log2_LFQintensity.txt", header = TRUE, sep = "\t")

# Removing the weird first row, and pHGG06
unfiltered_data <- data[-1,-16]
View(unfiltered_data)
colnames(unfiltered_data)

# Converting 'NaN' to numeric (NA)
sample_cols <- 1:24
unfiltered_data[sample_cols] <- lapply(unfiltered_data[sample_cols], function(x) 
  as.numeric(replace(x, x == "NaN", NA)))

astro_cols <- c("LFQ.intensity.Astro1", "LFQ.intensity.Astro2",
                "LFQ.intensity.Astro3")
endo_cols <- c("LFQ.intensity.Endo1", "LFQ.intensity.Endo2", 
               "LFQ.intensity.Endo3")
peri_cols <- c("LFQ.intensity.Peri1", "LFQ.intensity.Peri2", 
               "LFQ.intensity.Peri3")

NNB_proteins_66 <- unfiltered_data %>%
  select(1:46) %>%
  filter(rowSums(is.na(select(., all_of(astro_cols)))) <= 1 | 
           rowSums(is.na(select(., all_of(endo_cols)))) <= 1 |
           rowSums(is.na(select(., all_of(peri_cols)))) <= 1)

View(NNB_proteins_66)

aHGG_cols <- c("LFQ.intensity.BAH1", "LFQ.intensity.FPW1", 
               "LFQ.intensity.HW1", "LFQ.intensity.JK2", 
               "LFQ.intensity.MN1", "LFQ.intensity.PB1", 
               "LFQ.intensity.RKI1", "LFQ.intensity.RN1", 
               "LFQ.intensity.SB2b", "LFQ.intensity.MMK1", 
               "LFQ.intensity.WK1")

aHGG_proteins_66 <- unfiltered_data %>%
  select(1:46) %>%
  filter(rowSums(select(., all_of(aHGG_cols)) > 0, na.rm = TRUE) > 
           length(aHGG_cols) * 0.66)

View(aHGG_proteins_66)

pHGG_cols <- c("LFQ.intensity.pHGG01", "LFQ.intensity.pHGG02", 
               "LFQ.intensity.pHGG04", "LFQ.intensity.pHGG05")

pHGG_proteins_66 <- unfiltered_data %>%
  select(1:46) %>%
  filter(rowSums(select(., all_of(pHGG_cols)) > 0, na.rm = TRUE) > 
           length(pHGG_cols) * 0.66)

View(pHGG_proteins_66)

combined_HGG_cols <- c(aHGG_cols, pHGG_cols)

combined_HGG_proteins_66 <- unfiltered_data %>%
  select(1:46) %>%
  filter(rowSums(select(., all_of(combined_HGG_cols)) > 0, na.rm = TRUE) > 
           length(combined_HGG_cols) * 0.66)

View(combined_HGG_proteins_66)

# Exporting to excel
wb <- createWorkbook()

addWorksheet(wb, "NNB_proteins")
writeData(wb, "NNB_proteins", NNB_proteins_66)

addWorksheet(wb, "aHGG_proteins")
writeData(wb, "aHGG_proteins", aHGG_proteins_66)

addWorksheet(wb, "pHGG_proteins")
writeData(wb, "pHGG_proteins", pHGG_proteins_66)

addWorksheet(wb, "combined_HGG_proteins")
writeData(wb, "combined_HGG_proteins", combined_HGG_proteins_66)

# Saving the workbook
saveWorkbook(wb, "~/Desktop/surfaceome_venn_diagram_proteins.xlsx", overwrite = TRUE)

sets <- list(aHGG = aHGG_proteins, pHGG = pHGG_proteins, NNB = NNB_proteins)

# PCA Analysis of Samples ------------------------------------------------------

# Importing data (surfaceome_patient_derived)
surfaceome_pd <- read.delim("~/Desktop/data/mass_spec_raw/surfaceome_patient_derived/proteinGroups.txt", header = TRUE)

# Filtering out proteins with invalid data

# 1) proteins with decoy database hits, ie false positives
data_filt1 <- surfaceome_pd %>%
  filter(Reverse != "+" | is.na(Reverse))

# 2) proteins that are potential contaminants
data_filt2 <- data_filt1 %>%
  filter(Potential.contaminant != "+" | is.na(Potential.contaminant))

# 3) proteins only identified by site
data_filt3 <- data_filt2 %>%
  filter(Only.identified.by.site != "+" | is.na(Only.identified.by.site))

# 4) Removing proteins with less than 4 razor and unique peptides

## Finding the unique peptides column
unique_peptides_col <- grep("^Unique.*peptides$", names(data_filt3), value = TRUE)

## Keep proteins with ≥4 unique peptides
data_filt4 <- data_filt3 %>%
  filter(coalesce(.data[[unique_peptides_col]], 0L) >= 4)

# For DEP analysis, need to create unique names of proteins (will add name and ID columns to the end of the dataframe)
data_unique <- make_unique(data_filt4, "Gene.names", "Protein.IDs", delim = ";")

# Importing experimental design file (using pooled ctrl version)
expDesign <- read_xlsx("~/Desktop/results_and_codes/DEP_exp_design_pooled_ctrl.xlsx")

# Creating summarised experiment (se) object
abundance_col <- grep("LFQ.", colnames(data_unique))
data_se <- make_se(data_unique, abundance_col, expDesign)

data_norm <- normalize_vsn(data_se)

## Impute missing data using random draws from a Gaussian distribution centered around a minimal value (for MNAR)
data_imp <- impute(data_norm, fun = "MinProb", q = 0.01)

# Visualisation of the data

# Plotting the first and second principal components

# Getting the expression matrix
mat <- assay(data_imp)

# Selecting top 500 most variable proteins (as in plot_pca n = 500)
top_n <- min(500, nrow(mat))
ix <- order(rowVars(mat, na.rm = TRUE), decreasing = TRUE)[seq_len(top_n)]
mat_top <- mat[ix, , drop = FALSE]

# Removing rows with any NA before PCA (or impute upstream)
mat_top <- mat_top[complete.cases(mat_top), , drop = FALSE]

# Running PCA on samples
pc <- prcomp(t(mat_top), scale. = TRUE)

# Percent variance
percentVar <- (pc$sdev^2 / sum(pc$sdev^2)) * 100

# Plotting PCA
p <- plot_pca(data_imp, x = 1, y = 2, n = 500, point_size = 3, label = FALSE)

# Applying labels with variance
p +
  geom_point(aes(color = condition), size = 3, shape = 16, alpha = 0.8) +
  stat_ellipse(aes(color = condition), type = "norm", linetype = "dashed", linewidth = 0.7) +
  scale_color_manual(values = c("aHGG" = "#D55E00", "NNB" = "#009E73", "pHGG" = "#0072B2")) +
  labs(
    title = "PCA - Top 500 Variable Proteins",
    x = sprintf("PC1 (%.1f%%)", percentVar[1]),
    y = sprintf("PC2 (%.1f%%)", percentVar[2]),
    color = "Condition"
  ) +
  theme_classic(base_size = 14, base_family = "Times New Roman") +
  theme(
    legend.position = "right",
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.title = element_text(size = 14, face = "bold"),
    axis.text  = element_text(size = 12)
  ) +
  scale_shape_manual(values = rep(16, length(unique(p$data$replicate))), guide = "none")

# DIFFERENTIAL EXPRESSION ANALYSIS ---------------------------------------------

# Removing pHGG06, as PCA analysis showed it grouped with NNB
data_filt5 <- data_filt4[,-192]

# Making unique data columns for DEP analysis
data_unique <- make_unique(data_filt5, "Gene.names", "Protein.IDs", delim = ";")

# Removing missing value proteins

aHGG_cols <- c("LFQ.intensity.BAH1", "LFQ.intensity.FPW1", 
               "LFQ.intensity.HW1", "LFQ.intensity.JK2", 
               "LFQ.intensity.MN1", "LFQ.intensity.PB1", 
               "LFQ.intensity.RKI1", "LFQ.intensity.RN1", 
               "LFQ.intensity.SB2b", "LFQ.intensity.MMK1", 
               "LFQ.intensity.WK1")
pHGG_cols <- c("LFQ.intensity.pHGG01", "LFQ.intensity.pHGG02", 
               "LFQ.intensity.pHGG04", "LFQ.intensity.pHGG05")
Astro_cols <- c("LFQ.intensity.Astro1", "LFQ.intensity.Astro2", 
                "LFQ.intensity.Astro3")
Endo_cols <- c("LFQ.intensity.Endo1", "LFQ.intensity.Endo2", 
               "LFQ.intensity.Endo3")
Peri_cols <- c("LFQ.intensity.Peri1", "LFQ.intensity.Peri2", 
               "LFQ.intensity.Peri3")

data_unique_filt <- data_unique %>%
  select(1:239) %>%
  filter(
    rowMeans(select(., all_of(aHGG_cols)) > 0) >= 0.5 |
      rowMeans(select(., all_of(pHGG_cols)) > 0) >= 0.5 |
      rowMeans(select(., all_of(Astro_cols)) > 0) >= 0.5 |
      rowMeans(select(., all_of(Endo_cols)) > 0) >= 0.5 |
      rowMeans(select(., all_of(Peri_cols)) > 0) >= 0.5 )

# Importing experimental design file with non-neoplastic samples separated
expDesign <- read_xlsx("~/Desktop/results_and_codes/DEP_exp_design_sep_ctrl.xlsx")

# Creating summarised experiment (se) object
abundance_col <- grep("LFQ.", colnames(data_unique_filt))
data_se <- make_se(data_unique_filt, abundance_col, expDesign)

# Normalising the data
data_norm <- normalize_vsn(data_se)

# Plotting the normalisation before and after

# Store the plot first
p_norm <- plot_normalization(data_se, data_norm)

# Customise it
p_norm +
  theme_bw(base_family = "Times New Roman") +
  theme(
    text = element_text(family = "Times New Roman"),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8),
    strip.text = element_text(family = "Times New Roman", face = "bold", size = 10),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    plot.title = element_text(family = "Times New Roman", face = "bold", size = 12, hjust = 0.5)
  ) +
  labs(
    title = "Normalization of LFQ intensities",
    x = "log2 Intensity",
    y = "Samples"
  )

# Performing imputation (MNAR)

# Imputing missing data using random draws from a Gaussian distribution centered around a minimal value (for MNAR)
data_imp <- impute(data_norm, fun = "MinProb", q = 0.01)

# Reducing the Astro, Endo, and Peri replicates to NNB_1, NNB_2, NNB_3

assay_data <- assay(data_imp)
cd <- colData(data_imp)

astro_cols <- grep("Astro", colnames(assay_data), value = TRUE)
endo_cols  <- grep("Endo",  colnames(assay_data), value = TRUE)
peri_cols  <- grep("Peri",  colnames(assay_data), value = TRUE)

NNB_1 <- rowMeans(assay_data[, astro_cols, drop = FALSE], na.rm = TRUE)
NNB_2 <- rowMeans(assay_data[, endo_cols,  drop = FALSE], na.rm = TRUE)
NNB_3 <- rowMeans(assay_data[, peri_cols,  drop = FALSE], na.rm = TRUE)

drop_cols <- c(astro_cols, endo_cols, peri_cols)
keep_cols <- setdiff(colnames(assay_data), drop_cols)
new_assay <- cbind(assay_data[, keep_cols, drop = FALSE],
                   NNB_1 = NNB_1, NNB_2 = NNB_2, NNB_3 = NNB_3)

# keep existing metadata cols
new_cd <- cd[keep_cols, , drop = FALSE]

# make a 3-row data frame with identical columns
template <- new_cd[0, , drop = FALSE]
nnb_cd <- DataFrame(matrix(NA, nrow = 3, ncol = ncol(template)))
colnames(nnb_cd) <- colnames(template)
rownames(nnb_cd) <- c("NNB_1", "NNB_2", "NNB_3")

# set known fields if they exist in your colData
if ("condition" %in% colnames(nnb_cd)) nnb_cd$condition <- "NNB"
if ("replicate" %in% colnames(nnb_cd)) nnb_cd$replicate <- as.integer(1:3)

# bind and ensure column order matches assay
new_cd <- rbind(new_cd, nnb_cd)

# sanity check: columns of assay must match rows of colData
stopifnot(identical(colnames(new_assay), rownames(new_cd)))

# preserve original assay name
assay_name <- assayNames(data_imp)[1]
se_agg <- SummarizedExperiment(
  assays = SimpleList(setNames(list(as.matrix(new_assay)), assay_name)),
  colData = new_cd,
  rowData = rowData(data_imp))

# DEP differential expression analysis

## test_diff function performs a differential enrichment test based on protein-wise linear
## models and empirical Bayes statistics using limma. False discovery rates are estimated 
## fdrtool.

# Test every sample versus control
data_diff <- test_diff(se_agg, type = "control", control = "NNB")

# Denote significant proteins based on user defined cutoffs

# Denote significant proteins based on raw p-value cutoffs
dep <- add_rejections(data_diff, alpha = 0.05, lfc = log2(1.5))

# Extract results table from DEP object
res <- get_results(dep)

# Write to Excel
write.xlsx(res, "~/Desktop/14_10_DEP_results.xlsx", rowNames = TRUE)

# VISUALISING THE DATA ---------------------------------------------------------

# Plot a volcano plot for the contrast "aHGG vs NNB""
aHGG_volcano <- plot_volcano(dep, contrast = "aHGG_vs_NNB", label_size = 2, add_names = TRUE)

aHGG_volcano +
  theme_bw(base_family = "Arial") +
  theme(
    text = element_text(family = "Arial"),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8),
    strip.text = element_text(family = "Arial", face = "bold", size = 10),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    plot.title = element_text(family = "Arial", face = "bold", size = 12, hjust = 0.5)
  ) +
  labs(
    title = "aHGG vs NNB",
    x = "log2 Fold Change",
    y = "-log10 P-value"
  ) + guides(size = "none")


# Plot a volcano plot for the contrast "pHGG vs NNB""
pHGG_volcano <- plot_volcano(dep, contrast = "pHGG_vs_NNB", label_size = 2, add_names = TRUE)

pHGG_volcano +
  theme_bw(base_family = "Arial") +
  theme(
    text = element_text(family = "Arial"),
    axis.title = element_text(size = 10),
    axis.text = element_text(size = 8),
    strip.text = element_text(family = "Arial", face = "bold", size = 10),
    legend.title = element_text(size = 9),
    legend.text = element_text(size = 8),
    plot.title = element_text(family = "Arial", face = "bold", size = 12, hjust = 0.5)
  ) +
  labs(
    title = "pHGG vs NNB",
    x = "log2 Fold Change",
    y = "-log10 P-value"
  ) + guides(size = "none")


