library(DESeq2)
library(edgeR)
library(ggplot2)
library(readxl)
library(tidyverse)
library(EnhancedVolcano)
library(clusterProfiler)
library(AnnotationHub)
library(ensembldb)
library(BiocFileCache)
library(ggrepel)
library(gridExtra)
library(openxlsx)
library(stringr)
library(readxl)
library(knitr)
library(rtracklayer)      
library(GenomicRanges) 
library(Biostrings)       
library(TFBSTools)
library(tidyplots)
set.seed(12345)


counts_10min <- read_excel("Data/PAO1_10_mins_counts.xlsx") 
counts_10min <- as.data.frame(counts_10min)
rownames(counts_10min) <- counts_10min$gene_id
counts_10min <- counts_10min[,-1]
head(counts_10min)


counts_30min <- read_excel("Data/PAO1_30_mins_counts.xlsx") 
counts_30min <- as.data.frame(counts_30min)
rownames(counts_30min) <- counts_30min$gene_id
counts_30min <- counts_30min[,-1]
head(counts_30min)

all_genes <- union(rownames(counts_10min), rownames(counts_30min))
counts_10min_full <- counts_10min[match(all_genes, rownames(counts_10min)), ]
counts_30min_full <- counts_30min[match(all_genes, rownames(counts_30min)), ]
counts_10min_full[is.na(counts_10min_full)] <- 0
counts_30min_full[is.na(counts_30min_full)] <- 0
rownames(counts_10min_full) <- all_genes
rownames(counts_30min_full) <- all_genes
counts_all <- cbind(counts_10min_full, counts_30min_full)
head(counts_all) 


samples_10min <- data.frame(
  row.names = colnames(counts_10min),
  time = "10min",
  condition = c(rep("MHB", 3), rep("CFD", 3), rep("C3", 3)),  # 3 replicates each
  treated = c(rep("Untreated", 3), rep("Treated", 6))  # control is untreated, others treated
)

head(samples_10min)


samples_30min <- data.frame(
  row.names = colnames(counts_30min),
  time = "30min",
  condition = c(rep("CFD", 3), rep("C3", 3)), 
  treated = rep("Treated", 6)  
)

head(samples_30min)

samples_all <- rbind(samples_10min, samples_30min)
samples_all


dds <- DESeqDataSetFromMatrix(countData = counts_all, colData = samples_all, design = ~ condition + time) #allow testing of treatment and time effects
keep <- rowSums(counts(dds) >= 10) >= 3
dds <- dds[keep, ]
dds_vst <- vst(dds) 
samples_all$treated <- ifelse(samples_all$condition == "MHB", "Untreated", "Treated")

pca_data <- plotPCA(dds_vst, intgroup=c("condition", "time"), returnData=TRUE)
percentVar <- round(100 * attr(pca_data, "percentVar"))
names(pca_data)[names(pca_data) == "condition"] <- "Condition"
pca_data <- pca_data |> 
  mutate(group = fct_recode(group, "Untreated (MHB)" = "MHB:10min"))
pca_data <- pca_data |> 
  mutate(group = fct_recode(group, "PAO1 Treated (C3:30min)" = "C3:30min"))

pca_data |> 
  tidyplot(x = PC1, y = PC2, color = group) |> 
  add_data_points(size = 2, white_border = TRUE) |>
  adjust_x_axis_title(paste0("PC1 (", percentVar[1], "% variance)")) |> 
  adjust_y_axis_title(paste0("PC2 (", percentVar[2], "% variance)")) |> 
  adjust_colors(colors_discrete_friendly) |> 
  adjust_legend_title("Group") |> 
  add_ellipse()


