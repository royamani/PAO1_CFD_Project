
library(VennDiagram)
colData(dds)$time[colData(dds)$condition == "MHB" & colData(dds)$time == "10min"] <- "30min"

dds_10min <- dds[, dds$time == "30min"]
dds_10min$condition <- droplevels(dds_10min$condition)
dds_10min$condition <- relevel(dds_10min$condition, ref="MHB")
design(dds_10min) <- ~ condition
dds_10min <- DESeq(dds_10min)
padj.cutoff <- 0.05
lfc.cutoff  <- 1

# C3 vs Control
res_C3 <- results(dds_10min, contrast=c("condition","C3","MHB"))
deg_C3_up <- rownames(res_C3)[which(res_C3$padj < padj.cutoff &
                                      res_C3$log2FoldChange > lfc.cutoff)]

# CFD vs Control
res_CFD <- results(dds_10min, contrast=c("condition","CFD","MHB"))

res_C3vsCFD <- results(dds_10min, contrast=c("condition","C3","CFD"))
deg_CFD_up <- rownames(res_CFD)[which(res_CFD$padj < padj.cutoff &
                                        res_CFD$log2FoldChange > lfc.cutoff)]

colData(dds_10min)$Treatment <- ifelse(colData(dds_10min)$condition == "MHB",
                                       "Control","Treated")
colData(dds_10min)$Treatment <- factor(colData(dds_10min)$Treatment,
                                       levels=c("Control","Treated"))

design(dds_10min) <- ~ Treatment
dds_10min <- DESeq(dds_10min)

res_Control_vs_Treated <- results(dds_10min, contrast=c("Treatment","Control","Treated"))
deg_Control_up <- rownames(res_Control_vs_Treated)[which(res_Control_vs_Treated$padj < padj.cutoff &
                                                           res_Control_vs_Treated$log2FoldChange > lfc.cutoff)]


gene_sets <- list(
  "C3"         = deg_C3_up,
  "CFD"        = deg_CFD_up,
  "Untreated" = deg_Control_up
)

library(ggVennDiagram)

ggVennDiagram(gene_sets, label_alpha = 0, label = "count") +
  scale_fill_gradient(low = "white", high = "seagreen") +
  theme_void() +
  theme(
    legend.position = "none",
    plot.title = element_text(hjust = 0.5, size = 14),
    text = element_text(family = "Helvetica Neue")
  ) +
  ggtitle("Upregulated DEGs at 30min")

max_len <- max(length(deg_C3_up), length(deg_CFD_up), length(deg_Control_up))

deg_C3_up <- c(deg_C3_up, rep(NA, max_len - length(deg_C3_up)))
deg_CFD_up <- c(deg_CFD_up, rep(NA, max_len - length(deg_CFD_up)))
deg_Control_up <- c(deg_Control_up, rep(NA, max_len - length(deg_Control_up)))


df <- data.frame(
  C3_vs_untreated = deg_C3_up,
  CFD_vs_untreated = deg_CFD_up,
  Untreated_vs_treated = deg_Control_up
)

library(openxlsx)
write.xlsx(df, file = "Venn_up_30min_genes.xlsx")
