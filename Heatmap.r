mat <- assay(dds_vst) 
mat_scaled <- t(scale(t(mat)))
library(pheatmap)


# Add sample annotation
#ann <- as.data.frame(colData(dds)[, "condition", drop=FALSE])

# rename
colnames(mat_scaled) <- c("Untreated_1", "Untreated_2", "Untreated_3",
                          "FDC_10min_1", "FDC_10min_2", "FDC_10min_3",
                          "C3_10min_1", "C3_10min_2", "C3_10min_3",
                          "FDC_30min_1", "FDC_30min_2", "FDC_30min_3",
                          "C3_30min_1", "C3_30min_2", "C3_30min_3")

# reorder
desired_order <- c("Untreated_1", "Untreated_2", "Untreated_3",
                   "FDC_10min_1", "FDC_10min_2", "FDC_10min_3",
                   "C3_10min_1", "C3_10min_2", "C3_10min_3",
                   "FDC_30min_1", "FDC_30min_2", "FDC_30min_3",
                   "C3_30min_1", "C3_30min_2", "C3_30min_3")

mat_scaled <- mat_scaled[, desired_order]

annotation_col <- data.frame(
  Condition = c("Untreated","Untreated","Untreated",
                "FDC","FDC","FDC",
                "C3","C3","C3",
                "FDC","FDC","FDC",
                "C3","C3","C3"),
  Time = c("10 Minutes","10 Minutes","10 Minutes",
           "10 Minutes","10 Minutes","10 Minutes",
           "10 Minutes","10 Minutes","10 Minutes",
           "30 Minutes","30 Minutes","30 Minutes",
           "30 Minutes","30 Minutes","30 Minutes"),
  Treatment = c("Untreated","Untreated","Untreated",
                "Treated","Treated","Treated",
                "Treated","Treated","Treated",
                "Treated","Treated","Treated",
                "Treated","Treated","Treated")
)

annotation_col <- data.frame(
  Time = c("10 Minutes","10 Minutes","10 Minutes",
           "10 Minutes","10 Minutes","10 Minutes",
           "10 Minutes","10 Minutes","10 Minutes",
           "30 Minutes","30 Minutes","30 Minutes",
           "30 Minutes","30 Minutes","30 Minutes"),
  Treatment = c("Untreated","Untreated","Untreated",
                "Treated","Treated","Treated",
                "Treated","Treated","Treated",
                "Treated","Treated","Treated",
                "Treated","Treated","Treated")
)

rownames(annotation_col) <- colnames(mat_scaled)

ann_colors <- list(
  Time = c("10 Minutes" = "#00A087","30 Minutes" = "#F39C6B"),  # pastel green, red
  Treatment = c("Untreated" = "#4DBBD5", "Treated" = "#3C5488")        # pastel blue tones
)
pheatmap(mat_scaled,
         show_rownames = FALSE,
         cluster_rows = TRUE,
         cluster_cols = TRUE,
         annotation_col = annotation_col,
         annotation_colors = ann_colors,
         fontsize_col = 9,
         angle_col = 90,
         treeheight_row = 0)  
