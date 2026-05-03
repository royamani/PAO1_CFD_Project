# DEG Volcano Plot

#load packages
library(tidyverse)
library(ggrepel)

#read the DEGs result files
res_C3      <- read.csv("res_C3.csv", header = TRUE)
res_CFD     <- read.csv("res_CFD.csv", header = TRUE)
res_C3vsCFD <- read.csv("res_C3vsCFD.csv", header = TRUE)

#check each file
head(res_C3)
head(res_CFD)
head(res_C3vsCFD)

#example 
#              baseMean log2FoldChange     lfcSE        stat      pvalue        padj
#              <numeric>      <numeric> <numeric>   <numeric>   <numeric>   <numeric>
#PA0826_2     477522.7     0.00714352  0.231811  0.03081610 9.75416e-01 9.81288e-01
#sRNA00053     310722.1    -0.00154260  0.311305 -0.00495525 9.96046e-01 9.96543e-01

#combine all comparisons into one df
df <- bind_rows(
  as.data.frame(res_C3)      %>% rownames_to_column("gene") %>% mutate(comparison = "C3 vs Untreated"),
  as.data.frame(res_CFD)     %>% rownames_to_column("gene") %>% mutate(comparison = "CFD vs Untreated"),
  as.data.frame(res_C3vsCFD) %>% rownames_to_column("gene") %>% mutate(comparison = "C3 vs CFD")
) %>%
  mutate(
    Expression = case_when(
      padj < 0.05 & log2FoldChange > 0 ~ "Up regulated",
      padj < 0.05 & log2FoldChange < 0 ~ "Down regulated",
      TRUE ~ "Not significant"
    )
  )

#check combined df
head(df)

#define genes to label on the volcano
myGenes <- c("PA4513","PA4514","PA4515","PA4516","PA0929","PA0931","PA0930",
             "PA2386","PA2389","PA2390","PA2391","PA2413","PA2466","PA4688",
             "PA1910","PA4896","PA0386","PA2911","PA0931","PA5275","PA0470",
             "PA0434","PA1271","PA1302","PA2057","PA4837")

#remove NA
df_plot <- df %>%
  dplyr::filter(!is.na(log2FoldChange))

#label only selected and significant genes
df_labels <- df_plot %>%
  dplyr::filter(gene %in% myGenes, padj < 0.05, abs(log2FoldChange) > 1)


#define the layout
labels <- c("C3 vs CFD", "C3 vs Untreated", "CFD vs Untreated")

dfbar <- data.frame(
  x = factor(labels, levels = labels),
  y = c(4.5, 5, 5.5)
)
dfbar1 <- data.frame(
  x = factor(labels, levels = labels),
  y = c(-4, -5, -6)
)

#comparison name tiles
dfcol <- data.frame(
  x = factor(labels, levels = labels),
  y = 0,
  label = labels
)

#adding up/down annotation text
df_anno <- data.frame(
  x = factor(labels, levels = labels),
  above = c("Up regulated in C3", "Up regulated in C3", "Up regulated in CFD"),
  below = c("Up regulated in CFD", "Up regulated in Untreated", "Up regulated in Untreated")
)

#volcano plot
ggplot() +
  geom_col(data = dfbar, aes(x = x, y = y), fill = "#dcdcdc", alpha = 0.6) +  #gray background
  geom_col(data = dfbar1, aes(x = x, y = y), fill = "#dcdcdc", alpha = 0.6) +
  geom_jitter(data = df_plot,
              aes(x = comparison, y = log2FoldChange, color = Expression),    #add all point and color based on significance  
              size = 0.9, width = 0.4) +
  geom_tile(data = dfcol, aes(x = x, y = y),                                  #comparison box
            height = 1.0, color = "black", fill = "#E6E6FA", alpha = 0.6) +
  geom_text_repel(                                                            #label only selected genes
    data = df_labels,
    aes(x = comparison, y = log2FoldChange, label = gene),
    force = 1.2, size = 3,
    arrow = arrow(length = unit(0.008, "npc"), type = "open", ends = "last")
  ) +
  scale_color_manual(                                                          #choose expression colors
    name = "Expression",
    values = c(
      "Up regulated" = "#FF9AA2",   
      "Down regulated" = "#B0C4DE", 
      "Not significant" = "lightgrey"
    )
  ) +
  labs(x = "Comparison", y = "Average log2 Fold Change",
       title = "Differential Gene Expression at 10 Minutes") +
  geom_text(data = dfcol, aes(x = x, y = y, label = label),                   #comparison name tiles and annotations
            size = 4, color = "black") +
  geom_text(data = df_anno, aes(x = x, y = 5.5, label = above),
            vjust = 0, fontface = "bold") +
  geom_text(data = df_anno, aes(x = x, y = -5.5, label = below),
            vjust = 1, fontface = "bold") +
  theme_minimal() +                                                           #choose minimal theme
  theme(
    axis.title = element_text(size = 13, color = "black", face = "bold"),
    axis.line.y = element_line(color = "black", size = 1.2),
    axis.line.x = element_blank(),
    axis.text.x = element_blank(),
    panel.grid = element_blank(),
    axis.text.y = element_text(size = 12),
    legend.position = "right",
    legend.direction = "vertical",
    legend.text = element_text(size = 11),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold")
  )
