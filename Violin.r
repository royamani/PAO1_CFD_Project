library(DESeq2)
library(ggplot2)
library(ggpubr) 
library(dplyr)
library(tidyplots)


dds <- estimateSizeFactors(dds)

norm_counts <- counts(dds, normalized=TRUE)

df_norm <- as.data.frame(norm_counts) %>%
  rownames_to_column("gene") %>%
  pivot_longer(
    cols = -gene,
    names_to = "sample",
    values_to = "expression"
  )

meta <- as.data.frame(colData(dds)) %>%
  rownames_to_column("sample")

df_norm <- df_norm %>%
  left_join(meta, by = "sample")

tail(df_norm)

df_norm$Condition <- factor(
  paste0(df_norm$condition, ":", df_norm$time),
  levels = unique(paste0(df_norm$condition, ":", df_norm$time))
)

df_norm$condition <- factor(
  df_norm$condition,
  levels = c("Untreated", "CFD", "C3")
)

df_norm <- df_norm %>%
  rename(Time = time) %>%
  
  mutate(
    condition = ifelse(condition == "MHB", "Untreated", as.character(condition)),
    Time = ifelse(condition == "Untreated" & Time == "10min", "Untreated", as.character(Time))
  )

df_norm %>%
  dplyr::filter(gene %in% c("PA4513", "PA4514", "PA4515","PA4516","PA0929","PA0931","PA0930","PA2386","PA2389","PA2390","PA2391","PA2413")) %>%
  tidyplot(x = condition,   # or treated / sample_type depending on what you want
           y = expression,
           color = Time) %>%
  add_violin() %>%
  add_data_points_beeswarm(white_border = TRUE) %>%
  adjust_x_axis_title("") %>%
  adjust_colors(new_colors = c("#D1352C","#3B78B0","#F08533")) %>%
  adjust_y_axis_title("Gene expression") %>%
  adjust_size(width = 35, height = 25) %>%
  split_plot(by = gene, ncol = 2) 

#boxplot
df_norm %>%
  dplyr::filter(gene %in% c("PA4513", "PA4514", "PA4515","PA4516","PA0929","PA0931","PA0930","PA2386","PA2389","PA2390","PA2391","PA2413")) %>%
  tidyplot(x = condition,   # or treated / sample_type depending on what you want
           y = expression,
           color = Time) %>%
  add_boxplot() %>%
  add_data_points() %>%
  adjust_x_axis_title("")  %>%
  adjust_colors(new_colors = c("#D1352C","#3B78B0","#F08533")) %>%
  adjust_y_axis_title("Gene expression") %>%
  adjust_size(width = 35, height = 25) %>%
  split_plot(by = gene, ncol = 2)

