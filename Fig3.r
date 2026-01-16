# Fig 3A

library(Biostrings)
library(ggplot2)
library(dplyr)
library(scales) 

faa_file1 <- "E:/a_project/AMP/AMP_Bacillus/plots/data/04_biopython/all_sequences.faa"

if(file.exists(faa_file1)){

  seqs1 <- readAAStringSet(faa_file1)
  

  all_seq1 <- unlist(strsplit(as.character(seqs1), split = ""))
  

  aa_df1 <- as.data.frame(table(all_seq1))
  

  colnames(aa_df1) <- c("AminoAcid", "Count")
  
  aa_df1 <- aa_df1 %>%
    mutate(Frequency = Count / sum(Count), 
           Source = "Bacillus_AMPs")
           
} else {
  warning("文件1不存在")
  aa_df1 <- data.frame()
}

file2 <- "data/04_biopython/AMPsphere.tsv"
if(file.exists(file2)){
  df2 <- read.delim(file2, header = TRUE, stringsAsFactors = FALSE)
  all_seq2 <- unlist(strsplit(df2$sequence, split = ""))
  aa_df2 <- as.data.frame(table(all_seq2))
  
  if(nrow(aa_df2) > 0) {
    colnames(aa_df2) <- c("AminoAcid", "Count")
    aa_df2 <- aa_df2 %>% mutate(Frequency = Count / sum(Count), Source = "AMPsphere")
  }
} else { aa_df2 <- data.frame() }

file3 <- "data/04_biopython/dbAMP3_pepinfo.csv"
if(file.exists(file3)){
  df3 <- read.csv(file3, header = TRUE, stringsAsFactors = FALSE)
  all_seq3 <- unlist(strsplit(df3$Seq, split = ""))
  aa_df3 <- as.data.frame(table(all_seq3))
  
  if(nrow(aa_df3) > 0) {
    colnames(aa_df3) <- c("AminoAcid", "Count")
    
    valid_aa <- c("A","R","N","D","C","E","Q","G","H","I","L","K","M","F","P","S","T","W","Y","V")
    aa_df3 <- aa_df3 %>% 
      mutate(AminoAcid = toupper(AminoAcid)) %>%
      filter(AminoAcid %in% valid_aa) %>%
      group_by(AminoAcid) %>%
      summarise(Count = sum(Count), .groups = 'drop') %>%
      mutate(Frequency = Count / sum(Count), Source = "dbAMP3")
  }
} else { aa_df3 <- data.frame() }

faa_file4 <- "data/04_biopython/AMPs_APD2024a.faa"
if(file.exists(faa_file4)){
  seqs4 <- readAAStringSet(faa_file4)
  all_seq4 <- unlist(strsplit(as.character(seqs4), split = ""))
  aa_df4 <- as.data.frame(table(all_seq4))
  
  if(nrow(aa_df4) > 0) {
    colnames(aa_df4) <- c("AminoAcid", "Count")
    aa_df4 <- aa_df4 %>% mutate(Frequency = Count / sum(Count), Source = "APD2024a")
  }
} else { aa_df4 <- data.frame() }

faa_file5 <- "data/04_biopython/faa/human_AMP.faa"
if(file.exists(faa_file5)){
  seqs5 <- readAAStringSet(faa_file5)
  all_seq5 <- unlist(strsplit(as.character(seqs5), split = ""))
  aa_df5 <- as.data.frame(table(all_seq5))
  
  if(nrow(aa_df5) > 0) {
    colnames(aa_df5) <- c("AminoAcid", "Count")
    aa_df5 <- aa_df5 %>% mutate(Frequency = Count / sum(Count), Source = "Human_AMP")
  }
} else { aa_df5 <- data.frame() }

aa_combined <- bind_rows(aa_df1, aa_df2, aa_df3, aa_df4, aa_df5)

standard_aa <- c("A","C","D","E","F","G","H","I","K","L","M","N","P","Q","R","S","T","V","W","Y")
aa_combined <- aa_combined %>%
  filter(AminoAcid %in% standard_aa)

aa_combined$AminoAcid <- factor(aa_combined$AminoAcid, levels = sort(standard_aa))
aa_combined$Source <- factor(aa_combined$Source, 
                             levels = c("Bacillus_AMPs", "AMPsphere", "dbAMP3", "APD2024a", "Human_AMP"))


vivid_colors <- c(
  "Bacillus_AMPs" = "#D9381E", 
  "AMPsphere"     = "#007ACD", 
  "dbAMP3"        = "#009E73", 
  "APD2024a"      = "#FF8C00", 
  "Human_AMP"     = "#8E44AD"  
)

large_font_theme <- theme_minimal(base_size = 18) + 
  theme(
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 1.5),
    panel.grid.major.y = element_line(color = "grey85", linewidth = 0.8),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    plot.title         = element_blank(),
    legend.position    = "top",
    legend.title       = element_blank(),
    legend.text        = element_text(size = 30, face = "bold", color = "black"),
    legend.key.size    = unit(0.8, "cm"),
    axis.text.x        = element_text(size = 30, face = "bold", color = "black", margin = margin(t = 5)),
    axis.text.y        = element_text(size = 30, face = "bold", color = "black"),
    axis.title.x       = element_text(size = 36, face = "bold", margin = margin(t = 15)),
    axis.title.y       = element_text(size = 36, face = "bold", margin = margin(r = 15))
  )


p <- ggplot(aa_combined, aes(x = AminoAcid, y = Frequency, fill = Source)) +
  geom_bar(stat = "identity", 
           position = position_dodge(width = 0.8),
           color = "black",
           linewidth = 0.4, 
           width = 0.7) +
  scale_fill_manual(values = vivid_colors) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), 
                     expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Amino Acid", y = "Frequency") +
  large_font_theme

print(p)

# ggsave("plots/Fig3/Fig3A.pdf", plot = p, width = 24, height = 12, device = "pdf")


# Fig 3B

library(ggplot2)
library(ggforce) 
library(patchwork)
library(dplyr)

plot_ellipse_venn <- function(list_data, names, colors, title = "") {
  
  set1 <- list_data[[1]]
  set2 <- list_data[[2]]
  
  common     <- length(intersect(set1, set2))
  only_left  <- length(setdiff(set1, set2))
  only_right <- length(setdiff(set2, set1))
  
  ellipse_df <- data.frame(
    x0 = c(-1.5, 1.5),
    y0 = c(0, 0),
    a  = c(2.2, 2.2),
    b  = c(1, 1),
    angle = c(0, 0),
    group = names
  )
  
  text_df <- data.frame(
    x = c(-1.5, 1.5, 0),
    y = c(0, 0, 0),
    label = c(only_left, only_right, common),
    type = c("num", "num", "num")
  )
  
  name_df <- data.frame(
    x = c(-1.5, 1.5),
    y = c(1.4, 1.4),
    label = names
  )
  
  ggplot() +
    geom_ellipse(data = ellipse_df, 
                 aes(x0 = x0, y0 = y0, a = a, b = b, angle = angle, fill = group),
                 color = "white",
                 size = 2,
                 alpha = 0.6) +
    
    scale_fill_manual(values = colors) +
    
    geom_text(data = text_df, aes(x = x, y = y, label = label),
              size = 18, fontface = "bold", color = "black") +
    
    geom_text(data = name_df, aes(x = x, y = y, label = label),
              size = 14, fontface = "bold", color = "black") +
    
    labs(title = title) +
    
    coord_fixed() +
    theme_void() +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold", size = 20, margin = margin(b = 5)),
      plot.margin = margin(2, 2, 2, 2)
    )
}
base_red <- "#D73027" 
comp_colors <- c("#4575B4", "#1A9850", "#FDAE61", "#762A83")

bacillus_base <- paste0("B", 1:682)
intersection <- paste0("B_int_", 1:103)

set_bacillus_p1 <- c(bacillus_base, intersection)
set_sphere      <- c(paste0("S", 1:863498), intersection)
set_bacillus_base <- c(bacillus_base, intersection)
set_dbamp3 <- paste0("D", 1:35550)
set_apd    <- paste0("A", 1:7957)
set_human  <- paste0("H", 1:43000)

p1 <- plot_ellipse_venn(
  list(set_bacillus_p1, set_sphere),
  c("Bacillus_AMPs", "AMPsphere"),
  c(base_red, comp_colors[1])
)

p2 <- plot_ellipse_venn(
  list(set_bacillus_base, set_dbamp3),
  c("Bacillus_AMPs", "dbAMP3"),
  c(base_red, comp_colors[2])
)

p3 <- plot_ellipse_venn(
  list(set_bacillus_base, set_apd),
  c("Bacillus_AMPs", "APD2024a"),
  c(base_red, comp_colors[3])
)

p4 <- plot_ellipse_venn(
  list(set_bacillus_base, set_human),
  c("Bacillus_AMPs", "Human_AMP"),
  c(base_red, comp_colors[4])
)

p_final <- (p1) / (p2) / (p3) / (p4) +
  theme(plot.tag = element_text(size = 18, face = "bold"))

print(p_final)

# ggsave("plots/Fig3/Fig3B.pdf", p_final, width = 14, height = 20, device = "pdf")


# Fig 3C-F
library(tidyverse)
library(ggplot2)
library(ggpubr)
library(rstatix)

base_path <- "E:/a_project/AMP/AMP_Bacillus/plots/data/04_biopython/faa/"

file_map <- c(
  "Bacillus_AMPs" = "Bacillus_AMPs_sequences.csv",
  "AMPsphere"     = "AMPsphere_sequences.csv",
  "dbAMP3"        = "dbAMP3_sequences.csv",
  "APD2024a"      = "APD2024a_sequences.csv",
  "Human_AMP"     = "human_AMP.csv"
)

df_all <- imap_dfr(file_map, function(filename, source_name) {
  full_path <- file.path(base_path, filename)
  if (!file.exists(full_path)) return(NULL)
  read.csv(full_path, header = TRUE, stringsAsFactors = FALSE) %>%
    mutate(Source = source_name)
})

df_all <- df_all %>%
  filter(length <= 100) %>%
  mutate(Source = factor(Source, levels = names(file_map)))

# ==============================================================================
# 2.  绘图设置 (保持不变)
# ==============================================================================
property_labels <- c(
  "length"               = "Sequence Length (aa)",
  "gravy_hydrophobicity" = "GRAVY Hydrophobicity",
  "net_charge_pH7"       = "Net Charge (pH 7)",
  "isoelectric_point"    = "Isoelectric Point (pI)",
  "boman_index"          = "Boman Index (kcal/mol)"
)

my_colors <- c(
  "Bacillus_AMPs" = "#E64B35",
  "AMPsphere"     = "#4DBBD5",
  "dbAMP3"        = "#00A087",
  "APD2024a"      = "#F39B7F",
  "Human_AMP"     = "#3C5488"
)

my_theme <- theme_minimal(base_size = 20) +
  theme(
    panel.border       = element_rect(color = "black", fill = NA, linewidth = 4), 
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    legend.position    = "none",
    axis.text.x        = element_text(angle = 45, hjust = 1, color = "black", size = 60, face = "bold"),
    axis.text.y        = element_text(color = "black", size = 60, face = "bold"),
    axis.title.y       = element_text(face = "bold", size = 80)
  )
output_dir <- "plots/03_properties_final_perfect"
stats_dir <- "plots/03_properties_final_perfect/stats_tables"

if(!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)
if(!dir.exists(stats_dir)) dir.create(stats_dir, recursive = TRUE)
get_whisker_limits <- function(x) {
  s <- boxplot.stats(x, do.conf = FALSE, do.out = FALSE)$stats
  return(c(min = s[1], max = s[5]))
}
prop <- "length"

df_plot <- df_all %>% filter(!is.na(!! sym(prop)))

dunn_res <- df_plot %>%
  dunn_test(as.formula(paste(prop, "~ Source"))) %>%
  filter(group1 == "Bacillus_AMPs" | group2 == "Bacillus_AMPs") %>%
  adjust_pvalue(method = "bonferroni") %>%
  add_significance()

cohen_res <- df_plot %>%
  cohens_d(as.formula(paste(prop, "~ Source")), ref.group = "Bacillus_AMPs") %>%
  select(group1, group2, effsize)

stats_final <- dunn_res %>%
  left_join(cohen_res, by = c("group1", "group2")) %>%
  filter(p.adj < 0.05) %>% 
  mutate(
    custom_label = paste0(p.adj.signif, ", d=", sprintf("%.2f", abs(effsize)))
  )

stats_to_save <- stats_final %>%
  mutate(Property = prop, Property_Label = property_labels[prop]) %>%
  select(Property, Property_Label, group1, group2, p, p.adj, p.adj.signif, effsize, custom_label, everything())

write.csv(stats_to_save, file.path(stats_dir, paste0(prop, "_stats.csv")), row.names = FALSE)

ranges_df <- df_plot %>%
  group_by(Source) %>%
  summarise(
    min_w = get_whisker_limits(!!sym(prop))[1],
    max_w = get_whisker_limits(!!sym(prop))[2]
  , .groups = "drop")

global_vis_min <- min(ranges_df$min_w, na.rm = TRUE)
global_vis_max <- max(ranges_df$max_w, na.rm = TRUE)
vis_height <- global_vis_max - global_vis_min
if(vis_height == 0) vis_height <- 1

padding_bottom <- vis_height * 0.15
padding_top_gap <- vis_height * 0.20
step_size <- vis_height * 0.15

final_y_lower <- global_vis_min - padding_bottom
y_start_pos <- global_vis_max + padding_top_gap

if (nrow(stats_final) > 0) {
  stats_final <- stats_final %>% 
    arrange(desc(group2)) %>%
    mutate(y.position = y_start_pos + (row_number() - 1) * step_size)
  final_y_upper <- max(stats_final$y.position) + (step_size * 0.5)
} else {
  final_y_upper <- global_vis_max + padding_top_gap
}

p <- ggplot(df_plot, aes(x = Source, y = !!sym(prop), fill = Source)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 1.2 , linewidth = 2) + 
  scale_fill_manual(values = my_colors) +
  labs(x = NULL, y = property_labels[prop]) +
  coord_cartesian(ylim = c(final_y_lower, final_y_upper)) +
  my_theme

if (nrow(stats_final) > 0) {
  p <- p + stat_pvalue_manual(
    stats_final,
    label = "custom_label",
    tip.length = 0.01,
    bracket.size = 2,
    size = 25, 
    inherit.aes = FALSE
  )
}

print(p)
ggsave(paste0(output_dir, "/", prop, "_perfect.pdf"), plot = p, width = 20, height = 20)
cat(paste("✓ 完成:", prop, "\n"))
prop <- "gravy_hydrophobicity"

df_plot <- df_all %>% filter(!is.na(!!sym(prop)))

dunn_res <- df_plot %>%
  dunn_test(as.formula(paste(prop, "~ Source"))) %>%
  filter(group1 == "Bacillus_AMPs" | group2 == "Bacillus_AMPs") %>%
  adjust_pvalue(method = "bonferroni") %>%
  add_significance()

cohen_res <- df_plot %>%
  cohens_d(as.formula(paste(prop, "~ Source")), ref.group = "Bacillus_AMPs") %>%
  select(group1, group2, effsize)

stats_final <- dunn_res %>%
  left_join(cohen_res, by = c("group1", "group2")) %>%
  filter(p.adj < 0.05) %>% 
  mutate(custom_label = paste0(p.adj.signif, ", d=", sprintf("%.2f", abs(effsize))))

stats_to_save <- stats_final %>%
  mutate(Property = prop, Property_Label = property_labels[prop]) %>%
  select(Property, Property_Label, group1, group2, p, p.adj, p.adj.signif, effsize, custom_label, everything())

write.csv(stats_to_save, file.path(stats_dir, paste0(prop, "_stats.csv")), row.names = FALSE)

ranges_df <- df_plot %>%
  group_by(Source) %>%
  summarise(min_w = get_whisker_limits(!!sym(prop))[1],
            max_w = get_whisker_limits(!! sym(prop))[2], .groups = "drop")

global_vis_min <- min(ranges_df$min_w, na.rm = TRUE)
global_vis_max <- max(ranges_df$max_w, na.rm = TRUE)
vis_height <- global_vis_max - global_vis_min
if(vis_height == 0) vis_height <- 1

padding_bottom <- vis_height * 0.15
padding_top_gap <- vis_height * 0.20
step_size <- vis_height * 0.15
final_y_lower <- global_vis_min - padding_bottom
y_start_pos <- global_vis_max + padding_top_gap

if (nrow(stats_final) > 0) {
  stats_final <- stats_final %>% 
    arrange(desc(group2)) %>%
    mutate(y.position = y_start_pos + (row_number() - 1) * step_size)
  final_y_upper <- max(stats_final$y.position) + (step_size * 0.5)
} else {
  final_y_upper <- global_vis_max + padding_top_gap
}

p <- ggplot(df_plot, aes(x = Source, y = !! sym(prop), fill = Source)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 1.2 , linewidth = 2) + 
  scale_fill_manual(values = my_colors) +
  labs(x = NULL, y = property_labels[prop]) +
  coord_cartesian(ylim = c(final_y_lower, final_y_upper)) +
  my_theme

if (nrow(stats_final) > 0) {
  p <- p + stat_pvalue_manual(stats_final, label = "custom_label",
                               tip.length = 0.01, bracket.size = 2,
                               size = 25, inherit.aes = FALSE)
}

print(p)
ggsave(paste0(output_dir, "/", prop, "_perfect.pdf"), plot = p, width = 20, height = 20)
cat(paste("✓ 完成:", prop, "\n"))
prop <- "net_charge_pH7"

df_plot <- df_all %>% filter(!is.na(!!sym(prop)))

dunn_res <- df_plot %>%
  dunn_test(as.formula(paste(prop, "~ Source"))) %>%
  filter(group1 == "Bacillus_AMPs" | group2 == "Bacillus_AMPs") %>%
  adjust_pvalue(method = "bonferroni") %>%
  add_significance()

cohen_res <- df_plot %>%
  cohens_d(as.formula(paste(prop, "~ Source")), ref.group = "Bacillus_AMPs") %>%
  select(group1, group2, effsize)

stats_final <- dunn_res %>%
  left_join(cohen_res, by = c("group1", "group2")) %>%
  filter(p.adj < 0.05) %>% 
  mutate(custom_label = paste0(p.adj.signif, ", d=", sprintf("%.2f", abs(effsize))))

stats_to_save <- stats_final %>%
  mutate(Property = prop, Property_Label = property_labels[prop]) %>%
  select(Property, Property_Label, group1, group2, p, p.adj, p.adj.signif, effsize, custom_label, everything())

write.csv(stats_to_save, file.path(stats_dir, paste0(prop, "_stats.csv")), row.names = FALSE)

ranges_df <- df_plot %>%
  group_by(Source) %>%
  summarise(min_w = get_whisker_limits(!!sym(prop))[1],
            max_w = get_whisker_limits(!!sym(prop))[2], .groups = "drop")

global_vis_min <- min(ranges_df$min_w, na.rm = TRUE)
global_vis_max <- max(ranges_df$max_w, na.rm = TRUE)
vis_height <- global_vis_max - global_vis_min
if(vis_height == 0) vis_height <- 1

padding_bottom <- vis_height * 0.15
padding_top_gap <- vis_height * 0.20
step_size <- vis_height * 0.15
final_y_lower <- global_vis_min - padding_bottom
y_start_pos <- global_vis_max + padding_top_gap

if (nrow(stats_final) > 0) {
  stats_final <- stats_final %>% 
    arrange(desc(group2)) %>%
    mutate(y.position = y_start_pos + (row_number() - 1) * step_size)
  final_y_upper <- max(stats_final$y.position) + (step_size * 0.5)
} else {
  final_y_upper <- global_vis_max + padding_top_gap
}

p <- ggplot(df_plot, aes(x = Source, y = !!sym(prop), fill = Source)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 1.2 , linewidth = 2) + 
  scale_fill_manual(values = my_colors) +
  labs(x = NULL, y = property_labels[prop]) +
  coord_cartesian(ylim = c(final_y_lower, final_y_upper)) +
  my_theme

if (nrow(stats_final) > 0) {
  p <- p + stat_pvalue_manual(stats_final, label = "custom_label",
                               tip.length = 0.01, bracket.size = 2,
                               size = 25, inherit.aes = FALSE)
}

print(p)
ggsave(paste0(output_dir, "/", prop, "_perfect.pdf"), plot = p, width = 20, height = 20)
cat(paste("✓ 完成:", prop, "\n"))
prop <- "isoelectric_point"

df_plot <- df_all %>% filter(!is.na(!!sym(prop)))

dunn_res <- df_plot %>%
  dunn_test(as.formula(paste(prop, "~ Source"))) %>%
  filter(group1 == "Bacillus_AMPs" | group2 == "Bacillus_AMPs") %>%
  adjust_pvalue(method = "bonferroni") %>%
  add_significance()

cohen_res <- df_plot %>%
  cohens_d(as.formula(paste(prop, "~ Source")), ref.group = "Bacillus_AMPs") %>%
  select(group1, group2, effsize)

stats_final <- dunn_res %>%
  left_join(cohen_res, by = c("group1", "group2")) %>%
  filter(p.adj < 0.05) %>% 
  mutate(custom_label = paste0(p.adj.signif, ", d=", sprintf("%.2f", abs(effsize))))

stats_to_save <- stats_final %>%
  mutate(Property = prop, Property_Label = property_labels[prop]) %>%
  select(Property, Property_Label, group1, group2, p, p.adj, p.adj.signif, effsize, custom_label, everything())

write.csv(stats_to_save, file.path(stats_dir, paste0(prop, "_stats.csv")), row.names = FALSE)

ranges_df <- df_plot %>%
  group_by(Source) %>%
  summarise(min_w = get_whisker_limits(!!sym(prop))[1],
            max_w = get_whisker_limits(!!sym(prop))[2], .groups = "drop")

global_vis_min <- min(ranges_df$min_w, na.rm = TRUE)
global_vis_max <- max(ranges_df$max_w, na.rm = TRUE)
vis_height <- global_vis_max - global_vis_min
if(vis_height == 0) vis_height <- 1

padding_bottom <- vis_height * 0.15
padding_top_gap <- vis_height * 0.20
step_size <- vis_height * 0.15
final_y_lower <- global_vis_min - padding_bottom
y_start_pos <- global_vis_max + padding_top_gap

if (nrow(stats_final) > 0) {
  stats_final <- stats_final %>% 
    arrange(desc(group2)) %>%
    mutate(y.position = y_start_pos + (row_number() - 1) * step_size)
  final_y_upper <- max(stats_final$y.position) + (step_size * 0.5)
} else {
  final_y_upper <- global_vis_max + padding_top_gap
}

p <- ggplot(df_plot, aes(x = Source, y = !!sym(prop), fill = Source)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 1.2 , linewidth = 2) + 
  scale_fill_manual(values = my_colors) +
  labs(x = NULL, y = property_labels[prop]) +
  coord_cartesian(ylim = c(final_y_lower, final_y_upper)) +
  my_theme

if (nrow(stats_final) > 0) {
  p <- p + stat_pvalue_manual(stats_final, label = "custom_label",
                               tip.length = 0.01, bracket.size = 2,
                               size = 25, inherit.aes = FALSE)
}

print(p)
ggsave(paste0(output_dir, "/", prop, "_perfect.pdf"), plot = p, width = 20, height = 20)
cat(paste("✓ 完成:", prop, "\n"))
prop <- "boman_index"

df_plot <- df_all %>% filter(!is.na(!!sym(prop)))

dunn_res <- df_plot %>%
  dunn_test(as.formula(paste(prop, "~ Source"))) %>%
  filter(group1 == "Bacillus_AMPs" | group2 == "Bacillus_AMPs") %>%
  adjust_pvalue(method = "bonferroni") %>%
  add_significance()

cohen_res <- df_plot %>%
  cohens_d(as.formula(paste(prop, "~ Source")), ref.group = "Bacillus_AMPs") %>%
  select(group1, group2, effsize)

stats_final <- dunn_res %>%
  left_join(cohen_res, by = c("group1", "group2")) %>%
  filter(p.adj < 0.05) %>% 
  mutate(custom_label = paste0(p.adj.signif, ", d=", sprintf("%.2f", abs(effsize))))

stats_to_save <- stats_final %>%
  mutate(Property = prop, Property_Label = property_labels[prop]) %>%
  select(Property, Property_Label, group1, group2, p, p.adj, p.adj.signif, effsize, custom_label, everything())

write.csv(stats_to_save, file.path(stats_dir, paste0(prop, "_stats.csv")), row.names = FALSE)

ranges_df <- df_plot %>%
  group_by(Source) %>%
  summarise(min_w = get_whisker_limits(!!sym(prop))[1],
            max_w = get_whisker_limits(!!sym(prop))[2], .groups = "drop")

global_vis_min <- min(ranges_df$min_w, na.rm = TRUE)
global_vis_max <- max(ranges_df$max_w, na.rm = TRUE)
vis_height <- global_vis_max - global_vis_min
if(vis_height == 0) vis_height <- 1

padding_bottom <- vis_height * 0.15
padding_top_gap <- vis_height * 0.20
step_size <- vis_height * 0.15
final_y_lower <- global_vis_min - padding_bottom
y_start_pos <- global_vis_max + padding_top_gap

if (nrow(stats_final) > 0) {
  stats_final <- stats_final %>% 
    arrange(desc(group2)) %>%
    mutate(y.position = y_start_pos + (row_number() - 1) * step_size)
  final_y_upper <- max(stats_final$y.position) + (step_size * 0.5)
} else {
  final_y_upper <- global_vis_max + padding_top_gap
}

p <- ggplot(df_plot, aes(x = Source, y = !!sym(prop), fill = Source)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, alpha = 1.2 , linewidth = 2) + 
  scale_fill_manual(values = my_colors) +
  labs(x = NULL, y = property_labels[prop]) +
  coord_cartesian(ylim = c(final_y_lower, final_y_upper)) +
  my_theme

if (nrow(stats_final) > 0) {
  p <- p + stat_pvalue_manual(stats_final, label = "custom_label",
                               tip.length = 0.01, bracket.size = 2,
                               size = 25, inherit.aes = FALSE)
}

print(p)
# ggsave(paste0(output_dir, "/", prop, "_perfect.pdf"), plot = p, width = 20, height = 20)
