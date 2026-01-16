#### Fig 1 A

library(stringr)
library(dplyr)
library(ggplot2)


my_colors_quality <- c("High-quality" = "#00A087", "Medium-quality" = "#E64B35") # Teal vs Red-Orange
my_colors_amp     <- c("AMPs" = "#3C5488", "non-AMP" = "#F39B7F")               # Dark Blue vs Salmon

theme_sci_pie <- function() {
  theme_void() +
  theme(
    legend.position = "right",
    legend.title = element_blank(),
    legend.text = element_text(size = 12, face = "bold"),
    plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
    plot.margin = margin(t=10, r=10, b=10, l=10)
  )
}


quality <- read.csv("data/02_barplot/m_h_quality_Bacillus.csv")

high_quality_count <- sum(quality$CheckM.completeness >= 90 & 
                          quality$CheckM.contamination <= 5, na.rm = TRUE)
total_count <- nrow(quality)

quality_stats <- data.frame(
  category = c("High-quality", "Medium-quality"),
  count = c(high_quality_count, total_count - high_quality_count)
) %>%
  filter(count > 0) %>%
  mutate(
    percentage = count / sum(count) * 100,
    label_text = paste0(count, "\n(", round(percentage, 1), "%)"),
    category = factor(category, levels = c("High-quality", "Medium-quality"))
  )

p1 <- ggplot(quality_stats, aes(x = 3, y = count, fill = category)) +
  geom_col(width = 1.5, color = "white", size = 1) + 
  coord_polar(theta = "y") +
  xlim(1, 4.5) +
  scale_fill_manual(values = my_colors_quality) +
  geom_text(aes(label = label_text), 
            position = position_stack(vjust = 0.5), 
            color = "white", size = 4.5, fontface = "bold") +
  annotate("text", x = 1, y = 0, label = paste("Total\n", sum(quality_stats$count)), 
           size = 5, fontface = "bold", color = "#333333") +
  labs(title = "") +
  theme_sci_pie()

print(p1)
# ggsave("plots/02_pie/quality_donut.pdf", p1, width = 6, height = 4.5)

#### Fig 1 B
library(dplyr)

species <- read.csv("data/06_AMP_species/drep_with_species.csv")

head(species)

species$species_level <- sub(".*s__", "", species$classification)

head(species$species_level)
species_count <- table(species$species_level)
species_count
library(ggplot2)
df <- as.data.frame(species_count)
colnames(df) <- c("Species", "Count")


df <- species %>%
  mutate(species_level = sub(".*s__", "", classification)) %>%
  filter(!is.na(species_level) & species_level != "")

df_count <- df %>%
  count(species_level, name = "Count") %>%
  arrange(desc(Count))

top_n <- 19
df_count <- df_count %>%
  mutate(Species = ifelse(row_number() <= top_n, species_level, "Other"))

df_final <- df_count %>%
  group_by(Species) %>%
  summarise(Count = sum(Count)) %>%
  arrange(desc(Count))

df_final

library(viridis)

p <- ggplot(df_final, aes(x = reorder(Species, -Count), y = Count, fill = Species)) +
  geom_bar(stat = "identity", fill = "#4682B4", color = "black") +
  geom_text(aes(label = Count), vjust = -0.5, size = 5) +   
  scale_fill_viridis(discrete = TRUE, option = "C") +
  theme_minimal(base_size = 14) +   
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 15),
    axis.text.y = element_text(size = 15),                                   
    axis.title.x = element_text(size = 18),                                  
    axis.title.y = element_text(size = 18),
    legend.position = "none",
    panel.border = element_rect(color = "black", fill = NA, size = 1)
  ) +
  labs(x = "Species", y = "Count", title = "")

# ggsave("E:\\a_project\\AMP\\AMP_Bacillus\\plots\\plots\\Fig1\\species.pdf", width = 8, height = 8)

#### Fig 1 C


all_AMP <- readLines("data/02_barplot/all_sequences.txt")
sample_idx <- grep("^#", all_AMP)
sample_names <- trimws(sub("^# Sequences from ", "", all_AMP[sample_idx]))

amp_counts <- integer(length(sample_idx))
for(i in seq_along(sample_idx)) {
  start <- sample_idx[i] + 1
  end <- if(i < length(sample_idx)) sample_idx[i + 1] - 1 else length(all_AMP)
  seq_lines <- all_AMP[start:end]
  amp_counts[i] <- sum(seq_lines != "" & !grepl("^>", seq_lines)) # 假设 fasta 格式或纯序列
}


amp_summary <- data.frame(Sample = sample_names, AMP_count = amp_counts) %>%
  mutate(AMP_status = ifelse(AMP_count == 0, "non-AMP", "AMPs")) %>%
  group_by(AMP_status) %>%
  summarise(Count = n(), .groups = 'drop') %>%
  mutate(
    percentage = Count / sum(Count) * 100,
    label_text = paste0(Count, "\n(", round(percentage, 1), "%)"),
    AMP_status = factor(AMP_status, levels = c("AMPs", "non-AMP"))
  )

p2 <- ggplot(amp_summary, aes(x = 3, y = Count, fill = AMP_status)) +
  geom_col(width = 1.5, color = "white", size = 1) +
  coord_polar(theta = "y") +
  xlim(1, 4.5) +
  scale_fill_manual(values = my_colors_amp) +
  geom_text(aes(label = label_text), 
            position = position_stack(vjust = 0.5), 
            color = "white", size = 4.5, fontface = "bold") +
  annotate("text", x = 1, y = 0, label = paste("Total\n", sum(amp_summary$Count)), 
           size = 5, fontface = "bold", color = "#333333") +
  labs(title = "") +
  theme_sci_pie()

print(p2)
# ggsave("plots/02_pie/amp_donut.pdf", p2, width = 6, height = 4.5)

#### Fig 1 D

library(ggtree)
library(ggplot2)
library(dplyr)
library(ape)
library(stringr)
library(scales) 


tree <- read.tree("data/01_tree/gtdbtk.bac120.classify.tree.6.tree")
amp_table <- read.csv("data/01_tree/amp_table.csv")


species_amp_avg <- amp_table %>%
  group_by(species_name) %>%
  summarise(
    avg_AMP_count = mean(AMP_count, na.rm = TRUE),
    n_genomes = n(),
    .groups = 'drop'
  ) %>%
  filter(!is.na(species_name))


species_representatives <- amp_table %>%
  filter(genome %in% tree$tip.label) %>%
  left_join(species_amp_avg, by = "species_name", suffix = c("_genome", "_species")) %>%
  group_by(species_name) %>%
  slice(1) %>%
  ungroup()


tips_to_keep <- species_representatives$genome
subtree <- keep.tip(tree, tips_to_keep)

tip_to_species <- setNames(species_representatives$species_name, 
                           species_representatives$genome)

subtree$tip.label <- tip_to_species[subtree$tip.label]

plot_data <- species_representatives %>%
  select(species_name, avg_AMP_count, n_genomes)


p <- ggtree(subtree, ladderize = TRUE, size = 1.2, color = "#4D4D4D",
            branch.length = "none") +
  theme_tree2()

tree_data <- p$data

tip_data <- tree_data[tree_data$isTip, ]
tip_data <- merge(tip_data, plot_data, by.x = "label", by.y = "species_name", all.x = TRUE)


max_tree_x <- max(tree_data$x[tree_data$isTip], na.rm = TRUE)

label_offset <- 1       
label_width_est <- 15  
label_start <- max_tree_x + label_offset

bar_start <- max_tree_x + label_width_est + 2
bar_scale <- 2.5       

max_amp <- max(tip_data$avg_AMP_count, na.rm = TRUE)
bar_length <- max_amp * bar_scale
tick_interval <- ifelse(max_amp > 10, 5, 2) 


p2 <- ggplot(tree_data) +
  geom_tree(aes(x = x, y = y), size = 1.2, color = "#4D4D4D") +
  
  geom_segment(data = tip_data,
               aes(x = x, xend = label_start, y = y, yend = y),
               linetype = "dotted", color = "gray60", size = 0.5) +
  
  geom_text(data = tip_data, 
            aes(x = label_start, y = y, label = label), 
            hjust = 0, size = 8, fontface = "bold.italic", family = "sans") + # size 7 在 ggplot 中很大
  
  geom_segment(data = tip_data,
               aes(x = bar_start, 
                   xend = bar_start + avg_AMP_count * bar_scale,
                   y = y, yend = y, 
                   color = "#4E79A7"),
               size = 8, lineend = "round") + # size 8 对应很粗的柱子
  

  annotate("text", 
           x = seq(bar_start, bar_start + bar_length, by = bar_scale * tick_interval),
           y = -1, 
           label = seq(0, max_amp, by = tick_interval),
           size = 18, fontface = "bold", color = "#333333") +
  
  annotate("text", 
           x = bar_start + bar_length / 2,
           y = max(tree_data$y, na.rm = TRUE) + 5,
           label = "Average AMP Count",
           size = 18, fontface = "bold") +

  xlim(0, bar_start + bar_length + 5) +
  theme_tree2() +
  theme(
    legend.position = "none", 
    legend.title = element_text(size = 30, face = "bold"),
    legend.text = element_text(size = 30),
    legend.key.height = unit(4.5, "cm"),
    legend.key.width = unit(1.0, "cm"),
    
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    axis.line.x = element_blank(),
    
    plot.background = element_rect(fill = "white", color = NA),
    panel.background = element_rect(fill = "white", color = NA),
    plot.margin = margin(t = 50, r = 50, b = 50, l = 50)
  )

print(p2)

# ggsave("E:\\a_project\\AMP\\AMP_Bacillus\\plots\\plots\\Fig1optimized_tree_AMP.pdf", p2, width = 30, height = 30, limitsize = FALSE)
