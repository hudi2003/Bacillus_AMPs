library(Biostrings)
library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(RColorBrewer)
library(tibble)
library(ComplexHeatmap)
library(circlize)
library(Cairo)

seqs <- readAAStringSet("data/03_cdhit/all_amp_cdhit100.faa")
anno <- read.csv("data/02_barplot/m_h_quality_Bacillus.csv")
amp_table <- read.csv("data/06_AMP_species/genome_complete_info.csv")


seq_names <- names(seqs)
assembly_accessions <- str_extract(seq_names, "(GCA|GCF)_\\d+\\.\\d+")

assembly_df <- data.frame(Assembly.Accession = assembly_accessions)
merged_data <- merge(assembly_df, anno, 
                     by.x = "Assembly.Accession", 
                     by.y = "Assembly.Accession")


parse_cdhit_cluster <- function(cluster_file) {
  lines <- readLines(cluster_file)
  
  cluster_data <- list()
  current_cluster <- -1
  
  for (line in lines) {
    if (grepl("^>Cluster", line)) {
      current_cluster <- as.integer(sub("^>Cluster ", "", line))
    } else if (grepl("^[0-9]", line)) {
      seq_id <- sub(".*>([^.]+\\.[0-9]+).*", "\\1", line)
      cluster_data[[length(cluster_data) + 1]] <- data.frame(
        Cluster = current_cluster,
        Assembly.Accession = seq_id,
        stringsAsFactors = FALSE
      )
    }
  }
  
  return(bind_rows(cluster_data))
}

cluster_data <- parse_cdhit_cluster("data/03_cdhit/all_amp_cdhit100.faa.clstr")

cluster_data <- cluster_data %>%
  mutate(Accession_Base = str_replace(Assembly.Accession, "\\.[0-9]+$", ""))

anno <- anno %>%
  mutate(Accession_Base = str_replace(Assembly.Accession, "\\.[0-9]+$", ""))


cluster_species <- cluster_data %>%
  left_join(anno %>% select(Accession_Base, Organism.Name, Organism.Taxonomic.ID),
            by = "Accession_Base")


cluster_stats <- cluster_species %>%
  group_by(Cluster) %>%
  summarise(
    Total_Sequences = n(),
    Num_Species = n_distinct(Organism.Name, na.rm = TRUE),
    Num_Taxonomic_IDs = n_distinct(Organism.Taxonomic.ID, na.rm = TRUE),
    Species_List = paste(unique(na.omit(Organism.Name)), collapse = "; "),
    Cross_Species = ifelse(n_distinct(Organism.Name, na.rm = TRUE) > 1, "Yes", "No"),
    .groups = "drop"
  ) %>%
  arrange(Cluster)


cross_species_clusters <- cluster_stats %>%
  filter(Cross_Species == "Yes")


for (cluster_id in cross_species_clusters$Cluster) {
  cat(sprintf("\n----- Cluster %d Species Composition -----\n", cluster_id))
  
  cluster_detail <- cluster_species %>%
    filter(Cluster == cluster_id) %>%
    group_by(Organism.Name) %>%
    summarise(Sequence_Count = n(), .groups = "drop") %>%
    arrange(desc(Sequence_Count))
  
  print(cluster_detail)
}


total_clusters <- n_distinct(cluster_data$Cluster)
cross_species_count <- nrow(cross_species_clusters)
single_species_count <- sum(cluster_stats$Cross_Species == "No")

summary_stats <- data.frame(
  Metric = c(
    "Total Clusters",
    "Cross-Species Clusters",
    "Cross-Species Percentage",
    "Single-Species Clusters",
    "Total Sequences",
    "Total Species Identified"
  ),
  Value = c(
    total_clusters,
    cross_species_count,
    sprintf("%.2f%%", (cross_species_count / total_clusters) * 100),
    single_species_count,
    nrow(cluster_data),
    n_distinct(cluster_species$Organism.Name, na.rm = TRUE)
  ),
  stringsAsFactors = FALSE
)

cat("Creating Fig. 2A: ACF × Species Heatmap (Cross-species with >2 species)...\n")

clusters_to_keep <- cluster_stats %>%
  filter(Cross_Species == "Yes" & Num_Species > 2) %>%
  pull(Cluster)

species_acf_count <- cluster_species %>%
  filter(!is.na(Organism.Name) & Cluster %in% clusters_to_keep) %>%
  distinct(Cluster, Organism.Name) %>%
  group_by(Organism.Name) %>%
  summarise(ACF_Count = n(), .groups = "drop") %>%
  arrange(desc(ACF_Count))

top_n_species <- 100
top_species <- species_acf_count %>%
  slice_head(n = top_n_species) %>%
  pull(Organism.Name)

cat(sprintf("Showing labels for top %d species with most ACFs:\n", top_n_species))
print(species_acf_count %>% slice_head(n = top_n_species))
library(tibble)
presence_matrix <- cluster_species %>%
  filter(!is.na(Organism.Name) & Organism.Name != "" & Cluster %in% clusters_to_keep) %>%
  distinct(Cluster, Organism.Name) %>%
  mutate(Present = 1) %>%
  pivot_wider(
    names_from = Organism.Name,
    values_from = Present,
    values_fill = 0
  ) %>%
  column_to_rownames("Cluster")

n_species <- ncol(presence_matrix)
if (n_species <= 12) {
  species_colors <- brewer.pal(max(3, n_species), "Set3")[1:n_species]
} else {
  species_colors <- colorRampPalette(brewer.pal(12, "Set3"))(n_species)
}
names(species_colors) <- colnames(presence_matrix)

column_ha <- HeatmapAnnotation(
  Species = colnames(presence_matrix),
  col = list(Species = species_colors),
  annotation_legend_param = list(
    Species = list(
      title = "Species",
      ncol = 2,  
      title_gp = gpar(fontsize = 20, fontface = "bold"),
      labels_gp = gpar(fontsize = 20),
      grid_height = unit(10, "mm"),
      grid_width = unit(10, "mm"),
      column_gap = unit(8, "mm")
    )
  ),
  show_annotation_name = FALSE
)

col_fun <- colorRamp2(c(0, 1), c("white", "#2E7D32"))

# Create the heatmap
# pdf("plots/Fig2/Fig2A_ACF_Species_Heatmap.pdf", width = 16, height = 16)
# ht <- Heatmap(
#   as.matrix(presence_matrix),
#   name = "Presence",
#   col = col_fun,
#   cluster_rows = TRUE,
#   cluster_columns = TRUE,
#   clustering_distance_rows = "binary",
#   clustering_distance_columns = "binary",
#   top_annotation = column_ha,
#   show_row_names = TRUE,
#   show_column_names = FALSE,
#   row_names_gp = gpar(fontsize = 7),
#   column_title = "",
#   show_heatmap_legend = FALSE,
#   border = TRUE,
#   row_names_side = "left",
#   column_names_side = "top"
# )

# draw(ht, 
#      heatmap_legend_side = "right", 
#      annotation_legend_side = "right",
#      merge_legend = TRUE,
#      padding = unit(c(2, 2, 15, 2), "mm")) 

# dev.off()


###### Fig 2B
library(dplyr)
library(ggplot2)
library(stringr)
library(RColorBrewer)
library(Cairo)


all_species_in_heatmap <- colnames(presence_matrix)

n_species_heatmap <- length(all_species_in_heatmap)
if (n_species_heatmap <= 12) {
  species_colors_heatmap <- brewer.pal(max(3, n_species_heatmap), "Set3")[1:n_species_heatmap]
} else {
  species_colors_heatmap <- colorRampPalette(brewer.pal(12, "Set3"))(n_species_heatmap)
}
names(species_colors_heatmap) <- all_species_in_heatmap

cat("Color scheme generated for", n_species_heatmap, "species\n")


genome_count_per_species <- anno %>%
  group_by(Organism.Name) %>%
  summarise(Genome_Count = n(), .groups = "drop")

cluster_data_clean <- cluster_data %>%
  mutate(Accession_Base = str_replace(Assembly.Accession, "\\.[0-9]+$", ""))

anno_clean <- anno %>%
  mutate(Accession_Base = str_replace(Assembly.Accession, "\\.[0-9]+$", ""))

cluster_species <- cluster_data_clean %>%
  left_join(anno_clean %>% select(Accession_Base, Organism.Name),
            by = "Accession_Base")

acf_count_per_species <- cluster_species %>%
  filter(!is.na(Organism.Name)) %>%
  group_by(Organism.Name) %>%
  summarise(ACF_Count = n_distinct(Cluster), .groups = "drop")

species_summary <- genome_count_per_species %>%
  left_join(acf_count_per_species, by = "Organism.Name") %>%
  mutate(ACF_Count = ifelse(is.na(ACF_Count), 0, ACF_Count)) %>%
  arrange(desc(Genome_Count))


species_summary_top <- species_summary %>%
  filter(Genome_Count >= 50)

top_n <- nrow(species_summary_top)

cat(sprintf("\nSpecies with ≥100 genomes: %d\n", top_n))


if (top_n > 0) {
  
  # Extract colors for the filtered species from the heatmap color scheme
  species_in_plot <- species_summary_top$Organism.Name
  
  # Use heatmap colors if species exists in heatmap, otherwise assign new color
  plot_colors <- sapply(species_in_plot, function(sp) {
    if (sp %in% names(species_colors_heatmap)) {
      return(species_colors_heatmap[sp])
    } else {
      # Assign a default color for species not in heatmap
      return("#CCCCCC")
    }
  })
  names(plot_colors) <- species_in_plot
  
  cat("\nColor mapping for curve plot:\n")
  print(head(plot_colors, 10))
  
  # Create data with origin point for each species
  species_with_origin <- species_summary_top %>%
    rowwise() %>%
    do({
      data.frame(
        Organism.Name = rep(.$Organism.Name, 2),
        Genome_Count = c(0, .$Genome_Count),
        ACF_Count = c(0, .$ACF_Count)
      )
    }) %>%
    ungroup()
  
  # Create the plot
  p_unified <- ggplot(species_with_origin, 
                      aes(x = Genome_Count, y = ACF_Count, 
                          color = Organism.Name, group = Organism.Name)) +
    geom_smooth(method = "loess", se = FALSE, 
                linewidth = 1.5, alpha = 0.8, span = 1.5) +
    geom_point(data = species_summary_top,
               aes(x = Genome_Count, y = ACF_Count, color = Organism.Name),
               size = 4, alpha = 0.9, inherit.aes = FALSE) +
    labs(
      title = "",
      x = "Number of Genomes",
      y = "Number of ACFs",
      color = "Species"
    ) +
    theme_minimal(base_size = 14) +
    theme(
      plot.title = element_text(face = "bold", hjust = 0.5, size = 20),
      legend.position = "right",
      legend.text = element_text(size = 20),
      legend.key.height = unit(0.4, "cm"),
      legend.title = element_blank(),
      panel.border = element_rect(color = "black", fill = NA, size = 1),
      panel.grid.minor = element_blank(),
      axis.title = element_text(size = 20),
      axis.text = element_text(size = 20)
    ) +
    scale_color_manual(values = plot_colors) +  # Use unified colors!
    scale_x_continuous(expand = expansion(mult = c(0.05, 0.05))) +
    scale_y_continuous(expand = expansion(mult = c(0.05, 0.1)))
  
  print(p_unified)
  
  # Save with high quality
  ggsave("plots/Fig2/Fig2B_Species_Genome_vs_ACF_Unified.pdf", 
         plot = p_unified, width = 10, height = 7, device = CairoPDF)

  
} else {
  cat("\n⚠ No species with ≥100 genomes found!\n")
}

# Fig. 2C: Bar Plot - Number of Species per ACF (Vertical, >9 species)


# Prepare data for bar plot - filter only cross-species clusters with >9 species
acf_species_count_vertical <- cluster_stats %>%
  filter(Cross_Species == "Yes" & Num_Species > 9) %>%
  arrange(desc(Num_Species)) %>%
  mutate(
    Cluster_Label = paste0("ACF-", Cluster)
  )

# Create bar plot (vertical)
fig2b_vertical <- ggplot(acf_species_count_vertical, 
                aes(x = reorder(Cluster_Label, -Num_Species), 
                    y = Num_Species)) +
  geom_col(width = 0.7, fill = "#FF6B6B") +
  geom_text(aes(label = Num_Species), 
            vjust = -0.5, 
            size = 4) +
  labs(
    title = "",
    x = "ACF (Antimicrobial Cluster Family)",
    y = "Number of Species (species>=10)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 6),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 14),
    axis.text.y = element_text(size = 14),
    panel.grid.major.x = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, size = 1)
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15)))

print(fig2b_vertical)

# ggsave("E:/a_project/AMP/AMP_Bacillus/plots/plots/Fig2/heng_Fig2B_Species_per_ACF.pdf", 
#         plot = fig2b_vertical, width = 8, height = 6, device = CairoPDF)
