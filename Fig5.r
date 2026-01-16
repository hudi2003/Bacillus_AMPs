# Fig 5B
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork) 

setwd("E:/a_project/AMP/AMP_Bacillus/plots/data/MD_analysis/SMD")

read_xvg <- function(file_path) {
  lines <- readLines(file_path)
  
  data_lines <- lines[!grepl("^[#@]", lines)]
  
  data <- read.table(text = data_lines, col.names = c("Time", "RMSD"))
  
  return(data)
}

amps <- paste0("AMP_", 1:4)
membranes <- c("POPC", "POPG")

all_data <- list()

for (membrane in membranes) {
  membrane_data <- data.frame()
  
  for (amp in amps) {
    file_path <- file.path(paste0(amp, "_", membrane), "rmsd.xvg")
    
    if (file.exists(file_path)) {
      temp_data <- read_xvg(file_path)
      temp_data$AMP <- amp
      temp_data$Membrane <- membrane
      membrane_data <- rbind(membrane_data, temp_data)
    } else {
      warning(paste("文件不存在:", file_path))
    }
  }
  
  all_data[[membrane]] <- membrane_data
}

all_data[["POPC"]] <- all_data[["POPC"]] %>%
  mutate(Time = Time / 1000) %>%
  filter(Time <= 80)

all_data[["POPG"]] <- all_data[["POPG"]] %>%
  mutate(Time = Time / 1000) %>%
  filter(Time <= 80)


colors <- c("AMP_1" = "#E41A1C", "AMP_2" = "#377EB8", 
            "AMP_3" = "#4DAF4A", "AMP_4" = "#984EA3")


p_popc <- ggplot(all_data[["POPC"]], aes(x = Time, y = RMSD, color = AMP)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = colors) +
  scale_y_continuous(limits = c(0, 1.0), breaks = seq(0, 1.0, 0.2)) +
  labs(x = "Time (ns)",
       y = "RMSD (nm)",
       color = "Peptide") +
  annotate("text", x = 2, y = 0.95, 
           label = "POPC", size = 7, fontface = "bold", hjust = 0) +
  theme_bw(base_size = 18) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 20, face = "bold"),
    axis.text = element_text(size = 18),
    plot.margin = margin(10, 5, 10, 10)
  )


p_popg <- ggplot(all_data[["POPG"]], aes(x = Time, y = RMSD, color = AMP)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = colors) +
  scale_y_continuous(limits = c(0, 1.0), breaks = seq(0, 1.0, 0.2)) +
  labs(x = "Time (ns)",
       y = "",  
       color = "Peptide") +
  annotate("text", x = 2, y = 0.95, 
           label = "POPG", size = 7, fontface = "bold", hjust = 0) +
  theme_bw(base_size = 18) +
  theme(
    legend.position = "right",
    panel.grid.minor = element_blank(),
    legend.title = element_text(size = 20, face = "bold"),
    legend.text = element_text(size = 18),
    legend.background = element_rect(fill = "white", color = "black"),
    axis.title = element_text(size = 20, face = "bold"),
    axis.text = element_text(size = 18),
    plot.margin = margin(10, 10, 10, 5)
  )

combined_plot <- p_popc + p_popg + 
  plot_layout(ncol = 2, widths = c(1, 1), guides = "collect") &
  theme(plot.margin = margin(10, 10, 10, 10))

print(combined_plot)


# ggsave("RMSD_combined.pdf", plot = combined_plot, 
#        width = 16, height = 6)



# Fig 5C
library(ggplot2)
library(dplyr)
library(tidyr)
library(patchwork) 

setwd("E:/a_project/AMP/AMP_Bacillus/plots/data/MD_analysis/SMD")


read_xvg <- function(file_path) {

  lines <- readLines(file_path)

  data_lines <- lines[!grepl("^[#@]", lines)]

  data <- read.table(text = data_lines)

  data <- data.frame(Time = data[, 1], Rg = data[, 2])
  
  return(data)
}

amps <- paste0("AMP_", 1:4)
membranes <- c("POPC", "POPG")


all_data <- list()

for (membrane in membranes) {
  membrane_data <- data.frame()
  
  for (amp in amps) {
    file_path <- file.path(paste0(amp, "_", membrane), "rg.xvg")
    
    if (file.exists(file_path)) {
      temp_data <- read_xvg(file_path)
      temp_data$AMP <- amp
      temp_data$Membrane <- membrane
      membrane_data <- rbind(membrane_data, temp_data)
    } else {
      warning(paste("文件不存在:", file_path))
    }
  }
  
  all_data[[membrane]] <- membrane_data
}

all_data[["POPC"]] <- all_data[["POPC"]] %>%
  mutate(Time = Time / 1000) %>%
  filter(Time <= 80)

all_data[["POPG"]] <- all_data[["POPG"]] %>%
  mutate(Time = Time / 1000) %>%
  filter(Time <= 80)

colors <- c("AMP_1" = "#E41A1C", "AMP_2" = "#377EB8", 
            "AMP_3" = "#4DAF4A", "AMP_4" = "#984EA3")

y_min <- min(c(all_data[["POPC"]]$Rg, all_data[["POPG"]]$Rg))
y_max <- max(c(all_data[["POPC"]]$Rg, all_data[["POPG"]]$Rg))
y_min <- floor(y_min * 10) / 10
y_max <- ceiling(y_max * 10) / 10

p_popc <- ggplot(all_data[["POPC"]], aes(x = Time, y = Rg, color = AMP)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = colors) +
  scale_y_continuous(limits = c(y_min, y_max), 
                    breaks = seq(y_min, y_max, 0.1)) +
  labs(x = "Time (ns)",
       y = "Rg (nm)",
       color = "Peptide") +
  annotate("text", x = 2, y = y_max * 0.98, 
           label = "POPC", size = 7, fontface = "bold", hjust = 0) +
  theme_bw(base_size = 18) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    axis.title = element_text(size = 20, face = "bold"),
    axis.text = element_text(size = 18),
    plot.margin = margin(10, 5, 10, 10)
  )

p_popg <- ggplot(all_data[["POPG"]], aes(x = Time, y = Rg, color = AMP)) +
  geom_line(linewidth = 1.2) +
  scale_color_manual(values = colors) +
  scale_y_continuous(limits = c(y_min, y_max), 
                    breaks = seq(y_min, y_max, 0.1)) +
  labs(x = "Time (ns)",
       y = "",  # 去掉y轴标题
       color = "Peptide") +
  annotate("text", x = 2, y = y_max * 0.98, 
           label = "POPG", size = 7, fontface = "bold", hjust = 0) +
  theme_bw(base_size = 18) +
  theme(
    legend.position = "none",
    panel.grid.minor = element_blank(),
    legend.title = element_text(size = 20, face = "bold"),
    legend.text = element_text(size = 18),
    legend.background = element_rect(fill = "white", color = "black"),
    axis.title = element_text(size = 20, face = "bold"),
    axis.text = element_text(size = 18),
    plot.margin = margin(10, 10, 10, 5)
  )

combined_plot <- p_popc + p_popg + 
  plot_layout(ncol = 2, widths = c(1, 1), guides = "collect") &
  theme(plot.margin = margin(10, 10, 10, 10))

print(combined_plot)

# ggsave("Rg_combined.pdf", plot = combined_plot, 
#        width = 16, height = 6)


# Fig 5D
library(ggplot2)
library(dplyr)
library(tidyr)

setwd("E:/a_project/AMP/AMP_Bacillus/plots/data/MD_analysis/SMD")
read_xvg <- function(file_path) {

  lines <- readLines(file_path)
  

  data_lines <- lines[!grepl("^[#@]", lines)]
  

  data <- read.table(text = data_lines, col.names = c("Time", "SASA"))
  
  return(data)
}


amps <- paste0("AMP_", 1:4)
membranes <- c("POPC", "POPG")

average_data <- data.frame()

for (membrane in membranes) {
  for (amp in amps) {
    file_path <- file.path(paste0(amp, "_", membrane), "sasa.xvg")
    
    if (file.exists(file_path)) {
      temp_data <- read_xvg(file_path)
      
      temp_data <- temp_data %>%
        mutate(Time = Time / 1000) %>%
        filter(Time <= 80)
      

      avg_sasa <- mean(temp_data$SASA)

      average_data <- rbind(average_data, 
                           data.frame(AMP = amp, 
                                     Membrane = membrane, 
                                     Average_SASA = avg_sasa))
    } else {
      warning(paste("文件不存在:", file_path))
    }
  }
}


membrane_colors <- c("POPC" = "#FF6B6B", "POPG" = "#4ECDC4")

p <- ggplot(average_data, aes(x = AMP, y = Average_SASA, 
                               color = Membrane, group = Membrane)) +
  geom_line(linewidth = 1.5) +
  geom_point(size = 4, shape = 21, fill = "white", stroke = 2) +
  scale_color_manual(values = membrane_colors) +
  labs(x = "Peptide",
       y = expression(paste("Average SASA (nm"^2, ")")),
       color = "Membrane") +
  theme_bw(base_size = 18) +
theme(
    legend.position = c(0.95, 0.95),
    legend.justification = c("right", "top"),
    panel.grid.minor = element_blank(),
    legend.title = element_text(size = 20, face = "bold"),
    legend.text = element_text(size = 18),
    legend.background = element_blank(),
    legend.key = element_rect(fill = "white", color = NA),
    axis.title = element_text(size = 20, face = "bold"),
    axis.text = element_text(size = 18),
    plot.margin = margin(15, 15, 15, 15)
  )

print(p)


# ggsave("SASA_average_by_peptide.pdf", plot = p, 
#        width = 8, height = 6)



# Fig 5E
library(ggplot2)
library(dplyr)

setwd("E:\\a_project\\AMP\\AMP_Bacillus\\plots\\plots\\Fig5\\SMD_Density")
base_dir <- "E:\\a_project\\AMP\\AMP_Bacillus\\plots\\data\\MD_analysis\\SMD"
amp_types <- c("AMP_1", "AMP_2", "AMP_3", "AMP_4")
membrane_types <- c("POPC", "POPG")

amp_colors <- list(
  "AMP_1" = "#E64B35", 
  "AMP_2" = "#4DBBD5", 
  "AMP_3" = "#00A087", 
  "AMP_4" = "#F39B7F"  
)

center_positions <- list(
  "AMP_1_POPC" = 5.66956,
  "AMP_1_POPG" = 5.22795,
  "AMP_2_POPC" = 5.65932,
  "AMP_2_POPG" = 5.11615,
  "AMP_3_POPC" = 5.0797,
  "AMP_3_POPG" = 4.70374,
  "AMP_4_POPC" = 5.49592,
  "AMP_4_POPG" = 5.1282
)

all_data <- list()

for (amp in amp_types) {
  for (membrane in membrane_types) {
    system_name <- paste0(amp, "_", membrane)
    system_dir <- file.path(base_dir, system_name)
    
    center_pos <- center_positions[[system_name]]
    
    data_mem <- read.table(file.path(system_dir, "density_mem.xvg"), 
                           header = FALSE, skip = 29)
    colnames(data_mem) <- c("position", "density")
    data_mem$component <- membrane
    data_mem$position <- data_mem$position - center_pos
    data_mem$amp_type <- amp
    data_mem$system <- system_name
    
    data_amp <- read.table(file.path(system_dir, "density_AMP.xvg"), 
                           header = FALSE, skip = 29)
    colnames(data_amp) <- c("position", "density")
    data_amp$component <- "AMP"
    data_amp$position <- data_amp$position - center_pos
    data_amp$amp_type <- amp
    data_amp$system <- system_name
    
    data_water <- read.table(file.path(system_dir, "density_water.xvg"), 
                             header = FALSE, skip = 29)
    colnames(data_water) <- c("position", "density")
    data_water$component <- "WATER"
    data_water$position <- data_water$position - center_pos
    data_water$amp_type <- amp
    data_water$system <- system_name
    
    system_data <- rbind(data_mem, data_amp, data_water)
    all_data[[system_name]] <- system_data
  }
}

for (amp in amp_types) {
  for (membrane in membrane_types) {
    system_name <- paste0(amp, "_", membrane)
    data_subset <- all_data[[system_name]]
    
    amp_color <- amp_colors[[amp]]
    
    amp_data <- data_subset %>% filter(component == "AMP")
    

    amp_position_range <- range(amp_data$position[amp_data$density > max(amp_data$density) * 0.05])
    amp_density_range <- range(amp_data$density[amp_data$density > 0])
    
    main_plot <- ggplot(data_subset, aes(x = position, y = density, color = component)) +
      geom_line(size = 1) +
      labs(title = "", x = "", y = "") + 
      theme_minimal() +
      theme(
        panel.border = element_rect(color = "black", fill = NA, size = 1),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        legend.position = "none",
        axis.text.x = element_text(size = 20),  
        axis.text.y = element_text(size = 20)  
      ) +
      scale_color_manual(values = c("AMP" = amp_color,
                                     membrane = "#3C5488",
                                     "WATER" = "#00A087"))
    
    pdf(paste0(system_name, "_main.pdf"), width = 4, height = 4)
    print(main_plot)
    dev.off()
    
    inset_plot <- ggplot(amp_data, aes(x = position, y = density)) +
      geom_line(color = amp_color, size = 1.2) +
      coord_cartesian(xlim = amp_position_range,
                      ylim = amp_density_range) +
      labs(x = "", y = "", title = "") +  
      theme_minimal() +
      theme(
        panel.border = element_rect(color = "black", fill = NA, size = 0.8),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.text.x = element_text(size = 15),
        axis.text.y = element_blank(),  
        plot.background = element_rect(fill = "white", color = NA)
      )
    
    pdf(paste0(system_name, "_inset.pdf"), width = 2, height = 2.5)
    print(inset_plot)
    dev.off()
  }
}

for (amp in amp_types) {
  amp_color <- amp_colors[[amp]]
  amp_label <- gsub("_", "-", amp)
  
  legend_data <- data.frame(
    x = seq(0, 1, length.out = 100),
    y = rep(0.5, 100),
    component = amp_label
  )
  
  legend_plot <- ggplot(legend_data, aes(x = x, y = y, color = component)) +
    geom_line(size = 1.5) +
    scale_color_manual(values = setNames(amp_color, amp_label)) +
    theme_void() +
    theme(
      legend.position = "center",
      legend.title = element_blank(),
      legend.text = element_text(size = 14, face = "bold"),
      legend.key.width = unit(1.5, "cm"),
      legend.key.height = unit(0.5, "cm"),
      legend.background = element_rect(fill = "white", color = "black", size = 0.5),
      legend.margin = margin(10, 10, 10, 10)
    ) +
    guides(color = guide_legend(override.aes = list(size = 2)))
  
  pdf(paste0(amp, "_legend.pdf"), width = 2.5, height = 1)
  print(legend_plot)
  dev.off()
}




