# Fig 4A

library(fmsb)
library(RColorBrewer)

MIC <- data.frame(
  num = c("AMP-4", "AMP-3", "AMP-2", "AMP-1"),
  pipetide = c("KVVHSIFKSFRLIGLIVKPILKALSKSKF", "LKKLRKKLLKQWKELLKRKTIA", 
               "LRKLRKKLRRQWNGMIRKKAIA", "KKKIRFLKKFKNWVKRQNNNGKLIMN"),
  E.coli.ATCC11775 = c(16.54609, 28.92947, 40.27885, 28.22665),
  P.aeruginosa.PA14 = c(30.809092, 20.854961, 39.09342, 19.637968),
  S.aureus.ATCC12600 = c(39.96397, 65.86986, 71.51791, 52.4614),
  K.pneumoniae.ATCC13883 = c(38.78809, 68.1762, 89.3711, 67.60394),
  A.baumannii.ATCC19606 = c(4.26563, 19.37679, 16.4825, 11.65318),
  VRE.faecium.ATCC700221 = c(8.564366, 19.03043, 16.58357, 9.53588),
  Salmonella.NR515 = c(6.941911, 13.23795, 8.614866, 7.967049),
  L.monocytogenes.NR106 = c(14.34956, 21.04468, 18.01236, 17.51195)
)

pathogen_cols <- c("E.coli.ATCC11775", "P.aeruginosa.PA14", "S.aureus.ATCC12600",
                   "K.pneumoniae.ATCC13883", "A.baumannii.ATCC19606", 
                   "VRE.faecium.ATCC700221",
                   "Salmonella.NR515", "L.monocytogenes.NR106")

radar_pathogen <- as.matrix(MIC[, pathogen_cols])

max_val <- 100

radar_pathogen_final <- rbind(
  rep(max_val, ncol(radar_pathogen)),
  rep(0, ncol(radar_pathogen)),
  radar_pathogen
)

colnames(radar_pathogen_final) <- c(
  "E. coli",
  "P. aeruginosa",
  "S. aureus",
  "K. pneumoniae",
  "A. baumannii",
  "VRE faecium",
  "Salmonella",
  "L. monocytogenes"
)

par(mfrow = c(1, 1), mar = c(1, 1, 1, 1))

colors_border <- c("#FF6B6B", "#4ECDC4", "#45B7D1", "#FFA07A")

radar_pathogen_final <- as.data.frame(radar_pathogen_final)

# pdf("plots/radarchart_MIC.pdf",height = 16, width = 20)

par(font = 2)   # 全局字体加粗
par(cex = 1.8)        # 放大全局字体
par(cex.axis = 2)     # Axis 字体
par(cex.lab = 2)      # 标签字体（部分 plot 会使用）

radarchart(
  radar_pathogen_final,
  axistype = 1,
  pcol = colors_border,
  pfcol = NA,  # 不填充颜色
  plwd = 8,    # 加粗线条
  plty = 1,
  cglcol = "grey",
  cglty = 1,
  cglwd = 8,  # 加粗雷达网格线
  axislabcol = "grey30",
  caxislabels = round(seq(0, max_val, length.out = 5), 1),
  vlcex = 1.8,
  title = ""
)


legend(
  x = 1.18, y = -0.5,
  legend = rev(MIC$num[1:4]),   # 反转顺序
  bty = "n",
  pch = 20,
  col = rev(colors_border),     # 颜色顺序也要对应反转
  text.col = "black",
  cex = 2,
  pt.cex = 2.8
)

# dev.off()


# Fig 4C
library(pheatmap)
library(grid)

data <- matrix(c(
  19.74, 19.74, 19.74, 19.74, 39.48, 39.48, 78.96, 78.96, 4.93, 4.93, 9.86, 19.74,
  21.95, 87.80, 87.80, 43.90, 87.80, 87.80, 43.90, 43.90, 17.80, 17.80, 21.95, 21.95,
  5.69,  11.41, 22.82, 11.41, 45.63, 91.26, 91.26, 45.63, 5.69, 5.69, 22.82, 22.82,
  19.72, 157.78,157.78,9.86,  19.72, 19.72, 157.78,19.72, 4.94, 4.94, 19.72, 19.72
), nrow = 4, byrow = TRUE)

rownames(data) <- c("AMP-1", "AMP-2", "AMP-3", "AMP-4")

colnames(data) <- c(
  "A. baumannii ATCC 27853",
  "P. aeruginosa ATCC 19606",
  "S. Typhimurium CVCC 542",
  "V. parahaemolyticus ATCC 17802",
  "E. coli 25922",
  "S. aureus 1611 (oxacillin-resistant)",
  "S. aureus 2",
  "L. monocytogenes",
  "C. perfringens Type B",
  "C. perfringens Type D",
  "R. anatipestifer 22578",     
  "R. anatipestifer 22579"     
)

my_colors <- colorRampPalette(c("#006400", "#90EE90", "#FFFF00", "#FFA500", "#FF0000"))(100)

if (!dir.exists("plots")) dir.create("plots")

# pdf("plots/MIC_heatmap.pdf", width = 14, height = 6.5)
pheatmap(data, cluster_rows = FALSE, cluster_cols = FALSE,
         display_numbers = TRUE, number_format = "%.2f", number_color = "black",
         fontsize_number = 16, fontsize_row = 18, fontsize_col = 18, fontsize = 14, 
         color = my_colors, border_color = "white", angle_col = 45,
         cellwidth = 52, cellheight = 45, legend = TRUE,
         legend_breaks = c(4, 10, 20, 50, 100, 157),
         legend_labels = c("≤4", "10", "20", "50", "100", "158"))
grid.text(expression(bold("MIC (μM)")), x = 0.78, y = 0.96,
          gp = gpar(fontsize = 22, fontface = "bold"))
# dev.off()




# Fig 4D
library(ggplot2)
library(gridExtra)

experimental <- data.frame(
  AMP = c("AMP-1", "AMP-2", "AMP-3", "AMP-4"),
  AB = c(19.74, 21.95, 5.69, 19.72),     
  PA = c(19.74, 87.8, 11.41, 157.78),    
  ST = c(19.74, 87.8, 22.82, 157.78),   
  VP = c(19.74, 43.9, 11.41, 9.86),      
  EC = c(39.48, 87.8, 45.63, 19.72),    
  SA = c(39.48, 87.8, 91.26, 19.72),   
  stringsAsFactors = FALSE
)


predicted <- data.frame(
  AMP = c("AMP-1", "AMP-2", "AMP-3", "AMP-4"),
  AB = c(11.653175, 16.482502, 19.376787, 4.26563),   
  PA = c(14.0174, 27.76194, 15.79913, 32.28755),     
  ST = c(7.967049, 8.614866, 13.23795, 6.941911),    
  EC = c(28.22665, 40.27885, 28.92947, 16.54609),     
  SA = c(52.4614, 71.51791, 65.86986, 39.96397),     
  stringsAsFactors = FALSE
)


strain_names <- c(
  "AB" = "A. baumannii",
  "PA" = "P. aeruginosa",
  "ST" = "S. typhimurium",
  "VP" = "V. parahaemolyticus",
  "EC" = "E. coli",
  "SA" = "S. aureus"
)

strains <- c("AB", "PA", "ST", "EC", "SA") 
correlations <- data.frame(
  Strain = character(),
  Strain_Full = character(),
  R = numeric(),
  R2 = numeric(),
  P_value = numeric(),
  stringsAsFactors = FALSE
)

for (strain in strains) {
  exp_vals <- as.numeric(experimental[[strain]])
  pred_vals <- as.numeric(predicted[[strain]])
  
  if (length(exp_vals) == length(pred_vals) && !any(is.na(exp_vals)) && !any(is.na(pred_vals))) {
    cor_test <- cor.test(exp_vals, pred_vals, method = "pearson")
    
    correlations <- rbind(correlations, data.frame(
      Strain = strain,
      Strain_Full = strain_names[strain],
      R = as.numeric(cor_test$estimate),
      R2 = as.numeric(cor_test$estimate^2),
      P_value = cor_test$p.value,
      stringsAsFactors = FALSE
    ))
  }
}

# Calculate overall correlation
all_exp <- c()
all_pred <- c()
for (strain in strains) {
  all_exp <- c(all_exp, as.numeric(experimental[[strain]]))
  all_pred <- c(all_pred, as.numeric(predicted[[strain]]))
}

overall_cor <- cor.test(all_exp, all_pred, method = "pearson")

correlations$Interpretation <- ifelse(abs(correlations$R) > 0.7, "Strong",
                                     ifelse(abs(correlations$R) > 0.4, "Moderate", "Weak"))


correlations_long <- data.frame(
  Strain = rep(correlations$Strain_Full, 2),
  Metric = rep(c("r", "R²"), each = nrow(correlations)),
  Value = c(correlations$R, correlations$R2)
)

p3 <- ggplot(correlations_long, aes(x = reorder(Strain, Value), y = Value, fill = Metric)) +
  geom_bar(stat = "identity", position = "dodge", alpha = 0.8) +
  geom_text(aes(label = sprintf("%.3f", Value)), 
            position = position_dodge(width = 0.9), 
            hjust = -0.1, size = 3.5) +
  scale_fill_manual(values = c("r" = "#3498db", "R²" = "#e67e22"),
                    labels = c("r" = "Correlation (r)", "R²" = "R²")) +
  labs(title = "",
       x = "Bacterial Strain",
       y = "Value",
       fill = "Metric") +
  coord_flip() +
  ylim(-1, 1.2) +
  theme_bw(base_size = 13) +
  theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 15),
        legend.position = "bottom",
        legend.title = element_text(face = "bold"),
        axis.title = element_text(face = "bold"),
        axis.text.y = element_text(face = "italic"),
    panel.border = element_rect(color = "black", size = 1.5)  # <-- 这里控制框线粗细
  )

print(p3)

# ggsave("plots/Fig4/Fig4D.pdf", p3, width = 6, height = 4)



