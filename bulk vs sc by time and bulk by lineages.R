# --- LOAD REQUIRED LIBRARIES ---
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(ggpubr) # This fixes the 'ggbarplot' error!

# ====================================================================
# GRAPH 1: BULK VS scRNA-SEQ TIME SERIES (DAY 0 - 14)
# ====================================================================

message("Preparing the full Day 1.5 - 14 Timeline...")

# 1. Rebuild the standalone 'Day' column for the Bulk Data
assign_day_only <- function(id) {
  if(is.na(id)) return(NA)
  if(id >= 176087 & id <= 176094) return(1.5)
  if(id >= 176096 & id <= 176107) return(3.5)
  if((id >= 176108 & id <= 176120) | (id >= 176317 & id <= 176320)) return(4.5)
  if((id >= 176125 & id <= 176137) | (id >= 176321 & id <= 176324)) return(5.5)
  if((id >= 176138 & id <= 176152) | (id >= 176325 & id <= 176326)) return(7.5)
  if((id >= 176153 & id <= 176167) | (id >= 176327 & id <= 176328)) return(9.5)
  if((id >= 176168 & id <= 176180) | (id >= 176329 & id <= 176336)) return(14.0)
  return(NA) 
}

# Apply the Day dictionary to the raw bulk data
target_long$Day <- sapply(target_long$GEO_ID, assign_day_only)

# Calculate the Means and Standard Errors for the Bulk Data
bulk_summary <- target_long %>% 
  filter(!is.na(Day)) %>%
  pivot_longer(cols = starts_with("ENSG"), names_to = "Gene", values_to = "RPM") %>%
  mutate(Gene = ifelse(Gene == "ENSG00000108799", "EZH1", "EZH2")) %>%
  group_by(Day, Gene) %>%
  summarise(Mean_Exp = mean(RPM, na.rm = TRUE),
            SE = sd(RPM, na.rm = TRUE) / sqrt(n()), .groups = "drop") %>%
  mutate(Assay = "Bulk RNA-seq (RPM)")

# We use the dplyr:: prefix to stop R from getting confused
sc_summary <- sc_data %>%
  dplyr::filter(!is.na(Day_Num)) %>%
  tidyr::pivot_longer(cols = c("EZH1", "EZH2"), names_to = "Gene", values_to = "Expression") %>%
  dplyr::group_by(Day_Num, Gene) %>%
  dplyr::summarise(Mean_Exp = mean(Expression, na.rm = TRUE),
                   SE = sd(Expression, na.rm = TRUE) / sqrt(n()), .groups = "drop") %>%
  dplyr::rename(Day = Day_Num) %>%
  dplyr::mutate(Assay = "Single-Cell RNA-seq (LogNorm)")

# --- 3. COMBINE AND PLOT THE TIME SERIES ---
message("Drawing the Unified Timeline Plot...")
combined_timeline <- bind_rows(bulk_summary, sc_summary)

p_time <- ggplot(combined_timeline, aes(x = Day, y = Mean_Exp, color = Gene, group = Gene)) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 3) +
  geom_errorbar(aes(ymin = Mean_Exp - SE, ymax = Mean_Exp + SE), width = 0.4, linewidth = 0.8) +
  facet_wrap(~Assay, ncol = 1, scales = "free_y") +
  scale_color_manual(values = c("EZH1" = "#2c7bb6", "EZH2" = "#d7191c")) +
  theme_classic() +
  scale_x_continuous(breaks = c(0, 1.5, 3.5, 4.5, 5.5, 7.5, 9.5, 14)) +
  labs(title = "EZH1/2 Expression Timeline: Schmitz Data Comparison",
       x = "Differentiation Day",
       y = "Mean Expression Level (± SE)") +
  theme(strip.text = element_text(face = "bold", size = 12),
        strip.background = element_rect(fill = "gray90", color = "black"),
        axis.title = element_text(face = "bold"),
        legend.position = "top",
        legend.title = element_blank())

print(p_time)

# ====================================================================
# GRAPH 2: BULK RNA-SEQ BY LINEAGE (DAY 9.5) WITH P-VALUES
# ====================================================================

message("Drawing Lineage Bar Plot with Asterisks...")

# Ensure clean_bulk exists with the Lineage_Day column from earlier
if("Lineage_Day" %in% colnames(clean_bulk)) {
  
  bulk_lineage_data <- clean_bulk %>% 
    filter(grepl("Day 9.5", Lineage_Day)) %>%
    mutate(Lineage = gsub(" \\(Day 9.5\\)", "", Lineage_Day))
  
  p_lineage <- ggbarplot(bulk_lineage_data, x = "Lineage", y = "RPM", 
                         add = "mean_se", 
                         fill = "Gene", palette = c("#2c7bb6", "#d7191c"),
                         position = position_dodge(0.8)) +
    
    # This automatically adds the statistical asterisks
    stat_compare_means(aes(group = Gene), label = "p.signif", method = "t.test", hide.ns = TRUE) +
    
    labs(title = "Schmitz Bulk RNA-seq: EZH1 vs EZH2 by Lineage (Day 9.5)",
         x = "Cardiac Lineage",
         y = "Mean Expression (RPM)") +
    theme_classic() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
          legend.position = "top",
          legend.title = element_blank(),
          plot.title = element_text(face = "bold"))
  
  print(p_lineage)
} else {
  message("Please re-run the `assign_lineage` function step from earlier to create 'clean_bulk'")
}
