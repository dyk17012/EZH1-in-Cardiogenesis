library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

message("Extracting and ordering Schmitz scRNA-seq data by Day...")

# --- 1. EXTRACT AND FORMAT DATA ---
# Safely pull the genes and the Day column
sc_data_time <- FetchData(schmitz_sc, vars = c("EZH1", "EZH2", "Day"), layer = "data")

# Reshape into 'long' format and filter out any unknown cells
sc_time_long <- sc_data_time %>%
  pivot_longer(cols = c("EZH1", "EZH2"), names_to = "Gene", values_to = "Expression") %>%
  filter(!is.na(Day) & Day != "Unknown")

# Lock the chronological order so Day 7.5 is always on the left
sc_time_long$Day <- factor(sc_time_long$Day, levels = c("Day 7.5", "Day 9.5"))

# --- 2. DEFINE COMPARISON & BRACKET HEIGHT ---
my_time_comparisons <- list(c("Day 7.5", "Day 9.5"))

# Mathematically find the tallest mean bar to place the bracket perfectly
max_mean_time <- sc_time_long %>%
  group_by(Day, Gene) %>%
  summarise(Mean_Exp = mean(Expression, na.rm = TRUE), .groups = "drop") %>%
  pull(Mean_Exp) %>%
  max(na.rm = TRUE)

bracket_height <- max_mean_time + 0.1

message("Drawing the Split-Screen Timeline Plot...")

# --- 3. DRAW THE GRAPH ---
p_schmitz_time <- ggbarplot(sc_time_long, x = "Day", y = "Expression", 
                            add = "mean_se", 
                            fill = "Day",      
                            facet.by = "Gene",     
                            # A clean, light-to-dark blue progression for time
                            palette = c("#a6cee3", "#1f78b4"), 
                            position = position_dodge(0.8)) +
  
  # Add the significance bracket using the zero-proof Wilcoxon test
  stat_compare_means(comparisons = my_time_comparisons, 
                     method = "wilcox.test", 
                     label = "p.signif", 
                     hide.ns = FALSE,
                     label.y = bracket_height) + 
  
  # The Microscope Zoom to crop out single-cell outliers
  coord_cartesian(ylim = c(0, bracket_height + 0.15)) +
  
  theme_classic() +
  labs(title = "Schmitz scRNA-seq: EZH1/2 Expression Over Time",
       x = "Differentiation Day",
       y = "Mean Normalized Expression (± SE)") +
  theme(axis.text.x = element_text(face = "bold", size = 12),
        legend.position = "none", # Legend not needed since X-axis explains it
        strip.text = element_text(face = "bold", size = 14, color = "white"),
        strip.background = element_rect(fill = "black"))

print(p_schmitz_time)
