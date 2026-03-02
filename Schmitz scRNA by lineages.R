library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

message("Cleaning and Ordering Lineage Data...")

# 1. Safely extract the data
sc_data_lineage <- FetchData(schmitz_sc, vars = c("EZH1", "EZH2", "Lineage"), layer = "data")

# --- THE FIX: CLEAN NAMES AND ENFORCE BAR ORDER ---
# First, ensure we strip out any long names (like "LV (Left Ventricle)") 
# so they exactly match your short list
sc_data_lineage$Lineage <- gsub(" \\(.*\\)", "", sc_data_lineage$Lineage)

# Now, we forcefully lock the order of the X-axis bars
sc_data_lineage$Lineage <- factor(sc_data_lineage$Lineage, 
                                  levels = c("Atria", "AVC", "OFT", "RV", "LV"))

# Reshape into 'long' format and filter out any unknown cells
sc_lineage_long <- sc_data_lineage %>%
  pivot_longer(cols = c("EZH1", "EZH2"), names_to = "Gene", values_to = "Expression") %>%
  filter(!is.na(Lineage) & Lineage != "Unknown")

# 2. Define the comparisons using the exact short names
my_schmitz_comparisons <- list(
  c("Atria", "LV"),
  c("Atria", "RV"),
  c("Atria", "AVC"),
  c("LV", "RV")
)

message("Calculating Dynamic Bracket Heights...")

# 3. Mathematically find the tallest bar to place the brackets perfectly
max_mean_schmitz <- sc_lineage_long %>%
  group_by(Lineage, Gene) %>%
  summarise(Mean_Exp = mean(Expression, na.rm = TRUE), .groups = "drop") %>%
  pull(Mean_Exp) %>%
  max(na.rm = TRUE)

# Create a staggered sequence of heights for the brackets
bracket_start <- max_mean_schmitz + 0.1
bracket_heights <- seq(from = bracket_start, by = 0.1, length.out = length(my_schmitz_comparisons))

message("Drawing the Split-Screen Lineage Plot...")

# 4. Draw the finalized graph
p_schmitz_split <- ggbarplot(sc_lineage_long, x = "Lineage", y = "Expression", 
                             add = "mean_se", 
                             fill = "Lineage",      
                             facet.by = "Gene",     
                             palette = "Set2",      
                             position = position_dodge(0.8)) +
  
  # --- THE FIX: FORCE BRACKETS TO APPEAR ---
  stat_compare_means(comparisons = my_schmitz_comparisons, 
                     method = "t.test", 
                     label = "p.signif", 
                     hide.ns = FALSE, # Set to FALSE so we can diagnose if it's running
                     label.y = bracket_heights) + 
  
  # Overall ANOVA p-value for the panel
  stat_compare_means(label.y.npc = "top", method = "anova", size = 4) +
  
  # Zoom the camera appropriately
  coord_cartesian(ylim = c(0, max(bracket_heights) + 0.2)) +
  
  theme_classic() +
  labs(title = "Schmitz scRNA-seq: Expression Differences Across Lineages",
       x = "Cardiac Lineage",
       y = "Mean Normalized Expression (± SE)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "none", 
        strip.text = element_text(face = "bold", size = 14, color = "white"),
        strip.background = element_rect(fill = "black"))

print(p_schmitz_split)

##################################################################
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

message("Formatting and ordering data...")

# 1. Extract and clean the names
sc_data_lineage <- FetchData(schmitz_sc, vars = c("EZH1", "EZH2", "Lineage"), layer = "data")
sc_data_lineage$Lineage <- gsub(" \\(.*\\)", "", sc_data_lineage$Lineage)

# 2. Lock in the exact developmental order
sc_data_lineage$Lineage <- factor(sc_data_lineage$Lineage, 
                                  levels = c("Atria", "AVC", "OFT", "RV", "LV"))

# Reshape data
sc_lineage_long <- sc_data_lineage %>%
  pivot_longer(cols = c("EZH1", "EZH2"), names_to = "Gene", values_to = "Expression") %>%
  filter(!is.na(Lineage) & Lineage != "Unknown")

# 3. Define the comparisons
my_schmitz_comparisons <- list(
  c("Atria", "LV"),
  c("Atria", "RV"),
  c("Atria", "AVC"),
  c("LV", "RV")
)

message("Calculating safe bracket heights...")

# Mathematically find the tallest mean bar
max_mean_schmitz <- sc_lineage_long %>%
  group_by(Lineage, Gene) %>%
  summarise(Mean_Exp = mean(Expression, na.rm = TRUE), .groups = "drop") %>%
  pull(Mean_Exp) %>%
  max(na.rm = TRUE)

# Calculate heights for the brackets
bracket_start <- max_mean_schmitz + 0.1
bracket_heights <- seq(from = bracket_start, by = 0.08, length.out = length(my_schmitz_comparisons))

# Calculate a safe, visible height for the ANOVA text
anova_height <- max(bracket_heights) + 0.15

message("Drawing the final graph...")

# 4. Draw the plot using Non-Parametric (Wilcoxon) testing
p_schmitz_final <- ggbarplot(sc_lineage_long, x = "Lineage", y = "Expression", 
                             add = "mean_se", 
                             fill = "Lineage",      
                             facet.by = "Gene",     
                             palette = "Set2",      
                             position = position_dodge(0.8)) +
  
  # Switch to wilcox.test to prevent the zero-variance crash
  stat_compare_means(comparisons = my_schmitz_comparisons, 
                     method = "wilcox.test", 
                     label = "p.signif", 
                     hide.ns = FALSE, # Let's keep 'ns' visible just to be sure
                     label.y = bracket_heights) + 
  
  # Force the ANOVA test to draw at our specific, visible height
  stat_compare_means(label.y = anova_height, method = "kruskal.test", size = 4) +
  
  # Zoom the camera appropriately to include the bars, brackets, and ANOVA text
  coord_cartesian(ylim = c(0, anova_height + 0.1)) +
  
  theme_classic() +
  labs(title = "Schmitz scRNA-seq: Expression Differences Across Lineages",
       x = "Cardiac Lineage",
       y = "Mean Normalized Expression (± SE)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "none", 
        strip.text = element_text(face = "bold", size = 14, color = "white"),
        strip.background = element_rect(fill = "black"))

print(p_schmitz_final)
##################################################################
#이게 최종 그레프
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)
library(rstatix) # The external math engine

message("Cleaning and ordering data...")

# 1. Extract and perfectly order the data
sc_data_lineage <- FetchData(schmitz_sc, vars = c("EZH1", "EZH2", "Lineage"), layer = "data")
sc_data_lineage$Lineage <- gsub(" \\(.*\\)", "", sc_data_lineage$Lineage)
sc_data_lineage$Lineage <- factor(sc_data_lineage$Lineage, 
                                  levels = c("Atria", "AVC", "OFT", "RV", "LV"))

sc_lineage_long <- sc_data_lineage %>%
  pivot_longer(cols = c("EZH1", "EZH2"), names_to = "Gene", values_to = "Expression") %>%
  filter(!is.na(Lineage) & Lineage != "Unknown")

message("Calculating exact statistics and bracket heights...")

# --- THE FIX: CALCULATE MATH OUTSIDE THE PLOT ---
# 2. Pairwise tests for the brackets
stat.test <- sc_lineage_long %>%
  group_by(Gene) %>%
  wilcox_test(Expression ~ Lineage) %>%
  # Filter strictly for the comparisons you want to highlight
  filter(
    (group1 == "Atria" & group2 == "LV") |
      (group1 == "Atria" & group2 == "RV") |
      (group1 == "Atria" & group2 == "AVC") |
      (group1 == "RV" & group2 == "LV")
  ) %>%
  # Automatically build brackets based on the Mean + SE error bars
  add_y_position(fun = "mean_se", step.increase = 0.15)

# 3. Overall test (ANOVA equivalent) for the text at the top
kruskal.test <- sc_lineage_long %>%
  group_by(Gene) %>%
  kruskal_test(Expression ~ Lineage) %>%
  # Tell the text to hover safely above the highest bracket
  mutate(y.position = max(stat.test$y.position) + 0.1)

message("Rendering the guaranteed graph...")

# --- DRAW THE GRAPH ---
p_schmitz_final <- ggbarplot(sc_lineage_long, x = "Lineage", y = "Expression", 
                             add = "mean_se", 
                             fill = "Lineage",      
                             facet.by = "Gene",     
                             palette = "Set2",      
                             position = position_dodge(0.8)) +
  
  # Manually feed our externally calculated brackets
  stat_pvalue_manual(stat.test, label = "p.adj.signif", hide.ns = FALSE, tip.length = 0.02) +
  
  # Manually feed our externally calculated overall p-value text (x = 3 centers it over OFT)
  geom_text(data = kruskal.test, aes(x = 3, y = y.position, 
                                     label = paste0("Overall p = ", signif(p, 3))), 
            inherit.aes = FALSE, size = 4, fontface = "italic") +
  
  # Frame the camera perfectly
  coord_cartesian(ylim = c(0, max(kruskal.test$y.position) + 0.1)) +
  
  theme_classic() +
  labs(title = "Schmitz scRNA-seq: Expression Differences Across Lineages",
       x = "Cardiac Lineage",
       y = "Mean Normalized Expression (± SE)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "none", 
        strip.text = element_text(face = "bold", size = 14, color = "white"),
        strip.background = element_rect(fill = "black"))

print(p_schmitz_final)

##################################################################

library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

message("Drawing the clean Schmitz scRNA-seq figure...")

# (Assuming sc_lineage_long is still correctly loaded and ordered from the previous step)

p_schmitz_clean <- ggbarplot(sc_lineage_long, x = "Lineage", y = "Expression", 
                             add = "mean_se", 
                             fill = "Lineage",      
                             facet.by = "Gene",     
                             palette = "Set2",      
                             position = position_dodge(0.8)) +
  
  theme_classic() +
  labs(title = "Schmitz scRNA-seq: Expression Differences Across Lineages",
       x = "Cardiac Lineage",
       y = "Mean Normalized Expression (± SE)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "none", 
        strip.text = element_text(face = "bold", size = 14, color = "white"),
        strip.background = element_rect(fill = "black"))

print(p_schmitz_clean)

##################################################################
library(rstatix)
library(readr)

message("Calculating all pairwise lineage statistics...")

# Run the comprehensive math engine
stat_table_schmitz <- sc_lineage_long %>%
  group_by(Gene) %>%
  wilcox_test(Expression ~ Lineage, p.adjust.method = "fdr") %>%
  
  # Select the most important columns for the publication
  select(Gene, group1, group2, p, p.adj, p.adj.signif) %>%
  
  # Sort so the most significant differences appear at the top
  arrange(Gene, p.adj)

# Print a preview to the console
message("\nPreview of the Schmitz Lineage Comparisons:")
print(head(stat_table_schmitz, 10))

# Export to a CSV file
write.csv(stat_table_schmitz, "Table_S2_Schmitz_Lineage_Comparisons.csv", row.names = FALSE)

message("SUCCESS: 'Table_S2_Schmitz_Lineage_Comparisons.csv' has been saved!")
