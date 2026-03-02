library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

message("Extracting Friedman scRNA-seq Data...")

# 1. Safely extract the data
# (Replace "celltype" if your metadata column is named something else, like "seurat_clusters")
invitro_data <- FetchData(invitro_obj, vars = c("EZH1", "EZH2", "celltype"), layer = "data")

invitro_long <- invitro_data %>%
  pivot_longer(cols = c("EZH1", "EZH2"), names_to = "Gene", values_to = "Expression")

# 2. Define the exact biological comparisons you want to test
# UPDATE THESE EXACT NAMES to match what is inside your celltype column!
my_friedman_comparisons <- list(
  c("iPSC", "i-CP"), 
  c("iPSC", "iPSC-like"),
  c("iPSC", "i-Mes"),
  c("iPSC", "i-CP-like"),
  c("iPSC", "i-FB-like2"),
  c("iPSC", "i-Ecto"),
  c("iPSC", "i-FB-like3"),
  c("iPSC", "i-FB-like1"),
  c("iPSC", "i-CM"),
  c("iPSC", "i-CF"),
  c("iPSC", "i-EPC")
)

message("Calculating Dynamic Bracket Heights...")

# 3. Mathematically find the tallest bar so we know where to place the brackets
max_mean <- invitro_long %>%
  group_by(celltype, Gene) %>%
  summarise(Mean_Exp = mean(Expression, na.rm = TRUE), .groups = "drop") %>%
  pull(Mean_Exp) %>%
  max(na.rm = TRUE)

# Create a sequence of heights for the brackets starting just above the tallest bar
bracket_start <- max_mean + 0.05
bracket_heights <- seq(from = bracket_start, by = 0.08, length.out = length(my_friedman_comparisons))

message("Drawing the Zoomed Lineage Plot...")

# 4. Draw the finalized, publication-ready graph
ggbarplot(invitro_long, x = "celltype", y = "Expression", 
          add = "mean_se", 
          fill = "celltype", 
          facet.by = "Gene", 
          palette = "Set2", 
          position = position_dodge(0.8)) +
  
  # label.y forces the brackets to come down out of the stratosphere
  stat_compare_means(comparisons = my_friedman_comparisons, 
                     method = "t.test", 
                     label = "p.signif", 
                     hide.ns = TRUE,
                     label.y = bracket_heights) + 
  
  # Adds the overall ANOVA score at the very top of the zoomed window
  stat_compare_means(label.y.npc = "top", method = "anova", size = 4) +
  
  # The Microscope Zoom: We cut off the extreme single-cell outliers to remove the white space
  # (The highest bracket + a tiny bit of breathing room)
  coord_cartesian(ylim = c(0, max(bracket_heights) + 0.1)) +
  
  theme_classic() +
  labs(title = "Friedman scRNA-seq: Expression Differences Across Cell Identities",
       x = "Cell Lineage / Identity",
       y = "Mean Normalized Expression") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "none", 
        strip.text = element_text(face = "bold", size = 14, color = "white"),
        strip.background = element_rect(fill = "black"))

##################################################################################
library(Seurat)
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)
library(rstatix)

message("Extracting and formatting data...")

# 1. Extract data (Ensure your metadata column is named 'celltype')
invitro_data <- FetchData(invitro_obj, vars = c("EZH1", "EZH2", "celltype"), layer = "data")

invitro_long <- invitro_data %>%
  pivot_longer(cols = c("EZH1", "EZH2"), names_to = "Gene", values_to = "Expression")

# --- THE STATISTICAL ENGINE ---
message("Calculating all 105 pairwise comparisons automatically...")

# 2. Run independent t-tests for EZH1 and EZH2, adjusting for multiple comparisons (FDR)
stat.test <- invitro_long %>%
  group_by(Gene) %>%
  pairwise_t_test(Expression ~ celltype, p.adjust.method = "fdr") %>%
  # Remove anything that isn't statistically significant
  filter(p.adj.signif != "ns") 

# 3. VISUAL CLARITY FILTER (Highly Recommended)
# This filters the brackets to ONLY show comparisons against the mature cardiomyocytes (i-CM)
# If you want to see ALL brackets (it will be messy!), just put a # in front of this line:
stat.test <- stat.test %>% filter(group1 == "i-CM" | group2 == "i-CM")

# 4. Automatically calculate bracket heights to avoid the massive white space
stat.test <- stat.test %>%
  add_y_position(fun = "max", step.increase = 0.12) # step.increase controls the gap between brackets

# --- DRAWING THE GRAPH ---
message("Rendering the dynamic plot...")

ggbarplot(invitro_long, x = "celltype", y = "Expression", 
          add = "mean_se", 
          fill = "celltype", 
          facet.by = "Gene", 
          # Using a larger palette to accommodate 15 cell types
          palette = "rainbow", 
          position = position_dodge(0.8)) +
  
  # Feed the automated statistics directly into the plot
  stat_pvalue_manual(stat.test, label = "p.adj.signif", hide.ns = TRUE, tip.length = 0.01) +
  
  # Zoom the camera tightly around the bars and the dynamically generated brackets
  coord_cartesian(ylim = c(0, max(stat.test$y.position) + 0.1)) +
  
  theme_classic() +
  labs(title = "Friedman scRNA-seq: EZH1/2 Dynamics Across Development",
       subtitle = "Significant differences compared to mature cardiomyocytes (i-CM)",
       x = "Assigned Cell Identity",
       y = "Mean Normalized Expression") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "none", 
        strip.text = element_text(face = "bold", size = 14, color = "white"),
        strip.background = element_rect(fill = "black"))
#######################################################################
library(ggplot2)
library(dplyr)
library(tidyr)
library(ggpubr)

message("Drawing the clean main figure...")

# Assuming invitro_long is still in your environment from the previous steps
# We use fill = "Gene" to keep the strict Blue/Red consistency across all your slides
p_clean <- ggbarplot(invitro_long, x = "celltype", y = "Expression", 
                     add = "mean_se", 
                     fill = "Gene", 
                     palette = c("#2c7bb6", "#d7191c"), # Blue for EZH1, Red for EZH2
                     facet.by = "Gene", 
                     position = position_dodge(0.8)) +
  
  theme_classic() +
  labs(title = "Friedman scRNA-seq: EZH1 and EZH2 Expression Across Cell Identities",
       x = "Assigned Cell Identity",
       y = "Mean Normalized Expression") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "none", # Hide legend since the panels are labeled
        strip.text = element_text(face = "bold", size = 14, color = "white"),
        strip.background = element_rect(fill = "black"))

print(p_clean)
########################################################
library(rstatix)
library(readr)

message("Calculating pairwise statistics and generating Supplementary Table...")

# Run the math: T-tests with False Discovery Rate (FDR) correction
stat_table <- invitro_long %>%
  group_by(Gene) %>%
  pairwise_t_test(Expression ~ celltype, p.adjust.method = "fdr") %>%
  
  # Remove the "ns" (Not Significant) rows to keep the table clean
  filter(p.adj.signif != "ns") %>%
  
  # Select only the columns your reviewers actually care about
  select(Gene, group1, group2, p.adj, p.adj.signif) %>%
  
  # Sort the table so the most highly significant differences are at the top
  arrange(Gene, p.adj)

# Print the top 10 results to your R console so you can see it worked
message("\nTop 10 Most Significant Differences:")
print(head(stat_table, 10))

# Export the full table as a CSV file for your research paper
write.csv(stat_table, "Table_S1_Significant_celltype_Comparisons.csv", row.names = FALSE)

message("SUCCESS: 'Table_S1_Significant_celltype_Comparisons.csv' has been saved to your working directory!")
