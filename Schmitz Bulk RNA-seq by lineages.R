library(ggpubr)

message("Drawing Lineage Comparison Bar Plot...")

# 1. Define the specific biological comparisons you want to highlight
# (You can easily add or remove pairs from this list!)
my_comparisons <- list( 
  c("LV", "RV"),
  c("Atria", "AVC"),
  c("Atria", "OFT"),
  c("AVC", "OFT"),
  c("AVC", "RV"),
  c("AVC", "LV"),
  c("OFT", "RV"),
  c("OFT", "LV")
)

# 2. Draw the faceted bar plot
ggbarplot(bulk_lineage_data, x = "Lineage", y = "RPM", 
          add = "mean_se", 
          fill = "Lineage", # Color the bars by lineage now
          facet.by = "Gene", # This splits EZH1 and EZH2 into two side-by-side graphs
          palette = "Set2",  # A clean, distinct color palette for the different chambers
          position = position_dodge(0.8)) +
  
  # 3. Add the targeted significance brackets
  stat_compare_means(comparisons = my_comparisons, 
                     method = "t.test", 
                     label = "p.signif", 
                     hide.ns = TRUE) + # Hides the bracket if it's not significant
  
  # 4. (Optional) Add the overall ANOVA p-value for the whole panel
  stat_compare_means(label.y.npc = "top", method = "anova", size = 4) +
  
  theme_classic() +
  labs(title = "Schmitz Bulk RNA-seq: Expression Differences Across Lineages (Day 9.5)",
       x = "Cardiac Lineage",
       y = "Mean Expression (RPM)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "none", # Hide legend since the X-axis already has the names
        strip.text = element_text(face = "bold", size = 14, color = "white"),
        strip.background = element_rect(fill = "black"))
