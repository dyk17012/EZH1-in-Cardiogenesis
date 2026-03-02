library(dplyr)
library(ggplot2)
library(tidyr)

# Assuming you still have 'geo_counts' loaded from the featurecounts.count.gene.tsv.gz file
target_genes <- geo_counts[c("ENSG00000108799", "ENSG00000104856"), , drop = FALSE]
library_sizes <- colSums(geo_counts, na.rm = TRUE)
target_rpm <- sweep(target_genes, 2, library_sizes, FUN = "/") * 1e6

target_long <- as.data.frame(t(target_rpm)) %>% rownames_to_column("Raw_Col")
target_long$GEO_ID <- as.numeric(gsub("^X|\\..*$", "", target_long$Raw_Col))

# A specific dictionary for Day 7.5 and Day 9.5 Lineages based on your GEO list
assign_lineage <- function(id) {
  # Day 7.5
  if(id %in% 176138:176140) return("Atria (Day 7.5)")
  if(id %in% c(176325, 176326, 176143)) return("AVC (Day 7.5)")
  if(id %in% 176144:176146) return("OFT (Day 7.5)")
  if(id %in% 176147:176149) return("RV (Day 7.5)")
  if(id %in% 176150:176152) return("LV (Day 7.5)")
  # Day 9.5
  if(id %in% c(176153, 176327, 176155)) return("Atria (Day 9.5)")
  if(id %in% 176156:176158) return("AVC (Day 9.5)")
  if(id %in% c(176328, 176160, 176161)) return("OFT (Day 9.5)")
  if(id %in% 176162:176164) return("RV (Day 9.5)")
  if(id %in% 176165:176167) return("LV (Day 9.5)")
  return(NA)
}

target_long$Lineage_Day <- sapply(target_long$GEO_ID, assign_lineage)
clean_bulk <- target_long %>% filter(!is.na(Lineage_Day)) %>%
  pivot_longer(cols = starts_with("ENSG"), names_to = "Gene", values_to = "RPM") %>%
  mutate(Gene = ifelse(Gene == "ENSG00000108799", "EZH1", "EZH2"))

# Plot Bulk RNA-seq by Lineage
ggplot(clean_bulk, aes(x = Lineage_Day, y = RPM, fill = Gene)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_point(position = position_dodge(width = 0.75), alpha = 0.6) +
  theme_classic() +
  scale_fill_manual(values = c("EZH1" = "#2c7bb6", "EZH2" = "#d7191c")) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold")) +
  labs(title = "Schmitz Bulk RNA-seq: EZH1/2 by Chamber & Day", y = "Expression (RPM)", x = "")

#################################################################################

# Assuming clean_bulk has a 'Lineage_Day' or 'Lineage' column
# Let's filter for just Day 9.5 lineages for a clean comparison
bulk_lineage_data <- clean_bulk %>% 
  filter(grepl("Day 9.5", Lineage_Day)) %>%
  mutate(Lineage = gsub(" \\(Day 9.5\\)", "", Lineage_Day))

ggbarplot(bulk_lineage_data, x = "Lineage", y = "RPM", 
          add = "mean_se", # Adds the mean bar and standard error
          fill = "Gene", palette = c("#2c7bb6", "#d7191c"),
          position = position_dodge(0.8)) +
  
  # Automatically calculates and draws the asterisks
  stat_compare_means(aes(group = Gene), label = "p.signif", method = "t.test", hide.ns = TRUE) +
  
  labs(title = "Bulk RNA-seq: EZH1 vs EZH2 by Lineage (Day 9.5)",
       x = "Cardiac Lineage",
       y = "Mean Expression (RPM)") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "top",
        legend.title = element_blank())
