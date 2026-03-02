# Safely extract the data from your Seurat object
# IMPORTANT: Replace "celltype" below with the actual name of your cell type/cluster column!
invitro_data <- FetchData(invitro_obj, vars = c("EZH1", "EZH2", "celltype"), layer = "data")

# Convert to long format for plotting
invitro_long <- invitro_data %>%
  pivot_longer(cols = c("EZH1", "EZH2"), names_to = "Gene", values_to = "Expression")

ggbarplot(invitro_long, x = "celltype", y = "Expression", 
          add = "mean_se", 
          fill = "Gene", palette = c("#2c7bb6", "#d7191c"),
          position = position_dodge(0.8)) +
  
  stat_compare_means(aes(group = Gene), label = "p.signif", method = "t.test", hide.ns = TRUE) +
  
  labs(title = "Friedman scRNA-seq: EZH1 vs EZH2 by Cell Identity",
       x = "Cell Type",
       y = "Mean Normalized Expression") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "top",
        legend.title = element_blank())
