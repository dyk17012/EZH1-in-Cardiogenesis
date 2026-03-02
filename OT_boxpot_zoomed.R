library(ggplot2)

message("Drawing the Zoomed Boxplot...")

ggplot(plot_data, aes(x = EZH1_Status, y = cell_growth_rate, fill = EZH1_Status)) +
  # Draw the boxplot (outliers hidden to keep the visual clean)
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.5, color = "black", linewidth = 1) +
  theme_classic() +
  scale_fill_manual(values = c("EZH1 Negative (-)" = "darkgray", "EZH1 Positive (+)" = "#2c7bb6")) +
  
  # --- THE MAGIC FIX: ZOOMING IN ---
  # This zooms the Y-axis to focus only on where the boxes actually sit
  # Adjust these numbers (e.g., 0.6, 1.4) if you want it zoomed in even more!
  coord_cartesian(ylim = c(0.6, 1.5)) + 
  
  labs(title = "Machine Learning Validation: EZH1 Restricts Proliferation",
       subtitle = paste0("Optimal Transport Growth Rate by EZH1 Status (p = ", signif(pval_growth, 3), ")"),
       x = "Cellular EZH1 Status",
       y = "Predicted Growth Rate (Optimal Transport)") +
  theme(plot.title = element_text(face = "bold", size = 14),
        axis.title = element_text(face = "bold", size = 12),
        axis.text.x = element_text(size = 12, face = "bold"),
        legend.position = "none")
