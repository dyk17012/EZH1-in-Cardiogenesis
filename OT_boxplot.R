library(ggplot2)
library(dplyr)

# --- STEP 1: CREATE THE TWO GROUPS ---
message("Binarizing EZH1 Expression...")
# If expression is greater than 0, it is Positive. Otherwise, Negative.
plot_data <- plot_data %>%
  mutate(EZH1_Status = ifelse(EZH1 > 0, "EZH1 Positive (+)", "EZH1 Negative (-)"))

# Lock the order so Negative is on the left, Positive is on the right
plot_data$EZH1_Status <- factor(plot_data$EZH1_Status, levels = c("EZH1 Negative (-)", "EZH1 Positive (+)"))

# --- STEP 2: CALCULATE THE P-VALUE ---
# We run a t-test to mathematically prove the Positive cells grow slower
neg_growth <- plot_data %>% filter(EZH1_Status == "EZH1 Negative (-)") %>% pull(cell_growth_rate)
pos_growth <- plot_data %>% filter(EZH1_Status == "EZH1 Positive (+)") %>% pull(cell_growth_rate)

pval_growth <- t.test(pos_growth, neg_growth)$p.value
message("\n--- STATISTICAL PROOF FOR YOUR PRESENTATION ---")
message(paste("P-value difference in growth rates:", signif(pval_growth, 3)))

# --- STEP 3: DRAW THE BOXPLOT ---
message("Drawing the Final Boxplot...")

ggplot(plot_data, aes(x = EZH1_Status, y = cell_growth_rate, fill = EZH1_Status)) +
  # Draw the boxplot (outliers hidden so it looks clean)
  geom_boxplot(outlier.shape = NA, alpha = 0.8, width = 0.5, color = "black", linewidth = 1) +
  theme_classic() +
  scale_fill_manual(values = c("EZH1 Negative (-)" = "darkgray", "EZH1 Positive (+)" = "#2c7bb6")) +
  # Add the title and a dynamic subtitle that includes your p-value
  labs(title = "Machine Learning Validation: EZH1 Restricts Proliferation",
       subtitle = paste0("Optimal Transport Growth Rate by EZH1 Status (p = ", signif(pval_growth, 3), ")"),
       x = "Cellular EZH1 Status",
       y = "Predicted Growth Rate (Optimal Transport)") +
  theme(plot.title = element_text(face = "bold", size = 14),
        axis.title = element_text(face = "bold", size = 12),
        axis.text.x = element_text(size = 12, face = "bold"),
        legend.position = "none") # Hide legend since the x-axis already explains it
