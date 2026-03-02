library(Seurat)
library(ggplot2)
library(dplyr)

# --- STEP 1: RENAME STAGES TO DAYS ---
# Convert H1-H5 into your beautiful Day labels
plot_data <- plot_data %>%
  mutate(Day = case_when(
    Stage == "H1" ~ "Day 0",
    Stage == "H2" ~ "Day 2",
    Stage == "H3" ~ "Day 5",
    Stage == "H4" ~ "Day 15",
    Stage == "H5" ~ "Day 30",
    TRUE ~ "Unknown"
  ))

# Lock in the chronological order so the X-axis plots correctly
plot_data$Day <- factor(plot_data$Day, levels = c("Day 0", "Day 2", "Day 5", "Day 15", "Day 30"))

# --- STEP 2: DRAW THE WATERFALL PLOT ---
message("Drawing the Machine Learning Waterfall Plot...")

ggplot(plot_data, aes(x = Day, y = cell_growth_rate)) +
  # Draw a subtle violin shape in the background to show where the majority of cells sit
  geom_violin(fill = "gray95", color = "darkgray", alpha = 0.5, scale = "width") +
  # Overlay the actual cells, colored by EZH1 (high expression = bright blue)
  # We use jitter to spread them out slightly so you can see the density
  geom_jitter(aes(color = EZH1), width = 0.25, alpha = 0.7, size = 1.5) +
  theme_classic() +
  # Custom color scale: zeroes are light grey, positive expression is blue
  scale_color_gradient(low = "lightgrey", high = "blue") +
  labs(title = "Machine Learning Validation: Cellular Growth vs. EZH1",
       subtitle = "Optimal Transport confirms growth arrest coincides with EZH1 activation",
       x = "Differentiation Timeline",
       y = "Predicted Growth Rate (Optimal Transport)",
       color = "EZH1\nExpression") +
  theme(plot.title = element_text(face = "bold", size = 14),
        axis.title = element_text(face = "bold", size = 12),
        axis.text.x = element_text(size = 11, face = "bold"))
