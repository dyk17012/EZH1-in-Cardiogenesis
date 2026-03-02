library(Seurat)
library(ggplot2)
library(dplyr)

# --- STEP 1: LOAD THE MACHINE LEARNING RESULTS ---
message("Loading Optimal Transport results...")
wot_results <- read.csv("WOT_results_for_R.csv")

# We only extract the Cell_ID and the new Growth Rate
# (We completely ignore the empty EZH columns from Python)
growth_data <- wot_results[, c("Cell_ID", "cell_growth_rate")]

# R requires the row names to match the Seurat barcodes perfectly
rownames(growth_data) <- growth_data$Cell_ID

# --- STEP 2: MERGE BACK INTO SEURAT ---
message("Merging ML Growth Rates with In Vitro data...")
# Safely add the column to your existing object
invitro_obj <- AddMetaData(invitro_obj, metadata = growth_data["cell_growth_rate"])

# --- STEP 3: PREPARE DATA FOR PLOTTING ---
# Fetch the real EZH1 data directly from Seurat, plus our new ML metric
# Assuming your cell stages are still in 'Idents'
plot_data <- FetchData(invitro_obj, vars = c("EZH1", "EZH2", "cell_growth_rate"))
plot_data$Stage <- Idents(invitro_obj)

# Remove any cells that didn't get a growth rate (just in case)
plot_data <- plot_data %>% filter(!is.na(cell_growth_rate))

# --- STEP 4: DRAW THE GUARDIAN HYPOTHESIS PLOT ---
message("Drawing final validation figure...")

# Plot: EZH1 vs Machine Learning Growth Rate
ggplot(plot_data, aes(x = EZH1, y = cell_growth_rate)) +
  # Color the dots by their Developmental Stage (H1-H5)
  geom_point(aes(color = Stage), alpha = 0.5, size = 1.5) +
  # Draw a trend line to prove the negative correlation
  geom_smooth(method = "lm", color = "black", linewidth = 1.2) +
  theme_classic() +
  labs(title = "Machine Learning Validation: EZH1 as the 'Guardian'",
       subtitle = "Optimal Transport predicted growth rate vs. EZH1 Expression",
       x = "EZH1 Expression Level",
       y = "Optimal Transport Growth Rate",
       color = "Differentiation\nStage") +
  theme(plot.title = element_text(face = "bold", size = 14),
        axis.title = element_text(face = "bold"))



library(ggplot2)

message("Drawing the Zoomed Scatter Plot...")

ggplot(plot_data, aes(x = EZH1, y = cell_growth_rate)) +
  # Color the dots by their Developmental Day (0-30)
  geom_point(aes(color = Day), alpha = 0.6, size = 1.5) +
  # Draw the linear trend line
  geom_smooth(method = "lm", color = "black", linewidth = 1.5) +
  theme_classic() +
  
  # --- THE MICROSCOPE ZOOM ---
  # We restrict the Y-axis to the "meat" of the data (0.5 to 1.8).
  # The math for the black line still includes the outliers, but the camera ignores them.
  coord_cartesian(ylim = c(0.6, 1.2)) + 
  
  labs(title = "Machine Learning Validation: EZH1 as the 'Guardian'",
       subtitle = "Optimal Transport predicted growth rate vs. EZH1 Expression",
       x = "EZH1 Expression Level",
       y = "Predicted Growth Rate (Optimal Transport)",
       color = "Differentiation\nTimeline") +
  theme(plot.title = element_text(face = "bold", size = 14),
        axis.title = element_text(face = "bold", size = 12),
        legend.text = element_text(size = 11))

#################################################################
library(ggplot2)

message("Calculating Linear Regression Statistics...")
# Run the formal linear model: Growth Rate predicted by EZH1
lm_model <- lm(cell_growth_rate ~ EZH1, data = plot_data)
model_summary <- summary(lm_model)

# Extract the specific numbers
r_squared <- model_summary$r.squared
# Get the p-value specifically for the EZH1 slope
p_value <- model_summary$coefficients[2,4] 

# Print them to the console so you can see them
message(paste("R-squared:", signif(r_squared, 3)))
message(paste("P-value for the downward slope:", signif(p_value, 3)))

# --- DRAW THE FINAL, PUBLICATION-READY PLOT ---
message("Drawing Plot with Statistics...")

# Create a clean subtitle that includes your hard math
stats_subtitle <- paste0("Linear Fit: R² = ", signif(r_squared, 3), 
                         " | p-value = ", signif(p_value, 3))

ggplot(plot_data, aes(x = EZH1, y = cell_growth_rate)) +
  geom_point(aes(color = Day), alpha = 0.6, size = 1.5) +
  geom_smooth(method = "lm", color = "black", linewidth = 1.5) +
  theme_classic() +
  coord_cartesian(ylim = c(0.6, 1.3)) + 
  labs(title = "Machine Learning Validation: EZH1 as the 'Guardian'",
       subtitle = stats_subtitle, # Automatically adds your math here!
       x = "EZH1 Expression Level",
       y = "Predicted Growth Rate (Optimal Transport)",
       color = "Differentiation\nTimeline") +
  theme(plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(face = "italic", size = 12, color = "darkred"),
        axis.title = element_text(face = "bold", size = 12),
        legend.text = element_text(size = 11))
