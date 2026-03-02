library(Seurat)
library(slingshot)
library(RColorBrewer)

# --- STEP 1: EXTRACT THE MAP AND METADATA ---
message("Extracting UMAP coordinates...")
# Get the 2D coordinates of every cell
umap_coords <- Embeddings(invitro_obj, "umap")

# Ensure your cells have the updated Day labels we created earlier
# (If they are still H1-H5 in the main object, this safely converts them for the map)
cell_stages <- Idents(invitro_obj)
cell_days <- case_when(
  cell_stages == "H1" ~ "Day 0",
  cell_stages == "H2" ~ "Day 2",
  cell_stages == "H3" ~ "Day 5",
  cell_stages == "H4" ~ "Day 15",
  cell_stages == "H5" ~ "Day 30",
  TRUE ~ "Unknown"
)
cell_days <- factor(cell_days, levels = c("Day 0", "Day 2", "Day 5", "Day 15", "Day 30"))

# --- STEP 2: RUN THE TRAJECTORY ALGORITHM ---
message("Calculating the developmental trajectory (This takes a moment)...")
# We tell Slingshot to look at the map, group cells by Day, and start the path at Day 0
sling_out <- slingshot(data = umap_coords, clusterLabels = cell_days, start.clus = "Day 0")

# --- STEP 3: DRAW THE MAP ---
message("Rendering the Trajectory Map...")

# Set up a beautiful color palette for the timeline
my_colors <- brewer.pal(5, "Set1") 
cell_colors <- my_colors[as.numeric(cell_days)]

# We use base R plotting here because Slingshot's native curve drawing is incredibly smooth
plot(umap_coords, col = cell_colors, pch = 16, cex = 0.6, 
     main = "In Vitro Developmental Trajectory",
     xlab = "UMAP 1", ylab = "UMAP 2", axes = FALSE)

# Add the Trajectory Lines (The "Roads" of development)
# This draws a thick, dark line showing the exact path the cells take
lines(SlingshotDataSet(sling_out), lwd = 3, col = 'black')

# Add a legend so the audience knows which color is which day
legend("topright", legend = levels(cell_days), 
       col = my_colors, pch = 16, title = "Differentiation\nTimeline",
       bty = "n", cex = 0.9)