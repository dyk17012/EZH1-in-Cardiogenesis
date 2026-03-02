library(Seurat)
library(ggplot2)
library(patchwork)

# --- STEP 1: LOAD SCHMITZ scRNA-SEQ DATA ---
message("Loading Schmitz scRNA-seq object (This may take a few minutes)...")
# Make sure you unzipped the .rds.gz file first!
schmitz_sc <- readRDS("GSE239890_seurat_object.rds")

# --- STEP 2: INSPECT METADATA ---
# Since we don't know exactly what Schmitz named their columns, 
# let's look at the first few rows to find the 'Lineage' and 'Day' columns.
head(schmitz_sc@meta.data)

# NOTE: Based on standard GEO uploads, look for columns named something like "orig.ident", "Sample", or "Lineage".
# I will assume the column is called 'orig.ident' which usually holds names like "224105_LV_d7p5_TNI"

# Create clean 'Lineage' and 'Day' columns based on the sample names you provided
schmitz_sc$Lineage <- "Unknown"
schmitz_sc$Lineage[grepl("LV", schmitz_sc$orig.ident)] <- "LV (Left Ventricle)"
schmitz_sc$Lineage[grepl("RV", schmitz_sc$orig.ident)] <- "RV (Right Ventricle)"
schmitz_sc$Lineage[grepl("Atria", schmitz_sc$orig.ident)] <- "Atria"
schmitz_sc$Lineage[grepl("OFT", schmitz_sc$orig.ident)] <- "OFT (Outflow Tract)"
schmitz_sc$Lineage[grepl("AVC", schmitz_sc$orig.ident)] <- "AVC (Atrioventricular Canal)"

schmitz_sc$Day <- "Unknown"
schmitz_sc$Day[grepl("d7p5", schmitz_sc$orig.ident)] <- "Day 7.5"
schmitz_sc$Day[grepl("d9p5", schmitz_sc$orig.ident)] <- "Day 9.5"

library(ggplot2)
library(tidyr)
library(dplyr)

# --- STEP 1: SAFELY EXTRACT THE DATA ---
message("Extracting data manually to bypass Seurat bugs...")

# FetchData directly accepts 'layer' without crashing
sc_data <- FetchData(schmitz_sc, vars = c("EZH1", "EZH2", "Lineage", "Day"), layer = "data")

# Convert the data into 'long' format so ggplot can split it easily
sc_long <- sc_data %>%
  pivot_longer(cols = c("EZH1", "EZH2"), names_to = "Gene", values_to = "Expression")

# --- STEP 2: DRAW THE LINEAGE PLOT ---
message("Drawing Lineage Plot...")
p1 <- ggplot(sc_long, aes(x = Lineage, y = Expression, fill = Lineage)) +
  geom_violin(scale = "width", color = "black", trim = TRUE, alpha = 0.8) +
  # This splits the graph into EZH1 (top) and EZH2 (bottom)
  facet_wrap(~Gene, ncol = 1, scales = "free_y") +
  theme_classic() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
        legend.position = "none",
        strip.text = element_text(face = "bold", size = 12, color = "white"),
        strip.background = element_rect(fill = "black")) +
  labs(title = "Schmitz scRNA-seq: EZH1/2 Across Cardiac Lineages", 
       x = "Cardiac Lineage", 
       y = "Expression Level")

# --- STEP 3: DRAW THE DAY PLOT ---
message("Drawing Day Plot...")
p2 <- ggplot(sc_long, aes(x = Day, y = Expression, fill = Day)) +
  geom_violin(scale = "width", color = "black", trim = TRUE, alpha = 0.8) +
  facet_wrap(~Gene, ncol = 1, scales = "free_y") +
  theme_classic() +
  theme(axis.text.x = element_text(face = "bold", size = 12),
        legend.position = "none",
        strip.text = element_text(face = "bold", size = 12, color = "white"),
        strip.background = element_rect(fill = "black")) +
  labs(title = "Schmitz scRNA-seq: EZH1/2 Across Time", 
       x = "Differentiation Day", 
       y = "Expression Level")

# Show the Lineage plot first
p1

# To see the Day plot, run:
p2

###############################################################
# --- STEP 3: PLOT EZH1/EZH2 BY LINEAGE ---
p1 <- VlnPlot(schmitz_sc, features = c("EZH1", "EZH2"), group.by = "Lineage", pt.size = 0) +
  ggtitle("Schmitz scRNA-seq: EZH1/2 Across Cardiac Lineages")

# --- STEP 4: PLOT EZH1/EZH2 BY DAY ---
p2 <- VlnPlot(schmitz_sc, features = c("EZH1", "EZH2"), group.by = "Day", pt.size = 0) +
  ggtitle("Schmitz scRNA-seq: EZH1/2 Across Time")

# Show both plots side by side
p1 / p2