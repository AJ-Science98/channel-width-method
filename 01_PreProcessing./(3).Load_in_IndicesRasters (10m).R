library(terra)

# Define base directory where indices are stored
indices_dir <- "D:/Office/Uni_stuff/Documents/Markdow/Paper_1/Sentinel-2_Acc_Ero/Detecting_Land-use_Change/objects/Indices_calculated_R10m"

# List of indices to load
index_names <- c("NDVI", "NDWI", "NDBI", "GNDVI", "SAVI", "EVI", "WRI", "BI")

# Initialize an empty list to store all indices
indices_list <- list()

# Function to load rasters for each index
load_index_rasters <- function(index_name, base_dir) {
  index_path <- file.path(base_dir, index_name)
  
  # Get all acquisition date folders
  acquisition_dates <- list.dirs(index_path, recursive = FALSE, full.names = FALSE)
  
  # Initialize list for this index
  index_rasters <- list()
  
  for (date in acquisition_dates) {
    raster_path <- file.path(index_path, date, paste0(index_name, "_", date, ".tif"))
    
    if (file.exists(raster_path)) {
      index_rasters[[date]] <- rast(raster_path)
    } else {
      message(paste("⚠ Warning:", raster_path, "not found. Skipping."))
    }
  }
  
  return(index_rasters)
}

# Load each index separately
for (index_name in index_names) {
  cat("\n📂 Loading", index_name, "...\n")
  indices_list[[index_name]] <- load_index_rasters(index_name, indices_dir)
  cat("✅ Loaded", length(indices_list[[index_name]]), "rasters for", index_name, "\n")
}

# Assign separate lists for each index
NDVI_list <- indices_list[["NDVI"]]
NDWI_list <- indices_list[["NDWI"]]
NDBI_list <- indices_list[["NDBI"]]
GNDVI_list <- indices_list[["GNDVI"]]
SAVI_list <- indices_list[["SAVI"]]
EVI_list <- indices_list[["EVI"]]
WRI_list <- indices_list[["WRI"]]
BI_list <- indices_list[["BI"]]

cat("\n🎉 All indices loaded successfully!\n")
