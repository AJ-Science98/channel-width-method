library(terra)
library(sf)
library(tidyverse)

# ================================
# SETUP
# ================================
raster_dir <- "D:/Office/Uni_stuff/Documents/Markdow/Paper_1/Sentinel-2_Acc_Ero/Detecting_Land-use_Change/objects/Indices_classified"
output_dir <- "D:/Office/Uni_stuff/My_attempt/Data/GIS_stuff/Coppernicus_API_Rcode/Channel_width_ code (working)/Channel Widths/Objects/water_mask_closed_WatSoi"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Load new boundary polygon (WGS84)
sundarbans_poly <- st_read("D:/Office/Uni_stuff/My_attempt/Data/GIS_stuff/Coppernicus_API_Rcode/Channel_width_ code (working)/Channel Widths/ChannelBorders_soilWater_NDVI.kml")

# Convert to same CRS as rasters (EPSG:32646)
sundarbans_poly_utm <- st_transform(sundarbans_poly, crs = 32645)

# ================================
# LOAD RASTERS
# ================================
raster_files <- list.files(raster_dir, pattern = "\\.tif$", full.names = TRUE)
raster_list <- list()

for (file_path in raster_files) {
  filename <- basename(file_path)
  date_string <- gsub("classified_|NDVI_|\\.tif", "", filename)
  raster_list[[date_string]] <- rast(file_path)
}

cat("✅ Loaded", length(raster_list), "rasters.\n")

# ================================
# PROCESS LOOP
# ================================
for (i in seq_along(raster_list)) {
  date_str <- names(raster_list)[i]
  ndvi <- raster_list[[i]]
  
  out_path <- file.path(output_dir, paste0("water_mask_closed_", date_str, ".tif"))
  
  if (file.exists(out_path)) {
    cat("⏭️ Skipping", date_str, "- already processed.\n")
    next
  }
  
  cat("\n🔄 Processing:", date_str, "(", i, "of", length(raster_list), ")\n")
  
  # Reproject if needed
  if (!grepl("32645", crs(ndvi))) {
    cat("🗺 Reprojecting to EPSG:32645...\n")
    ndvi <- project(ndvi, "EPSG:32645")
  }
  
  # ================================
  # NEW STEP: CROP TO SUNDERBANS POLYGON
  # ================================
  cat("✂️ Cropping to Sundarbans boundary...\n")
  ndvi_crop <- mask(crop(ndvi, vect(sundarbans_poly_utm)), vect(sundarbans_poly_utm))
  
  # ================================
  # Create combined water + soil mask within boundary
  # ================================
  # Assuming: 0 = NA, 1 = water, 2 = soil, 3 = vegetation
  cat("💧 Creating water+soil mask inside forest...\n")
  water_mask <- (ndvi_crop == 1 | ndvi_crop == 2) * 1
  
  total_water <- global(water_mask, sum, na.rm = TRUE)[1, 1]
  if (is.na(total_water) || total_water == 0) {
    cat("⚠️ Skipping — no valid water/soil pixels in", date_str, "\n")
    next
  }
  
  # Apply focal modal smoothing
  cat("🔄 Applying modal smoothing...\n")
  water_mask_closed<-water_mask
 # water_mask_closed <- focal(water_mask, w = 3, fun = "modal", na.rm = TRUE, na.policy = "omit")
  
  # Save output
  writeRaster(water_mask_closed, out_path, overwrite = TRUE, datatype = "INT1U")
  cat("✅ Saved to:", out_path, "\n")
  
  gc()
}

cat("\n🎉 Done processing all rasters.\n")
