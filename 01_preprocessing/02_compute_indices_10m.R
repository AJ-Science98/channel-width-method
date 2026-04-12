library(terra)
library(dplyr)

# Define output directory
output_dir <- "D:/Office/Uni_stuff/Documents/Markdow/Paper_1/Sentinel-2_Acc_Ero/Detecting_Land-use_Change/objects/Indices_calculated_R10m"
# Function to compute spectral indices (only using available 10m bands: B02, B03, B04, B08)
compute_indices_10m <- function(raster, indices) {
  
  # Ensure raster is a valid SpatRaster
  if (!inherits(raster, "SpatRaster")) {
    cat("❌ ERROR: Input is not a SpatRaster! Skipping computation.\n")
    return(NULL)
  }
  
  # Extract necessary bands
  B02 <- raster[["B02"]]
  B03 <- raster[["B03"]]
  B04 <- raster[["B04"]]
  B08 <- raster[["B08"]]
  
  # Ensure bands exist before calculating
  available_bands <- names(raster)
  required_bands <- c("B02", "B03", "B04", "B08")
  missing_bands <- setdiff(required_bands, available_bands)
  
  if (length(missing_bands) > 0) {
    cat("⚠️ WARNING: Missing bands:", paste(missing_bands, collapse = ", "), "Skipping computation.\n")
    return(NULL)
  }
  
  # Initialize an empty list to store indices
  index_rasters <- list()
  
  # Compute indices only if the necessary bands are available
  if ("NDVI" %in% indices) index_rasters[["NDVI"]] <- (B08 - B04) / (B08 + B04)
  if ("NDWI" %in% indices) index_rasters[["NDWI"]] <- (B03 - B08) / (B03 + B08)
  if ("GNDVI" %in% indices) index_rasters[["GNDVI"]] <- (B08 - B03) / (B08 + B03)
  if ("SAVI" %in% indices) index_rasters[["SAVI"]] <- ((B08 - B04) * 1.5) / (B08 + B04 + 0.5)
  if ("EVI" %in% indices) index_rasters[["EVI"]] <- 2.5 * (B08 - B04) / (B08 + 6 * B04 - 7.5 * B02 + 1)
  if ("WRI" %in% indices) index_rasters[["WRI"]] <- (B03 + B04) / (B08 + B02)
  if ("BI" %in% indices) index_rasters[["BI"]] <- sqrt((B08^2 - B04^2))
  
  return(index_rasters)
}

# Function to safely delete temporary files without affecting scaled_R10m
clean_temp_files <- function(protected_files) {
  temp_files <- terra::tmpFiles()  # Get all temp files
  
  if (length(temp_files) > 0) {
    cat("🧹 Deleting temporary files used for index calculations...\n")
    
    for (file in temp_files) {
      # Only delete if it's NOT in the list of protected files
      if (file.exists(file) && !(file %in% protected_files)) {
        unlink(file, recursive = TRUE, force = TRUE)
      }
    }
  }
  
  gc()  # Free up memory
}

# Process each acquisition date
process_rasters_10m <- function(raster_list, output_dir, protected_files) {
  total_dates <- length(names(raster_list))
  counter <- 0  # Progress tracker
  
  for (date in names(raster_list)) {
    counter <- counter + 1
    raster <- raster_list[[date]]
    
    # Print progress message
    cat("\n🔄 Processing acquisition date", counter, "of", total_dates, "-", date, "...\n")
    
    # Ensure raster is valid before proceeding
    if (!inherits(raster, "SpatRaster")) {
      cat("❌ ERROR: Raster for", date, "is not a SpatRaster. Skipping.\n")
      next
    }
    
    # Define the indices to compute
    all_indices <- c("NDVI", "NDWI", "GNDVI", "SAVI", "EVI", "WRI", "BI")
    missing_indices <- c()
    
    # Check which indices are already computed
    for (index_name in all_indices) {
      index_folder <- file.path(output_dir, index_name, date)
      index_file <- file.path(index_folder, paste0(index_name, "_", date, ".tif"))
      
      if (!file.exists(index_file)) {
        missing_indices <- c(missing_indices, index_name)
      }
    }
    
    # If no indices are missing, skip this date
    if (length(missing_indices) == 0) {
      cat("✅ Skipping", date, "- all indices already processed.\n")
      next
    } else {
      cat("🔄 Processing", date, "- Missing indices:", paste(missing_indices, collapse = ", "), "\n")
    }
    
    # Compute only missing indices
    index_rasters <- compute_indices_10m(raster, missing_indices)
    
    if (is.null(index_rasters)) {
      cat("❌ ERROR: Index calculation failed for", date, ". Skipping.\n")
      next
    }
    
    for (index_name in names(index_rasters)) {
      index_raster <- index_rasters[[index_name]]
      
      # Ensure raster is valid before writing
      if (!inherits(index_raster, "SpatRaster")) {
        cat("❌ ERROR: Invalid raster object for", index_name, "on", date, ". Skipping.\n")
        next
      }
      
      # Define index folder
      index_folder <- file.path(output_dir, index_name, date)
      if (!dir.exists(index_folder)) dir.create(index_folder, recursive = TRUE)
      
      # Define file path
      index_file <- file.path(index_folder, paste0(index_name, "_", date, ".tif"))
      
      # Print saving message
      cat("📁 Saving", index_name, "for", date, "...\n")
      
      # Write raster safely
      tryCatch({
        writeRaster(index_raster, index_file, overwrite = TRUE)
        cat("✅ Successfully saved:", index_file, "\n")
      }, error = function(e) {
        cat("❌ ERROR writing", index_name, "for", date, ":", conditionMessage(e), "\n")
      })
      
      # Cleanup the temporary raster
      rm(index_raster)  # Remove from memory
      gc()
    }
    
    # Clean temp files **after every loop to prevent memory issues**
    clean_temp_files(protected_files)
  }
}

# 🚨 **Identify & Protect `scaled_R10m` Temporary Files**
scaled_temp_files <- unique(unlist(lapply(scaled_R10m, terra::sources)))  
scaled_temp_files <- scaled_temp_files[file.exists(scaled_temp_files)]  # Only keep existing files

# Run the processing function
process_rasters_10m(scaled_R10m, output_dir, scaled_temp_files)

cat("\n🎉 All missing indices calculated and saved successfully! 🎉\n")
