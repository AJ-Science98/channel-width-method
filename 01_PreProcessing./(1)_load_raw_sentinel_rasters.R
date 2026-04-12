
# Load the required package
library(terra)
tempdir <- function() { "D:/Office/Uni_stuff/My_attempt/Temp_dir" }

# Define the root directory where the extracted Sentinel-2 data is stored
root_dir <- "E:/Sundarbans_2023/MAPs/2016-2023/Extracted"

# List all product folders in the Extracted directory
product_folders <- list.dirs(root_dir, recursive = FALSE)

# Initialize empty lists for each resolution
rasters_10m <- list()
rasters_20m <- list()
rasters_60m <- list()

# Function to extract date from raster filenames
extract_date_from_filename <- function(filename) {
  date_match <- regmatches(filename, regexpr("_\\d{8}T\\d{6}", filename))
  if (length(date_match) > 0) {
    date_str <- substr(date_match, 2, 9)  # Extract YYYYMMDD
    return(as.Date(date_str, format = "%Y%m%d"))
  } else {
    return(NA)
  }
}

# Iterate through each product folder to access the nested structure
for (product in product_folders) {
  granule_path <- file.path(product, "GRANULE")
  
  if (dir.exists(granule_path)) {
    granule_folders <- list.dirs(granule_path, recursive = FALSE)
    
    # Select the only folder inside GRANULE
    if (length(granule_folders) == 1) {
      granule_subfolder <- granule_folders[1]
      img_data_path <- file.path(granule_subfolder, "IMG_DATA")
      
      if (dir.exists(img_data_path)) {
        # Process rasters for each resolution (R10m, R20m, R60m)
        for (res in c("R10m", "R20m", "R60m")) {
          res_path <- file.path(img_data_path, res)
          
          if (dir.exists(res_path)) {
            raster_files <- list.files(res_path, pattern = "\\.jp2$", full.names = TRUE)
            
            if (length(raster_files) > 0) {
              # Extract acquisition date from the first raster filename
              acquisition_date <- extract_date_from_filename(basename(raster_files[1]))
              
              # Load all bands as a multi-layer raster
              raster_stack <- rast(raster_files)
              
              # Ensure the number of names matches the number of layers
              if (nlyr(raster_stack) == length(raster_files)) {
                names(raster_stack) <- gsub(".jp2", "", basename(raster_files))  # Name layers by file names
              }
              
              # Store in the respective resolution list
              if (res == "R10m") {
                rasters_10m[[as.character(acquisition_date)]] <- raster_stack
              } else if (res == "R20m") {
                rasters_20m[[as.character(acquisition_date)]] <- raster_stack
              } else if (res == "R60m") {
                rasters_60m[[as.character(acquisition_date)]] <- raster_stack
              }
            }
          }
        }
      }
    } else {
      cat("More than one folder found inside GRANULE for:", product, "\n")
    }
  }
}

# Print summary of loaded rasters
cat("Loaded", length(rasters_10m), "10m-resolution rasters\n")
cat("Loaded", length(rasters_20m), "20m-resolution rasters\n")
cat("Loaded", length(rasters_60m), "60m-resolution rasters\n")

# Example: Access a raster from a specific date
# plot(rasters_10m[["2016-12-23"]])

# Function to extract band names from raster sources
extract_band_name <- function(filepath) {
  # Extract the band name from the filename (e.g., AOT, B01, B02)
  band_match <- regmatches(filepath, regexpr("_[A-Z0-9]{3,4}_\\d{2}m", filepath))
  if (length(band_match) > 0) {
    return(gsub("_\\d{2}m", "", substr(band_match, 2, nchar(band_match))))  # Remove resolution suffix
  } else {
    return(NA)
  }
}

# Function to rename layers and organize by acquisition date
rename_and_organize_rasters <- function(raster_list) {
  organized_rasters <- list()
  
  for (i in seq_along(raster_list)) {
    acquisition_date <- names(raster_list)[i]  # Use the date as the key
    raster <- raster_list[[i]]
    
    # Get the sources (file paths) of each layer
    source_files <- sources(raster)
    
    # Extract band names from file paths
    band_names <- sapply(source_files, extract_band_name)
    
    # Filter out NA band names (invalid layers)
    valid_indices <- !is.na(band_names)
    raster <- raster[[valid_indices]]  # Keep only valid layers
    band_names <- band_names[valid_indices]  # Keep only valid names
    
    # Check if the number of band names matches the number of layers
    if (length(band_names) != nlyr(raster)) {
      cat("Mismatch for acquisition date:", acquisition_date, "\n")
      cat("  Number of raster layers:", nlyr(raster), "\n")
      cat("  Number of extracted band names:", length(band_names), "\n")
      cat("  Band names extracted:", band_names, "\n")
    } else {
      # Assign band names to the raster layers
      names(raster) <- band_names
    }
    
    # Store the raster in the organized list with the date as the key
    organized_rasters[[acquisition_date]] <- raster
  }
  
  return(organized_rasters)
}

# Apply the renaming and organizing function to each resolution list
R10m <- rename_and_organize_rasters(rasters_10m)
R20m <- rename_and_organize_rasters(rasters_20m)
R60m <- rename_and_organize_rasters(rasters_60m)

# Example: Accessing bands for a specific acquisition date in 20m resolution
print(names(R10m[["2015-12-19"]]))  # Lists B01, B02, AOT, etc.
