# -------------------- Nearest transitions to peaks FUNCION
find_transition_thresholds <- function(ndvi_values, adjust = 1, plot = TRUE) {
  library(pracma)
  
  # Remove NA values
  ndvi_values <- na.omit(ndvi_values)
  
  # Estimate NDVI density
  ndvi_density <- density(ndvi_values, adjust = adjust)
  
  # First derivative (slope)
  ndvi_density_diff <- diff(ndvi_density$y) / diff(ndvi_density$x)
  ndvi_density_diff_x <- ndvi_density$x[-length(ndvi_density$x)]  # align x-values
  
  # Find the two highest peaks
  peaks <- findpeaks(ndvi_density$y, sortstr = TRUE, minpeakdistance = 5)
  peak_indices <- order(ndvi_density$y[peaks], decreasing = TRUE)[1:2]
  highest_two_peaks_x <- sort(ndvi_density$x[peaks][peak_indices])
  
  # Find valleys (negative to positive slope)
  transition_indices <- which(diff(sign(ndvi_density_diff)) == 2) + 1
  all_transition_points_x <- ndvi_density_diff_x[transition_indices]
  
  # Keep only those between the two peaks
  valid_transitions_x <- all_transition_points_x[
    all_transition_points_x > highest_two_peaks_x[1] &
      all_transition_points_x < highest_two_peaks_x[2]
  ]
  
  # Get the transition nearest each peak (from left and right)
  nearest_transitions_x <- numeric(2)
  for (i in 1:2) {
    if (i == 1) {
      candidates <- valid_transitions_x[valid_transitions_x < highest_two_peaks_x[i]]
    } else {
      candidates <- valid_transitions_x[
        valid_transitions_x < highest_two_peaks_x[i] &
          valid_transitions_x > highest_two_peaks_x[1]
      ]
    }
    if (length(candidates) > 0) {
      nearest_transitions_x[i] <- max(candidates)
    }
  }
  
  # Optional plot
  if (plot) {
    plot(ndvi_density, main = "NDVI Density and Transition Thresholds",
         xlab = "NDVI Value", ylab = "Density", col = "gray", type = "l")
    points(ndvi_density$x[peaks][peak_indices], ndvi_density$y[peaks][peak_indices],
           col = "red", pch = 19, cex = 1.5)
    abline(v = highest_two_peaks_x, col = "blue", lty = 2)
    abline(v = nearest_transitions_x, col = "purple", lty = 2, lwd = 2)
    legend("topright",
           legend = c("Density", "Peaks", "Peak Boundaries", "Transitions"),
           col = c("gray", "red", "blue", "purple"),
           lty = c(1, NA, 2, 2), pch = c(NA, 19, NA, NA), cex = 0.7)
  }
  
  return(sort(nearest_transitions_x))
}


##########      how to use ####
# Load NDVI raster
##  first_raster <- NDVI_list[[90]]
##  ndvi_vals <- values(first_raster)

# Get transition thresholds
##  thresholds <- find_transition_thresholds(ndvi_vals)
##   print(thresholds)

# Classify the NDVI raster based on thresholds
### ndvi_classified <- classify(first_raster, c(-Inf, thresholds[1], thresholds[2], Inf),  c("Water", "Soil", "Vegetation"))

# Plot the classified NDVI
##  plot(ndvi_classified, col = c("blue", "brown", "green"),main = "NDVI Classes Based on Transition Thresholds")

library(terra)
library(fs)
library(pracma)

# ---------------- SETUP ----------------
results_base_directory <- "F:/Sundarbans_2023/MAPs/2016-2023/results"
output_dir <- "D:/Office/Uni_stuff/Documents/Markdow/Paper_1/Sentinel-2_Acc_Ero/Detecting_Land-use_Change/objects/Indices_classified"
dir_create(output_dir, recurse = TRUE)

# --------------- FUNCTION ----------------
find_transition_thresholds <- function(ndvi_values, adjust = 1, plot = FALSE) {
  ndvi_values <- na.omit(ndvi_values)
  if (length(ndvi_values) < 100) return(rep(NA, 2))
  
  ndvi_density <- density(ndvi_values, adjust = adjust)
  ndvi_density_diff <- diff(ndvi_density$y) / diff(ndvi_density$x)
  ndvi_density_diff_x <- ndvi_density$x[-length(ndvi_density$x)]
  
  peaks <- findpeaks(ndvi_density$y, sortstr = TRUE, minpeakdistance = 5)
  if (is.null(peaks) || nrow(peaks) < 2) return(rep(NA, 2))
  
  peak_indices <- order(ndvi_density$y[peaks], decreasing = TRUE)[1:2]
  highest_two_peaks_x <- sort(ndvi_density$x[peaks][peak_indices])
  
  transition_indices <- which(diff(sign(ndvi_density_diff)) == 2) + 1
  all_transition_points_x <- ndvi_density_diff_x[transition_indices]
  
  valid_transitions_x <- all_transition_points_x[
    all_transition_points_x > highest_two_peaks_x[1] &
      all_transition_points_x < highest_two_peaks_x[2]
  ]
  
  nearest_transitions_x <- numeric(2)
  for (i in 1:2) {
    candidates <- if (i == 1) {
      valid_transitions_x[valid_transitions_x < highest_two_peaks_x[i]]
    } else {
      valid_transitions_x[valid_transitions_x < highest_two_peaks_x[i] &
                            valid_transitions_x > highest_two_peaks_x[1]]
    }
    if (length(candidates) > 0) nearest_transitions_x[i] <- max(candidates)
  }
  
  return(sort(nearest_transitions_x))
}

# --------------- PROCESS ----------------
ndvi_paths <- dir_ls(results_base_directory, recurse = TRUE, regexp = "_NDVI\\.tif$")
ndvi_rasters <- lapply(ndvi_paths, terra::rast)
names(ndvi_rasters) <- gsub("_NDVI\\.tif$", "", basename(ndvi_paths))

for (i in seq_along(ndvi_rasters)) {
  date <- names(ndvi_rasters)[i]
  cat(sprintf("🔄 Processing %d of %d: %s\n", i, length(ndvi_rasters), date))
  
  ndvi <- ndvi_rasters[[i]]
  
  
  if (all(is.na(values(ndvi)))) {
    cat("⚠️ Skipping", date, "- NDVI is fully NA.\n")
    next
  }
  
  thresholds <- find_transition_thresholds(values(ndvi))
  if (any(is.na(thresholds)) || thresholds[1] >= thresholds[2]) {
    cat("⚠️ Skipping", date, "- invalid thresholds.\n")
    next
  }
  
  # Classify into Water (1), Soil (2), Vegetation (3)
  classified <- classify(
    ndvi,
    rcl = matrix(c(-Inf, thresholds[1], 1,
                   thresholds[1], thresholds[2], 2,
                   thresholds[2], Inf, 3),
                 ncol = 3, byrow = TRUE),
    right = FALSE
  )
  
  # Add label metadata
  levels(classified) <- data.frame(
    value = c(1, 2, 3),
    label = c("Water", "Soil", "Vegetation")
  )
  
  
  # Save full classified raster
  class_path <- file.path(output_dir, paste0("classified_", date, ".tif"))
  writeRaster(classified, class_path, overwrite = TRUE)
  
  cat("✅ Saved classified raster for", date, "\n")
}

cat("🎉 Done! All NDVI rasters processed and saved with Water–Soil–Vegetation classes.\n")

### then seperate them out into the layers
library(terra)
library(fs)

# ----------- SETUP -----------
classified_dir <- "D:/Office/Uni_stuff/Documents/Markdow/Paper_1/Sentinel-2_Acc_Ero/Detecting_Land-use_Change/objects/Indices_classified"
output_dir <- "D:/Office/Uni_stuff/Documents/Markdow/Paper_1/Vegetation/Objects/Classified_Results"

# Debug: List and confirm input files
class_files <- dir_ls(classified_dir, regexp = "[Cc]lassified_\\d{8}\\.tif$")
cat("Found", length(class_files), "classified rasters.\n")

# ----------- PROCESS LOOP -----------
for (f in class_files) {
  date <- gsub("classified_|\\.tif", "", basename(f))
  
  # Output filenames
  water_out <- file.path(output_dir, paste0("water_", date, ".tif"))
  soil_out  <- file.path(output_dir, paste0("soil_", date, ".tif"))
  veg_out   <- file.path(output_dir, paste0("vegetation_", date, ".tif"))
  
  # Skip if all three files already exist
  if (file.exists(water_out) && file.exists(soil_out) && file.exists(veg_out)) {
    cat(sprintf("⏩ Skipping %s — already processed.\n", date))
    next
  }
  
  cat(sprintf("🔄 Splitting classes for %s\n", date))
  
  # Load and mask each class
  r <- rast(f)
  water <- mask(r, r == 1, maskvalues = FALSE)
  soil  <- mask(r, r == 2, maskvalues = FALSE)
  veg   <- mask(r, r == 3, maskvalues = FALSE)
  
  # Assign class labels
  levels(water) <- data.frame(value = 1, label = "Water")
  levels(soil)  <- data.frame(value = 2, label = "Soil")
  levels(veg)   <- data.frame(value = 3, label = "Vegetation")
  
  # Save output
  writeRaster(water, water_out, overwrite = TRUE)
  writeRaster(soil,  soil_out,  overwrite = TRUE)
  writeRaster(veg,   veg_out,   overwrite = TRUE)
  
  cat(sprintf("✅ Saved water/soil/vegetation rasters for %s\n", date))
}

cat("🎉 All classified rasters processed (skipping completed ones).\n")

