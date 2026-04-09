## AOI_OnlyScript3.3_WidthsAOI_fixed

library(terra)
library(sf)
library(dplyr)
library(future)
library(future.apply)
library(filelock)
sf_use_s2(FALSE)
options(bitmapType = "cairo")


# ==== INPUTS ====
ndvi_dir <- "/users/2830351s/sharedscratch/AJ.sund/Water_masks"
site_data_rdata <- "/users/2830351s/Desktop/Data/df_allGPS.RData"
output_dir <- "/users/2830351s/sharedscratch/AJ.sund/Widths+AOI"

source("/users/2830351s/Desktop/R_work/Channel_WidthsVegetation/Parallization/Test/AOI_shapefile_function_scripts/Script3.3_WidthAOI/Width+AOI_CreationFunction_V3_CenterlineImprov_V2.R")

source("/users/2830351s/Desktop/R_work/Channel_WidthsVegetation/Parallization/Test/AOI_shapefile_function_scripts/Script3_workingFunctions/extract_channel_centerline.R")



cat("== Cairo capability: ", capabilities("cairo"), "\n")
cat("== BitmapType option: ", getOption("bitmapType"), "\n")
cat("== User: ", Sys.info()[["user"]], "\n")
cat("== Working directory: ", getwd(), "\n")
cat("== Output dir exists: ", dir.exists(output_dir), "\n")
cat("== Can write file: ", tryCatch(file.create(file.path(output_dir, "test_batch_write.txt")), error=function(e) e$message), "\n")


# Add this near the INPUTS section (after output_dir is set)
csv_output <- file.path(output_dir, "channel_widths_summary.csv")


# ==== PREP DATA ====
tif_files <- list.files(path = ndvi_dir, pattern = "\\.tif$", full.names = TRUE)
extract_date_str <- function(file_path) {
  file_name <- basename(file_path)
  date_str <- sub("water_mask_closed_(\\d{8})\\.tif", "\\1", file_name)
  return(date_str)
}

file_date_strs <- sapply(tif_files, extract_date_str)
sorted_files <- tif_files[order(file_date_strs)]

# LIMIT to first 2 rasters
# sorted_files <- sorted_files[1:2]      # Keep only first 2 dates
#file_date_strs <- sapply(sorted_files, extract_date_str)  # recalculate date strings for these 2 files


# raster_list <- setNames(lapply(sorted_files, rast), file_date_strs)




load(site_data_rdata)
df_long <- data_with_abundance
site_data <- df_long %>%
  mutate(
    Site = as.character(Site),
    # Extract numeric part of Haul_ID (works for "H12" or "12")
    Haul_num = suppressWarnings(as.numeric(gsub("^H", "", Haul_ID)))
  ) %>%
  group_by(Site) %>%
  # Keep only the row with the largest haul number per site
  filter(Haul_num == max(Haul_num, na.rm = TRUE)) %>%
  slice(1) %>%  # In case of ties
  ungroup() %>%
  select(Site, x, y)

## test on couple sites
# site_data <- site_data[1:10,]

gps_sf <- st_as_sf(site_data, coords = c("x", "y"), crs = 4326)
gps_sf_proj <- st_transform(gps_sf, crs = 32646)
sites_vect <- vect(gps_sf_proj)


# ==== PARALLEL SETUP ====
plan(multicore, workers = 20)

# ==== TASK GRID ==== (replace your previous section with this)
task_grid <- expand.grid(
  raster_index = seq_along(sorted_files),
  site_id = site_data$Site,  # Use the real site name, not index!
  stringsAsFactors = FALSE
)

# Now output_file uses the actual site name
task_grid$output_file <- mapply(function(r_index, site_id) {
  ndvi_name <- extract_date_str(sorted_files[r_index])
  site_id_chr <- as.character(site_id)
  file.path(output_dir, ndvi_name, site_id_chr, paste0(site_id_chr, "_vegetation_aoi.shp"))
}, task_grid$raster_index, task_grid$site_id)

task_grid_filtered <- task_grid[!file.exists(task_grid$output_file), ]
if (nrow(task_grid_filtered) == 0) {
  cat("All site/date AOI shapefiles already exist. Nothing to do.\n")
  quit(save = "no")
}

# ==== LOG FILES ====
error_log_file <- file.path(output_dir, "failed_tasks.txt")
progress_log_file <- file.path(output_dir, "progress_log.txt")
success_log_file <- file.path(output_dir, "success_tasks.txt")

library(R.utils)

## create the width csv with the headers:
# Ensure CSV file exists with header before starting futures
if (!file.exists(csv_output)) {
  cat("Creating CSV with header...\n")
  write.table(
    data.frame(
      date = character(),
      site_id = character(),
      channel_width_m = numeric(),
      vegetation_aoi_path = character(),
      lon = numeric(),
      lat = numeric(),
      stringsAsFactors = FALSE
    ),
    file = csv_output,
    sep = ",",
    row.names = FALSE,
    col.names = TRUE,
    quote = TRUE
  )
}



future_lapply(seq_len(nrow(task_grid_filtered)), function(task_idx) {
  
  options(bitmapType = "cairo")
  cat("[Parallel] Cairo:", capabilities("cairo"), "\n")
  cat("[Parallel] BitmapType:", getOption("bitmapType"), "\n")
  
  r_index <- task_grid_filtered$raster_index[task_idx]
  site_id <- as.character(task_grid_filtered$site_id[task_idx]) # <-- The true site name
  date_str <- extract_date_str(sorted_files[r_index])
  ndvi_path <- sorted_files[r_index]
  
  pid <- Sys.getpid()
 # Write to .out immediately for tracking
  cat(sprintf("[WORKER] START: pid=%s site=%s date=%s ndvi=%s\n", pid, site_id, date_str, ndvi_path)); flush.console()

  # Grab the site_info row using the site name
  site_info <- site_data[site_data$Site == site_id, ]
  
  # Usual code, unchanged
  site_sf <- st_as_sf(site_info, coords = c("x", "y"), crs = 4326) %>%
    st_transform(crs = 32646)
  
  
  if (!inherits(site_sf, "sf") || nrow(site_sf) != 1) {
    stop(sprintf("site_sf not valid for site %s on date %s", site_id, date_str))
  }
  
  site_output_dir <- file.path(output_dir, date_str, site_id)
  dir.create(site_output_dir, recursive = TRUE, showWarnings = FALSE)
  shapefile_path <- file.path(site_output_dir, paste0(site_id, "_vegetation_aoi.shp"))
  site_log_file <- file.path(site_output_dir, paste0(site_id, "_debug.txt"))
  
  logmsg <- function(...) cat(paste0(..., "\n"), file = site_log_file, append = TRUE)
  
  start_time <- Sys.time()
  status <- "started"
  error_msg <- NA
  logmsg("==== Starting AOI extraction ====")
  logmsg("Site: ", site_id, ", Date: ", date_str)
  logmsg("NDVI raster: ", ndvi_path)
  
  # Log start (central)
 lock <- filelock::lock(progress_log_file, exclusive = TRUE, timeout = 10000)
  cat(sprintf("[%s] START: pid=%s site=%s date=%s ndvi=%s\n",
      format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      pid, site_id, date_str, ndvi_path),
      file = progress_log_file, append = TRUE)
  filelock::unlock(lock)
  
  # At start of function, record RAM
  ram_start <- sum(gc()[,2])/1024  # MB
  
  result <- NULL
  tryCatch({
    result <- withTimeout({
      create_aoi_for_site(
        site = site_sf,  # <-- use site_sf here!
        site_name = site_id,
        ndvi_path = ndvi_path,
        date_str = date_str,
        out_dir = site_output_dir
      )
      
    }, timeout = 1800, onTimeout = "error")
    logmsg("AOI function returned.")
    # Check for empty or invalid geometry
    if (is.null(result) || (inherits(result, "sfc") && st_is_empty(result))) {
      logmsg("❌ AOI is NULL or empty geometry.")
      status <- "FAILED"
      error_msg <- "AOI is NULL or empty geometry"
      stop(error_msg)
    }
    if (!file.exists(shapefile_path)) {
      logmsg("❌ AOI shapefile NOT written!")
      status <- "FAILED"
      error_msg <- "AOI shapefile NOT written"
      stop(error_msg)
    }
    logmsg("✅ AOI shapefile successfully written: ", shapefile_path)
    status <- "OK"
    # === BEGIN CSV WRITING BLOCK ===
    if (!is.null(result) && !is.null(result$channel_width_m)) {
      # Get WGS84 coordinates for the summary file
      site_wgs84 <- st_transform(site_sf, crs = 4326)
      site_coords <- st_coordinates(site_wgs84)
      lon <- site_coords[1, 1]
      lat <- site_coords[1, 2]
      
      # Build a one-row data frame
      this_result <- data.frame(
        date = date_str,
        site_id = site_id,
        channel_width_m = round(result$channel_width_m, 2),
        vegetation_aoi_path = shapefile_path,
        lon = lon,
        lat = lat,
        stringsAsFactors = FALSE
      )
      
      # Safely append to CSV using a file lock
      lock_csv <- filelock::lock(csv_output, exclusive = TRUE, timeout = 10000)
      write.table(
        this_result,
        file = csv_output,
        append = file.exists(csv_output),
        sep = ",",
        row.names = FALSE,
        col.names = !file.exists(csv_output),
        quote = TRUE
      )
      filelock::unlock(lock_csv)
    }
    # === END CSV WRITING BLOCK ===
    
  }, error = function(e) {
    status <- "ERROR"
    error_msg <- e$message

 # --- Log to .err via stderr ---
    msg <- sprintf("[WORKER][OOM/CRASH] pid=%s site=%s date=%s ndvi=%s\n  Error: %s\n", pid, site_id, date_str, ndvi_path, error_msg)
    cat(msg, file=stderr())
    flush.console() # Sometimes helps


    # Log error to central error log
    lock2 <- filelock::lock(error_log_file, exclusive = TRUE, timeout = 10000)
    cat(sprintf("[%s] ERROR: pid=%s site=%s date=%s ndvi=%s msg=%s\n",
        format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
        pid, site_id, date_str, ndvi_path, error_msg),
        file = error_log_file, append = TRUE)
    filelock::unlock(lock2)

    logmsg("Error: ", error_msg)

    gc()
  })
  
  end_time <- Sys.time()
  
  # Log completion (central)
  lock <- filelock::lock(progress_log_file, exclusive = TRUE, timeout = 10000)
  cat(sprintf("[%s] END: pid=%s site=%s date=%s status=%s duration=%.1f seconds\n",
      format(end_time, "%Y-%m-%d %H:%M:%S"),
      pid, site_id, date_str, status, as.numeric(difftime(end_time, Sys.time(), units="secs"))),
      file = progress_log_file, append = TRUE)
  filelock::unlock(lock)
  
  if (status == "OK") {
    lock3 <- filelock::lock(success_log_file, exclusive = TRUE, timeout = 10000)
    cat(sprintf("[%s] OK: site=%s date=%s ndvi=%s\n",
                format(end_time, "%Y-%m-%d %H:%M:%S"),
                site_id, date_str, ndvi_path),
        file = success_log_file, append = TRUE)
    filelock::unlock(lock3)
  }
  logmsg("RAM used at end: ", round(sum(gc()[,2])/1024, 2), " MB")
  gc()  # Add this


  # CLEANUP for THIS worker/session only
terra::tmpFiles(current = TRUE, orphan = TRUE, remove = TRUE)
  tmp_files <- list.files(tempdir(), full.names = TRUE, recursive = TRUE)
  if(length(tmp_files) > 0) file.remove(tmp_files)
  # Aggressive cleanup already done above...
# But now let's LOG the outcome!
tmp_total <- sum(file.info(tmp_files)$size, na.rm=TRUE)/1024^3
cat(sprintf("[WORKER] tempdir() after: %d files, %.2f GB\n", length(tmp_files), tmp_total)); flush.console()
cat(sprintf("[WORKER] RAM after cleanup: %.2f MB\n", sum(gc()[,2])/1024)); flush.console()


  invisible(NULL)
})

cat("🎉 Parallel AOI extraction finished!\n")

library(readr)
library(dplyr)

# Load site names and NDVI dates from your original data
all_sites <- as.character(site_data$Site)

# Find all unique date strings from the rasters (so it's not based on possibly-incomplete CSV)
all_dates <- unique(sapply(sorted_files, extract_date_str))

# Construct full set of expected site-date combinations
all_combos <- expand.grid(site_id = all_sites, date = all_dates, stringsAsFactors = FALSE)

# Get completed combinations by checking for the AOI shapefile file existence
all_combos$exists <- mapply(function(site_id, date) {
  file.exists(file.path(output_dir, date, site_id, paste0(site_id, "_vegetation_aoi.shp")))
}, all_combos$site_id, all_combos$date)

# Filter only missing
df_missing <- subset(all_combos, !exists, select = c("site_id", "date"))

# Write missing combos as a simple txt log (tab separated, no quotes)
write.table(df_missing,
            file = file.path(output_dir, "missing_site_date_combos.txt"),
            sep = "\t",
            row.names = FALSE,
            col.names = TRUE,
            quote = FALSE
)
cat("Wrote missing site-date combos to TXT log!\n")



