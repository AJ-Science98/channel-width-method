library(sf)
library(terra)

# 1. Load the core function
source("../R/create_aoi_for_site.R")

# 2. Example inputs
ndvi_path <- "../example_data/water_mask_closed_20231217.tif"
load("../example_data/df_allGPS.RData")

# Pick ONE site only
site_data <- df_allGPS[1, ]   # adjust name if needed
site_sf <- st_as_sf(site_data, coords = c("x", "y"), crs = 4326)

# 3. Run once
result <- create_aoi_for_site(
  site      = site_sf,
  site_name = site_data$Site,
  ndvi_path = ndvi_path,
  date_str  = "20231217",
  out_dir   = "example_output"
)

print(result$channel_width_m)
