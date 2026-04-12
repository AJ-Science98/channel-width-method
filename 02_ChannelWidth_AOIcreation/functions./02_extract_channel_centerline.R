## LCP centerine approach function:
# Example usage for one date and site
extract_channel_centerline <- function(
    ndvi,
    site,
    date_str = NULL,
    plot_dir = NULL,
    line_length = 7000,
    transect_length = 7000,
    python_path = NULL,
    crs_proj = 32645,
    save_plot = FALSE
) {
  # Load required packages
  suppressPackageStartupMessages({
    require(terra)
    require(sf)
    require(igraph)
    require(gdistance)
    require(FNN)
    require(dplyr)
  })
  
  # 1. Reproject NDVI if needed
  if (!grepl(as.character(crs_proj), crs(ndvi))) {
    ndvi <- terra::project(ndvi, paste0("+proj=utm +zone=", substr(crs_proj, 4, 5), " +datum=WGS84 +units=m +no_defs"))
  }
  
  # 2. Convert site to sf and transform
  site_sf <- st_as_sf(site) %>% st_transform(crs = crs_proj)
  
  # 3. NDVI thresholding and water polygon
  water_mask <- ndvi == 1
  water_poly <- as.polygons(water_mask, dissolve = T)
  water_sub_poly <- subset(water_poly, water_poly[[1]] == 1)
  water_poly_sf <- st_as_sf(water_sub_poly) %>% st_transform(crs = crs_proj)
  
  # 4. Find nearest water polygon
  water_sf_poly_cast <- st_cast(water_poly_sf, "POLYGON")
  nearest_poly <- water_sf_poly_cast[which.min(st_distance(site_sf, water_sf_poly_cast)), ]
  
  # 5. (Optional) Use specific python for reticulate, if provided
  if (!is.null(python_path)) {
    library(reticulate)
    use_python(python_path, required = TRUE)
  }
  
  # 6. Rasterize nearest polygon for masking
  poly_vect <- vect(nearest_poly)
  bbox <- ext(poly_vect)
  # Calculate 10% of the width and height of the polygon extent
  buffer_x <- buffer_y <- 5  # Fixed 5-meter buffer on all sides
  res <- 1  # keep resolution at 1 meter
  # Create the raster with the buffered extent
  r <- rast(
    xmin = bbox[1] - buffer_x,
    xmax = bbox[2] + buffer_x,
    ymin = bbox[3] - buffer_y,
    ymax = bbox[4] + buffer_y,
    resolution = res
  )
  crs(r) <- crs(poly_vect)
  
  mask_raster <- rasterize(poly_vect, r, field = 1)
  
  # 7. Distance to boundary (banks)
  lines_vect <- vect(st_boundary(nearest_poly))
  dist_to_banks <- terra::distance(r, lines_vect)
  dist_to_banks <- terra::mask(dist_to_banks, mask_raster)
  
  # 8. Normalize to cost raster
  max_val <- global(dist_to_banks, fun = "max", na.rm = TRUE)[1, 1]
  norm_dist_raster <- dist_to_banks / max_val
  cost_raster <- 1 - norm_dist_raster
  
  # 9. Polygon boundary as MULTILINESTRING
  poly <- as.polygons(!is.na(dist_to_banks), dissolve = TRUE)
  poly_sf <- st_as_sf(poly)
  boundary_sf <- st_cast(st_boundary(poly_sf), "MULTILINESTRING")
  boundary_1 <- boundary_sf[boundary_sf$lyr.1 == 1, ]
  boundary_rast <- rasterize(vect(boundary_1), dist_to_banks, field = 1)
  
  # 10. Extract boundary coordinates/values
  boundary_cells <- which(values(boundary_rast) == 1)
  boundary_coords <- terra::xyFromCell(boundary_rast, boundary_cells)
  vals_df <- terra::extract(dist_to_banks, boundary_coords)
  if ("lyr.1" %in% names(vals_df)) {
    boundary_vals <- vals_df$lyr.1
  } else if (ncol(vals_df) == 2) {
    boundary_vals <- vals_df[[2]]
  } else {
    stop("Unexpected structure in extracted values")
  }
  df <- data.frame(boundary_coords, val = boundary_vals)
  df <- df[!is.na(df$val), ]
  
  # 11. Find two boundary points furthest apart (for path)
  dmat <- as.matrix(dist(df))
  max_dist_idx <- which(dmat == max(dmat), arr.ind = TRUE)[1, ]
  pt1 <- df[max_dist_idx[1], ]
  pt2 <- df[max_dist_idx[2], ]
  top2 <- rbind(pt1, pt2)
  
  # 12. Prepare cost raster for gdistance
  r_gdist <- raster::raster(cost_raster)
  tr <- gdistance::transition(r_gdist, function(x) 1 / mean(x), directions = 8)
  tr_corrected <- geoCorrection(tr, type = "c")
  start <- SpatialPoints(matrix(c(top2$x[1], top2$y[1]), ncol = 2))
  end   <- SpatialPoints(matrix(c(top2$x[2], top2$y[2]), ncol = 2))
  
  # 13. Compute shortest path
  path <- shortestPath(tr_corrected, origin = start, goal = end, output = "SpatialLines")
  
  # 14. Plotting
  if (save_plot && !is.null(plot_dir)) {
    if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
    png(file.path(plot_dir, paste0("centerline_", ifelse(is.null(date_str), "unknown", date_str), "_site_", as.character(site$Site), ".png")), width = 800, height = 800)
  }
  plot(cost_raster, main = paste("Least-Cost Path (Centerline):", ifelse(is.null(date_str), "", date_str)))
  points(df$x, df$y, col = "grey", pch = 20)
  points(top2$x, top2$y, col = c("red", "blue"), pch = 19, cex = 2)
  legend("topright", legend = c("Start", "End"), col = c("red", "blue"), pch = 19)
  lines(path, col = "cyan", lwd = 2)
  if (save_plot && !is.null(plot_dir)) dev.off()
  
  # 15. Return useful results as a list
  list(
    path = path,
    start = pt1,
    end = pt2,
    cost_raster = cost_raster,
    boundary_points = df,
    site = site,
    date = date_str
  )
}
