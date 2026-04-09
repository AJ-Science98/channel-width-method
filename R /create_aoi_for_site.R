## Width+AOI_CreationFunction_V3_CenterlineImprov_V2

create_aoi_for_site <- function(
    site,           # sf POINT or terra vect, single site
    site_name,      # string, site name/id
    ndvi_path,      # file path to raster for this date
    date_str,       # string, date for file naming
    out_dir = "AOI_shapefiles"
) {
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  aoi_id <- paste0("AOI_", date_str, "_site_", site_name)
  aoi_path <- file.path(out_dir, paste0(site_name, "_vegetation_aoi.shp"))
  
  ndvi <- terra::rast(ndvi_path)
  
  # 1. Reproject NDVI if needed
  if (!grepl(as.character(32645), crs(ndvi))) {
    ndvi <- terra::project(ndvi, paste0("+proj=utm +zone=", substr(32645, 4, 5), " +datum=WGS84 +units=m +no_defs"))
  }
  
  water_mask <- ndvi == 1
  water_poly <- terra::as.polygons(water_mask, dissolve = T)
  water_sub_poly <- subset(water_poly, water_poly[[1]] == 1)
  if (nrow(water_sub_poly) == 0) return(NULL)
  water_sf_poly <- sf::st_as_sf(water_sub_poly) %>% sf::st_transform(crs = 32645)
  water_sf_poly_cast <- sf::st_cast(water_sf_poly, "POLYGON")
  all_areas <- sf::st_area(water_sf_poly_cast)
  all_perimeter<-sf::st_perimeter(water_sf_poly_cast)
  
  # Prepare geometry
  site_sf <- st_as_sf(site) %>% st_transform(crs = 32645)
  site_geom <- st_geometry(site_sf)
  dist_vec <- st_distance(site_sf, water_sf_poly_cast)
  min_i <- which.min(dist_vec)
  nearest_poly<-water_sf_poly_cast[which.min(st_distance(site_sf, water_sf_poly_cast)), ]
  nearest_poly <- water_sf_poly_cast[min_i, ]
  poly_bound <- st_boundary(nearest_poly)
  area <- st_area(nearest_poly)
  perimeter<-st_perimeter(nearest_poly)
  giant_area <- 100000
  
  is_giant <- as.numeric(perimeter) >= as.numeric(giant_area)
  
  site_to_poly_dist <- as.numeric(st_distance(site_sf, nearest_poly))
  inside <- (site_to_poly_dist <= 100) || (st_within(site_sf, nearest_poly, sparse = FALSE)[1,1])
  
  
  ## ========= CASE 1: Outside all polygons ==========
  if (!inside) {
    message("Case 1: Site ", site_name, " is >100m from water polygon — making 100m circle AOI")
    site_circle <- st_buffer(site_geom, dist = 100)
    st_write(site_circle, aoi_path, delete_dsn = TRUE, quiet = TRUE)
    return(list(
      vegetation_aoi = site_circle,
      channel_width_m =3   # 100m buffer, so 3m across
    ))
  }
  
  ## ========== CASE 2: SMALL polygon (centerline + arc) ==========
  if (!is_giant) {
    message("Case 2: Site ", site_name, " in SMALL polygon — extracting centerline & AOI arc")
    # ---- 1. Centerline extraction ----
    centline_result <- extract_channel_centerline(
      ndvi = ndvi,
      site = site_sf,
      date_str = date_str,
      plot_dir = NULL,
      save_plot = FALSE
    )
    centerline <- centline_result$path
    if (is.null(centerline)) return(NULL)
    centerline_sf <- if (inherits(centerline, "SpatVector") || inherits(centerline, "Spatial")) {
      st_as_sf(centerline)
    } else centerline
    
    # 🛠 Fix: Assign correct CRS from known polygon
    centerline_sf <- st_set_crs(centerline_sf, st_crs(nearest_poly))
    
    cl_coords <- st_coordinates(centerline_sf)[, 1:2]
    
    # ---- 2. Split boundary at centerline endpoints ----
    poly_bound <- st_boundary(nearest_poly)
    boundary_coords <- st_coordinates(poly_bound)[, 1:2]
    n <- nrow(boundary_coords)
    # Remove duplicate last point if present
    if (all(boundary_coords[1, ] == boundary_coords[n, ])) {
      boundary_coords <- boundary_coords[-n, ]
      n <- n - 1
    }
    # Find closest boundary points to each centerline endpoint
    start_cl <- cl_coords[1, ]
    end_cl   <- cl_coords[nrow(cl_coords), ]
    dists_start <- sqrt((boundary_coords[,1] - start_cl[1])^2 + (boundary_coords[,2] - start_cl[2])^2)
    dists_end   <- sqrt((boundary_coords[,1] - end_cl[1])^2 + (boundary_coords[,2] - end_cl[2])^2)
    idx_start <- which.min(dists_start)
    idx_end   <- which.min(dists_end)
    
    # Extract both arcs (wrapping)
    n <- nrow(boundary_coords)
    
    # Build arc1 from start→end
    arc1_idx <- idx_start:idx_end
    if (idx_start > idx_end) arc1_idx <- c(idx_start:n, 1:idx_end)
    arc1 <- boundary_coords[arc1_idx, ]
    
    # Proper arc2 wrapping (mirroring arc1 logic)
    if (idx_end <= idx_start) {
      arc2_idx <- idx_end:idx_start
    } else {
      arc2_idx <- c(idx_end:n, 1:idx_start)
    }
    arc2 <- boundary_coords[arc2_idx, , drop = FALSE]
    arc2 <- arc2[nrow(arc2):1, , drop = FALSE]  # Reverse to maintain direction
    
    
    # 3️⃣  Convert to sf lines with locked identities
    arc1_line <- st_sfc(st_linestring(arc1), crs = st_crs(nearest_poly))
    arc2_line <- st_sfc(st_linestring(arc2), crs = st_crs(nearest_poly))
    arc1_sf <- st_sf(arc_id = "Arc1_boundary", geometry = arc1_line)
    arc2_sf <- st_sf(arc_id = "Arc2_boundary", geometry = arc2_line)
    
    # 4️⃣  Choose arc closer to the site (real geometry check)
    site_xy <- st_coordinates(site_sf)[1, ]
    arc1_dist <- min(sqrt(rowSums((arc1 - matrix(site_xy, nrow = nrow(arc1), ncol = 2, byrow = TRUE))^2)))
    arc2_dist <- min(sqrt(rowSums((arc2 - matrix(site_xy, nrow = nrow(arc2), ncol = 2, byrow = TRUE))^2)))
    
    arc_boundary <- if (arc1_dist < arc2_dist) arc1 else arc2
    chosen_arc_label <- if (arc1_dist < arc2_dist) "Arc1_boundary" else "Arc2_boundary"
    
    cat("Arc1 dist:", round(arc1_dist, 2),
        "Arc2 dist:", round(arc2_dist, 2),
        "→ chosen:", chosen_arc_label, "\n")
    
    # ✅ From here onward, everything continues as before using arc_boundary
    
    # Densify arc
    arc_line <- st_sfc(st_linestring(arc_boundary), crs = st_crs(nearest_poly))
    arc_length <- as.numeric(st_length(arc_line))
    n_dense <- ceiling(arc_length)
    if (n_dense < 2) n_dense <- 2
    densified_points <- st_line_sample(arc_line, n = n_dense, type = "regular")
    arc_boundary <- st_coordinates(densified_points)[,1:2]
    
    # Get nearest point on arc to site
    dists_to_site <- sqrt((arc_boundary[,1] - site_xy[1])^2 +
                            (arc_boundary[,2] - site_xy[2])^2)
    nearest_idx <- which.min(dists_to_site)
    
    # Trace 50m in both directions (no wrap)
    # --- Replace the old extract_centered_segment with this version:
    extract_centered_segment_fair <- function(coords, nearest_idx, target_length = 100) {
      seg_lengths <- sqrt(rowSums(diff(coords)^2))
      
      # Forward (after nearest_idx)
      dist_fwd <- 0
      fwd_idx <- nearest_idx
      while (fwd_idx < nrow(coords) && dist_fwd < target_length / 2) {
        step <- sqrt(sum((coords[fwd_idx + 1, ] - coords[fwd_idx, ])^2))
        if ((dist_fwd + step) > target_length / 2) break
        dist_fwd <- dist_fwd + step
        fwd_idx <- fwd_idx + 1
      }
      # Backward (before nearest_idx)
      dist_back <- 0
      back_idx <- nearest_idx
      while (back_idx > 1 && dist_back < target_length / 2) {
        step <- sqrt(sum((coords[back_idx, ] - coords[back_idx - 1, ])^2))
        if ((dist_back + step) > target_length / 2) break
        dist_back <- dist_back + step
        back_idx <- back_idx - 1
      }
      
      # Calculate total so far
      total_extracted <- dist_fwd + dist_back
      remaining <- target_length - total_extracted
      
      # Extend forward if possible
      while (fwd_idx < nrow(coords) && remaining > 0) {
        step <- sqrt(sum((coords[fwd_idx + 1, ] - coords[fwd_idx, ])^2))
        if ((step) > remaining) break
        fwd_idx <- fwd_idx + 1
        remaining <- remaining - step
      }
      # Extend backward if possible
      while (back_idx > 1 && remaining > 0) {
        step <- sqrt(sum((coords[back_idx, ] - coords[back_idx - 1, ])^2))
        if ((step) > remaining) break
        back_idx <- back_idx - 1
        remaining <- remaining - step
      }
      
      idxs <- seq(back_idx, fwd_idx)
      centered_coords <- coords[idxs, , drop = FALSE]
      return(centered_coords)
    }
    
    # 1. Densify if needed
    arc_line_dense <- st_segmentize(arc_line, dfMaxLength = 0.5)
    arc_coords <- st_coordinates(arc_line_dense)[,1:2]
    
    # 2. Find index of arc point closest to site/centerline
    site_xy <- st_coordinates(site_sf)[1,]
    dists <- sqrt((arc_coords[,1] - site_xy[1])^2 + (arc_coords[,2] - site_xy[2])^2)
    nearest_idx <- which.min(dists)
    
    # 3. Extract up to 100m centered at nearest_idx, but allow full extension if arc is longer
    if (as.numeric(st_length(arc_line_dense)) <= 100) {
      # Use the full arc if it's short!
      segment_line <- arc_line_dense
    } else {
      segment_coords <- extract_centered_segment_fair(arc_coords, nearest_idx, target_length = 100)
      segment_line <- st_sfc(st_linestring(segment_coords), crs = st_crs(arc_line_dense))
    }
    
    #==========================================================================
    #==========================================================================
    #======= Create AOI Arc (semicircle) based on segment line and centerline
    #==========================================================================
    
    # AOI Arc logic (with centerline-based orientation)
    total_length <- as.numeric(st_length(segment_line))
    n_points <- ceiling(total_length / 1)
    densified_points <- st_line_sample(segment_line, n = n_points, type = "regular")
    densified_coords <- st_coordinates(densified_points)[,1:2]
    # Inputs (you already have these):
    # densified_coords: Nx2 matrix of coordinates along your segment line (from centerline to boundary)
    # centerline_sf: sf LINESTRING or MULTILINESTRING for the channel centerline
    # nearest_poly: sf POLYGON for the channel boundary
    
    library(sf)
    library(tmap)
    
    #--- Inputs (replace with your own objects as needed)
    # densified_coords: Nx2 matrix (your segment line from centerline to boundary)
    # nearest_poly: sf POLYGON for the boundary (already in correct CRS)
    # ptA/ptB: start and end of the segment (first/last row of densified_coords)
    
    # Example placeholders:
    # densified_coords <- ... # [your Nx2 segment matrix]
    # nearest_poly <- ...     # [your AOI polygon]
    ptA <- densified_coords[1, ]
    ptB <- densified_coords[nrow(densified_coords), ]
    
    #--- Build "outside" circle center 1 (perp outward from segment)
    chord_vec <- ptB - ptA
    chord_len <- sqrt(sum(chord_vec^2))
    chord_unit <- chord_vec / chord_len
    perp_unit <- c(-chord_unit[2], chord_unit[1])
    
    # --- Find the "midpoint" of the segment (true halfway, along the polyline)
    get_segment_midpoint <- function(coords) {
      seg_lengths <- sqrt(rowSums(diff(coords)^2))
      half_length <- sum(seg_lengths) / 2
      acc <- 0
      for (i in seq_along(seg_lengths)) {
        if (acc + seg_lengths[i] >= half_length) {
          remain <- half_length - acc
          lambda <- remain / seg_lengths[i]
          return(coords[i, ] * (1 - lambda) + coords[i+1, ] * lambda)
        }
        acc <- acc + seg_lengths[i]
      }
      coords[nrow(coords), ]
    }
    seg_mid <- get_segment_midpoint(densified_coords)
    
    # --- Circle radius/center logic
    desired_dist <- 50   # Desired max distance from seg_mid to arc midpoint
    N_arc <- 200
    
    # The two candidate circles: perp outward and perp inward
    for_dir <- function(sign = 1) {
      # The center must be such that the arc midpoint is `desired_dist` from seg_mid
      midpoint <- (ptA + ptB)/2
      # Place center perpendicular to chord at a distance to fit a circle
      # Get radius so that distance from seg_mid to arc midpoint is as desired
      half_chord <- chord_len / 2
      # The arc midpoint (on the circle) will be halfway around the arc (between ptA, ptB)
      # so we solve for radius: by triangle geometry (circle segment)
      # Law of cosines: let theta = angle at center between ptA and ptB
      theta <- acos(1 - (chord_len^2)/(2*desired_dist^2))
      # but more simply, use:
      h <- sqrt(desired_dist^2 - half_chord^2)
      # Center offset from segment midpoint in perp direction
      center <- midpoint + sign * perp_unit * h
      r <- sqrt((center[1]-ptA[1])^2 + (center[2]-ptA[2])^2)
      list(center=center, r=r)
    }
    
    circ1 <- for_dir(1)
    circ2 <- for_dir(-1)
    
    # -- New robust arc extraction (returns both arcs between ptA and ptB)
    get_arc_between_points <- function(center, r, ptA, ptB, N = 200) {
      thetaA <- atan2(ptA[2] - center[2], ptA[1] - center[1])
      thetaB <- atan2(ptB[2] - center[2], ptB[1] - center[1])
      # Arc 1: direct path
      arc1_theta <- seq(thetaA, thetaB, length.out = N)
      # Arc 2: wrap the "long" way (via +2pi or -2pi)
      arc2_theta <- seq(thetaA, ifelse(thetaB > thetaA, thetaB - 2*pi, thetaB + 2*pi), length.out = N)
      arc1 <- cbind(center[1] + r*cos(arc1_theta), center[2] + r*sin(arc1_theta))
      arc2 <- cbind(center[1] + r*cos(arc2_theta), center[2] + r*sin(arc2_theta))
      len1 <- sum(sqrt(rowSums(diff(arc1)^2)))
      len2 <- sum(sqrt(rowSums(diff(arc2)^2)))
      # Always keep the **longer arc** for each circle
      if (len1 > len2) list(arc=arc1, midpoint=arc1[round(N/2),], length=len1) else list(arc=arc2, midpoint=arc2[round(N/2),], length=len2)
    }
    
    # Get longest arc for both circles
    arc1dat <- get_arc_between_points(circ1$center, circ1$r, ptA, ptB, N_arc)
    arc2dat <- get_arc_between_points(circ2$center, circ2$r, ptA, ptB, N_arc)
    
    # Distance from segment midpoint to each arc's midpoint
    d1 <- sqrt(sum((seg_mid - arc1dat$midpoint)^2))
    d2 <- sqrt(sum((seg_mid - arc2dat$midpoint)^2))
    
    # For annotation: which is closer
    picked_idx <- which.min(c(d1, d2))
    picked_col <- c("red", "purple")[picked_idx]
    
    # --- Plotting!
    arc1_line <- st_sfc(st_linestring(arc1dat$arc), crs = st_crs(nearest_poly))
    arc2_line <- st_sfc(st_linestring(arc2dat$arc), crs = st_crs(nearest_poly))
    seg_line <- st_sfc(st_linestring(densified_coords), crs = st_crs(nearest_poly))
    ptA_sf <- st_as_sf(data.frame(x=ptA[1], y=ptA[2]), coords=c("x","y"), crs=st_crs(nearest_poly))
    ptB_sf <- st_as_sf(data.frame(x=ptB[1], y=ptB[2]), coords=c("x","y"), crs=st_crs(nearest_poly))
    seg_mid_sf <- st_as_sf(data.frame(x=seg_mid[1], y=seg_mid[2]), coords=c("x","y"), crs=st_crs(nearest_poly))
    arc1_mid_sf <- st_as_sf(data.frame(x=arc1dat$midpoint[1], y=arc1dat$midpoint[2]), coords=c("x","y"), crs=st_crs(nearest_poly))
    arc2_mid_sf <- st_as_sf(data.frame(x=arc2dat$midpoint[1], y=arc2dat$midpoint[2]), coords=c("x","y"), crs=st_crs(nearest_poly))
    
    
    # --- Function for arc-poly distance score (sum of distances from arc points to polygon)
 
    # --- Step 2. Choose which divider line to use
    inside_poly <- as.logical(st_within(site_sf, nearest_poly, sparse = FALSE)[,1])
    
    if (inside_poly) {
      divider_line <- centerline_sf  # inside → use the actual centerline
    } else {
      divider_line <- seg_line       # outside → use the segment
    }
    
    # --- Step 3. Create function to form “arc-space” polygons
    # Function to create closed polygons from divider and arc lines
    make_arc_space <- function(divider, arc) {
      # Get coordinates from each geometry separately
      divider_coords <- st_coordinates(divider)[, c("X", "Y")]
      arc_coords <- st_coordinates(arc)[, c("X", "Y")]
      
      # Find which ends need to connect
      divider_start <- divider_coords[1, ]
      divider_end <- divider_coords[nrow(divider_coords), ]
      arc_start <- arc_coords[1, ]
      arc_end <- arc_coords[nrow(arc_coords), ]
      
      # Determine the correct order and create closing line
      # Check which endpoints are closest
      distances <- c(
        dist(rbind(divider_end, arc_start)),  # divider_end to arc_start
        dist(rbind(divider_end, arc_end)),    # divider_end to arc_end
        dist(rbind(divider_start, arc_start)), # divider_start to arc_start
        dist(rbind(divider_start, arc_end))   # divider_start to arc_end
      )
      
      min_gap <- which.min(distances)
      
      # Create closing line for the actual gap
      if (min_gap == 1) {
        gap_line <- st_linestring(rbind(divider_end, arc_start))
        ordered_coords <- rbind(divider_coords, arc_coords)
      } else if (min_gap == 2) {
        gap_line <- st_linestring(rbind(divider_end, arc_end))
        ordered_coords <- rbind(divider_coords, arc_coords[nrow(arc_coords):1, ])
      } else if (min_gap == 3) {
        gap_line <- st_linestring(rbind(divider_start, arc_start))
        ordered_coords <- rbind(divider_coords[nrow(divider_coords):1, ], arc_coords)
      } else {
        gap_line <- st_linestring(rbind(divider_start, arc_end))
        ordered_coords <- rbind(divider_coords[nrow(divider_coords):1, ], arc_coords[nrow(arc_coords):1, ])
      }
      
      # Close the ring with only the gap line
      coords_closed <- rbind(ordered_coords, ordered_coords[1, ])
      polygon <- st_polygon(list(as.matrix(coords_closed)))
      polygon <- st_sfc(polygon, crs = st_crs(divider))
      
      return(polygon)
    }
    
    
    arc1_space <- make_arc_space(divider_line, arc1_line)
    arc2_space <- make_arc_space(divider_line, arc2_line)
    
    # --- Step 4. Check which space the site lies within
    inside_arc1 <- as.logical(st_within(site_sf, arc1_space, sparse = FALSE)[,1])
    inside_arc2 <- as.logical(st_within(site_sf, arc2_space, sparse = FALSE)[,1])
    
    # --- Step 5. Decide which arc is correct
    if (inside_arc1 && !inside_arc2) {
      chosen_arc_line <- arc1_line
      chosen_arc_col <- "red"
      chosen_arc_name <- "arc1"
    } else if (inside_arc2 && !inside_arc1) {
      chosen_arc_line <- arc2_line
      chosen_arc_col <- "purple"
      chosen_arc_name <- "arc2"
    } else {
      # fallback — pick closer one
      d1 <- st_distance(site_sf, arc1_line)
      d2 <- st_distance(site_sf, arc2_line)
      if (d1 < d2) {
        chosen_arc_line <- arc1_line
        chosen_arc_col <- "red"
        chosen_arc_name <- "arc1 (closest)"
      } else {
        chosen_arc_line <- arc2_line
        chosen_arc_col <- "purple"
        chosen_arc_name <- "arc2 (closest)"
      }
    }
    
    cat("Chosen arc:", chosen_arc_name, "\n")
    
    # Create visual labels based on which arc was chosen
    arc1_label <- if (grepl("arc1", chosen_arc_name)) "Arc1 (OUT, chosen)" else "Arc1 (OUT)"
    arc2_label <- if (grepl("arc2", chosen_arc_name)) "Arc2 (IN, chosen)" else "Arc2 (IN)"
    
    # Assume densified_coords goes from ptA to ptB
    # Assume arc_pts originally goes from ptA to ptB (so we need to reverse it)
    
    # --- Build polygon combining the segment and the chosen arc ---
    arc_pts <- if (grepl("arc1", chosen_arc_name)) arc1dat$arc else arc2dat$arc
    
    # 1. Reverse arc_pts if it starts same as segment
    if (all(arc_pts[1, ] == densified_coords[1, ])) {
      arc_pts <- arc_pts[nrow(arc_pts):1, , drop = FALSE]
    }
    
    # 2. Remove duplicate join point if exists
    if (all(densified_coords[nrow(densified_coords), ] == arc_pts[1, ])) {
      arc_pts <- arc_pts[-1, , drop = FALSE]
    }
    
    # 3. Combine segment and arc
    poly_coords <- rbind(densified_coords, arc_pts)
    
    # 4. Close polygon if not already closed
    if (!all(poly_coords[1, ] == poly_coords[nrow(poly_coords), ])) {
      poly_coords <- rbind(poly_coords, poly_coords[1, ])
    }
    
    
    # 5. Create AOI polygon
    vegetation_aoi <- st_sfc(st_polygon(list(poly_coords)), crs = st_crs(nearest_poly))
    
    # Now you can plot(vegetation_aoi, add=TRUE)
    # Plot
    tmap::tmap_mode("plot")
    # Gather all coordinate matrices from lines/arcs
    arc1_coords <- sf::st_coordinates(arc1_line)
    arc2_coords <- sf::st_coordinates(arc2_line)
    seg_coords  <- sf::st_coordinates(seg_line)
    
    # Combine all into one matrix
    all_coords <- rbind(arc1_coords, arc2_coords, seg_coords)
    all_points <- st_sfc(lapply(1:nrow(all_coords), function(i) st_point(all_coords[i,1:2])), crs=st_crs(nearest_poly))
    all_points <- st_union(all_points) # Union of all points
    
    # Add to the geometry list
    all_geom <- list(
      st_geometry(nearest_poly),
      st_geometry(arc1_line),
      st_geometry(arc2_line),
      st_geometry(seg_line),
      st_geometry(ptA_sf),
      st_geometry(ptB_sf),
      all_points
    )
    all_union <- st_union(do.call("c" , all_geom))
    bbox_arc <- st_bbox(all_union)
    
    # Expand margin if you want
    expand_bbox <- function(bbox_arc, margin = 0.10) {
      x_extra <- (bbox_arc["xmax"] - bbox_arc["xmin"]) * margin
      y_extra <- (bbox_arc["ymax"] - bbox_arc["ymin"]) * margin
      bbox_arc["xmin"] <- bbox_arc["xmin"] - x_extra
      bbox_arc["xmax"] <- bbox_arc["xmax"] + x_extra
      bbox_arc["ymin"] <- bbox_arc["ymin"] - y_extra
      bbox_arc["ymax"] <- bbox_arc["ymax"] + y_extra
      return(bbox_arc)
    }
    
    bbox_arcExt<- expand_bbox(bbox_arc, 0.15)
    
    Cairo::CairoPNG(file.path(out_dir,"PLot_SegmentLine_Arc.png"), width=900, height=700)
    print( 
      tm_shape(nearest_poly, bbox = bbox_arcExt) + tm_borders(col="grey", lwd=2) +
        tm_shape(site_sf) + tm_dots(col="yellow", size=0.3) +
        tm_shape(seg_line) + tm_lines(col="blue", lwd=3) +
        tm_shape(arc1_line) + tm_lines(col="red", lwd=2) +
        tm_shape(arc2_line) + tm_lines(col="purple", lwd=2, lty=2) +
        tm_shape(chosen_arc_line) + tm_lines(col=chosen_arc_col, lwd=4) +
        tm_shape(ptA_sf) + tm_dots(col="black", size=0.15) +
        tm_shape(ptB_sf) + tm_dots(col="black", size=0.15) +
        tm_shape(seg_mid_sf) + tm_dots(col="orange", size=0.2) +
        tm_shape(arc1_mid_sf) + tm_dots(col="red", size=0.18) +
        tm_shape(arc2_mid_sf) + tm_dots(col="purple", size=0.18) +
        tm_shape(arc1_mid_sf) + tm_text(text = arc1_label, size=1.1, col="red", ymod=0.8) +
        tm_shape(arc2_mid_sf) + tm_text(text = arc2_label, size=1.1, col="purple", ymod=-0.8) +
        tm_shape(st_sfc(st_linestring(rbind(seg_mid, arc1dat$midpoint)), crs=st_crs(nearest_poly))) +
        tm_lines(col="red", lwd=2, lty=3) +
        tm_shape(st_sfc(st_linestring(rbind(seg_mid, arc2dat$midpoint)), crs=st_crs(nearest_poly))) +
        tm_lines(col="purple", lwd=2, lty=3) +
        tm_title("Red = Arc1 (outward), Purple = Arc2 (inward)\nDashed lines: midpoint-to-midpoint distances") +
        tm_check_fix()
    ) 
    dev.off()
    # Optional: intersection check and bulge correction
    arc_dense <- arc_pts[2:(nrow(arc_pts) - 1), , drop = FALSE]
    arc_sample <- st_as_sf(data.frame(x = arc_dense[,1], y = arc_dense[,2]),
                           coords = c("x", "y"), crs = st_crs(nearest_poly))
    within_check <- st_within(arc_sample, nearest_poly, sparse = FALSE)[,1]
    proportion_inside <- sum(within_check) / nrow(arc_sample)
    intersects <- proportion_inside > 0.1
    # if (intersects) {
    #   message("    Semicircle AOI intersects polygon — applying bulge correction.")
    #   vegetation_aoi <- bulge_arc_create(
    #     ptA = ptA,
    #     ptB = ptB,
    #     seg_unit = seg_unit,
    #     midpoint = midpoint,
    #     radius = radius,
    #     site_coords = st_coordinates(site_sf)[1, ],
    #     crs = st_crs(nearest_poly),
    #     max_bulge = 50
    #   )
    # }
    
    st_write(vegetation_aoi, aoi_path, delete_dsn = TRUE)
    
    
    ##############################################################################
    ################ WIDTH extractionin this case ################################
    ##############################################################################
    # Split boundary at centerline endpoints ----
    poly_bound <- st_boundary(nearest_poly)
    boundary_coords <- st_coordinates(poly_bound)[, 1:2]
    n <- nrow(boundary_coords)
    # Remove duplicate last point if present
    if (all(boundary_coords[1, ] == boundary_coords[n, ])) {
      boundary_coords <- boundary_coords[-n, ]
      n <- n - 1
    }
    
    line_length<-15000
    transect_length = 15000
    
    nearest_line <- st_nearest_points(site_sf, poly_bound)
    nearest_coords <- st_coordinates(nearest_line)
    site_coords <- as.numeric(nearest_coords[1, ])
    boundary_coords <- as.numeric(nearest_coords[2, ])
    
    # Calculate distance to nearest polygon boundary
    site_to_boundary_dist <- as.numeric(st_distance(site_sf, poly_bound))
    
    dir_vector <- if (inside) site_coords - boundary_coords else boundary_coords - site_coords
    dir_magnitude <- sqrt(sum(dir_vector^2))
    
    if (dir_magnitude == 0) {
      cat("📍 Site is exactly on the polygon boundary. Using boundary tangent for direction vector...\n")
      
      boundary_coords_all <- st_coordinates(poly_bound)
      distances <- sqrt((boundary_coords_all[,1] - site_coords[1])^2 + (boundary_coords_all[,2] - site_coords[2])^2)
      closest_idx <- which.min(distances)
      
      idx1 <- max(closest_idx - 1, 1)
      idx2 <- min(closest_idx + 1, nrow(boundary_coords_all))
      
      pt1_tmp <- boundary_coords_all[idx1, 1:2]
      pt2_tmp <- boundary_coords_all[idx2, 1:2]
      
      tangent_vector <- as.numeric(pt2_tmp - pt1_tmp)
      tangent_vector <- tangent_vector / sqrt(sum(tangent_vector^2))
      
      # Perpendicular vector
      dir_vector <- c(-tangent_vector[2], tangent_vector[1])
      dir_vector <- as.numeric(dir_vector)
    } else {
      dir_vector <- dir_vector / dir_magnitude
    }
    
    
    cat("STEP 5: Create centerline...\n")
    # Step 3: Create centerline
    pt1 <- boundary_coords + dir_vector * line_length
    pt2 <- boundary_coords - dir_vector * line_length
    centerline <- st_sfc(st_linestring(rbind(pt1, pt2)), crs = st_crs(site_sf))
    
    cat("STEP 6: Clip centerline to polygon and extract valid segment...\n")
    # --- Helper: rotate a linestring around a point (site) ---
    rotate_linestring <- function(linestring, angle_deg, origin) {
      angle_rad <- angle_deg * pi / 180
      coords <- st_coordinates(linestring)[, 1:2]
      coords_centered <- t(t(coords) - origin)
      rot_matrix <- matrix(
        c(cos(angle_rad), -sin(angle_rad), sin(angle_rad), cos(angle_rad)),
        nrow = 2
      )
      coords_rotated <- t(rot_matrix %*% t(coords_centered))
      coords_new <- t(t(coords_rotated) + origin)
      st_sfc(st_linestring(coords_new), crs = st_crs(linestring))
    }
    
    origin <- as.numeric(st_coordinates(site_sf)[1, 1:2])
    angles_to_try <- c(0, 25, -25, 50, -50, 75, -75, 100, -100, 125, -125, 150, -150)
    found <- FALSE
    
    for (angle in angles_to_try) {
      # Rotate the *original* full-length centerline
      rotated_line <- rotate_linestring(centerline, angle, origin)
      # Intersect with polygon to get internal segment(s)
      clipped_segments <- st_intersection(rotated_line, nearest_poly)
      clipped_segments <- st_cast(clipped_segments, "LINESTRING")
      if (length(clipped_segments) < 1) next
      # Pick the segment closest to the site
      if (length(clipped_segments) > 1) {
        dists <- st_distance(clipped_segments, site_sf)
        best_idx <- which.min(dists)
        candidate_clipped <- clipped_segments[best_idx]
      } else {
        candidate_clipped <- clipped_segments
      }
      # Check number of crossings with boundary
      crossings <- st_intersection(candidate_clipped, poly_bound)
      cross_coords <- st_coordinates(st_cast(crossings, "POINT"))
      if (nrow(cross_coords) >= 2) {
        found <- TRUE
        final_clipped_centerline <- candidate_clipped
        dmat <- as.matrix(dist(cross_coords[, 1:2]))
        furthest <- which(dmat == max(dmat), arr.ind = TRUE)[1, ]
        entry_pt <- cross_coords[furthest[1], 1:2]
        exit_pt  <- cross_coords[furthest[2], 1:2]
        intersection_coords <- rbind(entry_pt, exit_pt)
        entry_sf <- st_sfc(st_point(entry_pt), crs = st_crs(candidate_clipped))
        exit_sf  <- st_sfc(st_point(exit_pt), crs = st_crs(candidate_clipped))
        cat(sprintf("✓ Found valid clipped centerline at angle %d degrees\n", angle))
        break
      }
    }
    
    if (!found) stop("❌ No clipped centerline segment found crossing both banks.")
    
    clipped_centerline <- final_clipped_centerline  # For compatibility with rest of script
    
    cat("STEP 6: Plot 1 — Centerline and Intersection Points...\n")
    x_range <- range(c(site_coords[1], intersection_coords[,1]))
    y_range <- range(c(site_coords[2], intersection_coords[,2]))
    x_margin <- diff(x_range) * 0.1
    y_margin <- diff(y_range) * 0.1
    
    Cairo::CairoPNG(file.path(out_dir, "plot1_centerline.png"), width = 800, height = 600)
    plot(clipped_centerline, col = "green", lwd = 2, main = "Detailed View: Centerline and Intersections",
         xlim = c(x_range[1] - x_margin, x_range[2] + x_margin),
         ylim = c(y_range[1] - y_margin, y_range[2] + y_margin))
    points(st_coordinates(site_sf), col = "red", pch = 19, cex = 1.5, lwd = 2)
    text(site_coords[1], site_coords[2], labels = "Site", pos = 4, col = "red")
    points(intersection_coords, col = c("blue", "orange"), pch = 19, cex = 1.5)
    text(intersection_coords[,1], intersection_coords[,2], labels = c("Point 1", "Point 2"), pos = 3, col = c("blue", "orange"))
    dev.off()
    
    
    cat("STEP 7: Calculate midpoint_coords and build transect...\n")
    midpoint_geom <- st_line_sample(clipped_centerline, sample = 0.5)
    midpoint_coords <- st_coordinates(midpoint_geom)[1, 1:2]
    
    cat("STEP 7: Plot 2 — Add Midpoint...\n")
    Cairo::CairoPNG(file.path(out_dir, "plot2_midpoint_added.png"), width = 800, height = 600)
    plot(centerline, col = "green", lwd = 2, main = "Midpoint on Centerline",
         xlim = c(x_range[1] - x_margin, x_range[2] + x_margin),
         ylim = c(y_range[1] - y_margin, y_range[2] + y_margin))
    points(st_coordinates(site_sf), col = "red", pch = 19, cex = 1.5, lwd = 2)
    points(intersection_coords, col = c("blue", "orange"), pch = 19, cex = 1.5)
    points(midpoint_coords[1], midpoint_coords[2], col = "black", pch = 4, cex = 2)
    text(midpoint_coords[1], midpoint_coords[2], "Midpoint", pos = 3, col = "black")
    dev.off()
    
    cat("STEP 8: Create transect...\n")
    
    deg_to_rad <- function(degrees) degrees * pi / 180
    
    create_transect <- function(perp_vec, angle_deg = 0) {
      angle_rad <- deg_to_rad(angle_deg)
      rotation_matrix <- matrix(c(cos(angle_rad), -sin(angle_rad), sin(angle_rad), cos(angle_rad)), nrow = 2)
      rotated_vec <- as.vector(rotation_matrix %*% perp_vec)
      transect_endpoints <- rbind(
        midpoint_coords - rotated_vec * transect_length,
        midpoint_coords + rotated_vec * transect_length
      )
      st_sfc(st_linestring(transect_endpoints), crs = st_crs(site_sf))
    }
    
    # Calculate perp vector
    samples <- st_line_sample(clipped_centerline, sample = c(0.495, 0.505))
    sample_coords <- st_coordinates(samples)
    tangent_vector <- sample_coords[2, 1:2] - sample_coords[1, 1:2]
    tangent_vector <- tangent_vector / sqrt(sum(tangent_vector^2))
    perp_vector <- c(-tangent_vector[2], tangent_vector[1])
    perp_vector <- perp_vector / sqrt(sum(perp_vector^2))
    
    # Try 0°, +25°, -25°
    angles_to_try <- c(0, 25, -25)
    transect <- NULL
    intersections <- NULL
    closest_left <- closest_right <- NULL
    
    for (angle in angles_to_try) {
      temp_transect <- create_transect(perp_vector, angle_deg = angle)
      intersections_temp <- st_intersection(temp_transect, poly_bound)
      intersections_temp <- st_cast(intersections_temp, "POINT")
      
      if (length(intersections_temp) >= 2) {
        ti_coords <- st_coordinates(intersections_temp)
        vecs <- ti_coords[, 1:2] - matrix(midpoint_coords[1:2], nrow = nrow(ti_coords), ncol = 2, byrow = TRUE)
        dot_products <- vecs[,1] * perp_vector[1] + vecs[,2] * perp_vector[2]
        side <- ifelse(dot_products < 0, "Left", "Right")
        distances <- sqrt(rowSums(vecs^2))
        df <- data.frame(x = ti_coords[,1], y = ti_coords[,2], side, distance = distances)
        
        if ("Left" %in% df$side && "Right" %in% df$side) {
          closest_left <- df[df$side == "Left", ][which.min(df$distance[df$side == "Left"]), ]
          closest_right <- df[df$side == "Right", ][which.min(df$distance[df$side == "Right"]), ]
          transect <- temp_transect
          intersections <- intersections_temp
          cat(paste("✓ Using transect with", angle, "degrees — 1 left & 1 right point found\n"))
          break
        } else {
          cat(paste("✗", angle, "degrees: Only one-sided or no valid points\n"))
        }
      } else {
        cat(paste("✗", angle, "degrees: Only", length(intersections_temp), "intersection(s)\n"))
      }
    }
    
    if (is.null(transect)) stop("❌ No valid transect with 1 left and 1 right intersection found.")
    
    
    cat("STEP 8: Plot 3 — Centerline and Transect...\n")
    Cairo::CairoPNG(file.path(out_dir, "plot_centerline_transect.png"), width = 800, height = 600)
    plot(st_geometry(nearest_poly), col = NA, border = "black", main = "Centerline & Transect")
    plot(clipped_centerline, add = TRUE, col = "green", lwd = 2)
    plot(transect, add = TRUE, col = "blue", lwd = 2)
    points(site_coords[1], site_coords[2], col = "red", pch = 19)
    points(midpoint_coords[1], midpoint_coords[2], col = "black", pch = 4, cex = 2)
    dev.off()
    
    
    cat("STEP 10: Plot 4 — Transect and Intersections...\n")
    Cairo::CairoPNG(file.path(out_dir, "plot_transect_intersections.png"), width = 800, height = 600)
    plot(st_geometry(nearest_poly), col = NA, border = "black", main = "Transect Intersections")
    plot(transect, add = TRUE, col = "blue", lwd = 2)
    points(midpoint_coords[1], midpoint_coords[2], col = "red", pch = 19, cex = 2)
    if (!is.null(closest_left)) {
      points(closest_left$x, closest_left$y, col = "purple", pch = 19, cex = 2)
      text(closest_left$x, closest_left$y, "Left", pos = 3, col = "purple")
    }
    if (!is.null(closest_right)) {
      points(closest_right$x, closest_right$y, col = "orange", pch = 19, cex = 2)
      text(closest_right$x, closest_right$y, "Right", pos = 3, col = "orange")
    }
    dev.off()
    
    cat("STEP 11: Plot 5 — All Elements Combined...\n")
    all_x <- c(site_coords[1], intersection_coords[,1], closest_left$x, closest_right$x, midpoint_coords[1])
    all_y <- c(site_coords[2], intersection_coords[,2], closest_left$y, closest_right$y, midpoint_coords[2])
    x_range <- range(all_x)
    y_range <- range(all_y)
    x_margin <- diff(x_range) * 0.1
    y_margin <- diff(y_range) * 0.1
    
    Cairo::CairoPNG(file.path(out_dir, "plot5_all_elements.png"), width = 800, height = 600)
    plot(x = NA, y = NA, type = "n", xlim = c(x_range[1] - x_margin, x_range[2] + x_margin),
         ylim = c(y_range[1] - y_margin, y_range[2] + y_margin),
         xlab = "X Coordinate", ylab = "Y Coordinate", main = "Detailed View: All Elements")
    lines(st_coordinates(transect), col = "blue", lwd = 2)
    lines(st_coordinates(clipped_centerline), col = "green", lwd = 2)
    points(st_coordinates(site_sf), col = "red", pch = 19, cex = 2)
    text(site_coords[1], site_coords[2], labels = "Site", pos = 4, col = "red")
    points(intersection_coords, col = c("orange", "purple"), pch = 19, cex = 1.5)
    text(intersection_coords[,1], intersection_coords[,2], labels = c("Point 1", "Point 2"), pos = 3, col = c("orange", "purple"))
    points(x = c(closest_left$x, closest_right$x), y = c(closest_left$y, closest_right$y), col = c("green", "blue"), pch = 19, cex = 1.5)
    text(x = c(closest_left$x, closest_right$x), y = c(closest_left$y, closest_right$y), labels = c("Point 3 (Left)", "Point 4 (Right)"), pos = 3, col = c("green", "blue"))
    points(midpoint_coords[1], midpoint_coords[2], col = "red", pch = 19, cex = 2)
    text(midpoint_coords[1], midpoint_coords[2], "Midpoint", pos = 3, col = "red")
    
    dev.off()
    
    cat("STEP 11: Create bounding box with key points...\n")
    points_of_interest <- st_sfc(
      st_point(site_coords[1:2]),
      st_point(c(closest_left$x, closest_left$y)),
      st_point(c(closest_right$x, closest_right$y)),
      st_point(entry_pt[1:2]),
      st_point(exit_pt[1:2])
    )
    points_of_interest <- st_set_crs(points_of_interest, st_crs(site_sf))
    bbox_polygon <- st_as_sfc(st_bbox(points_of_interest), crs = st_crs(site_sf))
    
    aoi_crop <- st_intersection(bbox_polygon, nearest_poly)
    
    Cairo::CairoPNG(file.path(out_dir, "plot_bounding_box.png"), width = 800, height = 600)
    plot(st_geometry(bbox_polygon), col = 'red', main = "Bounding Box with Points")
    plot(points_of_interest, add = TRUE, col = c("blue", "green", "yellow", "purple", "orange"), pch = 20, cex = 1.5)
    dev.off()
    
    library(sf)
    library(terra)
    library(raster)
    library(gdistance)
    library(units)
    
    aoi_polygons <- st_collection_extract(aoi_crop, "POLYGON")
    
    #Step 1: Find nearest polygon
    
    if (length(aoi_polygons) == 0) {
      warning("❌ No polygon geometries extracted from AOI intersection.")
      return(NULL)
    }
    
    # Choose the largest if needed
    largest_polygon <- aoi_polygons[which.max(st_area(aoi_polygons))]
    # Step 2: Bounding box expanded
    bbox <- st_bbox(points_of_interest)
    bbox_expanded <- bbox
    bbox_expanded[c("xmin", "xmax")] <- bbox_expanded[c("xmin", "xmax")] + c(-50, 50)
    bbox_expanded[c("ymin", "ymax")] <- bbox_expanded[c("ymin", "ymax")] + c(-50, 50)
    bbox_polygon <- st_as_sfc(st_bbox(bbox_expanded), crs = st_crs(points_of_interest))
    
    # Step 3: Crop and extract largest polygon
    cropped_polygon <- st_intersection(bbox_polygon, nearest_poly)
    aoi_polygons <- st_collection_extract(aoi_crop, "POLYGON")
    areas <- st_area(cropped_polygon)
    largest_polygon <- aoi_polygons[which.max(st_area(aoi_polygons))]
    
    closed_poly_boundary <- st_boundary(largest_polygon)
    
    Cairo::CairoPNG(file.path(out_dir, "plot7_AOIPolygon.png"), width = 800, height = 600)
    plot(st_geometry(largest_polygon), col = "lightblue", main = "Largest Polygon")
    plot(st_geometry(points_of_interest), add = TRUE, col = "red", pch = 19)
    dev.off()
    
    # Step 4: Estimate channel width from distance raster near the site
    
    cat("STEP 12: Estimating channel width using densified points near midpoint only...\n")
    # Convert inputs
    poly_vect       <- terra::vect(largest_polygon)
    boundary_vect   <- terra::vect(closed_poly_boundary)
    centerline_vect <- terra::vect(clipped_centerline)
    transect_vect   <- terra::vect(transect)
    
    # Clip centerline and transect to polygon interior
    centerline_clipped <- terra::intersect(centerline_vect, poly_vect)
    transect_clipped   <- terra::intersect(transect_vect, poly_vect)
    
    # Densify the clipped lines every 1 meter
    centerline_dense <- terra::densify(centerline_clipped, interval = 1)
    transect_dense   <- terra::densify(transect_clipped, interval = 1)
    
    # Convert densified lines to points
    centerline_pts <- terra::as.points(centerline_dense)
    transect_pts   <- terra::as.points(transect_dense)
    
    # Combine all points
    all_pts <- rbind(centerline_pts, transect_pts)
    
    # Convert to sf to spatially filter by distance to midpoint
    midpoint_pt <- st_sfc(st_point(midpoint_coords), crs = st_crs(site_sf))
    centerline_length <- st_length(st_geometry(clipped_centerline))
    buffer_radius <- as.numeric(centerline_length) / 2
    midpoint_buffer <- st_buffer(midpoint_pt, dist = buffer_radius)
    
    # Convert densified points to sf format
    all_pts_df <- as.data.frame(terra::crds(all_pts))
    all_pts_sf <- st_as_sf(all_pts_df, coords = c("x", "y"), crs = st_crs(site_sf))
    
    # Filter points within the midpoint buffer
    pts_in_buffer <- all_pts_sf[st_intersects(all_pts_sf, midpoint_buffer, sparse = FALSE), ]
    
    # If no points in buffer, fallback to all points
    if (nrow(pts_in_buffer) == 0) {
      warning("⚠️ No points found within midpoint buffer — falling back to all densified points.")
      pts_in_buffer <- all_pts_sf
    }
    
    # Convert to terra SpatVector for distance calculation
    pts_vect <- terra::vect(pts_in_buffer)
    
    # Compute distances to polygon boundary
    dists <- terra::distance(pts_vect, boundary_vect)
    
    # Get maximum
    max_idx <- which.max(dists)
    max_dist <- dists[max_idx]
    max_point <- pts_vect[max_idx]
    
    # Estimate channel width
    estimated_channel_width <- max_dist * 2
    
    cat("✅ Estimated channel width (within buffer):", round(estimated_channel_width, 2), "meters\n")
    library(terra)
    library(sf)
    
    # Assume max_point is a SpatVector with 1 point
    # boundary_vect is the polygon boundary (MULTILINESTRING)
    max_point_sf <- st_as_sf(as.data.frame(terra::crds(max_point)), coords = c("x", "y"), crs = st_crs(site_sf))
    # Convert boundary to sf LINESTRING if needed
    boundary_sf <- st_as_sf(boundary_vect)
    # Find nearest boundary point
    nearest <- st_nearest_points(max_point_sf, boundary_sf)
    # This is a LINESTRING from max_point to nearest point on boundary
    # Or, get coordinates:
    nearest_point_coords <- st_coordinates(nearest)[2, ]
    nearest_point_sf <- st_sfc(st_point(nearest_point_coords), crs = st_crs(site_sf))
    # Create a LINESTRING for the Shortest distance line
    width_line <- st_sfc(st_linestring(rbind(st_coordinates(max_point_sf), nearest_point_coords)), crs = st_crs(site_sf))
    
    # Shortest distance to Site boundary
    # Get coordinates of the boundary
    boundary_coords <- st_coordinates(poly_bound)[, 1:2]
    boundary_points <- st_sfc(lapply(1:nrow(boundary_coords), function(i) st_point(boundary_coords[i, ])), crs = st_crs(site_sf))
    boundary_points_sf <- st_sf(geometry = boundary_points)
    # Find the closest boundary point to the site
    dists_to_site <- st_distance(site_sf, boundary_points_sf)
    min_idx <- which.min(dists_to_site)
    closest_boundary_point <- boundary_points_sf[min_idx, ]
    # Convert max_point to sf POINT if not already
    max_point_sf <- st_as_sf(as.data.frame(terra::crds(max_point)), coords = c("x", "y"), crs = st_crs(site_sf))
    # Create a LINESTRING from max_point to closest boundary point
    width_line_to_site <- st_sfc(
      st_linestring(rbind(
        st_coordinates(max_point_sf), 
        st_coordinates(closest_boundary_point)
      )),
      crs = st_crs(site_sf)
    )
    
    # Optional plot
    Cairo::CairoPNG(file.path(out_dir, "plot_distance_raster_estimate_filtered.png"), width = 900, height = 700)
    plot(poly_vect, main = "Channel Width Estimation (Filtered)")
    lines(centerline_clipped, col = "red", lwd = 2)
    lines(transect_clipped, col = "green", lwd = 2)
    lines(st_coordinates(midpoint_buffer), add = TRUE, col= "orange", lwd = 2)
    points(pts_vect, col = "gray40", pch = 20, cex = 0.6)
    points(max_point, col = "blue", pch = 19, cex = 1.5)
    text(max_point, labels = paste0("Max dist = ", round(max_dist, 2), " m"), 
         pos = 3, col = "blue", cex = 0.9)
    dev.off()
    
    ##############################################################################
    ################ End of WIDTH extractionin this case #########################
    ##############################################################################
    
    return(list(
      vegetation_aoi = vegetation_aoi,
      channel_width_m = estimated_channel_width
    ))
    
  }
  
  ## ========== CASE 3: GIANT polygon (buffer around boundary point) ==========
  
  message("Case 3: Site ", site_name, " in GIANT polygon — simple buffer AOI from boundary")
  aoi_created <- FALSE
  
  # --- 1. Extract all holes (interior rings) from nearest_poly
  geom <- st_geometry(nearest_poly)[[1]]
  holes <- geom[-1]
  
  if (length(holes) == 0) {
    # --- NO HOLES: Use outer boundary for AOI ---
    boundary <- st_boundary(nearest_poly)
    boundary_coords <- st_coordinates(boundary)[, 1:2]
    site_xy <- st_coordinates(site_sf)[1, ]
    dists_to_site <- sqrt((boundary_coords[,1] - site_xy[1])^2 +
                            (boundary_coords[,2] - site_xy[2])^2)
    nearest_idx <- which.min(dists_to_site)
    nearest_boundary_pt <- as.numeric(boundary_coords[nearest_idx, 1:2])
    boundary_pt <- st_sfc(st_point(nearest_boundary_pt), crs = st_crs(site_sf))
    
    radius <- 50
    aoi_buffer <- st_buffer(boundary_pt, dist = radius)
    # Optionally intersect with polygon to keep only the buffer inside the polygon
    aoi <- st_difference(aoi_buffer, nearest_poly)
    # --- If MULTIPOLYGON, keep part containing the boundary point, or closest to the site ---
    if (inherits(aoi, "sfc_MULTIPOLYGON") || length(aoi) > 1) {
      polys <- st_cast(aoi, "POLYGON")
      # Find the part whose centroid is closest to the site
      site_pt <- st_geometry(site_sf)
      centroids <- st_centroid(polys)
      dists <- as.numeric(st_distance(site_pt, centroids))
      aoi <- polys[which.min(dists)]
    }
    
    st_write(aoi, aoi_path, delete_dsn = TRUE)
    #return(aoi)
    aoi_created<-T
  }
  
  # --- YES HOLES: Your original logic ---
 if(!aoi_created){ 
   hole_polys <- lapply(holes, function(h) st_polygon(list(h)))
  hole_sfc <- st_sfc(hole_polys, crs = st_crs(nearest_poly))
  hole_sf <- st_sf(ID = seq_along(hole_sfc), geometry = hole_sfc)
  
  # --- (after extracting hole_sf) ---
  site_xy <- st_coordinates(site_sf)[1, ]
  
  # 1. Distance to closest hole
  if (nrow(hole_sf) > 0) {
    hole_centroids <- st_coordinates(st_centroid(hole_sf))
    dists_to_hole <- sqrt((hole_centroids[,1] - site_xy[1])^2 + (hole_centroids[,2] - site_xy[2])^2)
    closest_hole_idx <- which.min(dists_to_hole)
    closest_hole <- hole_sf[closest_hole_idx, ]
    min_dist_hole <- min(dists_to_hole)
  } else {
    min_dist_hole <- Inf
  }
  
  # 2. Distance to outer boundary
  boundary <- st_boundary(nearest_poly)
  boundary_coords <- st_coordinates(boundary)[, 1:2]
  dists_to_boundary <- sqrt((boundary_coords[,1] - site_xy[1])^2 + (boundary_coords[,2] - site_xy[2])^2)
  nearest_boundary_idx <- which.min(dists_to_boundary)
  nearest_boundary_pt <- as.numeric(boundary_coords[nearest_boundary_idx, 1:2])
  min_dist_boundary <- min(dists_to_boundary)
  
  # 3. Compare distances and branch logic
  if (min_dist_boundary < min_dist_hole) {
    # Use boundary for AOI creation
    message("Site is closer to outer boundary than any hole—using boundary for AOI")
    boundary_pt <- st_sfc(st_point(nearest_boundary_pt), crs = st_crs(site_sf))
    radius <- 50
    aoi_buffer <- st_buffer(boundary_pt, dist = radius)
    aoi <- st_difference(aoi_buffer, nearest_poly)
    # If MULTIPOLYGON, keep part closest to site
    if (inherits(aoi, "sfc_MULTIPOLYGON") || length(aoi) > 1) {
      polys <- st_cast(aoi, "POLYGON")
      centroids <- st_centroid(polys)
      dists <- as.numeric(st_distance(st_geometry(site_sf), centroids))
      aoi <- polys[which.min(dists)]
    }
    st_write(aoi, aoi_path, delete_dsn = TRUE)
    # return(aoi)
    aoi_created<-T
    
  } else{ 
  
  # --- 4 Find the closest boundary point on the hole
  hole_boundary <- st_boundary(closest_hole)
  boundary_coords <- st_coordinates(hole_boundary)[, 1:2]
  site_xy <- st_coordinates(site_sf)[1, ]
  dists_to_site <- sqrt((boundary_coords[,1] - site_xy[1])^2 +
                          (boundary_coords[,2] - site_xy[2])^2)
  nearest_idx <- which.min(dists_to_site)
  nearest_boundary_pt <- as.numeric(boundary_coords[nearest_idx, 1:2])
  boundary_pt <- st_sfc(st_point(nearest_boundary_pt), crs = st_crs(site_sf))
  
  # --- 4. Create a circular buffer at the nearest boundary point
  radius <- 50
  aoi_buffer <- st_buffer(boundary_pt, dist = radius)
  # 4. Make sure these are valid
  aoi_buffer <- st_make_valid(aoi_buffer)
  closest_hole <- st_make_valid(closest_hole)
  
  # 5. Remove (subtract) the closest hole polygon from the buffer, or intersect if not fully inside
  buffer_contains_hole <- st_contains(aoi_buffer, closest_hole, sparse = FALSE)[1,1]
  
  if (buffer_contains_hole) {
    # Buffer fully contains the hole — punch it out
    aoi <- st_difference(aoi_buffer, closest_hole)
    # Optionally, if AOI has multiple pieces, keep piece closest to site
    if (inherits(aoi, "sfc_MULTIPOLYGON") || length(aoi) > 1) {
      polys <- st_cast(aoi, "POLYGON")
      site_pt <- st_geometry(site_sf)
      centroids <- st_centroid(polys)
      dists <- as.numeric(st_distance(site_pt, centroids))
      aoi <- polys[which.min(dists)]
    }
  } else {
    # Buffer does NOT fully contain the hole, or hole is not truly a hole
    # Use intersection with main polygon to get AOI
    aoi <- st_intersection(aoi_buffer, closest_hole)
    # If MULTIPOLYGON, keep part containing the boundary point
    if (inherits(aoi, "sfc_MULTIPOLYGON") || length(aoi) > 1) {
      polys <- st_cast(aoi, "POLYGON")
      boundary_in_poly <- sapply(seq_along(polys), function(i) st_contains(polys[i], boundary_pt, sparse = FALSE)[1])
      if (any(boundary_in_poly)) {
        aoi <- polys[which(boundary_in_poly)]
      } else {
        areas <- sapply(polys, st_area)
        aoi <- polys[which.max(areas)]
      }
    }
  }
  
  # Save and return AOI (do this **after** the if/else)
  st_write(aoi, aoi_path, delete_dsn = TRUE)
  aoi_created<-T
  }
 }
  
  ##############################################################################
  ################ WIDTH extractionin this case ################################
  ##############################################################################
  # ---- 2. Split boundary at centerline endpoints ----
  poly_bound <- st_boundary(nearest_poly)
  boundary_coords <- st_coordinates(poly_bound)[, 1:2]
  n <- nrow(boundary_coords)
  # Remove duplicate last point if present
  if (all(boundary_coords[1, ] == boundary_coords[n, ])) {
    boundary_coords <- boundary_coords[-n, ]
    n <- n - 1
  }
  
  line_length<-15000
  transect_length = 15000
  
  nearest_line <- st_nearest_points(site_sf, poly_bound)
  nearest_coords <- st_coordinates(nearest_line)
  site_coords <- as.numeric(nearest_coords[1, ])
  boundary_coords <- as.numeric(nearest_coords[2, ])
  
  # Calculate distance to nearest polygon boundary
  site_to_boundary_dist <- as.numeric(st_distance(site_sf, poly_bound))
  
  dir_vector <- if (inside) site_coords - boundary_coords else boundary_coords - site_coords
  dir_magnitude <- sqrt(sum(dir_vector^2))
  
  if (dir_magnitude == 0) {
    cat("📍 Site is exactly on the polygon boundary. Using boundary tangent for direction vector...\n")
    
    boundary_coords_all <- st_coordinates(poly_bound)
    distances <- sqrt((boundary_coords_all[,1] - site_coords[1])^2 + (boundary_coords_all[,2] - site_coords[2])^2)
    closest_idx <- which.min(distances)
    
    idx1 <- max(closest_idx - 1, 1)
    idx2 <- min(closest_idx + 1, nrow(boundary_coords_all))
    
    pt1_tmp <- boundary_coords_all[idx1, 1:2]
    pt2_tmp <- boundary_coords_all[idx2, 1:2]
    
    tangent_vector <- as.numeric(pt2_tmp - pt1_tmp)
    tangent_vector <- tangent_vector / sqrt(sum(tangent_vector^2))
    
    # Perpendicular vector
    dir_vector <- c(-tangent_vector[2], tangent_vector[1])
    dir_vector <- as.numeric(dir_vector)
  } else {
    dir_vector <- dir_vector / dir_magnitude
  }
  
  
  cat("STEP 5: Create centerline...\n")
  # Step 3: Create centerline
  pt1 <- boundary_coords + dir_vector * line_length
  pt2 <- boundary_coords - dir_vector * line_length
  centerline <- st_sfc(st_linestring(rbind(pt1, pt2)), crs = st_crs(site_sf))
  
  cat("STEP 6: Clip centerline to polygon and extract valid segment...\n")
  # --- Helper: rotate a linestring around a point (site) ---
  rotate_linestring <- function(linestring, angle_deg, origin) {
    angle_rad <- angle_deg * pi / 180
    coords <- st_coordinates(linestring)[, 1:2]
    coords_centered <- t(t(coords) - origin)
    rot_matrix <- matrix(
      c(cos(angle_rad), -sin(angle_rad), sin(angle_rad), cos(angle_rad)),
      nrow = 2
    )
    coords_rotated <- t(rot_matrix %*% t(coords_centered))
    coords_new <- t(t(coords_rotated) + origin)
    st_sfc(st_linestring(coords_new), crs = st_crs(linestring))
  }
  
  origin <- as.numeric(st_coordinates(site_sf)[1, 1:2])
  angles_to_try <- c(0, 25, -25, 50, -50, 75, -75, 100, -100, 125, -125, 150, -150)
  found <- FALSE
  
  for (angle in angles_to_try) {
    # Rotate the *original* full-length centerline
    rotated_line <- rotate_linestring(centerline, angle, origin)
    # Intersect with polygon to get internal segment(s)
    
    # After your clipping or intersection step
    clipped_segments <- st_intersection(rotated_line, nearest_poly)
    
    # Check geometry type and handle accordingly
    geom_type <- unique(st_geometry_type(clipped_segments))
    
    if ("GEOMETRYCOLLECTION" %in% geom_type) {
      # Extract only LINESTRING parts if it's a collection
      clipped_segments <- st_collection_extract(clipped_segments, "LINESTRING")
      message("GeometryCollection detected — extracted LINESTRINGs.")
      
    } else if ("MULTILINESTRING" %in% geom_type) {
      # Cast to LINESTRING (splitting multi-parts)
      clipped_segments <- st_cast(clipped_segments, "LINESTRING")
      message("MULTILINESTRING detected — cast to LINESTRING.")
      
    } else if ("LINESTRING" %in% geom_type) {
      # Already good
      message("LINESTRING geometry — no changes needed.")
      
    } else {
      # Unexpected type (like POINT)
      warning("Unexpected geometry type: ", paste(geom_type, collapse = ", "))
      clipped_segments <- NULL
    }
    
    # Chose the correct linestring 
    
    if (length(clipped_segments) < 1) next
    # Pick the segment closest to the site
    if (length(clipped_segments) > 1) {
      dists <- st_distance(clipped_segments, site_sf)
      best_idx <- which.min(dists)
      candidate_clipped <- clipped_segments[best_idx]
    } else {
      candidate_clipped <- clipped_segments
    }
    # Check number of crossings with boundary
    crossings <- st_intersection(
      candidate_clipped,
      poly_bound
    )
    cross_coords <- st_coordinates(st_cast(crossings, "POINT"))
    if (nrow(cross_coords) >= 2) {
      found <- TRUE
      final_clipped_centerline <- candidate_clipped
      dmat <- as.matrix(dist(cross_coords[, 1:2]))
      furthest <- which(dmat == max(dmat), arr.ind = TRUE)[1, ]
      entry_pt <- cross_coords[furthest[1], 1:2]
      exit_pt  <- cross_coords[furthest[2], 1:2]
      intersection_coords <- rbind(entry_pt, exit_pt)
      entry_sf <- st_sfc(st_point(entry_pt), crs = st_crs(candidate_clipped))
      exit_sf  <- st_sfc(st_point(exit_pt), crs = st_crs(candidate_clipped))
      cat(sprintf("✓ Found valid clipped centerline at angle %d degrees\n", angle))
      break
    }
  }
  
  if (!found) stop("❌ No clipped centerline segment found crossing both banks.")
  
  clipped_centerline <- final_clipped_centerline  # For compatibility with rest of script
  
  cat("STEP 6: Plot 1 — Centerline and Intersection Points...\n")
  x_range <- range(c(site_coords[1], intersection_coords[,1]))
  y_range <- range(c(site_coords[2], intersection_coords[,2]))
  x_margin <- diff(x_range) * 0.1
  y_margin <- diff(y_range) * 0.1
  
  Cairo::CairoPNG(file.path(out_dir, "plot1_centerline.png"), width = 800, height = 600)
  plot(clipped_centerline, col = "green", lwd = 2, main = "Detailed View: Centerline and Intersections",
       xlim = c(x_range[1] - x_margin, x_range[2] + x_margin),
       ylim = c(y_range[1] - y_margin, y_range[2] + y_margin))
  points(st_coordinates(site_sf), col = "red", pch = 19, cex = 1.5, lwd = 2)
  text(site_coords[1], site_coords[2], labels = "Site", pos = 4, col = "red")
  points(intersection_coords, col = c("blue", "orange"), pch = 19, cex = 1.5)
  text(intersection_coords[,1], intersection_coords[,2], labels = c("Point 1", "Point 2"), pos = 3, col = c("blue", "orange"))
  dev.off()
  
  cat("STEP 7: Calculate midpoint_coords and build transect...\n")
  midpoint_geom <- st_line_sample(clipped_centerline, sample = 0.5)
  midpoint_coords <- st_coordinates(midpoint_geom)[1, 1:2]
  
  cat("STEP 7: Plot 2 — Add Midpoint...\n")
  Cairo::CairoPNG(file.path(out_dir, "plot2_midpoint_added.png"), width = 800, height = 600)
  plot(centerline, col = "green", lwd = 2, main = "Midpoint on Centerline",
       xlim = c(x_range[1] - x_margin, x_range[2] + x_margin),
       ylim = c(y_range[1] - y_margin, y_range[2] + y_margin))
  points(st_coordinates(site_sf), col = "red", pch = 19, cex = 1.5, lwd = 2)
  points(intersection_coords, col = c("blue", "orange"), pch = 19, cex = 1.5)
  points(midpoint_coords[1], midpoint_coords[2], col = "black", pch = 4, cex = 2)
  text(midpoint_coords[1], midpoint_coords[2], "Midpoint", pos = 3, col = "black")
  dev.off()
  
  cat("STEP 8: Create transect...\n")
  
  deg_to_rad <- function(degrees) degrees * pi / 180
  
  create_transect <- function(perp_vec, angle_deg = 0) {
    angle_rad <- deg_to_rad(angle_deg)
    rotation_matrix <- matrix(c(cos(angle_rad), -sin(angle_rad), sin(angle_rad), cos(angle_rad)), nrow = 2)
    rotated_vec <- as.vector(rotation_matrix %*% perp_vec)
    transect_endpoints <- rbind(
      midpoint_coords - rotated_vec * transect_length,
      midpoint_coords + rotated_vec * transect_length
    )
    st_sfc(st_linestring(transect_endpoints), crs = st_crs(site_sf))
  }
  
  # Calculate perp vector
  samples <- st_line_sample(clipped_centerline, sample = c(0.495, 0.505))
  sample_coords <- st_coordinates(samples)
  tangent_vector <- sample_coords[2, 1:2] - sample_coords[1, 1:2]
  tangent_vector <- tangent_vector / sqrt(sum(tangent_vector^2))
  perp_vector <- c(-tangent_vector[2], tangent_vector[1])
  perp_vector <- perp_vector / sqrt(sum(perp_vector^2))
  
  # Try 0°, +25°, -25°
  angles_to_try <- c(0, 25, -25, 50, -50, 75, -75, 100, -100, 125, -125, 150, -150)
  transect <- NULL
  intersections <- NULL
  closest_left <- closest_right <- NULL
  
  for (angle in angles_to_try) {
    temp_transect <- create_transect(perp_vector, angle_deg = angle)
    intersections_temp <- st_intersection(temp_transect, poly_bound)
    intersections_temp <- st_cast(intersections_temp, "POINT")
    
    if (length(intersections_temp) >= 2) {
      ti_coords <- st_coordinates(intersections_temp)
      vecs <- ti_coords[, 1:2] - matrix(midpoint_coords[1:2], nrow = nrow(ti_coords), ncol = 2, byrow = TRUE)
      dot_products <- vecs[,1] * perp_vector[1] + vecs[,2] * perp_vector[2]
      side <- ifelse(dot_products < 0, "Left", "Right")
      distances <- sqrt(rowSums(vecs^2))
      df <- data.frame(x = ti_coords[,1], y = ti_coords[,2], side, distance = distances)
      
      if ("Left" %in% df$side && "Right" %in% df$side) {
        closest_left <- df[df$side == "Left", ][which.min(df$distance[df$side == "Left"]), ]
        closest_right <- df[df$side == "Right", ][which.min(df$distance[df$side == "Right"]), ]
        transect <- temp_transect
        intersections <- intersections_temp
        cat(paste("✓ Using transect with", angle, "degrees — 1 left & 1 right point found\n"))
        break
      } else {
        cat(paste("✗", angle, "degrees: Only one-sided or no valid points\n"))
      }
    } else {
      cat(paste("✗", angle, "degrees: Only", length(intersections_temp), "intersection(s)\n"))
    }
  }
  
  if (is.null(transect)) stop("❌ No valid transect with 1 left and 1 right intersection found.")
  
  
  cat("STEP 8: Plot 3 — Centerline and Transect...\n")
  Cairo::CairoPNG(file.path(out_dir, "plot_centerline_transect.png"), width = 800, height = 600)
  plot(st_geometry(nearest_poly), col = NA, border = "black", main = "Centerline & Transect")
  plot(clipped_centerline, add = TRUE, col = "green", lwd = 2)
  plot(transect, add = TRUE, col = "blue", lwd = 2)
  points(site_coords[1], site_coords[2], col = "red", pch = 19)
  points(midpoint_coords[1], midpoint_coords[2], col = "black", pch = 4, cex = 2)
  dev.off()
  
  
  cat("STEP 10: Plot 4 — Transect and Intersections...\n")
  Cairo::CairoPNG(file.path(out_dir, "plot_transect_intersections.png"), width = 800, height = 600)
  plot(st_geometry(nearest_poly), col = NA, border = "black", main = "Transect Intersections")
  plot(transect, add = TRUE, col = "blue", lwd = 2)
  points(midpoint_coords[1], midpoint_coords[2], col = "red", pch = 19, cex = 2)
  if (!is.null(closest_left)) {
    points(closest_left$x, closest_left$y, col = "purple", pch = 19, cex = 2)
    text(closest_left$x, closest_left$y, "Left", pos = 3, col = "purple")
  }
  if (!is.null(closest_right)) {
    points(closest_right$x, closest_right$y, col = "orange", pch = 19, cex = 2)
    text(closest_right$x, closest_right$y, "Right", pos = 3, col = "orange")
  }
  dev.off()
  
  cat("STEP 11: Plot 5 — All Elements Combined...\n")
  all_x <- c(site_coords[1], intersection_coords[,1], closest_left$x, closest_right$x, midpoint_coords[1])
  all_y <- c(site_coords[2], intersection_coords[,2], closest_left$y, closest_right$y, midpoint_coords[2])
  x_range <- range(all_x)
  y_range <- range(all_y)
  x_margin <- diff(x_range) * 0.1
  y_margin <- diff(y_range) * 0.1
  
  Cairo::CairoPNG(file.path(out_dir, "plot5_all_elements.png"), width = 800, height = 600)
  plot(x = NA, y = NA, type = "n", xlim = c(x_range[1] - x_margin, x_range[2] + x_margin),
       ylim = c(y_range[1] - y_margin, y_range[2] + y_margin),
       xlab = "X Coordinate", ylab = "Y Coordinate", main = "Detailed View: All Elements")
  lines(st_coordinates(transect), col = "blue", lwd = 2)
  lines(st_coordinates(clipped_centerline), col = "green", lwd = 2)
  points(st_coordinates(site_sf), col = "red", pch = 19, cex = 2)
  text(site_coords[1], site_coords[2], labels = "Site", pos = 4, col = "red")
  points(intersection_coords, col = c("orange", "purple"), pch = 19, cex = 1.5)
  text(intersection_coords[,1], intersection_coords[,2], labels = c("Point 1", "Point 2"), pos = 3, col = c("orange", "purple"))
  points(x = c(closest_left$x, closest_right$x), y = c(closest_left$y, closest_right$y), col = c("green", "blue"), pch = 19, cex = 1.5)
  text(x = c(closest_left$x, closest_right$x), y = c(closest_left$y, closest_right$y), labels = c("Point 3 (Left)", "Point 4 (Right)"), pos = 3, col = c("green", "blue"))
  points(midpoint_coords[1], midpoint_coords[2], col = "red", pch = 19, cex = 2)
  text(midpoint_coords[1], midpoint_coords[2], "Midpoint", pos = 3, col = "red")
  dev.off()
  
  cat("STEP 11: Create bounding box with key points...\n")
  points_of_interest <- st_sfc(
    st_point(site_coords[1:2]),
    st_point(c(closest_left$x, closest_left$y)),
    st_point(c(closest_right$x, closest_right$y)),
    st_point(entry_pt[1:2]),
    st_point(exit_pt[1:2])
  )
  points_of_interest <- st_set_crs(points_of_interest, st_crs(site_sf))
  bbox_polygon <- st_as_sfc(st_bbox(points_of_interest), crs = st_crs(site_sf))
  
  aoi_crop <- st_intersection(bbox_polygon, nearest_poly)
  
  Cairo::CairoPNG(file.path(out_dir, "plot_bounding_box.png"), width = 800, height = 600)
  plot(st_geometry(bbox_polygon), col = 'red', main = "Bounding Box with Points")
  plot(points_of_interest, add = TRUE, col = c("blue", "green", "yellow", "purple", "orange"), pch = 20, cex = 1.5)
  dev.off()
  
  library(sf)
  library(terra)
  library(raster)
  library(gdistance)
  library(units)
  
  aoi_polygons <- st_collection_extract(aoi_crop, "POLYGON")
  
  #Step 1: Find nearest polygon
  
  if (length(aoi_polygons) == 0) {
    warning("❌ No polygon geometries extracted from AOI intersection.")
    return(NULL)
  }
  
  # Choose the largest if needed
  largest_polygon <- aoi_polygons[which.max(st_area(aoi_polygons))]
  # Step 2: Bounding box expanded
  bbox <- st_bbox(points_of_interest)
  bbox_expanded <- bbox
  bbox_expanded[c("xmin", "xmax")] <- bbox_expanded[c("xmin", "xmax")] + c(-50, 50)
  bbox_expanded[c("ymin", "ymax")] <- bbox_expanded[c("ymin", "ymax")] + c(-50, 50)
  bbox_polygon <- st_as_sfc(st_bbox(bbox_expanded), crs = st_crs(points_of_interest))
  
  # Step 3: Crop and extract largest polygon
  cropped_polygon <- st_intersection(bbox_polygon, nearest_poly)
  aoi_polygons <- st_collection_extract(aoi_crop, "POLYGON")
  # --- Place this code here! ---
  site_within <- aoi_polygons[st_contains(aoi_polygons, site_sf, sparse = FALSE), ]
  
  if (length(site_within) > 0) {
    chosen_poly <- site_within[which.max(st_area(site_within))]
  } else {
    site_intersects <- aoi_polygons[st_intersects(aoi_polygons, site_sf, sparse = FALSE), ]
    if (length(site_intersects) > 0) {
      chosen_poly <- site_intersects[which.max(st_area(site_intersects))]
    } else {
      centroids <- st_centroid(aoi_polygons)
      # Get minimum distance from site to each polygon boundary
      dists <- st_distance(st_geometry(aoi_polygons), site_sf)
      chosen_poly <- aoi_polygons[which.min(dists), ]
      
    }
  }
  
  largest_polygon <- chosen_poly
  closed_poly_boundary <- st_boundary(largest_polygon)
  
  Cairo::CairoPNG(file.path(out_dir, "plot7_AOIPolygon.png"), width = 800, height = 600)
  plot(st_geometry(largest_polygon), col = "lightblue", main = "Largest Polygon")
  plot(st_geometry(points_of_interest), add = TRUE, col = "red", pch = 19)
  dev.off()
  
  # Step 4: Estimate channel width from distance raster near the site
  
  cat("STEP 12: Estimating channel width using densified points near midpoint only...\n")
  # Convert inputs
  poly_vect       <- terra::vect(largest_polygon)
  boundary_vect   <- terra::vect(closed_poly_boundary)
  centerline_vect <- terra::vect(clipped_centerline)
  transect_vect   <- terra::vect(transect)
  
  # Clip centerline and transect to polygon interior
  centerline_clipped <- terra::intersect(centerline_vect, poly_vect)
  transect_clipped   <- terra::intersect(transect_vect, poly_vect)
  
  # Densify the clipped lines every 1 meter
  centerline_dense <- terra::densify(centerline_clipped, interval = 1)
  transect_dense   <- terra::densify(transect_clipped, interval = 1)
  
  # Convert densified lines to points
  centerline_pts <- terra::as.points(centerline_dense)
  transect_pts   <- terra::as.points(transect_dense)
  
  # Combine all points
  all_pts <- rbind(centerline_pts, transect_pts)
  
  # Convert to sf to spatially filter by distance to midpoint
  midpoint_pt <- st_sfc(st_point(midpoint_coords), crs = st_crs(site_sf))
  centerline_length <- st_length(st_geometry(clipped_centerline))
  buffer_radius <- as.numeric(centerline_length) / 2
  midpoint_buffer <- st_buffer(midpoint_pt, dist = buffer_radius)
  
  # Convert densified points to sf format
  all_pts_df <- as.data.frame(terra::crds(all_pts))
  all_pts_sf <- st_as_sf(all_pts_df, coords = c("x", "y"), crs = st_crs(site_sf))
  
  # Filter points within the midpoint buffer
  pts_in_buffer <- all_pts_sf[st_intersects(all_pts_sf, midpoint_buffer, sparse = FALSE), ]
  
  # If no points in buffer, fallback to all points
  if (nrow(pts_in_buffer) == 0) {
    warning("⚠️ No points found within midpoint buffer — falling back to all densified points.")
    pts_in_buffer <- all_pts_sf
  }
  
  # Convert to terra SpatVector for distance calculation
  pts_vect <- terra::vect(pts_in_buffer)
  
  # Compute distances to polygon boundary
  dists <- terra::distance(pts_vect, boundary_vect)
  
  # Get maximum
  max_idx <- which.max(dists)
  max_dist <- dists[max_idx]
  max_point <- pts_vect[max_idx]
  
  # Estimate channel width
  estimated_channel_width <- max_dist * 2
  
  cat("✅ Estimated channel width (within buffer):", round(estimated_channel_width, 2), "meters\n")
  library(terra)
  library(sf)
  
  # Assume max_point is a SpatVector with 1 point
  # boundary_vect is the polygon boundary (MULTILINESTRING)
  max_point_sf <- st_as_sf(as.data.frame(terra::crds(max_point)), coords = c("x", "y"), crs = st_crs(site_sf))
  # Convert boundary to sf LINESTRING if needed
  boundary_sf <- st_as_sf(boundary_vect)
  # Find nearest boundary point
  nearest <- st_nearest_points(max_point_sf, boundary_sf)
  # This is a LINESTRING from max_point to nearest point on boundary
  # Or, get coordinates:
  nearest_point_coords <- st_coordinates(nearest)[2, ]
  nearest_point_sf <- st_sfc(st_point(nearest_point_coords), crs = st_crs(site_sf))
  # Create a LINESTRING for the Shortest distance line
  width_line <- st_sfc(st_linestring(rbind(st_coordinates(max_point_sf), nearest_point_coords)), crs = st_crs(site_sf))
  
  # Shortest distance to Site boundary
  # Get coordinates of the boundary
  boundary_coords <- st_coordinates(poly_bound)[, 1:2]
  boundary_points <- st_sfc(lapply(1:nrow(boundary_coords), function(i) st_point(boundary_coords[i, ])), crs = st_crs(site_sf))
  boundary_points_sf <- st_sf(geometry = boundary_points)
  # Find the closest boundary point to the site
  dists_to_site <- st_distance(site_sf, boundary_points_sf)
  min_idx <- which.min(dists_to_site)
  closest_boundary_point <- boundary_points_sf[min_idx, ]
  # Convert max_point to sf POINT if not already
  max_point_sf <- st_as_sf(as.data.frame(terra::crds(max_point)), coords = c("x", "y"), crs = st_crs(site_sf))
  # Create a LINESTRING from max_point to closest boundary point
  width_line_to_site <- st_sfc(
    st_linestring(rbind(
      st_coordinates(max_point_sf), 
      st_coordinates(closest_boundary_point)
    )),
    crs = st_crs(site_sf)
  )
  
  # Optional plot
  Cairo::CairoPNG(file.path(out_dir, "plot_distance_raster_estimate_filtered.png"), width = 900, height = 700)
  plot(poly_vect, main = "Channel Width Estimation (Filtered)")
  lines(centerline_clipped, col = "red", lwd = 2)
  lines(transect_clipped, col = "green", lwd = 2)
  lines(st_coordinates(midpoint_buffer), add = TRUE, col= "orange", lwd = 2)
  points(pts_vect, col = "gray40", pch = 20, cex = 0.6)
  points(max_point, col = "blue", pch = 19, cex = 1.5)
  text(max_point, labels = paste0("Max dist = ", round(max_dist, 2), " m"), 
       pos = 3, col = "blue", cex = 0.9)
  dev.off()
  
  ##############################################################################
  ################ End of WIDTH extractionin this case #########################
  ##############################################################################
  return(list(
    vegetation_aoi = aoi,
    channel_width_m = estimated_channel_width # or NA, or buffer diameter
  ))  
  
}

