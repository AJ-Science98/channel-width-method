# TECHNICAL METHODS DESCRIPTION — CHANNEL WIDTH EXTRACTION PIPELINE
# (Based on your actual R functions and geometry workflow)

This document describes the precise mathematical and algorithmic procedure implemented in your channel-width extraction workflow. It reflects the real behaviour of your scripts, including AOI construction, centerline reconstruction, transect selection, and final width estimation. This is intended for publication-level documentation or a methods section.

================================================================================
1. INPUTS AND PRIMARY DATA
================================================================================

The workflow operates on:

• Binary NDVI-based water masks (value == 1 indicates water).
• A set of site coordinates (GPS points transformed to UTM).
• Polygonal water bodies extracted from the water mask.
• The nearest water polygon to a site controls the geometry branch (Case 1, 2, or 3).

All operations occur in a projected CRS (UTM), ensuring distance units are metres.

================================================================================
2. WATER POLYGON EXTRACTION
================================================================================

From the NDVI binary raster, polygons are created using:

    water_mask  = (ndvi == 1)
    water_poly  = as.polygons(water_mask, dissolve = TRUE)
    water_sf    = st_as_sf(water_poly)  → st_transform to UTM

These polygons represent channel-like regions. The nearest polygon to the site is found using:

    dist_vec = st_distance(site_sf, water_sf)
    nearest_poly = polygon with minimal distance

================================================================================
3. AOI (AREA OF INTEREST) GENERATION — THREE GEOMETRIC CASES
================================================================================

The AOI determines which part of the polygon is inspected for local width.

---------------------------
CASE 1 — Site OUTSIDE polygon (>100m)
---------------------------

If the site is not within 100 m of the polygon:

    AOI = circle of fixed radius R = 100 m centered at site

Mathematically:
    AOI = { x : ||x - site|| ≤ 100 }

This ensures a consistent buffer even when the channel mask does not reach the site.

---------------------------
CASE 2 — Site INSIDE SMALL polygon
---------------------------

This is the most complex and important case — used when the polygon resembles a well-defined channel.

It contains 4 mathematical stages:

---------------------------
(2A) CENTERLINE EXTRACTION
---------------------------

Your function `extract_channel_centerline()` computes an internal path representing the channel thalweg using graph-based pathfinding on the raster. The centerline is returned as a LINESTRING.

This centerline is used to anchor the AOI arc.

---------------------------
(2B) BOUNDARY ARC SELECTION
---------------------------

The boundary of the nearest polygon is:

    B = ∂Ω = st_boundary(nearest_poly)

Two endpoints of the centerline are projected onto B to find:

    p_start, p_end = closest boundary points to the centerline’s endpoints.

The boundary is then split into two possible arcs:

    arc1 = boundary path from p_start to p_end (forward)
    arc2 = boundary path from p_end to p_start (reverse)

Distance-to-site tests compute:

    d1 = min distance(site, arc1)
    d2 = min distance(site, arc2)

The arc closer to the site is chosen:

    arc_boundary = argmin(d1, d2)

This ensures AOI follows the correct bank segment nearest the site.

---------------------------
(2C) ARC DENSIFICATION + TRIMMING TO 100 m
---------------------------

The chosen arc is densified at ≈1 m spacing:

    arc_dense = segmentize(arc_boundary, dfMaxLength = 1)

The point on the arc closest to the site is found:

    nearest_idx = argmin ||arc_dense[i] - site||

Then a 100-m segment centred on that point is extracted. Length is computed as cumulative segment lengths L(s), and coordinates corresponding to s ∈ [−50, +50] m around the nearest point are selected.

---------------------------
(2D) SEMICIRCLE-LIKE AOI ARC CONSTRUCTION
---------------------------

Given two endpoints A and B of the trimmed arc, the midpoint M, and the perpendicular direction vector n, your algorithm solves for a circle with:

• Chord AB
• Desired offset distance D = 50 m from M
• Circle centre C positioned along ±n

Using geometry:

    chord = B − A
    |chord| = L
    half_chord = L/2
    height h = sqrt(D² − half_chord²)
    center C = midpoint(chord) ± n * h
    radius R = distance(C, A)

Two candidate arcs are computed:

    arc1_circle, arc2_circle = arcs from A to B on each candidate circle.

A scoring function selects the arc that best matches the polygon orientation:

    score(arc) = Σ distance(arc point, centerline/segment)
                 + penalties for points inside polygon

Final AOI arc = arc with minimal score.

The AOI polygon is constructed by concatenating:

    poly_coords = segment_line (from centerline outward)
                  + chosen_arc
                  (closed back to start)

Hence:

    AOI = polygon( segment ∪ arc )

---------------------------
CASE 3 — Site INSIDE GIANT polygon
---------------------------

Large polygons (> threshold perimeter) are treated differently. AOIs come from:

• nearest polygon boundary or
• nearest hole boundary if site is closer to an internal void.

In both cases:

    AOI = buffer of radius 50 m around nearest boundary point
          minus intersecting geometry

This yields a compact polygonal region containing the “local channel”.

================================================================================
4. CENTERLINE RECONSTRUCTION (FOR WIDTH CALCULATION)
================================================================================

For width estimation, a separate centerline is computed using nearest boundary geometry.

Step 1 — Nearest boundary point B0 to the site S:

    B0 = projection of S onto boundary B

Step 2 — Direction vector:

If S lies inside the polygon:

    v = S − B0   (towards interior)

Else:

    v = B0 − S   (towards polygon)

Normalize:  v̂ = v / ||v||

Step 3 — Create a very long line L along ±v̂:

    L_raw = line(S ± 15000 m * v̂)

Step 4 — Rotational sweep:

Rotate L_raw around the site S at angles:

    0°, ±25°, ±50°, ±75°, ±100°, ±125°, ±150°

For each angle θ:

    L(θ) = rotation(L_raw, θ)

Intersect with polygon:

    segments = L(θ) ∩ nearest_poly

Valid centerline is the segment with **two boundary crossings**, meaning it actually passes through the channel.

The segment with the largest distance between intersection points is selected:

    centerline_final = argmax distance(entry, exit)

================================================================================
5. TRANSECT CONSTRUCTION (TRUE WIDTH MEASUREMENT LINE)
================================================================================

To compute the local channel width, a perpendicular transect to the centerline is needed.

Step 1 — Compute tangent vector at centerline midpoint:

Take samples at 49.5% and 50.5% of the centerline:

    t = normalized( P(0.505) − P(0.495) )

Step 2 — Compute perpendicular vector:

    n = (-t_y, t_x)
    n̂ = n / ||n||

Step 3 — Candidate transects:

For angles θ ∈ {0°, ±25°, ±50°, ±75°, ±100°, ±125°, ±150°}:

    T(θ) = line( midpoint ± 15000 m * rotation(n̂, θ) )

Intersections with boundary are computed:

    I(θ) = T(θ) ∩ boundary

Valid transect must have:

    Exactly 2 intersection points
    One on each side of the midpoint (left and right)

First θ satisfying this criterion is chosen as:

    transect_final

================================================================================
6. WIDTH MEASUREMENT — DENSITY AND DISTANCE METHOD
================================================================================

Width is computed not by the transect intersection points directly, but by a more robust geometric distance field.

Step A — Densify both centerline and transect:

    centerline_dense = densify(centerline_final, interval = 1 m)
    transect_dense   = densify(transect_final, interval = 1 m)

Points:

    P = centerline_dense ∪ transect_dense

Step B — Restrict to points lying within a circular buffer centered on the midpoint:

Buffer radius = half the centerline length:

    buffer = circle(midpoint, radius = length(centerline)/2)

Filtered points:

    P_filtered = { p ∈ P : p inside buffer }

If P_filtered = ∅, fallback to P.

Step C — Compute distance from each point to polygon boundary:

    d(p) = min distance(p, ∂Ω)

Step D — Maximum boundary distance:

    d_max = max_p d(p)

This is interpreted as HALF the channel width.

Thus:

    WIDTH = 2 * d_max

================================================================================
7. OUTPUT
================================================================================

Your final function returns:

• vegetation_aoi  – the polygon describing the AOI
• channel_width_m – estimated width in metres

================================================================================
8. MATHEMATICAL SUMMARY
================================================================================

The final width W is:

    W = 2 * max_{p ∈ AOI-near-midpoint} distance( p , boundary(polygon) )

Where sampled points p include:

• 1-m sampled points on the clipped centerline
• 1-m sampled points on the selected transect
• Only points near the midpoint (inside buffer) to ensure local measurement

This approximates the diameter of the largest inscribed circle centered in the channel near the site.

================================================================================
END OF DOCUMENT
================================================================================
