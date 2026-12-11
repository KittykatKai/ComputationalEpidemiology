# real_map.R
# Turn real roads into the pixel maps the model uses.
#
# This is the R version of rasterize_osm() in road_grid.py, but it reads
# Natural Earth (https://www.naturalearthdata.com, public domain) instead of
# OpenStreetMap. Natural Earth only has the major roads, which is what we
# want for travel between cities, and it downloads as plain files.
#
# Needs the sf package (install.packages("sf")) and, the first time,
# internet access to download the Natural Earth files.

library(sf)

# Download one Natural Earth layer (all four shapefile parts) into `folder`,
# unless it is already there. Returns the path to the .shp file.
ne_layer <- function(layer, folder = "data/natural_earth") {
  base <- "https://raw.githubusercontent.com/nvkelso/natural-earth-vector/master"
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  for (ext in c("shp", "shx", "dbf", "prj")) {
    file <- file.path(folder, paste0(basename(layer), ".", ext))
    if (!file.exists(file)) download.file(paste0(base, "/", layer, ".", ext), file, mode = "wb")
  }
  file.path(folder, paste0(basename(layer), ".shp"))
}

# Read a layer and keep only the part inside the lon/lat box
read_cropped <- function(file, box) {
  old <- sf_use_s2(FALSE); on.exit(sf_use_s2(old))   # plain lon/lat cropping is fine for a small box
  x <- st_read(file, quiet = TRUE)
  suppressWarnings(st_crop(x[st_intersects(x, box, sparse = FALSE)[, 1], ], box))
}

# Build a map for a set of cities.
#   cities      : data frame with columns name, lon, lat
#   box_lonlat  : c(xmin, ymin, xmax, ymax) in degrees
#   km_per_cell : size of one grid cell
#   city_radius : cities are square blocks of (2 * radius + 1)^2 cells
#   n_road      : NULL keeps every road; a number trims the roads with
#                 Method A (trim_road_map), growing from all city centres
#   crs         : projection in metres; 32632 (UTM zone 32N) suits Switzerland and northern Italy
make_city_map <- function(cities, box_lonlat, km_per_cell = 2.5, city_radius = 2,
                          n_road = NULL, crs = 32632) {
  box <- st_as_sfc(st_bbox(c(xmin = box_lonlat[1], ymin = box_lonlat[2],
                             xmax = box_lonlat[3], ymax = box_lonlat[4]), crs = 4326))

  roads  <- read_cropped(ne_layer("10m_cultural/ne_10m_roads"), box)
  roads  <- roads[roads$type %in% c("Major Highway", "Secondary Highway", "Road"), ]
  lakes  <- rbind(read_cropped(ne_layer("10m_physical/ne_10m_lakes"), box)["name"],
                  read_cropped(ne_layer("10m_physical/ne_10m_lakes_europe"), box)["name"])
  border <- read_cropped(ne_layer("10m_cultural/ne_10m_admin_0_boundary_lines_land"), box)

  # Project everything to metres so every cell is the same size
  roads <- st_transform(roads, crs); lakes <- st_transform(lakes, crs)
  border <- st_transform(border, crs); box_m <- st_bbox(st_transform(box, crs))
  cell <- km_per_cell * 1000
  n_col <- ceiling((box_m["xmax"] - box_m["xmin"]) / cell)
  n_row <- ceiling((box_m["ymax"] - box_m["ymin"]) / cell)

  # metres -> grid position; cell centres sit on whole numbers, row 1 at the top
  to_col <- function(x) (x - box_m["xmin"]) / cell + 0.5
  to_row <- function(y) (box_m["ymax"] - y) / cell + 0.5
  to_px  <- function(x, y) cbind(pmin(pmax(round(to_row(y)), 1), n_row),
                                 pmin(pmax(round(to_col(x)), 1), n_col))

  # ---- rasterise the roads (as rasterize_osm does) ---------------------------
  # importance: major highway = 5, secondary highway = 3, other road = 1
  rank <- c(`Major Highway` = 5, `Secondary Highway` = 3, Road = 1)
  importance <- matrix(0, n_row, n_col)
  for (i in seq_len(nrow(roads))) {
    xy <- st_coordinates(roads[i, ])
    part <- interaction(as.data.frame(xy[, -(1:2), drop = FALSE]), drop = TRUE)  # one line per part
    for (pts in split(seq_len(nrow(xy)), part)) {
      px <- to_px(xy[pts, "X"], xy[pts, "Y"])
      for (j in seq_len(nrow(px) - 1)) {
        line <- line_pixels(px[j, ], px[j + 1, ])
        importance[line] <- pmax(importance[line], rank[roads$type[i]])
      }
    }
  }

  # ---- cities -----------------------------------------------------------------
  city_xy <- st_coordinates(st_transform(st_as_sf(cities, coords = c("lon", "lat"), crs = 4326), crs))
  centres <- to_px(city_xy[, 1], city_xy[, 2])
  town <- make_towns_rect(n_row, n_col, centres, city_radius)

  road <- if (is.null(n_road)) (importance > 0) * 1L else {
    # Method A from every city: snap each centre to its nearest road pixel first
    on_road <- which(importance > 0, arr.ind = TRUE)
    starts <- t(apply(centres, 1, function(cen)
      on_road[which.min((on_road[, 1] - cen[1])^2 + (on_road[, 2] - cen[2])^2), ]))
    trim_road_map(importance, starts, n_road)
  }

  # A city whose block touches no road gets a short access road to the nearest one
  for (k in seq_len(nrow(centres))) {
    if (!any(road[town == k] == 1)) {
      on_road <- which(road == 1, arr.ind = TRUE)
      nearest <- on_road[which.min((on_road[, 1] - centres[k, 1])^2 + (on_road[, 2] - centres[k, 2])^2), ]
      road[line_pixels(centres[k, ], nearest)] <- 1L
    }
  }

  map <- list(road = road, importance = importance * road, town = town,
              walkable = road == 1 | town > 0, centres = centres,
              names = cities$name, km_per_cell = km_per_cell)

  # Every city must be reachable from every other one
  d <- flood_distance(map$walkable, map$town == 1)
  if (any(is.na(d[map$town > 0]))) stop("Not all cities are connected by road; increase n_road or the box.")

  # Lakes and the national border, in grid coordinates, for drawing only
  poly_df <- function(g) {
    if (length(g) == 0) return(data.frame(col = numeric(0), row = numeric(0), group = factor()))
    xy <- st_coordinates(g)
    data.frame(col = to_col(xy[, "X"]), row = to_row(xy[, "Y"]),
               group = interaction(as.data.frame(xy[, -(1:2), drop = FALSE]), drop = TRUE))
  }
  # (cropping can leave mixed geometry types; keep the polygons and lines)
  map$lakes  <- poly_df(suppressWarnings(st_cast(st_collection_extract(st_geometry(lakes), "POLYGON"), "POLYGON")))
  map$border <- poly_df(suppressWarnings(st_cast(st_collection_extract(st_geometry(border), "LINESTRING"), "LINESTRING")))
  map
}

# Square city blocks on a grid of any shape (make_towns() assumes a square grid)
make_towns_rect <- function(n_row, n_col, centres, radius) {
  town <- matrix(0L, n_row, n_col)
  for (k in seq_len(nrow(centres))) {
    rows <- max(1, centres[k, 1] - radius):min(n_row, centres[k, 1] + radius)
    cols <- max(1, centres[k, 2] - radius):min(n_col, centres[k, 2] + radius)
    town[rows, cols] <- k
  }
  town
}


# A fine grid for the T5-style model: roads, and which cells are lake.
# Uses make_city_map() for the roads (the places in `labels` are only used to
# put names on the map, they are not special in the model), then marks every
# cell whose centre lies in a lake.
make_grid_map <- function(labels, box_lonlat, km_per_cell = 1, crs = 32632) {
  map <- make_city_map(labels, box_lonlat, km_per_cell = km_per_cell, city_radius = 0, crs = crs)

  box <- st_as_sfc(st_bbox(c(xmin = box_lonlat[1], ymin = box_lonlat[2],
                             xmax = box_lonlat[3], ymax = box_lonlat[4]), crs = 4326))
  box_m <- st_bbox(st_transform(box, crs))
  cell <- km_per_cell * 1000
  centres <- st_as_sf(data.frame(x = box_m["xmin"] + (as.vector(col(map$road)) - 0.5) * cell,
                                 y = box_m["ymax"] - (as.vector(row(map$road)) - 0.5) * cell),
                      coords = c("x", "y"), crs = crs)
  lakes <- st_transform(rbind(read_cropped(ne_layer("10m_physical/ne_10m_lakes"), box)["name"],
                              read_cropped(ne_layer("10m_physical/ne_10m_lakes_europe"), box)["name"]), crs)
  lake <- matrix(lengths(st_intersects(centres, lakes)) > 0, nrow(map$road), ncol(map$road))

  list(road = map$road * (!lake), lake = lake, label_pos = map$centres, names = map$names,
       lakes = map$lakes, border = map$border, km_per_cell = km_per_cell)
}
