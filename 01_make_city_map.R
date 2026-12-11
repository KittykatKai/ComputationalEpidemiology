# 01_make_city_map.R
#
# Builds the real road maps and saves them to data/: the 2.5 km map of Bern,
# Zurich and Milan (map_bern_zurich_milan.rds) and two 1 km grids for the
# T5-style model (grid_map_milan.rds and grid_map_bern_zurich.rds), so the
# simulations don't need the sf package or internet. Run this once (it needs install.packages("sf") and
# internet the first time, to download the Natural Earth files into
# data/natural_earth/).
#
# Data: Natural Earth 1:10m roads, lakes and land borders (public domain),
# https://www.naturalearthdata.com

source("R/roads.R")
source("R/real_map.R")
library(ggplot2)
dir.create("figures", showWarnings = FALSE)

# City centres in degrees (longitude east, latitude north)
cities <- data.frame(name = c("Bern", "Zurich", "Milan"),
                     lon  = c(7.447, 8.540, 9.190),
                     lat  = c(46.948, 47.377, 45.464))

map <- make_city_map(cities,
                     box_lonlat  = c(6.9, 45.2, 9.8, 47.75),  # west, south, east, north
                     km_per_cell = 2.5,
                     city_radius = 2,                          # 5 x 5 cells = 12.5 km across
                     n_road      = NULL)                       # keep every road

saveRDS(map, "data/map_bern_zurich_milan.rds")

# Road distances between the cities
dist_km <- sapply(1:3, function(k) {
  d <- flood_distance(map$walkable, map$town == k)
  sapply(1:3, function(j) min(d[map$town == j])) * map$km_per_cell
})
dimnames(dist_km) <- list(map$names, map$names)
cat("Road distances (km):\n"); print(dist_km)

# Figure: the map, roads shaded by importance
nr <- nrow(map$road)
cells <- data.frame(row = as.vector(row(map$road)), col = as.vector(col(map$road)),
                    importance = as.vector(map$importance), town = as.vector(map$town))
roads <- subset(cells, importance > 0)
roads$type <- factor(c("other road", "secondary highway", "major highway")[match(roads$importance, c(1, 3, 5))],
                     levels = c("major highway", "secondary highway", "other road"))
labels <- data.frame(name = map$names, col = map$centres[, 2], row = map$centres[, 1] - 4)

fig4 <- ggplot() +
  geom_polygon(data = map$lakes, aes(col, -row, group = group), fill = "#cfe8f3") +
  geom_path(data = map$border, aes(col, -row, group = group), colour = "grey50", linetype = "dashed") +
  geom_tile(data = roads, aes(col, -row, fill = type)) +
  geom_tile(data = subset(cells, town > 0), aes(col, -row), fill = "#E69F00") +
  geom_label(data = labels, aes(col, -row, label = name), size = 4, label.size = 0) +
  scale_fill_manual(values = c(`major highway` = "grey25", `secondary highway` = "grey55",
                               `other road` = "grey80"), name = NULL) +
  coord_equal(expand = FALSE) +
  theme_void(base_size = 13) +
  labs(caption = sprintf("%.1f km per cell. Roads, lakes and border: Natural Earth.", map$km_per_cell))
ggsave("figures/fig4_city_map.png", fig4, width = 7, height = 8, dpi = 150)


# ---- 1 km grids for the T5-style model (04_run_grid_model.R) ----------------------
# Town names are only labels on the map; the model treats every cell the same.
# To label other towns, change the names and coordinates (degrees east, north).

# Large map: Bern to Milan. Labels: the 5 largest places in Natural Earth's
# populated places layer inside this box (Como and Lucerne tie; Como has the
# larger city population).
towns_milan <- data.frame(name = c("Milan", "Zurich", "Basel", "Bern", "Como"),
                          lon  = c(9.203, 8.548, 7.590, 7.467, 9.080),
                          lat  = c(45.472, 47.382, 47.580, 46.917, 45.810))
grid_milan <- make_grid_map(towns_milan, box_lonlat = c(6.9, 45.2, 9.8, 47.75), km_per_cell = 1)
saveRDS(grid_milan, "data/grid_map_milan.rds")

# Smaller map: between Bern and Zurich
towns_bz <- data.frame(name = c("Bern", "Aarau", "Lucerne", "Zug", "Zurich"),
                       lon  = c(7.467, 8.034, 8.280, 8.487, 8.548),
                       lat  = c(46.917, 47.390, 47.050, 47.179, 47.382))
grid_bz <- make_grid_map(towns_bz, box_lonlat = c(7.1, 46.7, 8.9, 47.65), km_per_cell = 1)
saveRDS(grid_bz, "data/grid_map_bern_zurich.rds")
