# 03_run_gifs.R
#
# Runs one epidemic on each map with record = TRUE and turns it into a GIF:
#   figures/spread_two_towns.gif          the toy two-town map
#   figures/spread_bern_zurich_milan.gif  the real map (make it first with 01_make_city_map.R)
# Each GIF frame is one or two time steps (days). Takes a few minutes.
#
# All parameters are toy values. One step is read as one day, so q = 0.1
# means people are infectious for 10 days on average.

source("R/roads.R")
source("R/model.R")
source("R/animate.R")
dir.create("figures", showWarnings = FALSE)

R0 <- 2
q  <- 0.1
# R0 = (people per cell) * p / q, so p follows from R0 (see 02_run_travel_scan.R)
p_for <- function(map, n_per_town) R0 * q / ((n_per_town - 1) / sum(map$town == 1))


# ---- two towns ---------------------------------------------------------------
set.seed(1)
map2 <- make_two_town_map(size = 64, town_radius = 4, n_road = 200)
map2$names <- c("Town A", "Town B")
sp2 <- make_signposts(map2)

set.seed(11)
sim2 <- simulate_travel(map2, sp2, n_per_town = 1000, I0 = 10, p = p_for(map2, 1000), q = q,
                        tau = 0.003, v = 8, stay = 3, t_max = 400, record = TRUE)
cat("Two towns: first infection in town B on day", sim2$arrival[2], "\n")
animate_spread(map2, sim2, "figures/spread_two_towns.gif", every = 1, delay = 0.1)


# ---- Bern, Zurich and Milan ------------------------------------------------------
map3 <- readRDS("data/map_bern_zurich_milan.rds")
sp3  <- make_signposts(map3)

speed_km <- 30                              # km travelled per day: 30 is walking pace
v3 <- round(speed_km / map3$km_per_cell)    # in cells per step

set.seed(7)
sim3 <- simulate_travel(map3, sp3, n_per_town = 1000, I0 = 10, p = p_for(map3, 1000), q = q,
                        tau = 0.005, v = v3, stay = 3, t_max = 400, record = TRUE)
cat("Starting in Bern, first infection on day:",
    paste(map3$names, sim3$arrival, sep = " ", collapse = ", "), "\n")
animate_spread(map3, sim3, "figures/spread_bern_zurich_milan.gif", every = 2, delay = 0.08)
