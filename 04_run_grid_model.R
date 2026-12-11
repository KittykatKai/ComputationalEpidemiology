# 04_run_grid_model.R
#
# T5's grid model on the real map, with residents who walk to a road, drive,
# and settle somewhere else (rules in R/grid_model.R). Every cell is treated
# the same; the town names are only labels.
#
# Runs one simulation per scenario and saves a GIF for each:
#   figures/grid_<scenario>.gif
# plus figures/grid_model_montage.png (four days of the default scenario).
#
# To change something, edit the SETTINGS block below and run the script again.
# All values are toy values; p and q are T5's. One step is read as one day.

source("R/roads.R")
source("R/grid_model.R")
library(ggplot2)
dir.create("figures", showWarnings = FALSE)

# ==== SETTINGS ===================================================================
map_file   <- "data/grid_map_milan.rds"   # or "data/grid_map_bern_zurich.rds" (made by 01)
start_town <- "Bern"   # the epidemic starts in the occupied cells closest to this label
days       <- 300      # how many days to simulate
seed       <- 5        # change for a different random run (the same seed for every scenario)
gif_every  <- 3        # draw every 3rd day in the GIFs (1 = every day, slower)
montage_days <- c(30, 100, 200, 300)

default <- list(
  density    = 0.8,    # share of land cells with a resident, the same everywhere
  p          = 0.3,    # infection probability per infected neighbour per day
  q          = 0.2,    # removal probability per day: infectious for 1 / q = 5 days on average
  death      = 0.05,   # chance that a removed person dies instead of recovering (case fatality rate)
  jump       = 1e-3,   # chance per day that a resident leaves their cell
  walk       = 1,      # cells (km) walked per day on the way to a road
  v          = 25,     # cells (km) driven per day on a road
  trip_steps = 3,      # average number of days spent driving
  I0         = 20)     # infected residents on day 1

# Each scenario lists only what it changes from the defaults
scenarios <- list(
  default       = list(),
  fast_travel   = list(v = 50),       # drive twice as far per day
  fast_recovery = list(q = 0.3),      # infectious for 3.3 days instead of 5
  walking_speed = list(v = 1))        # driving no faster than walking
# =================================================================================

map  <- readRDS(map_file)
grid <- prepare_grid(map)
start <- match(start_town, map$names)
if (is.na(start)) stop("start_town must be one of: ", paste(map$names, collapse = ", "))

for (name in names(scenarios)) {
  pars <- modifyList(default, scenarios[[name]])
  set.seed(seed)
  sim <- do.call(simulate_grid, c(list(map, grid, start = start, t_max = days), pars))

  cat("\n==", name, "== stopped on day", sim$t_end, "| deaths:", sim$deaths,
      "(of which on the road:", sim$deaths_road, ")\n")
  last <- sim$frames[[length(sim$frames)]]$state
  cat("Share of residents ever infected within 5 km of each town:\n")
  print(setNames(round(infected_near(map, last, radius = 5), 2), map$names))

  changed <- scenarios[[name]]
  title <- if (length(changed) == 0) "Default" else
    paste0(name, ": ", paste(names(changed), unlist(changed), sep = " = ", collapse = ", "))
  make_grid_gif(map, sim, sprintf("figures/grid_%s.gif", name), every = gif_every, title = title)

  if (name == "default") {
    keep <- Filter(function(f) f$t %in% montage_days, sim$frames)
    fig <- plot_grid_frames(map, keep) +
      labs(title = "T5 grid model on the real map, with residents travelling by road",
           subtitle = sprintf("Default settings. 1 km cells, %d%% occupied everywhere. Starts next to %s.",
                              round(100 * pars$density), start_town))
    aspect <- nrow(map$road) / ncol(map$road)
    ggsave("figures/grid_model_montage.png", fig, width = 12, height = 12 * aspect + 2, dpi = 110)
  }
}
