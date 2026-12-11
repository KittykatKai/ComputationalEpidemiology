# How does travel change the spread of infection?

The project has two models built on the same road maps:

* **The travel model** (scripts 02 and 03): towns are well-mixed blocks of people, and people travel between them along the roads.
* **The grid model** (script 04): T5's grid, where every 1 km cell is one person who infects their 4 neighbours, on a real map. Residents also travel: they leave their cell, walk to a road, drive, and settle somewhere else.

## How the project fits together

```
Natural Earth files (downloaded by 01)
        |
01_make_city_map.R  -->  data/*.rds  (road maps on a grid, saved so nothing else needs sf or internet)
        |
        +--> 02_run_travel_scan.R   two-town travel model: scan over travel rates, figures 1 to 3
        +--> 03_run_gifs.R          travel model GIFs (two towns, and Bern / Zurich / Milan)
        +--> 04_run_grid_model.R    grid model: one GIF per scenario, plus a montage

The numbered scripts load their functions from the R/ folder.
```

| File | What it does |
|---|---|
| `01_make_city_map.R` | Downloads Natural Earth (first time only) and saves the maps in `data/`: the 2.5 km Bern / Zurich / Milan map for 03, and the two 1 km grids for 04 |
| `02_run_travel_scan.R` | Two-town travel model: reference case, scan over travel rates, theory fit, figures 1 to 3 |
| `03_run_gifs.R` | Travel model GIFs |
| `04_run_grid_model.R` | Grid model. **All its settings are in the SETTINGS block at the top.** |
| `R/roads.R` | Road maps on a pixel grid: Method A and Method B from `road_grid.py`, flood fill, signposts |
| `R/real_map.R` | Turns Natural Earth roads, lakes and borders into grid maps (`make_city_map()`, `make_grid_map()`) |
| `R/model.R` | `simulate_travel()`: the travel model |
| `R/animate.R` | `animate_spread()`: travel model GIFs |
| `R/grid_model.R` | `simulate_grid()`: the grid model, plus `plot_grid_frames()`, `make_grid_gif()` and `infected_near()` |
| `road_grid.py` | The original Python road builders |

## How to run

Open `Computational_Epidemiology.Rproj` in RStudio, then `source()` the scripts:

1. `01_make_city_map.R`: only needed if you change a map (the maps are already in `data/`). Needs `sf` and internet the first time.
2. `02_run_travel_scan.R`: about 3 to 4 minutes (`n_reps <- 20` at the top for a quick test).
3. `03_run_gifs.R`: about 2 minutes.
4. `04_run_grid_model.R`: about 3 minutes for all four scenarios.

Packages: `ggplot2`, `gifski` (GIFs), and `sf` for step 1 only. Steps 2, 3 and 4 don't depend on each other.

## Grid model (04)

**Rules, one day at a time** (details in `R/grid_model.R`):

1. Infection as in T5: a susceptible cell with k infected neighbours (up, down, left, right) is infected with probability 1 - (1 - p)^k. Travellers count as neighbours of the cell they are on.
2. Removal with probability q: the person dies with probability `death` (the case fatality rate), otherwise recovers. Dead residents stay as purple cells that nobody can move into; travellers who die leave the road.
3. Jumps: each resident leaves with probability `jump`. Their cell becomes empty.
4. Travel: they walk `walk` cells per day to the nearest road, then drive `v` cells per day, straight on where possible and turning at random at junctions.
5. Settling: after a drive of random length (mean `trip_steps` days) they settle in an empty cell as far from the road as they lived before.

Every land cell has a resident with the same probability (`density`); lakes are empty. The town names are only labels. "Day" just means one time step.

**Changing things: edit the SETTINGS block at the top of `04_run_grid_model.R`**

| To change | Edit |
|---|---|
| Which map | `map_file`: `"data/grid_map_milan.rds"` or `"data/grid_map_bern_zurich.rds"` |
| Where it starts | `start_town`: one of the labels on that map |
| How long it runs | `days` |
| A different random run | `seed` |
| Travel speed | `v` (km driven per day) and `walk` (km walked per day) in `default` |
| How often people travel | `jump` |
| How infectious / how long infectious | `p` and `q` (infectious for 1 / q days on average) |
| How deadly | `death`: chance that an infected person dies instead of recovering (0 = nobody dies) |
| How crowded | `density` (around 0.75 to 0.85 is where T5's percolation threshold makes a big difference) |
| GIF smoothness | `gif_every` (1 = every day, slower to make) |
| Scenarios | the `scenarios` list: each scenario lists only what it changes, e.g. `fast_travel = list(v = 50)`. Add, remove or rename entries; each gets its own `figures/grid_<name>.gif`. |

**Outputs:** `figures/grid_default.gif`, `grid_fast_travel.gif`, `grid_fast_recovery.gif`, `grid_walking_speed.gif`, `figures/grid_model_montage.png`, and in the console the number of deaths and a table of the share of residents ever infected within 5 km of each town.

Each scenario is one random run with the same seed. To compare scenarios properly (for the report), run each one many times with different seeds.

## Travel model (02, 03)

Each town has 1000 residents who move to a random cell of their own town each step, so a town is well mixed. Each step, a person at home starts a trip with probability tau, follows the road signposts at v cells per step, spends 3 steps in the other town, then goes home. A susceptible person sharing a cell with k infected people is infected with probability 1 - (1 - p)^k, and infected people recover with probability q = 0.1 per step. p is set so that R0 = 2 inside a town.

**Theory line in figures 2 and 3:** infections reach town B at a rate proportional to tau times the number infected in A, delayed by the trip time, so P(B reached by time t) = 1 - exp(-c tau load(t)). The constant c is fitted to figure 3 and then predicts the arrival times in figure 2.

## Maps

Natural Earth 1:10m roads, lakes, land borders and populated places (public domain, naturalearthdata.com), projected to UTM zone 32N. Natural Earth only has major roads, so some routes are longer than in reality, and its list of places mostly covers larger towns and cantonal capitals.

* Bern to Milan map (1 km grid, 286 x 228 cells): labels are the 5 largest places in Natural Earth inside the box: Milan, Zurich, Basel, Bern, Como.
* Bern to Zurich map (1 km grid): labels Bern, Aarau, Lucerne, Zug, Zurich.

To label different towns, change the names and coordinates in `01_make_city_map.R` and run it again.

## Things to keep in mind

* Travel model: travellers take the shortest road, so only the main road between the towns matters.
* Travel model: at high travel rates people spend a lot of time on empty roads, which lowers the epidemic in town A itself.
* R draws different random numbers from Python, so Method B layouts differ from the Python version.
* Grid model: death doesn't change how infection spreads, because dead and recovered people can't be infected either way. It only changes who is left to travel and resettle, and it lets you count deaths.
* Travel model: R means removed (recovered or dead), as in T1.
