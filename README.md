# How does travel change the spread of infection between two towns?

**Question:** How does the travel rate between two towns change how soon, and how often, an epidemic in town A reaches town B?

**Reference case:** no travel (tau = 0). Town B is never infected.

## Files

| File | What it does |
|---|---|
| `R/roads.R` | Road maps on a pixel grid: Method A (`trim_road_map`) and Method B (`grow_roads`) ported from `road_grid.py`, plus towns, a flood fill for road distances and signposts for travellers |
| `R/model.R` | `simulate_travel()`: individual-based SIR model of two towns joined by roads |
| `run_travel_scan.R` | Builds the map, runs the reference case and the scan over travel rates, fits the theory and draws the figures |
| `road_grid.py` | The original Python road builders |

## How to run

Open `Computational_Epidemiology.Rproj` in RStudio and run `source("run_travel_scan.R")`. The only package needed is `ggplot2`. With 200 replicates per travel rate it takes about 3 to 4 minutes; set `n_reps <- 20` at the top for a quick test.

Outputs:

* `figures/fig1_road_maps.png`: Method A on the fake city from `road_grid.py`, Method B from one centre, and the two-town map the model uses
* `figures/fig2_arrival_time.png` (main figure): time until the first infection inside town B against travel rate, with each run as a faint point, medians in black, the theory in blue and the trip time dotted
* `figures/fig3_probability_reached.png`: probability that town B gets any infection, or a major outbreak, against travel rate
* `results/travel_scan.csv`: one row per simulation

## The model in one paragraph

Each town has 1000 residents who move to a random cell of their own town each step, so a town is well mixed. Each step, a person at home starts a trip to the other town with probability tau. They follow the road signposts at v = 8 cells per step, spend 3 steps mixing with the other town, then walk home. A susceptible person sharing a cell with k infected people is infected with probability 1 - (1 - p)^k, on roads too, and infected people recover with probability q = 0.1 per step. p is set so that R0 = 2 inside a town. All values are toy values.

## Theory line

Infections reach town B at a rate proportional to tau times the number infected in A, delayed by the trip time. So P(B reached by time t) = 1 - exp(-c tau load(t)), where load(t) is the cumulative number infected in A (from the no-travel runs) up to t minus the trip time. The single constant c is fitted to the probability that B is reached (figure 3). The same c then predicts the arrival times in figure 2, which it was not fitted to.

## Things to keep in mind

* Travellers take the shortest road, so with this map only the main road matters. The side roads would matter if people lived along them or the road layout changed.
* At high travel rates people spend a large share of their time on the road, where they meet almost no one. That lowers the epidemic in town A itself (attack rate about 0.80 with no travel, about 0.63 at the highest rate).
* R draws different random numbers from Python, so Method B layouts differ from the Python version even with the same seed.
