# model.R
# Individual-based SIR model of towns joined by roads (any number of towns).
#
# Every person has
#   home  : their home town (1, 2, ...)
#   pos   : the cell they are in (linear index into the map)
#   state : 0 = susceptible, 1 = infected, 2 = recovered
#   mode  : 0 = at home, 1 = travelling out, 2 = visiting, 3 = travelling back
#   dest  : the town they are heading to or visiting
#
# One time step:
#   1. Movement
#      * At home: with probability tau the person starts a trip to one of the
#        other towns, chosen at random; otherwise they move to a random cell of
#        their own town, so each town is well mixed.
#      * Travelling: move v cells along the signposts towards their destination
#        (out: the town they are visiting; back: home).
#      * Visiting: move to a random cell of the town they are visiting. They
#        spend `stay` steps there (counting the step they arrive), then head home.
#   2. Infection, as in T5: a susceptible person sharing a cell with k infected
#      people is infected with probability 1 - (1 - p)^k. This happens
#      everywhere, on the road too.
#   3. Recovery: each infected person recovers with probability q.
#
# Output: the step of the first infection inside each town, the share of each
# town's residents ever infected, the number of infected residents of town 1
# at every step (used to measure the growth rate r), and, if record = TRUE,
# everyone's position, state and mode at every step (for animations).

simulate_travel <- function(map, signposts,
                            n_per_town = 500,   # residents of each town
                            I0 = 10,            # infected residents of town 1 at t = 0
                            p = 0.02,           # infection probability per infected cell-mate per step
                            q = 0.1,            # recovery probability per step
                            tau = 0.001,        # probability per step that someone at home starts a trip
                            v = 8,              # cells travelled per step
                            stay = 3,           # steps spent in the other town
                            t_max = 500,
                            record = FALSE) {
  n_towns    <- max(map$town)
  town_cells <- lapply(seq_len(n_towns), function(k) which(map$town == k))
  town_of    <- as.vector(map$town)          # town id of every cell (0 = none)
  n_cells    <- length(town_of)

  n     <- n_towns * n_per_town
  home  <- rep(seq_len(n_towns), each = n_per_town)
  pos   <- integer(n)
  state <- integer(n)
  mode  <- integer(n)
  dest  <- home
  stay_left <- integer(n)
  state[sample(which(home == 1), I0)] <- 1L

  # a random cell of `town` for each person in `who`
  random_cell <- function(who, town) {
    cells <- town_cells[[town]]
    cells[sample.int(length(cells), length(who), replace = TRUE)]
  }
  for (k in seq_len(n_towns)) pos[home == k] <- random_cell(which(home == k), k)

  arrival  <- rep(NA_integer_, n_towns)      # first infection inside each town
  arrival[1] <- 0L
  I_home1  <- integer(t_max)
  frames   <- list()

  for (t in 1:t_max) {
    # ---- 1. movement ------------------------------------------------------
    at_home <- mode == 0
    leaving <- which(at_home & runif(n) < tau)
    mode[leaving] <- 1L
    # pick a destination among the other towns: add 1 to (n_towns - 1) to
    # the home town number and wrap around
    dest[leaving] <- (home[leaving] - 1L + sample.int(n_towns - 1L, length(leaving), replace = TRUE)) %% n_towns + 1L

    for (k in seq_len(n_towns)) {            # stay-at-homes mix within their town
      who <- which(mode == 0 & home == k)
      pos[who] <- random_cell(who, k)
    }

    dest[mode == 3] <- home[mode == 3]       # on the way back, home is the destination
    moving <- which(mode == 1 | mode == 3)
    for (s in seq_len(v)) pos[moving] <- signposts[cbind(pos[moving], dest[moving])]

    arrived_out  <- mode == 1 & town_of[pos] == dest   # reached the town they are visiting
    arrived_home <- mode == 3 & town_of[pos] == home   # back home
    mode[arrived_out] <- 2L
    stay_left[arrived_out] <- stay
    mode[arrived_home] <- 0L

    visiting <- which(mode == 2)
    for (k in seq_len(n_towns)) {            # visitors mix with the locals
      who <- visiting[dest[visiting] == k]
      pos[who] <- random_cell(who, k)
    }
    stay_left[visiting] <- stay_left[visiting] - 1L
    mode[visiting[stay_left[visiting] <= 0]] <- 3L

    # ---- 2. infection and 3. recovery ------------------------------------
    infected_here <- tabulate(pos[state == 1], nbins = n_cells)
    k_inf <- infected_here[pos]
    new_inf <- state == 0 & k_inf > 0 & runif(n) < 1 - (1 - p)^k_inf
    recover <- state == 1 & runif(n) < q
    state[new_inf] <- 1L
    state[recover] <- 2L

    # ---- record ----------------------------------------------------------
    where <- town_of[pos[new_inf]]           # towns where new infections happened
    first <- is.na(arrival) & tabulate(where[where > 0], nbins = n_towns) > 0
    arrival[first] <- t
    I_home1[t] <- sum(state == 1 & home == 1)
    if (record) frames[[t]] <- list(pos = pos, state = state, mode = mode)
    if (!any(state == 1)) break              # epidemic over
  }

  list(arrival   = arrival,
       arrival_B = arrival[2],               # kept for the two-town scan
       attack    = sapply(seq_len(n_towns), function(k) mean(state[home == k] > 0)),
       attack_A  = mean(state[home == 1] > 0),
       attack_B  = mean(state[home == 2] > 0),
       I_A       = I_home1[seq_len(t)],
       t_end     = t,
       home      = home,
       frames    = if (record) frames else NULL)
}
