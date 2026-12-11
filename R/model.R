# model.R
# Individual-based SIR model with two towns joined by roads.
#
# Every person has
#   home  : their home town (1 = A, 2 = B)
#   pos   : the cell they are in (linear index into the map)
#   state : 0 = susceptible, 1 = infected, 2 = recovered
#   mode  : 0 = at home, 1 = travelling out, 2 = visiting, 3 = travelling back
#
# One time step:
#   1. Movement
#      * At home: with probability tau the person starts a trip to the other
#        town; otherwise they move to a random cell of their own town, so each
#        town is well mixed.
#      * Travelling: move v cells along the signposts towards the destination
#        (out: the other town; back: home).
#      * Visiting: move to a random cell of the town they are visiting; after
#        `stay` steps they set off home.
#   2. Infection, as in T5: a susceptible person sharing a cell with k infected
#      people is infected with probability 1 - (1 - p)^k. This happens
#      everywhere, on the road too.
#   3. Recovery: each infected person recovers with probability q.
#
# Output: when the first infection happens inside town B, how many people
# from each town were ever infected, and the number of infected residents of
# town A at every step (used to measure the growth rate r).

simulate_travel <- function(map, signposts,
                            n_per_town = 500,   # residents of each town
                            I0 = 10,            # infected residents of A at t = 0
                            p = 0.02,           # infection probability per infected cell-mate per step
                            q = 0.1,            # recovery probability per step
                            tau = 0.001,        # probability per step that someone at home starts a trip
                            v = 8,              # cells travelled per step
                            stay = 3,           # steps spent in the other town
                            t_max = 500) {
  town_cells <- lapply(1:2, function(k) which(map$town == k))
  town_of    <- as.vector(map$town)            # town id of every cell (0 = none)
  n_cells    <- length(town_of)

  n     <- 2 * n_per_town
  home  <- rep(1:2, each = n_per_town)
  pos   <- integer(n)
  state <- integer(n)
  mode  <- integer(n)
  stay_left <- integer(n)
  state[sample(which(home == 1), I0)] <- 1L

  # put everyone in a random cell of their own town
  random_cell <- function(who, town) {
    cells <- town_cells[[town]]
    cells[sample.int(length(cells), length(who), replace = TRUE)]
  }
  for (k in 1:2) pos[home == k] <- random_cell(which(home == k), k)

  arrival_B   <- NA_integer_
  I_A_resident <- integer(t_max)

  for (t in 1:t_max) {
    # ---- 1. movement ------------------------------------------------------
    at_home <- mode == 0
    leaving <- at_home & runif(n) < tau
    mode[leaving] <- 1L

    for (k in 1:2) {                          # stay-at-homes mix within their town
      who <- which(at_home & !leaving & home == k)
      pos[who] <- random_cell(who, k)
    }

    dest <- ifelse(mode == 1, 3L - home, home) # where travellers are heading
    moving <- which(mode == 1 | mode == 3)
    for (s in seq_len(v)) pos[moving] <- signposts[cbind(pos[moving], dest[moving])]

    arrived_out  <- mode == 1 & town_of[pos] == dest   # reached the other town
    arrived_home <- mode == 3 & town_of[pos] == home   # back home
    mode[arrived_out] <- 2L
    stay_left[arrived_out] <- stay
    mode[arrived_home] <- 0L

    visiting <- which(mode == 2)
    for (k in 1:2) {                          # visitors mix with the locals
      who <- visiting[home[visiting] != k]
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
    if (is.na(arrival_B) && any(new_inf & town_of[pos] == 2)) arrival_B <- t
    I_A_resident[t] <- sum(state == 1 & home == 1)
    if (!any(state == 1)) break               # epidemic over
  }

  list(arrival_B = arrival_B,
       attack_A  = mean(state[home == 1] > 0),
       attack_B  = mean(state[home == 2] > 0),
       I_A       = I_A_resident[seq_len(t)],
       t_end     = t)
}
