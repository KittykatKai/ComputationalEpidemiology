# grid_model.R
# T5's grid model on a real map, with residents who jump along the roads.
#
# Every cell is one of: empty (-1), susceptible (0), infected (1), recovered (2),
# dead (3).
# Lake cells are always empty. Every other cell is occupied with the same
# probability `density`, everywhere on the map: no cities, no countryside.
#
# One time step:
#   1. Infection, as in T5: a susceptible cell with k infected neighbours
#      (up, down, left, right) is infected with probability 1 - (1 - p)^k.
#      Travellers count too: an infected traveller is an infected neighbour of
#      the cell they are on and its 4 neighbours, and a susceptible traveller
#      catches infection from infected cells there in the same way.
#   2. Removal with probability q, for residents and travellers. A removed
#      person dies with probability `death` (the case fatality rate) and
#      otherwise recovers. A dead resident stays as a dead cell: nobody can
#      move in and it can't be infected. A traveller who dies leaves the road.
#   3. Jumps: every resident leaves their cell with probability `jump`. Their
#      cell becomes empty and they start walking from it.
#   4. Travel: walkers move `walk` cells per step towards the nearest road
#      (over land, round lakes). Once on a road they drive `v` road cells per
#      step. They keep going straight where they can; at a junction or bend
#      they pick a random road onwards (never straight back, unless it is a
#      dead end). No destinations, so any road can be used.
#   5. Settling: each drive lasts a random number of steps (mean `trip_steps`).
#      At the end the traveller settles as far from the road as they lived
#      before: in a random empty cell near where they stopped whose distance
#      to the nearest road matches (within 1 cell) the distance they walked
#      to get on. This keeps people from piling up next to the roads. If there
#      is no such cell they take any empty cell within 5 cells, and if there
#      is none of those either they drive on and try again next step.

# T5's shift(), for a grid of any shape: shift a matrix, filling with 0
shift <- function(m, dr, dc) {
  out <- matrix(0, nrow(m), ncol(m))
  rs <- max(1, 1 + dr):min(nrow(m), nrow(m) + dr)
  cs <- max(1, 1 + dc):min(ncol(m), ncol(m) + dc)
  out[rs, cs] <- m[rs - dr, cs - dc]
  out
}
# a cell plus its 4 neighbours
around <- function(m) m + shift(m, 1, 0) + shift(m, -1, 0) + shift(m, 0, 1) + shift(m, 0, -1)


# Things that only depend on the map, worked out once:
#   nbr          : for every cell, its neighbour in each of the 4 directions (NA off the map)
#   road_nbr     : the same, but NA unless that neighbour is a road
#   nearest_road : for every land cell, the closest road cell (flood fill from all roads)
#   toward_road  : for every land cell, the next cell on the way to that road
#   road_dist    : for every land cell, how many cells it is from that road
prepare_grid <- function(map) {
  nr <- nrow(map$road); nc <- ncol(map$road); n <- nr * nc
  r <- (seq_len(n) - 1) %% nr + 1; c <- (seq_len(n) - 1) %/% nr + 1
  nbr <- sapply(1:4, function(k) {               # directions in NEIGHBOURS order: up, down, left, right
    rr <- r + NEIGHBOURS[k, 1]; cc <- c + NEIGHBOURS[k, 2]
    ifelse(rr >= 1 & rr <= nr & cc >= 1 & cc <= nc, rr + (cc - 1) * nr, NA_integer_)
  })
  road <- as.vector(map$road == 1)
  road_nbr <- nbr
  road_nbr[!is.na(nbr)] <- ifelse(road[nbr[!is.na(nbr)]], nbr[!is.na(nbr)], NA_integer_)

  nearest <- toward <- dist <- rep(NA_integer_, n)
  land <- !as.vector(map$lake)
  queue <- which(road); nearest[queue] <- queue; toward[queue] <- queue; dist[queue] <- 0L; head <- 1
  while (head <= length(queue)) {
    i <- queue[head]; head <- head + 1
    for (j in nbr[i, ]) if (!is.na(j) && land[j] && is.na(nearest[j])) {
      nearest[j] <- nearest[i]
      toward[j] <- i                              # from j, step to i to get closer to the road
      dist[j] <- dist[i] + 1L
      queue[length(queue) + 1] <- j
    }
  }
  list(nbr = nbr, road_nbr = road_nbr, nearest_road = nearest, toward_road = toward, road_dist = dist)
}

REVERSE <- c(2L, 1L, 4L, 3L)                     # opposite of up, down, left, right

simulate_grid <- function(map, grid, density = 0.8, p = 0.3, q = 0.2,
                          death = 0, jump = 1e-3, walk = 1, v = 25, trip_steps = 3,
                          start = 1, I0 = 20, t_max = 120, record_every = 1) {
  nr <- nrow(map$road); nc <- ncol(map$road); n <- nr * nc
  occupied <- !map$lake & runif(n) < density
  state <- matrix(ifelse(occupied, 0L, -1L), nr, nc)

  # start the epidemic in the I0 occupied cells closest to the labelled place `start`
  centre <- map$label_pos[start, ]
  d2 <- (row(state) - centre[1])^2 + (col(state) - centre[2])^2
  d2[state != 0] <- Inf
  state[order(d2)[seq_len(I0)]] <- 1L

  # travellers: position, walking (TRUE until they reach a road), direction
  # (1 to 4), SIR state, driving steps left, how far from the road they lived
  tr <- data.frame(pos = integer(0), walking = logical(0), dir = integer(0),
                   state = integer(0), left = integer(0), home_dist = integer(0))
  frames <- list()
  deaths_road <- 0                               # travellers who died on the road

  for (t in 1:t_max) {
    # ---- 1. infection ---------------------------------------------------------
    inf <- (state == 1) * 1
    trav_inf <- matrix(tabulate(tr$pos[tr$state == 1], nbins = n), nr, nc)
    k <- around(inf) - inf + around(trav_inf)     # infected neighbours, plus infected travellers nearby
    k_trav <- around(inf)[tr$pos]
    new_inf  <- state == 0 & runif(n) < 1 - (1 - p)^k
    trav_new <- tr$state == 0 & runif(nrow(tr)) < 1 - (1 - p)^k_trav

    # ---- 2. removal: recovery or death -----------------------------------------
    removed  <- state == 1 & runif(n) < q
    dies     <- removed & runif(n) < death
    trav_rem <- tr$state == 1 & runif(nrow(tr)) < q
    trav_die <- trav_rem & runif(nrow(tr)) < death
    state[new_inf] <- 1L
    state[removed] <- 2L; state[dies] <- 3L
    tr$state[trav_new] <- 1L; tr$state[trav_rem] <- 2L
    deaths_road <- deaths_road + sum(trav_die)
    tr <- tr[!trav_die, ]

    # ---- 3. jumps -----------------------------------------------------------------
    leaving <- which(state >= 0 & state <= 2 & runif(n) < jump & !is.na(grid$nearest_road))  # the dead don't travel
    if (length(leaving) > 0) {
      tr <- rbind(tr, data.frame(pos = leaving, walking = TRUE,
                                 dir = sample.int(4, length(leaving), replace = TRUE),
                                 state = state[leaving],
                                 left = rgeom(length(leaving), 1 / trip_steps) + 1L,
                                 home_dist = grid$road_dist[leaving]))
      state[leaving] <- -1L                       # their cell is now empty
    }

    # ---- 4. travel ----------------------------------------------------------------
    for (s in seq_len(walk)) {                    # walkers head for the nearest road
      w <- tr$walking
      tr$pos[w] <- grid$toward_road[tr$pos[w]]
    }
    reached <- tr$walking & map$road[tr$pos] == 1  # they start driving next step
    tr$walking[reached] <- FALSE
    drivers <- which(!tr$walking & !reached)

    for (s in seq_len(v)) {
      if (length(drivers) == 0) break
      ahead <- rep(NA_integer_, nrow(tr))
      ahead[drivers] <- grid$road_nbr[cbind(tr$pos[drivers], tr$dir[drivers])]
      stuck <- drivers[is.na(ahead[drivers])]     # can't go straight: pick another road
      if (length(stuck) > 0) {
        open_dirs <- !is.na(grid$road_nbr[tr$pos[stuck], , drop = FALSE])   # one row per driver
        turns <- open_dirs
        turns[cbind(seq_along(stuck), REVERSE[tr$dir[stuck]])] <- FALSE     # no U-turns...
        dead_end <- rowSums(turns) == 0
        turns[dead_end, ] <- open_dirs[dead_end, ]                           # ...unless it's a dead end
        can_go <- rowSums(turns) > 0             # FALSE only on an isolated road pixel
        pick <- max.col(turns * matrix(runif(length(turns)), nrow(turns)))  # random allowed direction
        tr$dir[stuck[can_go]] <- pick[can_go]
        ahead[stuck[can_go]] <- grid$road_nbr[cbind(tr$pos[stuck[can_go]], pick[can_go])]
      }
      moved <- !is.na(ahead)
      tr$pos[moved] <- ahead[moved]
    }

    # ---- 5. settling --------------------------------------------------------------
    tr$left[drivers] <- tr$left[drivers] - 1L     # only driving counts towards the trip
    done <- drivers[tr$left[drivers] <= 0]
    settled <- logical(nrow(tr))
    for (i in done) {
      r0 <- (tr$pos[i] - 1) %% nr + 1; c0 <- (tr$pos[i] - 1) %/% nr + 1
      h <- tr$home_dist[i]
      square <- function(reach) {                 # all cells within `reach` of where they stopped
        rows <- max(1, r0 - reach):min(nr, r0 + reach); cols <- max(1, c0 - reach):min(nc, c0 + reach)
        as.vector(outer(rows, (cols - 1) * nr, `+`))
      }
      spots <- square(h + 2)
      spots <- spots[state[spots] == -1L & !map$lake[spots] & grid$road_dist[spots] %in% (h - 1):(h + 1)]
      if (length(spots) == 0) {                   # fall back to any empty cell nearby
        spots <- square(5)
        spots <- spots[state[spots] == -1L & !map$lake[spots]]
      }
      if (length(spots) > 0) {
        state[spots[sample.int(length(spots), 1)]] <- tr$state[i]
        settled[i] <- TRUE
      }
    }
    tr <- tr[!settled, ]

    if (t %% record_every == 0) frames[[length(frames) + 1]] <- list(t = t, state = state, travellers = tr)
    if (!any(state == 1) && !any(tr$state == 1)) break
  }
  list(frames = frames, t_end = t,
       deaths = sum(state == 3) + deaths_road, deaths_road = deaths_road)
}


# Share of the occupied cells around each labelled place that were ever infected
# (infected, recovered or dead).
# Used for a rough "which place had the most infection" table: a square of
# +- `radius` cells around each label. (Proper town boundaries would need a map
# with town outlines.)
infected_near <- function(map, state, radius = 5) {
  sapply(seq_len(nrow(map$label_pos)), function(k) {
    rows <- max(1, map$label_pos[k, 1] - radius):min(nrow(state), map$label_pos[k, 1] + radius)
    cols <- max(1, map$label_pos[k, 2] - radius):min(ncol(state), map$label_pos[k, 2] + radius)
    s <- state[rows, cols]
    mean(s[s >= 0] >= 1)
  })
}


# Plot one or more recorded frames: cells coloured by state, travellers as dots.
plot_grid_frames <- function(map, frames) {
  nr <- nrow(map$road)
  cells <- do.call(rbind, lapply(frames, function(f) data.frame(
    row = as.vector(row(f$state)), col = as.vector(col(f$state)), s = as.vector(f$state),
    panel = paste("Day", f$t))))
  cells$what <- factor(ifelse(map$lake[cbind(cells$row, cells$col)], "lake",
                       c("empty", "susceptible", "infected", "recovered", "dead")[cells$s + 2]),
                       levels = c("susceptible", "infected", "recovered", "dead", "empty", "lake"))
  trav <- do.call(rbind, lapply(frames, function(f) if (nrow(f$travellers) > 0) data.frame(
    row = (f$travellers$pos - 1) %% nr + 1, col = (f$travellers$pos - 1) %/% nr + 1,
    status = factor(c("susceptible", "infected", "recovered")[f$travellers$state + 1],
                    levels = c("susceptible", "infected", "recovered")),
    panel = paste("Day", f$t))))
  roads <- data.frame(row = (which(map$road == 1) - 1) %% nr + 1, col = (which(map$road == 1) - 1) %/% nr + 1)
  labels <- data.frame(name = map$names, col = map$label_pos[, 2], row = map$label_pos[, 1] - 6)
  lev <- paste("Day", sapply(frames, `[[`, "t"))
  cells$panel <- factor(cells$panel, levels = lev)
  if (!is.null(trav)) trav$panel <- factor(trav$panel, levels = lev)

  ggplot() +
    geom_raster(data = cells, aes(col, -row, fill = what)) +
    geom_tile(data = roads, aes(col, -row), fill = "grey20", alpha = 0.25) +
    { if (!is.null(trav)) geom_point(data = trav, aes(col, -row, colour = status), size = 1.2) } +
    geom_label(data = labels, aes(col, -row, label = name), size = 3.3, fill = "white", colour = "black", alpha = 0.85) +
    facet_wrap(~panel) +
    scale_fill_manual(values = c(susceptible = "grey88", infected = "#E69F00", recovered = "#56B4E9",
                                 dead = "#5E3C99", empty = "white", lake = "#cfe8f3"),
                      drop = FALSE, name = "Residents") +
    scale_colour_manual(values = c(susceptible = "grey15", infected = "#D55E00", recovered = "#0072B2"),
                        drop = FALSE, name = "Travellers") +
    guides(colour = guide_legend(override.aes = list(size = 3))) +
    coord_equal(expand = FALSE) + theme_void(base_size = 12) +
    theme(strip.text = element_text(face = "bold", size = 13), legend.position = "bottom",
          legend.box = "vertical", plot.background = element_rect(fill = "white", colour = NA),
          panel.border = element_rect(fill = NA, colour = "grey60"))
}


# Run plot_grid_frames() on every `every`-th recorded day and join the frames
# into a GIF with gifski (or magick if gifski isn't installed).
make_grid_gif <- function(map, sim, gif_file, every = 3, delay = 0.1, title = NULL) {
  aspect <- nrow(map$road) / ncol(map$road)
  w_in <- 7; h_in <- w_in * aspect + 1.6
  frame_dir <- tempfile("grid_frames_"); dir.create(frame_dir)
  files <- character(0)
  for (f in sim$frames[seq(1, length(sim$frames), by = every)]) {
    file <- file.path(frame_dir, sprintf("frame_%04d.png", f$t))
    p <- plot_grid_frames(map, list(f)) + labs(title = title) +
      theme(strip.text = element_text(size = 15, face = "bold"))
    ggsave(file, p, width = w_in, height = h_in, dpi = 90)
    files <- c(files, file)
  }
  if (requireNamespace("gifski", quietly = TRUE)) {
    gifski::gifski(files, gif_file = gif_file, width = 90 * w_in, height = round(90 * h_in),
                   delay = delay, progress = FALSE)
  } else if (requireNamespace("magick", quietly = TRUE)) {
    magick::image_write(magick::image_animate(magick::image_read(files), delay = round(100 * delay)), gif_file)
  } else stop("Install gifski to make GIFs: install.packages(\"gifski\")")
  unlink(frame_dir, recursive = TRUE)
  invisible(gif_file)
}
