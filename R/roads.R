# roads.R
# Road maps on a pixel grid, ported from road_grid.py, plus the pieces the
# travel model needs: towns, a flood fill for road distances, and "signposts"
# that tell a traveller which neighbouring cell takes them closer to a town.
#
# Conventions
#   * A map is a matrix: 1 = road, 0 = no road.
#   * Cells are 4-connected (up, down, left, right), so no diagonal roads.
#   * R matrices are indexed [row, col]; a cell can also be addressed by its
#     linear index i = row + (col - 1) * nrow, which is what the model uses.

# The four directions as (d_row, d_col)
NEIGHBOURS <- rbind(c(-1, 0), c(1, 0), c(0, -1), c(0, 1))

# Turn a direction (dr, dc) left or right by 90 degrees
turn_left  <- function(d) c(-d[2],  d[1])
turn_right <- function(d) c( d[2], -d[1])

inside <- function(r, c, nr, nc) r >= 1 && r <= nr && c >= 1 && c <= nc


# -----------------------------------------------------------------------------
# Method A: trim a real road map down to exactly n_pixels
# -----------------------------------------------------------------------------
# importance : matrix, 0 = no road, bigger = more important road
# start      : c(row, col) of the city centre (must be on a road), or a
#              matrix with one row per centre to grow from several cities
# n_pixels   : how many road pixels to keep
#
# Best-first growth: always add the most important road pixel touching what
# has been built so far. road_grid.py keeps the candidates in a priority
# queue (heapq). With a few hundred candidates an ordinary vector plus
# order() does the same job, and is easier to read.
trim_road_map <- function(importance, start, n_pixels) {
  nr <- nrow(importance); nc <- ncol(importance)
  out  <- matrix(0L, nr, nc)
  seen <- matrix(FALSE, nr, nc)
  start <- matrix(start, ncol = 2)

  # the frontier: candidate pixels waiting to be added
  f_r <- start[, 1]; f_c <- start[, 2]; f_dist <- rep(0, nrow(start))
  seen[start] <- TRUE
  placed <- 0

  while (length(f_r) > 0 && placed < n_pixels) {
    # pick the most important candidate; break ties by distance from the
    # centre (as road_grid.py does), then by row and column
    imp  <- importance[cbind(f_r, f_c)]
    best <- order(-imp, f_dist, f_r, f_c)[1]
    r <- f_r[best]; c <- f_c[best]; d <- f_dist[best]
    f_r <- f_r[-best]; f_c <- f_c[-best]; f_dist <- f_dist[-best]

    out[r, c] <- 1L
    placed <- placed + 1

    # add its unseen road neighbours to the frontier
    for (k in 1:4) {
      rr <- r + NEIGHBOURS[k, 1]; cc <- c + NEIGHBOURS[k, 2]
      if (inside(rr, cc, nr, nc) && !seen[rr, cc] && importance[rr, cc] > 0) {
        seen[rr, cc] <- TRUE
        f_r <- c(f_r, rr); f_c <- c(f_c, cc); f_dist <- c(f_dist, d + 1)
      }
    }
  }
  out
}


# -----------------------------------------------------------------------------
# Method B: grow roads outward from one or more starting points
# -----------------------------------------------------------------------------
# grid     : an existing road matrix to build on (all zeros for a blank map)
# starts   : matrix with one row per starting point, columns (row, col)
# n_pixels : stop when the map has exactly this many road pixels in total
#
# Four "builders" leave every starting point, one per direction. Each step,
# every builder lays one pixel ahead of itself. With probability p_turn it
# turns left or right first; with probability p_branch it also spawns a new
# builder heading sideways. A builder that runs off the map dies.
grow_roads <- function(grid, starts, n_pixels,
                       p_turn = 0.08, p_branch = 0.06, max_steps = 10000) {
  nr <- nrow(grid); nc <- ncol(grid)
  starts <- matrix(starts, ncol = 2)
  for (i in seq_len(nrow(starts))) grid[starts[i, 1], starts[i, 2]] <- 1L
  placed <- sum(grid)

  # one builder per row: columns are row, col, d_row, d_col
  builders <- do.call(rbind, lapply(seq_len(nrow(starts)), function(i)
    cbind(starts[i, 1], starts[i, 2], NEIGHBOURS)))

  step <- 0
  while (placed < n_pixels && nrow(builders) > 0 && step < max_steps) {
    step <- step + 1
    new_builders <- list()
    for (b in seq_len(nrow(builders))) {
      if (placed >= n_pixels) break
      r <- builders[b, 1]; c <- builders[b, 2]
      d <- builders[b, 3:4]
      if (runif(1) < p_turn) {                      # turn left or right
        d <- if (runif(1) < 0.5) turn_right(d) else turn_left(d)
      }
      rr <- r + d[1]; cc <- c + d[2]
      if (!inside(rr, cc, nr, nc)) next             # ran off the map: builder dies
      if (grid[rr, cc] == 0) {
        grid[rr, cc] <- 1L
        placed <- placed + 1
      }
      new_builders[[length(new_builders) + 1]] <- c(rr, cc, d)
      if (runif(1) < p_branch) {                    # spawn a side road
        side <- if (runif(1) < 0.5) turn_right(d) else turn_left(d)
        new_builders[[length(new_builders) + 1]] <- c(rr, cc, side)
      }
    }
    builders <- if (length(new_builders) > 0) do.call(rbind, new_builders) else matrix(0, 0, 4)
  }
  grid
}


# 4-connected staircase line from p0 to p1, as in road_grid.py's line_pixels().
# Returns a matrix of (row, col) pixels, including both ends.
line_pixels <- function(p0, p1) {
  r <- p0[1]; c <- p0[2]
  pts <- list(c(r, c))
  while (r != p1[1] || c != p1[2]) {
    # step along whichever axis is further from the target
    if (abs(p1[1] - r) >= abs(p1[2] - c)) r <- r + sign(p1[1] - r) else c <- c + sign(p1[2] - c)
    pts[[length(pts) + 1]] <- c(r, c)
  }
  do.call(rbind, pts)
}


# -----------------------------------------------------------------------------
# Towns and a two-town map
# -----------------------------------------------------------------------------
# Town cells are square blocks around each centre. Returns a matrix of town
# ids: 0 = no town, 1 = town A, 2 = town B, ...
make_towns <- function(size, centres, radius) {
  town <- matrix(0L, size, size)
  for (k in seq_len(nrow(centres))) {
    rows <- (centres[k, 1] - radius):(centres[k, 1] + radius)
    cols <- (centres[k, 2] - radius):(centres[k, 2] + radius)
    town[rows, cols] <- k
  }
  town
}

# Build the map used by the model.
# 1. Lay a main road between the two town centres, so the towns are always
#    connected (two separately grown networks might never meet).
# 2. Spend the rest of the road budget with Method B builders that start at
#    both town centres.
# The layout is random: call set.seed() first to get the same map every time.
make_two_town_map <- function(size = 64, centres = rbind(c(20, 14), c(44, 50)),
                              town_radius = 3, n_road = 200,
                              p_turn = 0.08, p_branch = 0.06) {
  road <- matrix(0L, size, size)
  road[line_pixels(centres[1, ], centres[2, ])] <- 1L
  road <- grow_roads(road, centres, n_road, p_turn, p_branch)
  if (sum(road) != n_road) stop("Builders died before using the budget; try another seed.")

  town <- make_towns(size, centres, town_radius)
  list(road = road, town = town, walkable = road == 1 | town > 0, centres = centres)
}


# -----------------------------------------------------------------------------
# Flood fill and signposts
# -----------------------------------------------------------------------------
# Breadth-first flood fill over walkable cells, starting from all cells
# where `source` is TRUE. Returns the number of steps from the nearest
# source cell (NA where unreachable).
flood_distance <- function(walkable, source) {
  nr <- nrow(walkable); nc <- ncol(walkable)
  dist <- matrix(NA_integer_, nr, nc)
  queue <- which(source & walkable)
  dist[queue] <- 0L
  head <- 1
  while (head <= length(queue)) {
    i <- queue[head]; head <- head + 1
    r <- (i - 1) %% nr + 1; c <- (i - 1) %/% nr + 1
    for (k in 1:4) {
      rr <- r + NEIGHBOURS[k, 1]; cc <- c + NEIGHBOURS[k, 2]
      if (inside(rr, cc, nr, nc) && walkable[rr, cc] && is.na(dist[rr, cc])) {
        dist[rr, cc] <- dist[r, c] + 1L
        queue <- c(queue, rr + (cc - 1) * nr)
      }
    }
  }
  dist
}

# For every cell and every town, the neighbouring cell one step closer to
# that town. Returns a matrix with one row per cell (linear index) and one
# column per town. Cells inside the town point to themselves, so a traveller
# who has arrived simply stays put.
make_signposts <- function(map) {
  nr <- nrow(map$walkable); n_towns <- max(map$town)
  nxt <- matrix(NA_integer_, nr * ncol(map$walkable), n_towns)
  for (k in seq_len(n_towns)) {
    dist <- flood_distance(map$walkable, map$town == k)
    for (i in which(!is.na(dist))) {
      if (dist[i] == 0) { nxt[i, k] <- i; next }
      r <- (i - 1) %% nr + 1; c <- (i - 1) %/% nr + 1
      for (j in 1:4) {
        rr <- r + NEIGHBOURS[j, 1]; cc <- c + NEIGHBOURS[j, 2]
        if (inside(rr, cc, nr, ncol(dist)) && !is.na(dist[rr, cc]) &&
            dist[rr, cc] == dist[i] - 1) {
          nxt[i, k] <- rr + (cc - 1) * nr
          break
        }
      }
    }
  }
  nxt
}
