# 02_run_travel_scan.R
#
# Question: How does the travel rate between two towns change how soon, and
#           how often, an epidemic in town A reaches town B?
#
# Reference case: tau = 0 (nobody travels), so town B is never infected.
#
# Prediction (written before running): infected people reach B at a rate
# proportional to tau times the number infected in A. So B is reached sooner
# and more often as tau grows, and arrival time should fall roughly linearly
# in log(tau) while A is still growing exponentially. Below that, B is often
# never reached; above it, arrival can't be faster than the trip itself.
#
# Run from the project folder (open the .Rproj in RStudio, then source this
# file). Writes figures to figures/ and the simulation results to results/.
# Every parameter here is a toy value; the scan over tau is the experiment.

source("R/roads.R")
source("R/model.R")
library(ggplot2)
theme_set(theme_classic(base_size = 14))
dir.create("figures", showWarnings = FALSE)
dir.create("results", showWarnings = FALSE)

n_reps   <- 200                              # replicates per travel rate (use 20 for a quick test)
tau_vals <- 10^seq(-4, -1.5, by = 0.25)      # travel rates to scan

# ---- map ---------------------------------------------------------------------
set.seed(1)                                  # fixes the random road layout
map <- make_two_town_map(size = 64, centres = rbind(c(20, 14), c(44, 50)),
                         town_radius = 4, n_road = 200)
signposts <- make_signposts(map)

road_dist  <- min(flood_distance(map$walkable, map$town == 1)[map$town == 2])
cells_town <- sum(map$town == 1)

# ---- parameters (toy values) -------------------------------------------------
pars <- list(n_per_town = 1000, I0 = 10, q = 0.1, v = 8, stay = 3, t_max = 600)
R0 <- 2
# Each step a person shares a cell with about (n_per_town - 1) / cells_town
# others and infects each with probability p, for 1 / q steps on average:
#   R0 = (people per cell) * p / q
pars$p <- R0 * pars$q / ((pars$n_per_town - 1) / cells_town)
trip_steps <- ceiling(road_dist / pars$v)

cat("Road pixels:", sum(map$road), "| road distance A to B:", road_dist,
    "cells | trip:", trip_steps, "steps | p =", signif(pars$p, 3), "\n")

run <- function(tau) do.call(simulate_travel, c(list(map, signposts, tau = tau), pars))


# ---- figure 1: road maps -----------------------------------------------------
# Method A on the same fake city as road_grid.py, Method B from one centre,
# and the two-town map the model uses.
fake_city <- function(size = 48, centre = c(25, 25)) {
  imp <- matrix(0, size, size)
  imp[seq(1, size, 6), ] <- 1                 # residential grid
  imp[, seq(1, size, 6)] <- 1
  imp[centre[1], ] <- 4                       # two main roads
  imp[, centre[2]] <- 4
  ring <- abs(sqrt((row(imp) - centre[1])^2 + (col(imp) - centre[2])^2) - 12) < 0.7
  imp[ring] <- 3                              # ring road
  imp
}
map_A <- trim_road_map(fake_city(), c(25, 25), 200)
set.seed(3)
map_B <- grow_roads(matrix(0L, 48, 48), c(25, 25), 200)

to_df <- function(m, panel) data.frame(row = as.vector(row(m)), col = as.vector(col(m)),
                                       cell = as.vector(m), panel = panel)
model_map <- ifelse(map$town == 1, "town A", ifelse(map$town == 2, "town B",
                    ifelse(map$road == 1, "road", "nothing")))
maps <- rbind(to_df(ifelse(map_A == 1, "road", "nothing"), paste0("A: trimmed city map (", sum(map_A), " px)")),
              to_df(ifelse(map_B == 1, "road", "nothing"), paste0("B: grown roads (", sum(map_B), " px)")),
              to_df(model_map, paste0("Model: two towns, ", sum(map$road), " road px")))

fig1 <- ggplot(maps, aes(col, row, fill = cell)) +
  geom_raster() +
  scale_y_reverse() +
  facet_wrap(~panel, scales = "free") +
  scale_fill_manual(values = c(nothing = "white", road = "black",
                               `town A` = "#E69F00", `town B` = "#56B4E9")) +
  theme_void(base_size = 12) + labs(fill = NULL) +
  theme(aspect.ratio = 1, panel.border = element_rect(fill = NA, colour = "grey60"))
ggsave("figures/fig1_road_maps.png", fig1, width = 11, height = 4.2, dpi = 150)


# ---- reference case: no travel -----------------------------------------------
set.seed(2026)                               # fixes the simulations
ref <- lapply(seq_len(n_reps), function(i) run(tau = 0))

# Sanity checks: B is never reached, and A's final size matches SIR theory
final_size <- uniroot(function(z) z - (1 - exp(-R0 * z)), c(1e-6, 1))$root
cat("Reference: runs where B was reached:", sum(!is.na(sapply(ref, `[[`, "arrival_B"))),
    "| mean attack rate in A:", round(mean(sapply(ref, `[[`, "attack_A")), 3),
    "| SIR final size:", round(final_size, 3), "\n")

# Average number of infected residents in A over time (runs that end early
# are padded with zeros)
t_len <- max(sapply(ref, `[[`, "t_end"))
I_A <- rowMeans(sapply(ref, function(r) c(r$I_A, rep(0, t_len - length(r$I_A)))))

# Early growth rate r of the epidemic in A (from 2% to 10% of the town infected)
early <- which(I_A > 0.02 * pars$n_per_town & I_A < 0.10 * pars$n_per_town &
               seq_along(I_A) < which.max(I_A))
r_growth <- unname(coef(lm(log(I_A[early]) ~ early))[2])
cat("Early growth rate r in A:", round(r_growth, 3), "per step\n")


# ---- the scan ----------------------------------------------------------------
scan <- do.call(rbind, lapply(tau_vals, function(tau) {
  do.call(rbind, lapply(seq_len(n_reps), function(i) {
    res <- run(tau)
    data.frame(tau = tau, rep = i, arrival_B = res$arrival_B,
               attack_A = res$attack_A, attack_B = res$attack_B)
  }))
}))
write.csv(scan, "results/travel_scan.csv", row.names = FALSE)

summ <- do.call(rbind, lapply(split(scan, scan$tau), function(d) data.frame(
  tau      = d$tau[1],
  p_reach  = mean(!is.na(d$arrival_B)),          # any infection inside B
  p_major  = mean(d$attack_B > 0.2),            # more than 20% of B infected
  median_arrival = median(d$arrival_B, na.rm = TRUE),
  attack_A = mean(d$attack_A))))
rownames(summ) <- NULL
print(summ, digits = 3)


# ---- theory ------------------------------------------------------------------
# Infections reach B at a rate c * tau * I_A(t - trip): proportional to how many
# people travel and how many of them are infected, delayed by the trip.
# Summing that rate over time gives the expected number of "seeding events"
# up to time t, and with Poisson events
#   P(B reached by t) = 1 - exp(-c * tau * load(t)),
# where load(t) is the cumulative number infected in A up to t - trip.
# c is one unknown constant: we fit it to P(B reached), then check whether
# the same c predicts the arrival times, which it was not fitted to.
load <- c(rep(0, trip_steps), cumsum(I_A))[seq_len(t_len)]
total_load <- sum(I_A)

n_reached <- sapply(split(scan, scan$tau), function(d) sum(!is.na(d$arrival_B)))
neg_loglik <- function(log_c) {
  p <- 1 - exp(-exp(log_c) * tau_vals * total_load)
  -sum(dbinom(n_reached, n_reps, pmin(p, 1 - 1e-12), log = TRUE))
}
c_hat <- exp(optimize(neg_loglik, c(-15, 5))$minimum)

tau_fine <- 10^seq(log10(min(tau_vals)), log10(max(tau_vals)), length.out = 100)
theory <- do.call(rbind, lapply(tau_fine, function(tau) {
  F_t <- (1 - exp(-c_hat * tau * load)) / (1 - exp(-c_hat * tau * total_load))
  data.frame(tau = tau,
             p_reach = 1 - exp(-c_hat * tau * total_load),
             median_arrival = which(F_t >= 0.5)[1])   # median, given B is reached
}))
cat("Fitted c:", signif(c_hat, 3), "\n")


# ---- figure 2 (main figure): arrival time against travel rate -----------------
arrived <- subset(scan, !is.na(arrival_B))
fig2 <- ggplot(arrived, aes(tau, arrival_B)) +
  geom_jitter(width = 0.03, height = 0, alpha = 0.15, size = 1, colour = "#E69F00") +
  geom_point(data = summ, aes(y = median_arrival), size = 3) +
  geom_line(data = theory, aes(y = median_arrival), linewidth = 1, colour = "#0072B2") +
  geom_hline(yintercept = trip_steps, linetype = "dotted") +
  scale_x_log10() +
  labs(x = expression("Travel rate " * tau * " (trips per person per step, log scale)"),
       y = "Steps until first infection in town B")
ggsave("figures/fig2_arrival_time.png", fig2, width = 7.5, height = 5, dpi = 150)


# ---- figure 3: how often town B is reached ------------------------------------
p_long <- rbind(data.frame(tau = summ$tau, P = summ$p_reach, what = "any infection in B"),
                data.frame(tau = summ$tau, P = summ$p_major, what = "major outbreak in B (>20%)"))
fig3 <- ggplot(p_long, aes(tau, P, colour = what)) +
  geom_line(data = theory, aes(tau, p_reach), inherit.aes = FALSE,
            linewidth = 1, colour = "#0072B2") +
  geom_point(size = 3) +
  scale_x_log10() +
  scale_colour_manual(values = c("black", "#D55E00")) +
  labs(x = expression("Travel rate " * tau * " (log scale)"),
       y = "Probability", colour = NULL) +
  theme(legend.position = "bottom")
ggsave("figures/fig3_probability_reached.png", fig3, width = 7.5, height = 5, dpi = 150)

cat("Done. Figures in figures/, results in results/travel_scan.csv\n")
