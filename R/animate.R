# animate.R
# Turn one recorded simulation (simulate_travel(..., record = TRUE)) into a GIF.
#
# Each frame shows
#   * roads in grey (plus lakes and the national border on real maps),
#   * every town coloured by the share of the people in it who are infected,
#   * every traveller on the road as a dot: blue = susceptible,
#     red = infected, grey = recovered.
#
# Frames are saved as PNGs with ggsave() and joined with the gifski package,
# as suggested in T5 (install.packages("gifski")). If gifski is not
# installed but magick is, magick is used instead.

library(ggplot2)

# ggplot2 4.0.2 and later need S7 1.0 or newer. With an older S7 every colour
# bar fails with "Can't find property <ggplot2::element_line>@arrow", and
# install.packages("ggplot2") does not update S7 by itself.
if (packageVersion("ggplot2") >= "4.0.2" && packageVersion("S7") < "1.0.0") {
  stop("Your S7 package is too old for this ggplot2. Run install.packages(\"S7\"), ",
       "then restart R (Session > Restart R) and run the script again.")
}

animate_spread <- function(map, sim, gif_file, every = 2, delay = 0.08,
                           t_last = sim$t_end, width_px = 600, max_share = 0.15) {
  n_towns <- max(map$town)
  if (is.null(map$names)) map$names <- paste("Town", LETTERS[seq_len(n_towns)])
  town_of <- as.vector(map$town)
  nr <- nrow(map$road)
  cell_row <- function(i) (i - 1) %% nr + 1
  cell_col <- function(i) (i - 1) %/% nr + 1

  # ---- layers that are the same in every frame ---------------------------------
  roads <- data.frame(row = cell_row(which(map$road == 1)), col = cell_col(which(map$road == 1)))
  town_df <- data.frame(row = cell_row(which(map$town > 0)), col = cell_col(which(map$town > 0)),
                        town = map$town[map$town > 0])
  label_df <- do.call(rbind, lapply(seq_len(n_towns), function(k) data.frame(
    town = k, col = mean(town_df$col[town_df$town == k]),
    row = min(town_df$row[town_df$town == k]) - 2.5)))

  base <- ggplot() +
    { if (!is.null(map$lakes)) geom_polygon(data = map$lakes, aes(col, -row, group = group),
                                            fill = "#cfe8f3", colour = NA) } +
    { if (!is.null(map$border)) geom_path(data = map$border, aes(col, -row, group = group),
                                          colour = "grey60", linetype = "dashed", linewidth = 0.4) } +
    geom_tile(data = roads, aes(col, -row), fill = "grey82") +
    # rows count down from the top, so plot -row to put row 1 at the top
    coord_equal(expand = FALSE, xlim = c(0.5, ncol(map$road) + 0.5), ylim = c(-nrow(map$road) - 0.5, -0.5)) +
    scale_fill_gradient(low = "grey97", high = "#D55E00", limits = c(0, max_share),
                        oob = scales::squish, labels = scales::percent,
                        name = "Infected\nin town") +
    scale_colour_manual(values = c(susceptible = "#0072B2", infected = "#D55E00", recovered = "grey45"),
                        drop = FALSE, name = "Travellers") +
    theme_void(base_size = 13) +
    guides(colour = guide_legend(override.aes = list(size = 3), order = 1),
           fill = guide_colourbar(order = 2)) +
    theme(plot.background = element_rect(fill = "white", colour = NA),
          panel.background = element_rect(fill = "white", colour = NA),
          plot.title = element_text(face = "bold"), legend.position = "bottom",
          legend.box = "vertical", legend.spacing.y = unit(2, "pt"),
          plot.margin = margin(8, 8, 8, 8))

  # ---- one PNG per frame ---------------------------------------------------------
  aspect <- nrow(map$road) / ncol(map$road)
  height_px <- round(width_px * aspect + 190)       # room for the title and legends
  frame_dir <- tempfile("frames_"); dir.create(frame_dir)
  steps <- seq(1, min(t_last, length(sim$frames)), by = every)
  files <- character(length(steps))

  for (f in seq_along(steps)) {
    fr <- sim$frames[[steps[f]]]

    # share infected among everyone currently inside each town
    in_town <- town_of[fr$pos]
    share <- sapply(seq_len(n_towns), function(k) mean(fr$state[in_town == k] == 1))
    town_df$share <- share[town_df$town]
    label_df$text <- sprintf("%s  %d%%", map$names, round(100 * share))

    on_road <- fr$mode == 1 | fr$mode == 3
    travellers <- data.frame(row = cell_row(fr$pos[on_road]), col = cell_col(fr$pos[on_road]),
                             state = factor(c("susceptible", "infected", "recovered")[fr$state[on_road] + 1],
                                            levels = c("susceptible", "infected", "recovered")))

    p <- base +
      geom_tile(data = town_df, aes(col, -row, fill = share)) +
      geom_point(data = travellers, aes(col, -row, colour = state), size = 1.3, alpha = 0.8) +
      geom_label(data = label_df, aes(col, -row, label = text), size = 3.6,
                 label.size = 0, fill = "white", alpha = 0.85) +
      labs(title = paste("Day", steps[f]),
           subtitle = sprintf("%d people travelling, %d of them infected",
                              sum(on_road), sum(on_road & fr$state == 1)))

    files[f] <- file.path(frame_dir, sprintf("frame_%04d.png", f))
    ggsave(files[f], p, width = width_px / 100, height = height_px / 100, dpi = 100)
  }

  # ---- join the frames -----------------------------------------------------------
  if (requireNamespace("gifski", quietly = TRUE)) {
    gifski::gifski(files, gif_file = gif_file, width = width_px, height = height_px,
                   delay = delay, progress = FALSE)
  } else if (requireNamespace("magick", quietly = TRUE)) {
    gif <- magick::image_animate(magick::image_read(files), delay = round(100 * delay), optimize = TRUE)
    magick::image_write(gif, gif_file)
  } else {
    stop("Install the gifski package to make GIFs: install.packages(\"gifski\")")
  }
  unlink(frame_dir, recursive = TRUE)
  invisible(gif_file)
}
