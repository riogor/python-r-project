cluster_map <- function(assignments) {
  countries <- unique(assignments$region)
  region_map <- function(name) {
    box <- filter(regions, region == name)
    # Leave room for the Pacific and the Andes beside Chile's long coastline.
    pad <- if (name == "Chile") 4 else 1
    lon <- c(box$west - pad, box$east + pad)
    lat <- c(box$south - 1, box$north + 1)
    land <- map_data("world", xlim = lon + c(-1, 1), ylim = lat + c(-1, 1), lforce = "e")
    events <- assignments |> filter(region == name) |>
      mutate(panel = paste(region, dimension))

    ggplot(events, aes(longitude, latitude)) +
      geom_polygon(data = land, aes(long, lat, group = group, fill = region == name),
                   colour = "#536B73", linewidth = 0.3, inherit.aes = FALSE) +
      scale_fill_manual(values = c("FALSE" = "#F2F1EB", "TRUE" = "#DCE6D6"), guide = "none") +
      annotate("rect", xmin = box$west, xmax = box$east, ymin = box$south, ymax = box$north,
               fill = NA, colour = "#537C96", linetype = "dashed", linewidth = 0.35) +
      geom_point(data = filter(events, cluster == 0), colour = "grey45", size = 0.4,
                 stroke = 0, alpha = 0.6) +
      geom_point(data = filter(events, cluster > 0), aes(colour = factor(cluster)),
                 size = 0.6, stroke = 0, show.legend = FALSE) +
      facet_wrap(~panel, ncol = if (name == "Japan" && length(countries) == 2) 1 else 2) +
      coord_fixed(1 / cos(mean(lat) * pi / 180), xlim = lon, ylim = lat, expand = FALSE) +
      labs(x = NULL, y = NULL) +
      theme(panel.background = element_rect(fill = "#E8F3F8", colour = NA),
            panel.grid = element_blank(), strip.text = element_text(face = "bold"))
  }

  key <- labs(title = "DBSCAN earthquake clusters",
              subtitle = "Coloured points: clusters     Grey points: noise     Dashed line: study area")
  if (length(countries) == 1) return(region_map(countries[1]) + key)

  # Measure the panels without opening Rplots.pdf in non-interactive sessions.
  pdf(NULL)
  on.exit(dev.off())
  # Stack the two Japan maps next to the two tall Chile maps on one page.
  ggplot() +
    annotation_custom(ggplotGrob(region_map("Japan")), xmin = 0, xmax = 0.4) +
    annotation_custom(ggplotGrob(region_map("Chile")), xmin = 0.4, xmax = 1) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    key +
    theme_void(base_size = 12) +
    theme(plot.margin = margin(12, 12, 12, 12), plot.title = element_text(face = "bold"))
}

run_clustering <- function(df, max_events = 20000, eps_km = 25, min_pts = 10) {
  eq <- valid_locations(df) |>
    filter(type == "earthquake", is.finite(depth)) |>
    drop_na(id) |> distinct(id, .keep_all = TRUE)

  assignments <- tibble()
  results <- tibble()
  knn <- tibble()

  for (region_name in c("Japan", "Chile")) {
    box <- regions |> filter(region == region_name)
    data <- in_region(eq, box) |> select(id, latitude, longitude, depth, magnitude)
    available <- nrow(data)
    if (available < min_pts) next
    data <- sample_rows(data, max_events)

    # Convert latitude/longitude to local x/y coordinates in km.
    lat0 <- (box$south + box$north) / 2
    lon0 <- (box$west + box$east) / 2
    projection <- paste0("+proj=aeqd +lat_0=", lat0, " +lon_0=", lon0,
                         " +datum=WGS84 +units=m +no_defs")
    points <- sf::st_as_sf(data, coords = c("longitude", "latitude"), crs = 4326)
    xy <- sf::st_coordinates(sf::st_transform(points, projection)) / 1000
    data$x_km <- xy[, 1]
    data$y_km <- xy[, 2]

    for (dim in c("2D", "3D")) {
      x <- xy
      if (dim == "3D") x <- cbind(xy, depth = data$depth)

      # k-nearest neighbour distance plot for choosing eps.
      distances <- sort(dbscan::kNNdist(x, k = min_pts - 1))
      knn <- bind_rows(knn, tibble(region = region_name, dimension = dim,
                                   rank = seq_along(distances), distance_km = distances))
      for (eps in eps_km * c(0.75, 1, 1.25)) {
        elapsed <- system.time(fit <- dbscan::dbscan(x, eps = eps, minPts = min_pts))
        sizes <- table(fit$cluster[fit$cluster > 0])
        results <- bind_rows(results, tibble(
          region = region_name, dimension = dim, eps_km = eps, min_pts = min_pts,
          available = available, n = nrow(data), clusters = length(sizes),
          noise = sum(fit$cluster == 0), noise_pct = mean(fit$cluster == 0) * 100,
          largest_cluster = if (length(sizes)) max(sizes) else 0,
          elapsed_seconds = elapsed[["elapsed"]]
        ))
        if (eps == eps_km) {
          assignments <- bind_rows(assignments, data |>
            mutate(region = region_name, dimension = dim, cluster = fit$cluster))
        }
      }
    }
  }

  if (nrow(assignments) == 0) {
    warning("Not enough events for DBSCAN.")
    return(invisible(NULL))
  }
  save_table(assignments, "dbscan_assignments")
  save_table(results, "dbscan_summary")
  save_table(knn, "dbscan_knn")
  save_table(assignments |> filter(cluster > 0) |>
               count(region, dimension, cluster, name = "n"), "dbscan_cluster_sizes")

  p <- ggplot(knn, aes(rank, distance_km)) + geom_line() +
    geom_hline(yintercept = eps_km, linetype = 2) +
    facet_grid(region ~ dimension, scales = "free")
  save_plot(p, "dbscan_knn", 10, 7)

  save_plot(cluster_map(assignments), "dbscan_clusters", 11, 9)

  p <- ggplot(filter(results, eps_km == .env$eps_km),
              aes(dimension, clusters, fill = dimension)) +
    geom_col() + facet_wrap(~region, scales = "free_y") +
    labs(title = "DBSCAN 2D vs 3D")
  save_plot(p, "dbscan_comparison")
  invisible(results)
}
