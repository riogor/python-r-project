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

  p <- ggplot(assignments, aes(longitude, latitude)) +
    geom_point(data = filter(assignments, cluster == 0), colour = "grey80", size = 0.3) +
    geom_point(data = filter(assignments, cluster > 0), aes(colour = factor(cluster)),
               size = 0.5, show.legend = FALSE) +
    facet_wrap(~region + dimension, scales = "free") +
    labs(title = "DBSCAN clusters (grey: noise)")
  save_plot(p, "dbscan_clusters", 11, 9)

  p <- ggplot(filter(results, eps_km == .env$eps_km),
              aes(dimension, clusters, fill = dimension)) +
    geom_col() + facet_wrap(~region, scales = "free_y") +
    labs(title = "DBSCAN 2D vs 3D")
  save_plot(p, "dbscan_comparison")
  invisible(results)
}
