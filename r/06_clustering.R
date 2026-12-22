source("r/01_preprocessing.R")

# DBSCAN измеряет расстояния в километрах. Центр проекции берём в середине региона.
local_coordinates <- function(data, box) {
  lat0 <- (box$south + box$north) / 2
  lon0 <- (box$west + box$east) / 2
  projection <- paste0(
    "+proj=aeqd +lat_0=", lat0, " +lon_0=", lon0,
    " +datum=WGS84 +units=m +no_defs"
  )

  points <- sf::st_as_sf(data, coords = c("longitude", "latitude"), crs = 4326)
  projected <- sf::st_transform(points, projection)
  sf::st_coordinates(projected) / 1000
}

# Проверяем, как меняется результат, если уменьшить или увеличить радиус на 25%.
compare_radii <- function(coords, eps_km, min_pts) {
  results <- tibble()
  for (radius in eps_km * c(0.75, 1, 1.25)) {
    elapsed <- system.time({
      fit <- dbscan::dbscan(coords, eps = radius, minPts = min_pts)
    })

    # DBSCAN помечает шум нулём. На карту выводим только основной радиус.
    cluster <- fit$cluster
    if (radius == eps_km) main_cluster <- cluster
    sizes <- table(cluster[cluster > 0])

    row <- tibble(
      eps_km = radius, min_pts = min_pts, n = nrow(coords),
      clusters = length(sizes),
      noise = sum(cluster == 0),
      noise_pct = mean(cluster == 0) * 100,
      largest_cluster = max(0, sizes),
      elapsed_seconds = elapsed[["elapsed"]]
    )
    results <- bind_rows(results, row)
  }
  list(summary = results, cluster = main_cluster)
}

run_clustering <- function(df, max_events = 20000, eps_km = 25, min_pts = 10) {
  eq <- valid_locations(df) |>
    filter(type == "earthquake", is.finite(depth)) |>
    drop_na(id) |>
    distinct(id, .keep_all = TRUE) |>
    select(id, latitude, longitude, depth, magnitude)

  assignments <- tibble()
  results <- tibble()
  knn <- tibble()

  for (region_name in c("Japan", "Chile")) {
    box <- regions |> filter(region == region_name)
    data <- in_region(eq, box)
    available <- nrow(data)
    if (available < min_pts) next

    # Для 2D и 3D используем одни и те же события. В 3D добавляем глубину.
    data <- sample_rows(data, max_events)
    xy <- local_coordinates(data, box)
    data$x_km <- xy[, 1]
    data$y_km <- xy[, 2]
    coordinates <- list("2D" = xy, "3D" = cbind(xy, depth = data$depth))

    for (mode in names(coordinates)) {
      coords <- coordinates[[mode]]
      # Сама точка входит в minPts, поэтому ищем ещё minPts - 1 соседей.
      distances <- sort(dbscan::kNNdist(coords, k = min_pts - 1))
      knn <- bind_rows(knn, tibble(
        region = region_name, dimension = mode,
        rank = seq_along(distances), distance_km = distances
      ))

      fit <- compare_radii(coords, eps_km, min_pts)
      stats <- fit$summary |>
        mutate(region = region_name, dimension = mode, available = available) |>
        select(region, dimension, eps_km, min_pts, available, everything())
      results <- bind_rows(results, stats)

      labels <- data |>
        mutate(region = region_name, dimension = mode, cluster = fit$cluster)
      assignments <- bind_rows(assignments, labels)
    }
  }

  if (nrow(assignments) == 0) {
    warning("Not enough events for DBSCAN.")
    return(invisible(NULL))
  }

  sizes <- assignments |>
    filter(cluster > 0) |>
    count(region, dimension, cluster, name = "n")
  save_table(assignments, "dbscan_assignments")
  save_table(results, "dbscan_summary")
  save_table(knn, "dbscan_knn")
  save_table(sizes, "dbscan_cluster_sizes")

  plot_clusters(assignments, results, knn, eps_km)
  invisible(results)
}

region_map <- function(assignments, region_name, columns = 2) {
  box <- regions |> filter(region == region_name)
  events <- assignments |>
    filter(region == region_name) |>
    mutate(panel = paste(region, dimension))

  # Для вытянутой карты Чили оставляем побольше места по бокам.
  pad <- if (region_name == "Chile") 4 else 1
  lon <- c(box$west - pad, box$east + pad)
  lat <- c(box$south - 1, box$north + 1)
  land <- map_data("world", xlim = lon + c(-1, 1), ylim = lat + c(-1, 1), lforce = "e")

  ggplot(events, aes(longitude, latitude)) +
    geom_polygon(
      data = land, aes(long, lat, group = group, fill = region == region_name),
      colour = "#536B73", linewidth = 0.3, inherit.aes = FALSE
    ) +
    scale_fill_manual(values = c("FALSE" = "#F2F1EB", "TRUE" = "#DCE6D6"), guide = "none") +
    annotate(
      "rect", xmin = box$west, xmax = box$east, ymin = box$south, ymax = box$north,
      fill = NA, colour = "#537C96", linetype = "dashed", linewidth = 0.35
    ) +
    geom_point(
      data = filter(events, cluster == 0), colour = "grey45",
      size = 0.4, stroke = 0, alpha = 0.6
    ) +
    geom_point(
      data = filter(events, cluster > 0), aes(colour = factor(cluster)),
      size = 0.6, stroke = 0, show.legend = FALSE
    ) +
    facet_wrap(~panel, ncol = columns) +
    coord_fixed(1 / cos(mean(lat) * pi / 180), xlim = lon, ylim = lat, expand = FALSE) +
    labs(x = NULL, y = NULL) +
    theme(
      panel.background = element_rect(fill = "#E8F3F8", colour = NA),
      panel.grid = element_blank(),
      strip.text = element_text(face = "bold")
    )
}

cluster_map <- function(assignments) {
  countries <- unique(assignments$region)
  key <- labs(
    title = "DBSCAN earthquake clusters",
    subtitle = "Coloured points: clusters     Grey points: noise     Dashed line: study area"
  )
  if (length(countries) == 1) {
    return(region_map(assignments, countries[1]) + key)
  }

  # Две карты Японии друг над другом слева, две карты Чили рядом справа.
  pdf(NULL)  # При сборке графика не создаём лишний Rplots.pdf.
  on.exit(dev.off())
  japan <- region_map(assignments, "Japan", columns = 1)
  chile <- region_map(assignments, "Chile", columns = 2)

  ggplot() +
    annotation_custom(ggplotGrob(japan), xmin = 0, xmax = 0.4) +
    annotation_custom(ggplotGrob(chile), xmin = 0.4, xmax = 1) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    key +
    theme_void(base_size = 12) +
    theme(plot.margin = margin(12, 12, 12, 12), plot.title = element_text(face = "bold"))
}

plot_clusters <- function(assignments, results, knn, radius) {
  plots <- list()
  plots$dbscan_knn <- ggplot(knn, aes(rank, distance_km)) +
    geom_line() +
    geom_hline(yintercept = radius, linetype = 2) +
    facet_grid(region ~ dimension, scales = "free")
  save_plot(plots$dbscan_knn, "dbscan_knn", 10, 7)

  plots$dbscan_clusters <- cluster_map(assignments)
  save_plot(plots$dbscan_clusters, "dbscan_clusters", 11, 9)

  comparison <- results |> filter(eps_km == radius)
  plots$dbscan_comparison <- ggplot(comparison, aes(dimension, clusters, fill = dimension)) +
    geom_col() +
    facet_wrap(~region, scales = "free_y") +
    labs(title = "DBSCAN 2D vs 3D")
  save_plot(plots$dbscan_comparison, "dbscan_comparison")
  save_pdf(plots, "clustering")
}

run_clustering_manual <- function() {
  df <- preprocess_catalog(load_catalog())
  run_clustering(df)
}
