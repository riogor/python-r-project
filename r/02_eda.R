source("r/01_preprocessing.R")

# Один и тот же график частот для типа события, шкалы, статуса и сети.
category_plot <- function(values, title, limit = NULL) {
  counts <- tibble(value = values) |>
    count(value, name = "events", sort = TRUE) |>
    mutate(value = replace_na(as.character(value), "NA"))

  if (!is.null(limit)) counts <- head(counts, limit)

  ggplot(counts, aes(events, reorder(value, events))) +
    geom_col() +
    scale_x_log10() +
    labs(title = title, x = "Events (log scale)", y = NULL)
}

run_eda <- function(df, show_plots = interactive()) {
  eq <- df |> filter(type == "earthquake")
  plots <- list()

  # Пропуски считаем по всему каталогу.
  missing <- tibble(column = names(df), missing_pct = colMeans(is.na(df)) * 100)
  plots$eda_missing <- ggplot(missing, aes(missing_pct, reorder(column, missing_pct))) +
    geom_col() +
    labs(title = "Missing values", x = "Missing (%)", y = NULL)

  # Распределения по годам, магнитуде и глубине только для землетрясений.
  years <- eq |>
    filter(!is.na(time)) |>
    count(year = year(time), name = "events")
  plots$eda_years <- ggplot(years, aes(year, events)) +
    geom_line() +
    geom_point() +
    labs(title = "Recorded earthquakes by year", y = "Events")

  magnitudes <- eq |>
    filter(is.finite(magnitude)) |>
    count(magnitude = round(magnitude * 10) / 10, name = "events")
  plots$eda_magnitude <- ggplot(magnitudes, aes(magnitude, events)) +
    geom_col(width = 0.095) +
    labs(title = "Magnitude distribution (mixed scales)")

  depths <- eq |>
    filter(is.finite(depth)) |>
    count(depth_km = floor(depth / 10) * 10, name = "events")
  plots$eda_depth <- ggplot(depths, aes(depth_km, events)) +
    geom_col(width = 9) +
    labs(title = "Depth distribution (10 km bins)", x = "Depth (km)")

  plots$eda_event_types <- category_plot(df$type, "Distribution: type")
  plots$eda_magnitude_types <- category_plot(eq$mag_type, "Distribution: mag_type")
  plots$eda_status <- category_plot(df$status, "Distribution: status")
  plots$eda_networks <- category_plot(df$net, "Top 20 networks", limit = 20)

  # На первую карту берём выборку, на вторую — все сильные землетрясения.
  points <- valid_locations(eq)
  map_sample <- sample_rows(points, 30000)
  large <- points |> filter(is.finite(magnitude), magnitude >= 6)

  world <- ggplot() +
    geom_polygon(
      data = map_data("world"), aes(long, lat, group = group),
      fill = "grey90", colour = "white", linewidth = 0.1
    ) +
    coord_quickmap() +
    labs(x = "Longitude", y = "Latitude")

  plots$eda_world <- world +
    geom_point(
      data = map_sample, aes(longitude, latitude),
      size = 0.3, alpha = 0.4, colour = "steelblue"
    ) +
    labs(title = "Recorded earthquakes (sample)")

  plots$eda_large_events <- world +
    geom_point(
      data = large, aes(longitude, latitude, colour = magnitude),
      size = 0.8, alpha = 0.6
    ) +
    labs(title = "Large earthquakes (M >= 6)")

  # Корреляцию считаем до того, как отберём точки для графика.
  pairs <- eq |>
    filter(is.finite(magnitude), is.finite(depth)) |>
    select(magnitude, depth)
  correlation <- NA_real_
  if (nrow(pairs) > 1) {
    correlation <- cor(pairs$magnitude, pairs$depth)
  }

  scatter <- sample_rows(pairs, 30000)
  plots$eda_magnitude_depth <- ggplot(scatter, aes(depth, magnitude)) +
    geom_point(alpha = 0.15, size = 0.5) +
    labs(
      title = "Magnitude vs depth (sample)",
      subtitle = paste("Pearson correlation:", round(correlation, 3)),
      x = "Depth (km)", y = "Magnitude"
    )

  tall_plots <- c("eda_missing", "eda_event_types", "eda_magnitude_types", "eda_networks")
  for (name in names(plots)) {
    if (show_plots) print(plots[[name]])
    height <- if (name %in% tall_plots) 8 else 5
    save_plot(plots[[name]], name, width = 10, height = height)
  }
  save_pdf(plots, "eda")
  invisible(plots)
}

run_eda_manual <- function() {
  df <- preprocess_catalog(load_catalog())
  run_eda(df)
}
