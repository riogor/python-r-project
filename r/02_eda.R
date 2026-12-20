run_eda <- function(df, show_plots = interactive()) {
  eq <- df |> filter(type == "earthquake")

  missing <- tibble(
    column = names(df),
    missing_pct = colMeans(is.na(df)) * 100
  )
  years <- eq |> filter(!is.na(time)) |> count(year = year(time), name = "events")
  mags <- eq |> filter(is.finite(magnitude)) |>
    count(magnitude = round(magnitude * 10) / 10, name = "events")
  depths <- eq |> filter(is.finite(depth)) |>
    count(depth_km = floor(depth / 10) * 10, name = "events")

  plots <- list(
    eda_missing = ggplot(missing, aes(missing_pct, reorder(column, missing_pct))) +
      geom_col() + labs(title = "Missing values", x = "Missing (%)", y = NULL),
    eda_years = ggplot(years, aes(year, events)) +
      geom_line() + geom_point() + labs(title = "Recorded earthquakes by year", y = "Events"),
    eda_magnitude = ggplot(mags, aes(magnitude, events)) +
      geom_col(width = 0.095) + labs(title = "Magnitude distribution (mixed scales)"),
    eda_depth = ggplot(depths, aes(depth_km, events)) +
      geom_col(width = 9) + labs(title = "Depth distribution (10 km bins)", x = "Depth (km)")
  )

  # Distributions of categorical columns.
  categories <- c(type = "eda_event_types", mag_type = "eda_magnitude_types",
                  status = "eda_status", net = "eda_networks")
  for (column in names(categories)) {
    data <- if (column == "mag_type") eq else df
    counts <- data |>
      count(value = .data[[column]], name = "events", sort = TRUE) |>
      mutate(value = replace_na(as.character(value), "NA"))

    # Show the most common networks to keep the chart readable.
    if (column == "net") counts <- head(counts, 20)
    plots[[categories[[column]]]] <- ggplot(counts, aes(events, reorder(value, events))) +
      geom_col() + scale_x_log10() +
      labs(title = if (column == "net") "Top 20 networks" else paste("Distribution:", column),
           x = "Events (log scale)", y = NULL)
  }

  # Use samples for the scatter plots, not for the frequency distributions.
  points <- valid_locations(eq)
  map_sample <- sample_rows(points, 30000)
  large <- points |> filter(is.finite(magnitude), magnitude >= 6)
  world <- ggplot(map_data("world"), aes(long, lat, group = group)) +
    geom_polygon(fill = "grey90", colour = "white", linewidth = 0.1) +
    coord_quickmap() + labs(x = "Longitude", y = "Latitude")

  plots$eda_world <- world +
    geom_point(data = map_sample, aes(longitude, latitude), inherit.aes = FALSE,
               size = 0.3, alpha = 0.4, colour = "steelblue") +
    labs(title = "Recorded earthquakes (sample)")

  plots$eda_large_events <- world +
    geom_point(data = large, aes(longitude, latitude, colour = magnitude),
               inherit.aes = FALSE, size = 0.8, alpha = 0.6) +
    labs(title = "Large earthquakes (M >= 6)")

  pairs <- eq |> filter(is.finite(magnitude), is.finite(depth)) |> select(magnitude, depth)
  correlation <- if (nrow(pairs) > 1) cor(pairs$magnitude, pairs$depth) else NA_real_
  scatter <- sample_rows(pairs, 30000)
  plots$eda_magnitude_depth <- ggplot(scatter, aes(depth, magnitude)) +
    geom_point(alpha = 0.15, size = 0.5) +
    labs(title = "Magnitude vs depth (sample)",
         subtitle = paste("Pearson correlation:", round(correlation, 3)),
         x = "Depth (km)", y = "Magnitude")

  # Show graphs in VS Code, save PNGs and collect plots for the shared PDF.
  for (name in names(plots)) {
    if (show_plots) print(plots[[name]])
    height <- if (name %in% c("eda_missing", "eda_event_types", "eda_magnitude_types",
                              "eda_networks")) 8 else 5
    save_plot(plots[[name]], name, width = 10, height = height)
  }

  invisible(plots)
}
