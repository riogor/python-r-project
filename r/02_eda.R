run_eda <- function(df) {
  eq <- df |> filter(type == "earthquake")
  missing <- tibble(column = names(df), missing = colSums(is.na(df)),
                    missing_pct = 100 * missing / nrow(df))
  years <- eq |> filter(!is.na(time)) |> count(year = year(time), name = "events")
  types <- df |> count(type, sort = TRUE, name = "events")
  mag_types <- eq |> count(mag_type, sort = TRUE, name = "events")
  networks <- df |> count(net, sort = TRUE, name = "events")
  save_table(missing, "eda_missing")
  save_table(years, "eda_years")
  save_table(types, "eda_event_types")
  save_table(mag_types, "eda_magnitude_types")
  save_table(networks, "eda_networks")
  save_table(df |> count(status, sort = TRUE), "eda_status")
  save_table(tibble(rows = nrow(df), earthquakes = nrow(eq),
                    duplicate_ids = sum(duplicated(df$id[!is.na(df$id)])),
                    missing_ids = sum(is.na(df$id))), "eda_catalog_summary")

  # Aggregate before plotting millions of rows. Negative depth is retained.
  mags <- eq |> filter(is.finite(magnitude)) |>
    count(magnitude = round(magnitude * 10) / 10, name = "events")
  depths <- eq |> filter(is.finite(depth)) |>
    count(depth_km = floor(depth / 10) * 10, name = "events")
  save_table(mags, "eda_magnitude")
  save_table(depths, "eda_depth")

  save_plot(ggplot(years, aes(year, events)) + geom_line() +
              labs(title = "Recorded earthquakes by year", y = "Events"), "eda_years")
  save_plot(ggplot(mags, aes(magnitude, events)) + geom_col(width = 0.095) +
              labs(title = "Magnitude distribution (mixed scales, descriptive)"),
            "eda_magnitude")
  save_plot(ggplot(depths, aes(depth_km, events)) + geom_col(width = 9) +
              labs(title = "Depth distribution (10 km bins)"), "eda_depth")
  save_plot(ggplot(types, aes(reorder(type, events), events)) + geom_col() +
              scale_y_log10() + coord_flip() +
              labs(title = "Catalog event types", x = NULL), "eda_event_types", height = 8)

  points <- valid_locations(eq)
  map_sample <- sample_rows(points |> select(id, longitude, latitude, magnitude), 30000)
  large <- points |> filter(is.finite(magnitude), magnitude >= 6) |>
    select(id, longitude, latitude, magnitude, mag_type, time)
  save_table(map_sample, "eda_map_sample")
  save_table(large, "eda_large_events")
  world <- map_data("world")
  world_map <- ggplot(world, aes(long, lat, group = group)) +
    geom_polygon(fill = "grey90", colour = "white", linewidth = 0.1) +
    coord_quickmap() + labs(x = "Longitude", y = "Latitude")
  save_plot(world_map +
              geom_point(data = map_sample, aes(longitude, latitude), inherit.aes = FALSE,
                         size = 0.3, alpha = 0.4, colour = "steelblue") +
              labs(title = "Recorded earthquakes (random sample)"), "eda_world", 11, 6)
  save_plot(world_map +
              geom_point(data = large, aes(longitude, latitude, colour = magnitude),
                         inherit.aes = FALSE, size = 0.8, alpha = 0.6) +
              labs(title = "Recorded large events (M >= 6)"), "eda_large_events", 11, 6)

  pairs <- eq |> filter(is.finite(magnitude), is.finite(depth)) |> select(magnitude, depth)
  save_table(tibble(n = nrow(pairs),
                    pearson = if (nrow(pairs) > 1) cor(pairs$magnitude, pairs$depth) else NA_real_),
             "eda_magnitude_depth_summary")
  scatter <- sample_rows(pairs, 30000)
  save_table(scatter, "eda_magnitude_depth_sample")
  save_plot(ggplot(scatter, aes(depth, magnitude)) + geom_point(alpha = 0.15, size = 0.5) +
              labs(title = "Magnitude vs depth (sample)", x = "Depth (km)"),
            "eda_magnitude_depth")
  invisible(NULL)
}
