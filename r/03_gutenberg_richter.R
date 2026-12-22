source("r/01_preprocessing.R")

# Сравниваем три порога для одной шкалы магнитуд в одном регионе.
estimate_gr <- function(freq, mc_bin, delta, min_events) {
  thresholds <- c(all = min(freq$bin), Mc = mc_bin, Mc_plus_2_bins = mc_bin + 2)
  estimates <- tibble()

  for (method in names(thresholds)) {
    first_bin <- thresholds[[method]]
    threshold <- first_bin * delta
    selected <- freq |> filter(bin >= first_bin)
    n_events <- sum(selected$events)

    b <- NA_real_
    if (n_events >= min_events && nrow(selected) >= 2) {
      # Каждая магнитуда встречается столько раз, сколько событий в её интервале.
      mean_mag <- weighted.mean(selected$magnitude, selected$events)
      lower_edge <- threshold - delta / 2
      b <- log10(exp(1)) / (mean_mag - lower_edge)
    }

    # Из log10(N) = a - b * M находим a при M = threshold.
    estimates <- bind_rows(estimates, tibble(
      region = freq$region[1],
      mag_type = as.character(freq$mag_type[1]),
      method = method,
      mc = mc_bin * delta,
      threshold = threshold,
      n = n_events,
      b_value = b,
      a_value = log10(n_events) + b * threshold
    ))
  }
  estimates
}

run_gr <- function(df, delta = 0.1, min_events = 100) {
  eq <- df |>
    filter(type == "earthquake", is.finite(magnitude), !is.na(mag_type), mag_type != "")
  curves <- tibble()
  results <- tibble()

  for (region_name in c("Global", regions$region)) {
    events <- eq
    if (region_name != "Global") {
      box <- regions |> filter(region == region_name)
      events <- in_region(eq, box)
    }

    # Считаем частоты отдельно для каждой шкалы, например ml и mb.
    frequencies <- events |>
      count(mag_type, bin = round(magnitude / delta), name = "events") |>
      arrange(bin)

    for (scale_name in unique(as.character(frequencies$mag_type))) {
      freq <- frequencies |> filter(mag_type == scale_name)
      if (sum(freq$events) < min_events || nrow(freq) < 3) next

      # MAXC оценивает Mc по самому частому интервалу магнитуд.
      mc_bin <- freq$bin[which.max(freq$events)]
      freq <- freq |>
        mutate(
          region = region_name,
          magnitude = bin * delta,
          cumulative = rev(cumsum(rev(events))),  # Число событий с M >= m
          mc = mc_bin * delta
        )

      curves <- bind_rows(curves, freq)
      estimates <- estimate_gr(freq, mc_bin, delta, min_events)
      results <- bind_rows(results, estimates)
    }
  }

  if (nrow(curves) == 0) {
    warning("Not enough events for Gutenberg-Richter.")
    return(invisible(NULL))
  }

  curves <- curves |> select(region, mag_type, magnitude, events, cumulative, mc)
  save_table(curves, "gr_curves")
  save_table(results, "gr_summary")
  plot_gr(curves, results)
}

plot_gr <- function(curves, results) {
  # Для графика берём самую распространённую шкалу в каждом регионе.
  scales <- curves |>
    group_by(region, mag_type) |>
    summarise(n = sum(events), .groups = "drop") |>
    group_by(region) |>
    slice_max(n, n = 1, with_ties = FALSE) |>
    ungroup()

  shown <- semi_join(curves, scales, by = c("region", "mag_type"))
  coefficients <- results |>
    filter(method == "Mc", !is.na(b_value)) |>
    select(region, mag_type, threshold, a_value, b_value)
  fitted <- shown |>
    inner_join(coefficients, by = c("region", "mag_type")) |>
    filter(magnitude >= threshold) |>
    mutate(predicted = 10^(a_value - b_value * magnitude))

  plots <- list()
  plots$gr_curves <- ggplot(shown, aes(magnitude, cumulative)) +
    geom_point() +
    geom_line(data = fitted, aes(y = predicted), colour = "red") +
    geom_vline(aes(xintercept = mc), linetype = 2) +
    scale_y_log10() +
    facet_wrap(~region + mag_type, scales = "free") +
    labs(title = "Gutenberg–Richter", y = "N(M >= m)")
  save_plot(plots$gr_curves, "gr_curves", 12, 7)

  estimates <- results |>
    filter(region != "Global", method != "all", !is.na(b_value))

  if (nrow(estimates) > 0) {
    plots$gr_b_values <- ggplot(estimates, aes(region, b_value, colour = method)) +
      geom_point(position = position_dodge(width = 0.5)) +
      facet_wrap(~mag_type, scales = "free_x") +
      labs(title = "b-value by region and scale")
    save_plot(plots$gr_b_values, "gr_b_values", 12, 7)
  }
  save_pdf(plots, "gr")
}

run_gr_manual <- function() {
  df <- preprocess_catalog(load_catalog())
  run_gr(df)
}
