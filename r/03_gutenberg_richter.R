run_gr <- function(df, delta = 0.1, min_events = 100) {
  eq <- df |> filter(type == "earthquake", is.finite(magnitude), !is.na(mag_type),
                     mag_type != "")
  curves <- tibble()
  results <- tibble()

  # Separate regions and magnitude scales.
  for (region_name in c("Global", regions$region)) {
    events <- eq
    if (region_name != "Global") {
      events <- in_region(eq, filter(regions, region == region_name))
    }
    frequencies <- events |>
      count(mag_type, bin = round(magnitude / delta), name = "events") |>
      arrange(bin)

    for (scale in unique(as.character(frequencies$mag_type))) {
      freq <- frequencies |> filter(mag_type == scale)
      if (sum(freq$events) < min_events || nrow(freq) < 3) next

      # MAXC: peak of the non-cumulative magnitude distribution.
      mc_bin <- freq$bin[which.max(freq$events)]
      freq <- freq |>
        mutate(region = region_name, magnitude = bin * delta,
               cumulative = rev(cumsum(rev(events))), mc = mc_bin * delta)
      curves <- bind_rows(curves, freq)

      thresholds <- c(all = min(freq$bin), Mc = mc_bin, Mc_plus_2_bins = mc_bin + 2)
      for (method in names(thresholds)) {
        threshold <- thresholds[[method]]
        tail <- freq |> filter(bin >= threshold)
        n_events <- sum(tail$events)
        b <- NA_real_
        if (n_events >= min_events && nrow(tail) >= 2) {
          # MLE with correction for discrete magnitude bins.
          b <- log10(exp(1)) / (weighted.mean(tail$magnitude, tail$events) -
                                  (threshold * delta - delta / 2))
        }
        results <- bind_rows(results, tibble(
          region = region_name, mag_type = scale, method = method,
          mc = mc_bin * delta, threshold = threshold * delta, n = n_events,
          b_value = b, a_value = log10(n_events) + b * threshold * delta
        ))
      }
    }
  }

  if (nrow(curves) == 0) {
    warning("Not enough events for Gutenberg-Richter.")
    return(invisible(NULL))
  }
  save_table(curves |> select(region, mag_type, magnitude, events, cumulative, mc),
             "gr_curves")
  save_table(results, "gr_summary")

  # Plot the most frequent magnitude scale in each region.
  scales <- curves |> group_by(region, mag_type) |>
    summarise(n = sum(events), .groups = "drop") |>
    group_by(region) |> slice_max(n, n = 1, with_ties = FALSE) |> ungroup()
  shown <- semi_join(curves, scales, by = c("region", "mag_type"))
  fitted <- shown |>
    inner_join(results |> filter(method == "Mc") |>
                 select(region, mag_type, threshold, a_value, b_value),
               by = c("region", "mag_type")) |>
    filter(magnitude >= threshold, !is.na(b_value)) |>
    mutate(predicted = 10^(a_value - b_value * magnitude))

  p <- ggplot(shown, aes(magnitude, cumulative)) +
    geom_point() + geom_line(data = fitted, aes(y = predicted), colour = "red") +
    geom_vline(aes(xintercept = mc), linetype = 2) +
    scale_y_log10() + facet_wrap(~region + mag_type, scales = "free") +
    labs(title = "Gutenberg–Richter", y = "N(M >= m)")
  save_plot(p, "gr_curves", 12, 7)

  estimates <- results |> filter(region != "Global", method != "all", !is.na(b_value))
  if (nrow(estimates) > 0) {
    p <- ggplot(estimates, aes(region, b_value, colour = method)) +
      geom_point(position = position_dodge(width = 0.5)) +
      facet_wrap(~mag_type, scales = "free_x") + labs(title = "b-value by region and scale")
    save_plot(p, "gr_b_values", 12, 7)
  }
}
