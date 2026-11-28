# Optional one-month-ahead forecast of counts, not individual earthquakes.
run_monthly_forecast <- function(df) {
  eq <- valid_locations(df) |> filter(type == "earthquake", !is.na(time))
  if (nrow(eq) == 0) return(invisible(NULL))
  first <- floor_date(min(eq$time), "month") %m+% months(1)
  last <- floor_date(max(eq$time), "month") %m-% months(1)
  if (last <= first) return(invisible(NULL))
  calendar <- seq(first, last, by = "month")
  if (length(calendar) < 30) return(invisible(NULL))

  results <- tibble()
  for (i in seq_len(nrow(regions))) {
    box <- regions[i, ]
    data <- in_region(eq, box) |>
      count(month = floor_date(time, "month"), name = "events") |>
      filter(month >= first, month <= last) |>
      complete(month = calendar, fill = list(events = 0L)) |>
      arrange(month) |>
      mutate(lag1 = lag(events), lag12 = lag(events, 12),
             historical_mean = lag(cummean(events))) |>
      drop_na(lag1, lag12, historical_mean)

    train <- head(data, -12)
    test <- tail(data, 12)
    fit <- lm(events ~ lag1, data = train)
    predictions <- test |>
      transmute(region = box$region, month, actual = events,
                previous_month = lag1, seasonal_naive = lag12, historical_mean,
                regression = pmax(0, predict(fit, newdata = test))) |>
      pivot_longer(previous_month:regression, names_to = "model", values_to = "predicted")
    results <- bind_rows(results, predictions)
  }

  metrics <- results |> group_by(region, model) |>
    summarise(mae = mean(abs(actual - predicted)),
              rmse = sqrt(mean((actual - predicted)^2)), .groups = "drop")
  save_table(results, "forecast_predictions")
  save_table(metrics, "forecast_metrics")
  p <- ggplot(results, aes(month, predicted, colour = model)) +
    geom_line() + geom_line(aes(y = actual), colour = "black") +
    facet_wrap(~region, scales = "free_y") +
    labs(title = "Monthly event counts (black: observed)")
  save_plot(p, "forecast", 12, 7)
  invisible(metrics)
}
