run_omori <- function(df, days = 90, min_mag = 4.5) {
  eq <- valid_locations(df) |> filter(type == "earthquake", !is.na(time), is.finite(magnitude))
  events <- tribble(
    ~sequence, ~date,        ~south, ~north, ~west, ~east, ~radius_km,
    "Tohoku",  "2011-03-11",      34,     42,   139,   145,        500,
    "Sumatra", "2004-12-26",       0,      9,    90,   100,       1200
  )
  results <- tibble()
  curves <- tibble()

  # Expected count in a day (using the midpoint).
  rate <- function(par, day) exp(par[1]) / (day + 0.5 + exp(par[2]))^exp(par[3])

  for (i in seq_len(nrow(events))) {
    box <- events[i, ]
    start <- as.POSIXct(box$date, tz = "UTC")
    main <- in_region(eq, box) |>
      filter(time >= start, time < start + 86400, magnitude >= 8) |>
      slice_max(magnitude, n = 1, with_ties = FALSE)

    if (nrow(main) == 0) {
      results <- bind_rows(results, tibble(sequence = box$sequence, status = "mainshock_missing"))
      next
    }

    after <- eq |>
      filter(time > main$time, time < main$time + days * 86400, magnitude >= min_mag,
             !is.na(mag_type), mag_type != "",
             distance_km(latitude, longitude, main$latitude, main$longitude) <= box$radius_km)
    # Select the most common magnitude scale in the sequence.
    scales <- after |> count(mag_type, sort = TRUE)
    scale <- if (nrow(scales) > 0) as.character(scales$mag_type[1]) else NA_character_
    after <- after |> filter(mag_type == scale)
    daily <- after |>
      count(day = floor(as.numeric(difftime(time, main$time, units = "days"))), name = "events") |>
      complete(day = 0:(days - 1), fill = list(events = 0L)) |>
      arrange(day) |> mutate(sequence = box$sequence, in_fit = day >= 1)

    # Omit the first day, when small aftershocks are easily missed.
    fit_data <- daily |> filter(in_fit)
    pars <- c(NA_real_, NA_real_, NA_real_)
    daily$predicted <- NA_real_
    if (sum(fit_data$events) >= 10 && sum(fit_data$events > 0) >= 3) {
      fit <- optim(
        log(c(max(fit_data$events), 0.5, 1)),
        function(par) -sum(dpois(fit_data$events, rate(par, fit_data$day), log = TRUE)),
        method = "L-BFGS-B", lower = log(c(1e-6, 0.01, 0.05)),
        upper = log(c(1e9, 100, 5))
      )
      if (fit$convergence == 0) {
        pars <- exp(fit$par)
        daily$predicted <- rate(fit$par, daily$day)
      }
    }

    results <- bind_rows(results, tibble(
      sequence = box$sequence, main_id = main$id, main_time = main$time,
      main_mag = main$magnitude, latitude = main$latitude, longitude = main$longitude,
      radius_km = box$radius_km, min_mag = min_mag, mag_type = scale, days = days,
      n_aftershocks = nrow(after), n_fit = sum(fit_data$events),
      K = pars[1], c = pars[2], p = pars[3],
      status = if (all(is.finite(pars))) "ok" else "insufficient_data_or_fit_failed"
    ))
    curves <- bind_rows(curves, daily)
  }
  save_table(results, "omori_summary")
  if (nrow(curves) > 0) {
    save_table(curves, "omori_daily")
    p <- ggplot(curves, aes(day + 0.5, events)) +
      geom_point() + geom_line(aes(y = predicted), colour = "red", na.rm = TRUE) +
      geom_vline(xintercept = 1, linetype = 2) +
      facet_wrap(~sequence, scales = "free_y") +
      labs(title = "Omori–Utsu law", x = "Days since mainshock")
    save_plot(p, "omori_daily")
  }
}
