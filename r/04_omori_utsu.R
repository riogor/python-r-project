source("r/01_preprocessing.R")

# По закону Омори–Уцу частота афтершоков равна K / (t + c)^p.
omori_rate <- function(day, params) {
  t <- day + 0.5  # Середина суток
  params[["K"]] / (t + params[["c"]])^params[["p"]]
}

fit_omori <- function(day, events) {
  no_fit <- c(K = NA_real_, c = NA_real_, p = NA_real_)
  if (sum(events) < 10 || sum(events > 0) < 3) return(no_fit)

  # Число событий за сутки моделируем распределением Пуассона.
  # Подбираем логарифмы параметров, чтобы K, c и p оставались положительными.
  negative_log_likelihood <- function(log_params) {
    expected <- omori_rate(day, exp(log_params))
    -sum(dpois(events, lambda = expected, log = TRUE))
  }

  fit <- optim(
    par = log(c(K = max(events), c = 0.5, p = 1)),
    fn = negative_log_likelihood,
    method = "L-BFGS-B",
    lower = log(c(1e-6, 0.01, 0.05)),
    upper = log(c(1e9, 100, 5))
  )

  if (fit$convergence != 0) return(no_fit)
  exp(fit$par)
}

run_omori <- function(df, days = 90, min_mag = 4.5) {
  eq <- valid_locations(df) |>
    filter(type == "earthquake", !is.na(time), is.finite(magnitude))

  sequences <- tribble(
    ~sequence, ~date,        ~south, ~north, ~west, ~east, ~radius_km,
    "Tohoku",  "2011-03-11",      34,     42,   139,   145,        500,
    "Sumatra", "2004-12-26",       0,      9,    90,   100,       1200
  )
  results <- tibble()
  curves <- tibble()

  for (i in seq_len(nrow(sequences))) {
    box <- sequences[i, ]
    start <- as.POSIXct(box$date, tz = "UTC")

    # Главный толчок — самое сильное событие в области за выбранные сутки.
    main <- in_region(eq, box) |>
      filter(time >= start, time < start + 86400, magnitude >= 8) |>
      slice_max(magnitude, n = 1, with_ties = FALSE)

    if (nrow(main) == 0) {
      missing <- tibble(sequence = box$sequence, status = "mainshock_missing")
      results <- bind_rows(results, missing)
      next
    }

    # Сначала отбираем события по времени, затем считаем расстояние до эпицентра.
    after <- eq |>
      filter(
        time > main$time, time < main$time + days * 86400,
        magnitude >= min_mag, !is.na(mag_type), mag_type != ""
      ) |>
      filter(distance_km(latitude, longitude, main$latitude, main$longitude) <= box$radius_km)

    # Используем самую частую шкалу и учитываем дни без афтершоков.
    scales <- after |> count(mag_type, sort = TRUE)
    scale_name <- as.character(scales$mag_type[1])
    daily <- after |>
      filter(mag_type == scale_name) |>
      mutate(day = floor(as.numeric(difftime(time, main$time, units = "days")))) |>
      count(day, name = "events") |>
      complete(day = 0:(days - 1), fill = list(events = 0L)) |>
      arrange(day) |>
      mutate(sequence = box$sequence, in_fit = day >= 1)

    # В первые сутки мелкие толчки часто пропускают. Оставляем их только на графике.
    fit_data <- daily |> filter(in_fit)
    params <- fit_omori(fit_data$day, fit_data$events)
    daily$predicted <- omori_rate(daily$day, params)
    curves <- bind_rows(curves, daily)

    result <- tibble(
      sequence = box$sequence,
      main_id = main$id, main_time = main$time, main_mag = main$magnitude,
      latitude = main$latitude, longitude = main$longitude,
      radius_km = box$radius_km, min_mag = min_mag, mag_type = scale_name,
      days = days, n_aftershocks = sum(daily$events), n_fit = sum(fit_data$events),
      K = params[["K"]], c = params[["c"]], p = params[["p"]],
      status = if (all(is.finite(params))) "ok" else "insufficient_data_or_fit_failed"
    )
    results <- bind_rows(results, result)
  }

  save_table(results, "omori_summary")
  if (nrow(curves) == 0) return(invisible(NULL))

  save_table(curves, "omori_daily")
  plot <- ggplot(curves, aes(day + 0.5, events)) +
    geom_point() +
    geom_line(aes(y = predicted), colour = "red", na.rm = TRUE) +
    geom_vline(xintercept = 1, linetype = 2) +
    facet_wrap(~sequence, scales = "free_y") +
    labs(title = "Omori–Utsu law", x = "Days since mainshock")
  save_plot(plot, "omori_daily")
}

run_omori_manual <- function() {
  df <- preprocess_catalog(load_catalog())
  run_omori(df)
}
