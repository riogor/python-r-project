source("r/01_preprocessing.R")

prepare_features <- function(df) {
  types <- c("earthquake", "quarry blast", "explosion", "mining explosion")

  valid_locations(df) |>
    filter(type %in% types, is.finite(magnitude), is.finite(depth)) |>
    drop_na(id, time) |>
    distinct(id, .keep_all = TRUE) |>
    mutate(
      event_class = if_else(type == "earthquake", "earthquake", "explosion"),
      event_class = factor(event_class, levels = c("earthquake", "explosion")),
      year = year(time),

      # На окружности 23:59 и 00:01 близки, как и воскресенье с понедельником.
      hour_of_day = hour(time) + minute(time) / 60 + second(time) / 3600,
      day_of_week = wday(time, week_start = 1) - 1,
      hour_angle = 2 * pi * hour_of_day / 24,
      week_angle = 2 * pi * day_of_week / 7,
      hour_sin = sin(hour_angle),
      hour_cos = cos(hour_angle),
      weekday_sin = sin(week_angle),
      weekday_cos = cos(week_angle)
    ) |>
    select(
      id, event_class, magnitude, depth, latitude, longitude, year,
      hour_sin, hour_cos, weekday_sin, weekday_cos
    )
}

split_events <- function(data, negative_ratio) {
  split_path <- Sys.getenv("POSEIDON_ML_SPLIT")

  if (split_path == "") {
    # Берём 80% каждого класса для обучения. Остальные события идут в тест.
    pool <- data |>
      group_by(event_class) |>
      slice_sample(prop = 0.8) |>
      ungroup()
    test <- anti_join(data, pool, by = "id")

    # Уменьшаем число землетрясений только в обучающей выборке.
    explosions <- pool |> filter(event_class == "explosion")
    earthquakes <- pool |> filter(event_class == "earthquake")
    limit <- min(nrow(earthquakes), floor(negative_ratio * nrow(explosions)))
    train <- bind_rows(explosions, slice_sample(earthquakes, n = limit)) |>
      slice_sample(prop = 1)
  } else {
    # Для сравнения с Python можно взять готовое разбиение по id.
    split <- read_csv(
      split_path, col_types = cols(id = col_character()), show_col_types = FALSE
    )
    stopifnot(
      !anyNA(split$id), !anyDuplicated(split$id),
      all(split$id %in% data$id), all(split$partition %in% c("train", "test"))
    )
    rows <- split |> select(id, partition) |> inner_join(data, by = "id")
    train <- rows |> filter(partition == "train") |> select(-partition)
    test <- rows |> filter(partition == "test") |> select(-partition)
  }

  stopifnot(all(table(train$event_class) > 0), all(table(test$event_class) > 0))
  list(train = train, test = test)
}

# Положительный класс — взрыв, второй уровень фактора event_class.
model_metrics <- function(model, truth, predicted, prob, train_n, seconds) {
  tp <- sum(predicted == "explosion" & truth == "explosion")
  fp <- sum(predicted == "explosion" & truth == "earthquake")
  fn <- sum(predicted == "earthquake" & truth == "explosion")
  tn <- sum(predicted == "earthquake" & truth == "earthquake")

  tibble(
    model = model,
    threshold = 0.5,
    accuracy = (tp + tn) / length(truth),
    precision = if (tp + fp > 0) tp / (tp + fp) else NA_real_,
    recall = tp / (tp + fn),
    f1 = 2 * tp / (2 * tp + fp + fn),
    roc_auc = yardstick::roc_auc_vec(truth, prob, event_level = "second"),
    pr_auc = yardstick::pr_auc_vec(truth, prob, event_level = "second"),
    average_precision = yardstick::average_precision_vec(truth, prob, event_level = "second"),
    tp = tp, fp = fp, fn = fn, tn = tn,
    train_n = train_n, test_n = length(truth), train_seconds = seconds
  )
}

run_classification <- function(df, negative_ratio = 5, trees = 200, rounds = 100,
                               seed = 42, threads = 2) {
  data <- prepare_features(df)
  if (any(table(data$event_class) < 5)) stop("Not enough events in both classes.")

  set.seed(seed)
  split <- split_events(data, negative_ratio)
  train <- split$train
  test <- split$test

  partitions <- bind_rows(
    train |> transmute(id, event_class, partition = "train"),
    test |> transmute(id, event_class, partition = "test")
  )
  counts <- bind_rows(
    train |> count(event_class) |> mutate(partition = "train"),
    test |> count(event_class) |> mutate(partition = "test")
  )
  save_table(partitions, "ml_split")
  save_table(counts, "ml_class_counts")

  x_train <- train |> select(-id, -event_class) |> as.matrix()
  x_test <- test |> select(-id, -event_class) |> as.matrix()
  y_train <- train$event_class
  truth <- test$event_class

  # 1. Логистическая регрессия. Среднее и отклонение считаем только по train.
  center <- colMeans(x_train)
  spread <- apply(x_train, 2, sd)
  spread[spread == 0] <- 1
  lr_train <- data.frame(scale(x_train, center, spread), target = y_train)
  lr_test <- as.data.frame(scale(x_test, center, spread))
  lr_time <- system.time({
    logistic <- glm(target ~ ., data = lr_train, family = binomial())
  })
  lr_prob <- predict(logistic, newdata = lr_test, type = "response")

  # 2. Случайный лес
  rf_time <- system.time({
    forest <- ranger::ranger(
      x = as.data.frame(x_train), y = y_train, probability = TRUE,
      num.trees = trees, max.depth = 15, importance = "impurity",
      num.threads = threads, seed = seed
    )
  })
  rf_result <- predict(forest, data = as.data.frame(x_test), num.threads = threads)
  rf_prob <- rf_result$predictions[, "explosion"]

  # 3. Градиентный бустинг
  dtrain <- xgboost::xgb.DMatrix(x_train, label = as.integer(y_train == "explosion"))
  dtest <- xgboost::xgb.DMatrix(x_test)
  gb_time <- system.time({
    boosting <- xgboost::xgb.train(
      params = list(
        objective = "binary:logistic", eval_metric = "logloss",
        max_depth = 6, eta = 0.1, nthread = threads, seed = seed
      ),
      data = dtrain, nrounds = rounds, verbose = 0
    )
  })
  gb_prob <- predict(boosting, dtest)

  # Для сравнения добавляем вариант, который всегда предсказывает землетрясение.
  models <- list(
    "Majority baseline" = list(prob = rep(0, nrow(test)), seconds = 0),
    "Logistic regression" = list(prob = lr_prob, seconds = lr_time[["elapsed"]]),
    "Random forest" = list(prob = rf_prob, seconds = rf_time[["elapsed"]]),
    "Gradient boosting" = list(prob = gb_prob, seconds = gb_time[["elapsed"]])
  )
  scores <- tibble()
  predictions <- tibble()

  for (model in names(models)) {
    result <- models[[model]]
    prob <- as.numeric(result$prob)
    predicted <- if_else(prob >= 0.5, "explosion", "earthquake")

    metrics <- model_metrics(model, truth, predicted, prob, nrow(train), result$seconds)
    scores <- bind_rows(scores, metrics)
    predictions <- bind_rows(predictions, tibble(
      id = test$id, model = model, truth = truth, score = prob, prediction = predicted
    ))
  }
  save_table(scores, "ml_metrics")
  save_table(predictions, "ml_predictions")
  print(scores, width = Inf)

  plot_classification(scores, predictions, logistic, forest, boosting)
  invisible(scores)
}

plot_classification <- function(scores, predictions, logistic, forest, boosting) {
  plots <- list()
  classes <- levels(predictions$truth)
  confusion <- predictions |>
    count(model, truth, prediction, name = "n") |>
    complete(model, truth, prediction = classes, fill = list(n = 0))
  save_table(confusion, "ml_confusion")

  plots$ml_confusion <- ggplot(confusion, aes(prediction, truth, fill = log10(n + 1))) +
    geom_tile() +
    geom_text(aes(label = n)) +
    facet_wrap(~model)
  save_plot(plots$ml_confusion, "ml_confusion", 10, 8)

  # У каждой модели своя мера важности признаков.
  lr_imp <- abs(coef(logistic)[-1])
  rf_imp <- forest$variable.importance
  gb_imp <- xgboost::xgb.importance(model = boosting)
  feature_col <- if ("Features" %in% names(gb_imp)) "Features" else "Feature"
  importance <- bind_rows(
    tibble(model = "Logistic regression", feature = names(lr_imp), importance = unname(lr_imp)),
    tibble(model = "Random forest", feature = names(rf_imp), importance = unname(rf_imp)),
    tibble(model = "Gradient boosting", feature = as.character(gb_imp[[feature_col]]),
           importance = gb_imp$Gain)
  )
  save_table(importance, "ml_importance")

  plots$ml_importance <- ggplot(importance, aes(reorder(feature, importance), importance)) +
    geom_col() +
    facet_wrap(~model, scales = "free") +
    coord_flip() +
    labs(title = "Feature importance (different scales)", x = NULL)
  save_plot(plots$ml_importance, "ml_importance", 12, 6)

  plot_data <- scores |>
    select(model, accuracy, precision, recall, f1, roc_auc, pr_auc, average_precision) |>
    pivot_longer(-model, names_to = "metric", values_to = "score")
  plots$ml_metrics <- ggplot(plot_data, aes(metric, score, fill = model)) +
    geom_col(position = "dodge", na.rm = TRUE) +
    coord_cartesian(ylim = c(0, 1))
  save_plot(plots$ml_metrics, "ml_metrics", 12, 5)
  save_pdf(plots, "classification")
}

run_classification_manual <- function() {
  df <- preprocess_catalog(load_catalog())
  run_classification(df)
}
