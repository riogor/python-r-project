run_classification <- function(df, negative_ratio = 5, trees = 200, rounds = 100,
                               seed = 42, threads = 2) {
  classes <- c("earthquake", "explosion")
  data <- valid_locations(df) |>
    filter(type %in% c("earthquake", "quarry blast", "explosion", "mining explosion"),
           is.finite(magnitude), is.finite(depth)) |>
    drop_na(id, time) |> distinct(id, .keep_all = TRUE) |>
    mutate(event_class = factor(if_else(type == "earthquake", "earthquake", "explosion"),
                                levels = classes),
           year = year(time),
           hm = hour(time) + minute(time) / 60 + second(time) / 3600,
           hour_sin = sin(2 * pi * hm / 24), hour_cos = cos(2 * pi * hm / 24),
           weekday_sin = sin(2 * pi * (wday(time, week_start = 1) - 1) / 7),
           weekday_cos = cos(2 * pi * (wday(time, week_start = 1) - 1) / 7)) |>
    select(id, event_class, magnitude, depth, latitude, longitude, year,
           hour_sin, hour_cos, weekday_sin, weekday_cos)

  if (any(table(data$event_class) < 5)) stop("Not enough events in both classes.")
  set.seed(seed)

  # Stratified split; undersample the training set ONLY.
  split_path <- Sys.getenv("POSEIDON_ML_SPLIT", "")
  if (split_path == "") {
    pool <- data |> group_by(event_class) |> slice_sample(prop = 0.8) |> ungroup()
    test <- anti_join(data, pool, by = "id")
    positive <- pool |> filter(event_class == "explosion")
    negative <- pool |> filter(event_class == "earthquake")
    n_negative <- min(nrow(negative), floor(negative_ratio * nrow(positive)))
    train <- bind_rows(positive, slice_sample(negative, n = n_negative)) |>
      slice_sample(prop = 1)
  } else {
    # Can reuse a split shared with Python.
    split <- read_csv(split_path, col_types = cols(id = col_character()), show_col_types = FALSE)
    stopifnot(!anyNA(split$id), !anyDuplicated(split$id),
              all(split$id %in% data$id), all(split$partition %in% c("train", "test")))
    train <- split |> filter(partition == "train") |> select(id) |> inner_join(data, by = "id")
    test <- split |> filter(partition == "test") |> select(id) |> inner_join(data, by = "id")
  }
  stopifnot(all(table(train$event_class) > 0), all(table(test$event_class) > 0))
  save_table(bind_rows(train |> transmute(id, event_class, partition = "train"),
                       test |> transmute(id, event_class, partition = "test")), "ml_split")
  save_table(bind_rows(train |> count(event_class) |> mutate(partition = "train"),
                       test |> count(event_class) |> mutate(partition = "test")), "ml_class_counts")

  x_train <- train |> select(-id, -event_class) |> as.matrix()
  x_test <- test |> select(-id, -event_class) |> as.matrix()
  y_train <- train$event_class
  truth <- test$event_class

  # Logistic regression: scale using train only.
  center <- colMeans(x_train)
  spread <- apply(x_train, 2, sd)
  spread[spread == 0] <- 1
  lr_train <- data.frame(scale(x_train, center, spread), target = y_train)
  lr_test <- as.data.frame(scale(x_test, center, spread))
  t_lr <- system.time(lr <- glm(target ~ ., data = lr_train, family = binomial()))
  p_lr <- predict(lr, newdata = lr_test, type = "response")

  # Random forest.
  t_rf <- system.time(rf <- ranger::ranger(
    x = as.data.frame(x_train), y = y_train, probability = TRUE,
    num.trees = trees, max.depth = 15, importance = "impurity",
    num.threads = threads, seed = seed
  ))
  p_rf <- predict(rf, data = as.data.frame(x_test), num.threads = threads)$predictions[, "explosion"]

  # Gradient boosting.
  dtrain <- xgboost::xgb.DMatrix(x_train, label = as.integer(y_train == "explosion"))
  dtest <- xgboost::xgb.DMatrix(x_test)
  t_gb <- system.time(gb <- xgboost::xgb.train(
    params = list(objective = "binary:logistic", eval_metric = "logloss",
                  max_depth = 6, eta = 0.1, nthread = threads, seed = seed),
    data = dtrain, nrounds = rounds, verbose = 0
  ))
  p_gb <- predict(gb, dtest)

  probabilities <- list("Majority baseline" = rep(0, nrow(test)),
                        "Logistic regression" = p_lr, "Random forest" = p_rf,
                        "Gradient boosting" = p_gb)
  times <- c(0, t_lr[["elapsed"]], t_rf[["elapsed"]], t_gb[["elapsed"]])
  scores <- tibble()
  predictions <- tibble()

  for (i in seq_along(probabilities)) {
    prob <- as.numeric(probabilities[[i]])
    model <- names(probabilities)[i]
    predicted <- if_else(prob >= 0.5, "explosion", "earthquake")
    tp <- sum(predicted == "explosion" & truth == "explosion")
    fp <- sum(predicted == "explosion" & truth == "earthquake")
    fn <- sum(predicted == "earthquake" & truth == "explosion")
    tn <- sum(predicted == "earthquake" & truth == "earthquake")
    scores <- bind_rows(scores, tibble(
      model = model, threshold = 0.5, accuracy = (tp + tn) / length(truth),
      precision = if (tp + fp > 0) tp / (tp + fp) else NA_real_,
      recall = tp / (tp + fn), f1 = 2 * tp / (2 * tp + fp + fn),
      roc_auc = yardstick::roc_auc_vec(truth, prob, event_level = "second"),
      pr_auc = yardstick::pr_auc_vec(truth, prob, event_level = "second"),
      average_precision = yardstick::average_precision_vec(truth, prob, event_level = "second"),
      tp = tp, fp = fp, fn = fn, tn = tn, train_n = nrow(train), test_n = nrow(test),
      train_seconds = times[i]
    ))
    predictions <- bind_rows(predictions, tibble(id = test$id, model = model,
                              truth = truth, score = prob, prediction = predicted))
  }
  save_table(scores, "ml_metrics")
  save_table(predictions, "ml_predictions")
  print(scores, width = Inf)

  confusion <- predictions |> count(model, truth, prediction, name = "n") |>
    complete(model, truth, prediction = classes, fill = list(n = 0))
  save_table(confusion, "ml_confusion")
  p <- ggplot(confusion, aes(prediction, truth, fill = log10(n + 1))) +
    geom_tile() + geom_text(aes(label = n)) + facet_wrap(~model)
  save_plot(p, "ml_confusion", 10, 8)

  lr_imp <- abs(coef(lr)[-1])
  rf_imp <- rf$variable.importance
  gb_imp <- xgboost::xgb.importance(model = gb)
  feature_col <- if ("Features" %in% names(gb_imp)) "Features" else "Feature"
  importance <- bind_rows(
    tibble(model = "Logistic regression", feature = names(lr_imp), importance = unname(lr_imp)),
    tibble(model = "Random forest", feature = names(rf_imp), importance = unname(rf_imp)),
    tibble(model = "Gradient boosting", feature = as.character(gb_imp[[feature_col]]), importance = gb_imp$Gain)
  )
  save_table(importance, "ml_importance")
  p <- ggplot(importance, aes(reorder(feature, importance), importance)) +
    geom_col() + facet_wrap(~model, scales = "free") + coord_flip() +
    labs(title = "Feature importance (different scales)", x = NULL)
  save_plot(p, "ml_importance", 12, 6)

  plot_data <- scores |> select(model, accuracy, precision, recall, f1, roc_auc, pr_auc, average_precision) |>
    pivot_longer(-model, names_to = "metric", values_to = "score")
  p <- ggplot(plot_data, aes(metric, score, fill = model)) +
    geom_col(position = "dodge", na.rm = TRUE) + coord_cartesian(ylim = c(0, 1))
  save_plot(p, "ml_metrics", 12, 5)
  invisible(scores)
}
