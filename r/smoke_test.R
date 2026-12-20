# No real catalog or network data required. Run from project root.
Sys.setenv(POSEIDON_RESULTS = tempfile("poseidon-results-"), POSEIDON_ML_SPLIT = "")
source("r/common.R")
source("r/01_preprocessing.R")
source("r/02_eda.R")
source("r/03_gutenberg_richter.R")
source("r/04_omori_utsu.R")
source("r/05_classification.R")
source("r/06_clustering.R")
source("r/07_benchmark.R")
source("r/08_monthly_forecast.R")

set.seed(123)
make_events <- function(n, lat, lon, label = "earthquake", start = "1999-01-01",
                        span_days = 8000) {
  tibble(
    latitude = rnorm(n, lat, 0.12), longitude = rnorm(n, lon, 0.12),
    magnitude = round(2 + rexp(n, 1.8), 1), depth = runif(n, 1, 40),
    time = as.POSIXct(start, tz = "UTC") + runif(n, 0, span_days * 86400),
    type = label, status = "reviewed", net = "synthetic", mag_type = "ml",
    tsunami = 0L, rms = 0.2, nst = 10L, dmin = 0.5, gap = 50,
    sig = 10L, horizontal_error = NA_real_, depth_error = NA_real_,
    mag_error = NA_real_, mag_nst = NA_real_, place = "Synthetic"
  )
}
sequence <- function(lat, lon, start) {
  main <- make_events(1, lat, lon, start = start, span_days = 0) |>
    mutate(latitude = lat, longitude = lon, magnitude = 9, mag_type = "mw")
  after <- make_events(150, lat, lon, start = start, span_days = 90) |>
    mutate(magnitude = 4.5 + magnitude / 10,
           time = as.POSIXct(start, tz = "UTC") +
             (exp(runif(n(), 0.01, log(89))) - 1) * 86400)
  bind_rows(main, after)
}
raw <- bind_rows(
  make_events(350, 38, 142), make_events(350, 37, -120),
  make_events(350, -34, -71), make_events(350, 39, 32),
  make_events(90, 37, -120, "quarry blast"),
  make_events(60, 39, 32, "explosion"),
  sequence(38, 142, "2011-03-11"), sequence(3, 95, "2004-12-26")
) |>
  mutate(id = paste0("synthetic-", row_number()),
         year = year(time), month = month(time), day = day(time),
         hour = hour(time), minute = minute(time), second = second(time))
raw$rms[1] <- NA_real_
raw$magnitude[2] <- NA_real_
raw$depth[3] <- NA_real_

# Exercise CSV input as well as preprocessing.
path <- tempfile(fileext = ".csv")
write_csv(raw, path)
df <- time_step("load", load_catalog(path))
df <- time_step("preprocessing", preprocess_catalog(df))
stopifnot(nrow(df) == nrow(raw), is.logical(df$tsunami), is.factor(df$type),
          inherits(df$time, "POSIXct"), "id" %in% names(df),
          !"nst" %in% names(df), sum(is.na(df$rms)) == 1L,
          abs(distance_km(0, 1, 0, 0) - 111.195) < 0.1)
eda_plots <- time_step("eda", run_eda(df, show_plots = FALSE))
time_step("gr", run_gr(df, min_events = 15))
time_step("omori", run_omori(df))
scores <- time_step("ml", run_classification(df, trees = 10, rounds = 10, threads = 1))
time_step("dbscan", run_clustering(df, max_events = 500))
time_step("forecast", run_monthly_forecast(df))
time_step("pdf", save_pdf(pdf_plots, "all_plots"))
save_benchmark()

read_result <- function(name, col_types = NULL) {
  read_csv(file.path(results_dir, paste0(name, ".csv")),
           col_types = col_types, show_col_types = FALSE)
}
gr <- read_result("gr_summary")
omori <- read_result("omori_summary")
split <- read_result("ml_split")
clusters <- read_result("dbscan_assignments", cols(dimension = col_character()))
print(count(clusters, region, dimension))
forecast <- read_result("forecast_metrics")
stopifnot(nrow(gr) > 0, any(gr$method == "Mc" & is.finite(gr$b_value)),
          all(gr$b_value[is.finite(gr$b_value)] > 0),
          nrow(omori) == 2, all(omori$status == "ok"),
          all(is.finite(omori$p)), nrow(read_result("omori_daily")) == 180,
          nrow(scores) == 4, all(scores$accuracy >= 0 & scores$accuracy <= 1),
          all(scores$tp + scores$tn + scores$fp + scores$fn == scores$test_n),
          all(scores$roc_auc >= 0 & scores$roc_auc <= 1),
          all(scores$average_precision >= 0 & scores$average_precision <= 1),
          !anyDuplicated(split$id), setequal(split$partition, c("train", "test")),
          nrow(clusters) > 0,
          setequal(clusters$dimension, c("2D", "3D")),
          all(clusters$cluster >= 0),
          all(is.finite(forecast$mae)),
          file.exists(file.path(results_dir, "benchmark.csv")),
          all(file.exists(file.path(results_dir, paste0(names(eda_plots), ".png")))),
          length(eda_plots) == 11,
          length(list.files(results_dir, pattern = "^eda_.*[.]csv$")) == 0)

# All analyses contribute to one report, with one page per saved PNG.
png_paths <- list.files(results_dir, pattern = "[.]png$", full.names = TRUE)
report_path <- file.path(results_dir, "all_plots.pdf")
# Cairo writes page dictionaries outside compressed content streams.
pdf_pages <- function(path) {
  bytes <- readBin(path, "raw", n = file.info(path)$size)
  length(grepRaw("/Type /Page", bytes, fixed = TRUE, all = TRUE)) -
    length(grepRaw("/Type /Pages", bytes, fixed = TRUE, all = TRUE))
}
stopifnot(length(png_paths) > 0,
          setequal(names(pdf_plots), tools::file_path_sans_ext(basename(png_paths))),
          identical(list.files(results_dir, pattern = "[.]pdf$"), "all_plots.pdf"),
          file.info(report_path)$size > 0,
          identical(readBin(report_path, "raw", n = 5L), charToRaw("%PDF-")),
          pdf_pages(report_path) == length(png_paths),
          "pdf" %in% read_result("benchmark")$stage)

# A list produces a multipage PDF without leaving a device open.
original_results_dir <- results_dir
results_dir <- tempdir()
device_before <- dev.cur()
save_pdf(eda_plots[1:2], "smoke_multipage")
stopifnot(dev.cur() == device_before,
          pdf_pages(file.path(results_dir, "smoke_multipage.pdf")) == 2)

# on.exit() must also close the PDF device when printing a plot fails.
print.pdf_error_test <- function(x, ...) stop("Expected PDF render error")
error <- try(save_pdf(list(structure(list(), class = "pdf_error_test")),
                      "smoke_error"), silent = TRUE)
stopifnot(inherits(error, "try-error"), dev.cur() == device_before)
results_dir <- original_results_dir
message("Smoke test passed.")
