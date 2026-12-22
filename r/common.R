library(tidyverse)
library(lubridate)

theme_set(theme_minimal(base_size = 12))

test_run <- FALSE

set_test_mode <- function() {
  test_run <<- TRUE
}

unset_test_mode <- function() {
  test_run <<- FALSE
}

# Куда сохраняем результаты всех этапов
results_dir <- Sys.getenv("POSEIDON_RESULTS", "results/r")
dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)

save_table <- function(data, name) {
  path <- file.path(results_dir, paste0(name, ".csv"))
  write_csv(data, path)
}

save_plot <- function(plot, name, width = 9, height = 5) {
  path <- file.path(results_dir, paste0(name, ".png"))
  ggsave(path, plot, width = width, height = height, dpi = 130, bg = "white")
}

save_pdf <- function(plots, filename) {
  path <- file.path(results_dir, paste0(filename, ".pdf"))
  cairo_pdf(path, width = 10, height = 7, onefile = TRUE)
  on.exit(dev.off())

  for (plot in plots) {
    print(plot)
  }
}

# Границы областей в градусах
regions <- tribble(
  ~region,      ~south, ~north, ~west, ~east,
  "Japan",          30,     46,   128,   147,
  "California",     32,     42,  -125,  -114,
  "Chile",         -56,    -17,   -77,   -66,
  "Turkey",         35,     43,    25,    45
)

valid_locations <- function(data) {
  data |> filter(between(latitude, -90, 90), between(longitude, -180, 180))
}

in_region <- function(data, box) {
  data |>
    filter(
      between(latitude, box$south, box$north),
      between(longitude, box$west, box$east)
    )
}

# Расстояние по поверхности Земли от каждой точки до эпицентра (lat0, lon0).
distance_km <- function(lat, lon, lat0, lon0) {
  earth_radius <- 6371
  radians <- pi / 180
  d_lat <- (lat - lat0) * radians
  d_lon <- (lon - lon0) * radians

  a <- sin(d_lat / 2)^2 + cos(lat * radians) * cos(lat0 * radians) * sin(d_lon / 2)^2
  a <- pmin(1, pmax(0, a))  # Защита от погрешности округления
  2 * earth_radius * asin(sqrt(a))
}

sample_rows <- function(data, limit, seed = 42) {
  if (nrow(data) <= limit) return(data)

  set.seed(seed)
  slice_sample(data, n = limit)
}
