library(tidyverse)
library(lubridate)

load_catalog <- function(path = Sys.getenv("POSEIDON_CSV", "poseidon.csv")) {
  if (!file.exists(path)) {
    stop("Catalog not found: ", path, ". Set POSEIDON_CSV or put poseidon.csv in the project root.")
  }
  read_csv(path, col_types = cols(id = col_character(), time = col_datetime()),
           show_col_types = FALSE)
}

inspect_catalog <- function(df) {
  glimpse(df)
  print(summary(df))
  print(df, n = 5)
  print(colSums(is.na(df)))
  print(sum(duplicated(df$id)))

  quality_cols <- intersect(c("net", "nst", "dmin", "rms", "gap"), names(df))
  print(df |>
    summarise(across(all_of(quality_cols), ~ mean(is.na(.x)) * 100)))
  df |>
    group_by(type) |>
    summarise(count = n(), across(all_of(quality_cols), ~ mean(is.na(.x)) * 100),
              .groups = "drop") |>
    arrange(desc(count)) |>
    print(n = 50)
}

preprocess_catalog <- function(df) {
  required <- c("id", "time", "latitude", "longitude", "depth", "magnitude",
                "mag_type", "type", "status", "net", "tsunami")
  stopifnot(all(required %in% names(df)))
  stopifnot(inherits(df$time, "POSIXct"))
  stopifnot(is.numeric(df$tsunami) || is.logical(df$tsunami))
  stopifnot(all(is.na(df$tsunami) | df$tsunami %in% c(0, 1)))

  # Keep the original preprocessing choices; keep id for matching Python rows.
  df |>
    select(-any_of(c("horizontal_error", "depth_error", "mag_error", "mag_nst",
                     "place", "nst", "dmin", "gap"))) |>
    mutate(
      tsunami = as.logical(tsunami),
      across(c(type, status, mag_type), ~ str_to_lower(str_squish(.x))),
      across(c(status, type, mag_type), as.factor),
      across(any_of(c("sig", "year", "month", "day", "hour", "minute")), as.integer)
    )
  # Keep second and coordinate bins as they were: they may be fractional.
  # Missing values are handled separately by each analysis.
}

# This file can also be executed on its own.
if (sys.nframe() == 0L) {
  raw <- load_catalog()
  inspect_catalog(raw)
  df <- preprocess_catalog(raw)
  glimpse(df)
  print(colSums(is.na(df)))
}
