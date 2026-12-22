source("r/common.R")

load_catalog <- function(path = Sys.getenv("POSEIDON_CSV", "poseidon.csv")) {
  if (!file.exists(path)) {
    stop("Catalog not found: ", path,
         ". Set POSEIDON_CSV or put poseidon.csv in the project root.")
  }

  df <- read_csv(
    path,
    col_types = cols(id = col_character(), time = col_datetime()),
    show_col_types = FALSE
  )

  if (test_run) {
    set.seed(42)
    df <- slice_sample(df, n = 100000)
  }

  df
}

inspect_catalog <- function(df) {
  glimpse(df)
  print(summary(df))
  print(df, n = 5)
  print(colSums(is.na(df)))
  print(sum(duplicated(df$id)))

  quality_cols <- c("net", "nst", "dmin", "rms", "gap")
  missing_pct <- function(x) mean(is.na(x)) * 100

  df |>
    summarise(across(all_of(quality_cols), missing_pct)) |>
    print()

  df |>
    group_by(type) |>
    summarise(count = n(), across(all_of(quality_cols), missing_pct)) |>
    arrange(desc(count)) |>
    print(n = 50)
}

preprocess_catalog <- function(df) {
  # "Reviewed" и " reviewed " должны попасть в одну категорию.
  clean_category <- function(x) {
    x |> str_squish() |> str_to_lower() |> as.factor()
  }

  # id нужен для сравнения выборок с Python.
  df |>
    select(
      -c(horizontal_error, depth_error, mag_error, mag_nst),
      -c(place, nst, dmin, gap)
    ) |>
    mutate(
      tsunami = as.logical(tsunami),
      across(c(status, type, mag_type), clean_category),
      across(c(sig, year, month, day, hour, minute, second, lat_bin, lon_bin), as.integer)
    )
}

run_preprocessing_manual <- function() {
  raw <- load_catalog()
  inspect_catalog(raw)
  df <- preprocess_catalog(raw)
  glimpse(df)
  print(colSums(is.na(df)))
}
