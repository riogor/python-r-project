library(tidyverse)

df <- read_csv("poseidon.csv")

glimpse(df)
summary(df)
print(df, n = 5)

# Check missing values and duplicates
colSums(is.na(df))
sum(duplicated(df$id))

quality_cols <- c("net", "nst", "dmin", "rms", "gap")

# Analyze these cols for skips
df |>
  summarise(across(
    all_of(quality_cols),
    ~ mean(is.na(.x)) * 100
  ))

df |>
  group_by(type) |>
  summarise(
    count = n(),
    across(
      all_of(quality_cols),
      ~ mean(is.na(.x)) * 100
    )
  ) |>
  arrange(desc(count)) |>
  print(n = 50)

# These are not filled by authors, so drop them
df <- df |>
  select(!c(horizontal_error, depth_error, mag_error, mag_nst))

# These are string info, also useless
df <- df |>
  select(!c(place))

# These contain a lot of skips and not that useful, so also drop
df <- df |>
  select(!c(nst, dmin, gap))

# Transform to correct types
df <- df |>
  mutate(
    tsunami = as.logical(tsunami),
    across(c(type, status, mag_type), ~ str_to_lower(str_squish(.x))),
    across(c(status, type, mag_type), as.factor),
    across(c(sig, year, month, day, hour, minute, second, lat_bin, lon_bin), as.integer)
  )

glimpse(df)
summary(df$mag)
summary(df$depth)
summary(df$latitude)
summary(df$longitude)
count(df, mag_type, sort = TRUE)
count(df, status, sort = TRUE)
colSums(is.na(df))
