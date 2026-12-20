# Run from the repository root. Optional arguments select analysis stages.
source("r/common.R")
source("r/01_preprocessing.R")
source("r/02_eda.R")
source("r/03_gutenberg_richter.R")
source("r/04_omori_utsu.R")
source("r/05_classification.R")
source("r/06_clustering.R")
source("r/07_benchmark.R")
source("r/08_monthly_forecast.R")

stages <- list(eda = run_eda, gr = run_gr, omori = run_omori,
               ml = run_classification, dbscan = run_clustering,
               forecast = run_monthly_forecast)
requested <- commandArgs(trailingOnly = TRUE)
if (length(requested) == 0) requested <- names(stages)
if (!all(requested %in% names(stages))) stop("Choose stages: ", paste(names(stages), collapse = ", "))

raw <- time_step("load", load_catalog())
quality_cols <- intersect(c("net", "nst", "dmin", "rms", "gap"), names(raw))
save_table(raw |> group_by(type) |>
             summarise(count = n(), across(all_of(quality_cols), ~ mean(is.na(.x)) * 100),
                       .groups = "drop"), "preprocessing_quality_by_type")
save_table(tibble(column = names(raw), missing = colSums(is.na(raw))),
           "preprocessing_missing")
df <- time_step("preprocessing", preprocess_catalog(raw))
rm(raw)
invisible(gc())

for (stage in requested) {
  time_step(stage, stages[[stage]](df))
}
if (length(pdf_plots) > 0) {
  time_step("pdf", save_pdf(pdf_plots, "all_plots"))
}
save_benchmark()
