# Record elapsed time for each part of the pipeline.
timings <- tibble(stage = character(), elapsed_seconds = double())

time_step <- function(stage, expr) {
  elapsed <- system.time(result <- force(expr))
  timings <<- bind_rows(timings, tibble(stage = stage,
                                     elapsed_seconds = elapsed[["elapsed"]]))
  message(stage, ": ", round(elapsed[["elapsed"]], 3), " s")
  result
}

save_benchmark <- function() {
  save_table(timings, "benchmark")
  writeLines(capture.output(sessionInfo()), file.path(results_dir, "session_info.txt"))
  print(timings)
}
