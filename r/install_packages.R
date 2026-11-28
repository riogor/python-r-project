packages <- c("tidyverse", "lubridate", "maps", "ranger", "xgboost", "yardstick", "dbscan", "sf")
missing <- setdiff(packages, rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
