FROM rocker/r2u:24.04

RUN apt-get update && apt-get install -y --no-install-recommends \
    fonts-dejavu-core r-cran-tidyverse r-cran-lubridate r-cran-maps \
    r-cran-ranger r-cran-xgboost r-cran-yardstick r-cran-dbscan \
    r-cran-sf r-cran-qpdf \
    && rm -rf /var/lib/apt/lists/*

ENV TZ=UTC
WORKDIR /app
COPY *.R ./r/
ENTRYPOINT ["Rscript", "r/run_all.R"]
