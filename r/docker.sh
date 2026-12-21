#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")/.."
docker build -t poseidon-r r
run=(docker run --rm --user "$(id -u):$(id -g)")

if [[ ${1:-} == --test ]]; then
  exec "${run[@]}" --entrypoint Rscript poseidon-r r/smoke_test.R
fi

catalog=$(realpath -e -- "${POSEIDON_CSV:-poseidon.csv}")
results=${POSEIDON_RESULTS:-results/r}
mkdir -p -- "$results"
results=$(realpath -- "$results")
run+=(--mount "type=bind,src=$catalog,dst=/app/poseidon.csv,readonly"
      --mount "type=bind,src=$results,dst=/app/results/r")
if [[ -n ${POSEIDON_ML_SPLIT:-} ]]; then
  split=$(realpath -e -- "$POSEIDON_ML_SPLIT")
  run+=(--mount "type=bind,src=$split,dst=/app/split.csv,readonly"
        -e POSEIDON_ML_SPLIT=/app/split.csv)
fi
exec "${run[@]}" poseidon-r "$@"
