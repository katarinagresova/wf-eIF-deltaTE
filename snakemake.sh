#!/bin/bash
# Local run: ./snakemake.sh [snakemake args], e.g. ./snakemake.sh -n for a dry run.
set -eo pipefail

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate snake

# Untracked machine-specific paths, layered over config/config.yaml (README.md);
# then $RUN_CONFIG if set (another dataset's config, e.g.
# RUN_CONFIG=config/local/<dataset>/config.yaml), in the same --configfile: a second
# --configfile replaces the first
CONFIGS=()
[[ -f config/local/config.yaml ]] && CONFIGS+=(config/local/config.yaml)
[[ -n "$RUN_CONFIG" ]] && CONFIGS+=("$RUN_CONFIG")
LOCAL_CONFIG=()
(( ${#CONFIGS[@]} )) && LOCAL_CONFIG=(--configfile "${CONFIGS[@]}")

# The run id (README.md, Runs): `--config run_id=<id>` if the command line has
# it, else the start time, added to the command line's --config (a second
# --config replaces the first)
ARGS=("$@")
RUN_ID=""
for a in "$@"; do
    [[ $a == run_id=* ]] && RUN_ID=${a#run_id=}
    [[ $a == --config=* ]] && { echo "write --config k=v, not --config=k=v" >&2; exit 1; }
done
if [[ -z $RUN_ID ]]; then
    RUN_ID=$(date +%Y-%m-%d_%H%M%S)
    ARGS=()
    for a in "$@"; do
        ARGS+=("$a")
        [[ $a == --config || $a == -C ]] && ARGS+=("run_id=$RUN_ID")
    done
    [[ " ${ARGS[*]} " == *" run_id=$RUN_ID "* ]] || ARGS+=(--config "run_id=$RUN_ID")
fi
echo "run_id: $RUN_ID"

snakemake --workflow-profile workflow/profiles/default -s workflow/Snakefile "${ARGS[@]}" "${LOCAL_CONFIG[@]}"
