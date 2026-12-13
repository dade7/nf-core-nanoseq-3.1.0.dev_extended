#!/usr/bin/env bash
# Pre-pull the pinned SV-report containers into the Nextflow singularity cache (run once on a node with internet).
# Usage: NXF_SINGULARITY_CACHEDIR=/path/to/cache bin/pull_containers.sh [workflow_dir]
# Uses the image names from nextflow.config (params.container_*), so a pinned tag is changed in ONE place.
# Fails loudly if a tag does not exist -> fix params.container_* in your local.config and rerun.
set -euo pipefail
wf=${1:-$(cd "$(dirname "$0")/.." && pwd)}
cache=${NXF_SINGULARITY_CACHEDIR:?set NXF_SINGULARITY_CACHEDIR}
mkdir -p "$cache"
cfg=$(nextflow config "$wf" -flat ${EXTRA_CONFIG:+-c "$EXTRA_CONFIG"} | grep '^params.container_' || true)
[ -n "$cfg" ] || { echo "no params.container_* found" >&2; exit 1; }
echo "$cfg" | while IFS=' = ' read -r key val; do
    img=$(echo "$val" | tr -d "'\"")
    name=$(echo "$img" | sed 's#[/:]#-#g').img          # same naming scheme as Nextflow
    if [ -s "$cache/$name" ]; then echo "present  $name"; continue; fi
    echo "pulling  $img"
    apptainer pull "$cache/$name" "docker://$img"
done
