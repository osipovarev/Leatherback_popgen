#!/bin/bash
# Writes the job tables and prints the sbatch commands.
#   bash make_jobs.sh            -> jobs_history.tsv     (model, rep, seed)
#   bash make_jobs.sh projection -> jobs_projection.tsv  (model, rep, mitigation, seed)
#                                   (needs the history runs' pre-decline VCFs)
set -euo pipefail
source params.sh
mkdir -p logs

if [ "${1:-history}" = "history" ]; then
  echo -e "model\trep\tseed" > jobs_history.tsv
  seed=1000
  for m in $MODELS; do for r in $(seq 1 "$NREPS"); do
    seed=$((seed + 1)); echo -e "${m}\t${r}\t${seed}" >> jobs_history.tsv
  done; done
  n=$(($(wc -l < jobs_history.tsv) - 1))
  echo "Wrote $n jobs. Submit with:  sbatch --array=1-${n} run_history.sbatch"
else
  echo -e "model\trep\tmitigation\tseed" > jobs_projection.tsv
  seed=5000
  for m in $MODELS; do for r in $(seq 1 "$NREPS"); do for x in $MITIGATIONS; do
    seed=$((seed + 1)); echo -e "${m}\t${r}\t${x}\t${seed}" >> jobs_projection.tsv
  done; done; done
  n=$(($(wc -l < jobs_projection.tsv) - 1))
  echo "Wrote $n jobs. Submit with:  sbatch --array=1-${n} run_projection.sbatch"
fi
