#!/bin/bash
# TEMPLATE. Not submitted. Taksir must approve the request first, and the line goes into jobs/JOBS_LOG.md.
#SBATCH --job-name=lf_features
#SBATCH --partition=small
#SBATCH --account=rc_pardoman_pi
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=32
#SBATCH --mem=96G
#SBATCH --output=/work/users/t/a/taksir/lf_blindspot_paper_2026-12/jobs/lf_features_%j.out

set -euo pipefail
W=/work/users/t/a/taksir/lf_blindspot_paper_2026-12
REPO=$W/code/eviTEA                       # a clone of Taksir/eviTEA at the hashed commit
export EVITEA_SRC=$REPO/src
export PYTHONHASHSEED=0
cd "$W"
mkdir -p data/features
python3 "$REPO/tools/lf_no_tsd_step/build_features.py" \
    --manifest "$W/data/features/manifest.tsv" \
    --out "$W/data/features" \
    --workers "${SLURM_CPUS_PER_TASK}"
sha256sum "$REPO"/tools/lf_no_tsd_step/*.py > "$W/data/features/script_hashes_at_run.sha256"
