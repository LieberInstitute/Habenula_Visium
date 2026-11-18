#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=48G
#SBATCH --job-name=07_prep_hd_assets
#SBATCH -c 4
#SBATCH -t 2-00:00:00
#SBATCH -o ../../processed-data/12_apps_and_sharing/logs/07_prep_hd_assets.txt
#SBATCH -e ../../processed-data/12_apps_and_sharing/logs/07_prep_hd_assets.txt

set -euo pipefail

# Submit from code/12_apps_and_sharing.
module load visium_hd/1.0
module list
export VIPS_CONCURRENCY="${SLURM_CPUS_PER_TASK:-4}"
date
python "$(dirname "${BASH_SOURCE[0]}")/07_prep_hd_assets.py" "$@"
date
