#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=48G
#SBATCH --job-name=07_prep_hd_assets
#SBATCH -c 4
#SBATCH -t 2-00:00:00
#SBATCH -o ../../processed-data/12_apps_and_sharing/logs/07_prep_hd_assets.txt
#SBATCH -e ../../processed-data/12_apps_and_sharing/logs/07_prep_hd_assets.txt

set -euo pipefail

# Submit from code/12_apps_and_sharing with a prepared Python environment.
# No module is loaded: the older visium_hd module does not supply this stack.
# Set HD_ASSETS_PYTHON to the full interpreter path when submitting the job.
: "${HD_ASSETS_PYTHON:?Set HD_ASSETS_PYTHON to a Python with numpy, scipy, h5py, shapely, tifffile, imagecodecs, and pyvips (plus libvips)}"
export VIPS_CONCURRENCY="${SLURM_CPUS_PER_TASK:-4}"
date
"${HD_ASSETS_PYTHON}" "$(dirname "${BASH_SOURCE[0]}")/07_prep_hd_assets.py" "$@"
date
