#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=48G
#SBATCH --job-name=07_prep_hd_assets
#SBATCH -c 4
#SBATCH -t 2-00:00:00
#SBATCH -o ../../processed-data/12_apps_and_sharing/logs/07_prep_hd_assets.%A_%a.txt
#SBATCH -e ../../processed-data/12_apps_and_sharing/logs/07_prep_hd_assets.%A_%a.txt
#SBATCH --mail-type=ALL
#SBATCH --array=1-10%3

set -e

echo "**** Job starts ****"
date

echo "**** JHPCE info ****"
echo "User: ${USER}"
echo "Job id: ${SLURM_JOB_ID}"
echo "Job name: ${SLURM_JOB_NAME}"
echo "Node name: ${HOSTNAME}"
echo "Task id: ${SLURM_ARRAY_TASK_ID}"

## Load the Python environment
module load visium_hd/1.0
module list
export VIPS_CONCURRENCY="${SLURM_CPUS_PER_TASK:-4}"
python 07_prep_hd_assets.py

echo "**** Job ends ****"
date

## Adapted from slurmjobs version 1.5.0
## available from http://research.libd.org/slurmjobs/
