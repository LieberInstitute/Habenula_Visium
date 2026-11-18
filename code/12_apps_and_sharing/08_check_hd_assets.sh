#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=10G
#SBATCH --job-name=08_check_hd_assets
#SBATCH -c 1
#SBATCH -t 1-00:00:00
#SBATCH -o ../../processed-data/12_apps_and_sharing/logs/08_check_hd_assets.txt
#SBATCH -e ../../processed-data/12_apps_and_sharing/logs/08_check_hd_assets.txt
#SBATCH --mail-type=ALL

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

## List current modules for reproducibility
module list

python 08_check_hd_assets.py

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.0
## available from http://research.libd.org/slurmjobs/
