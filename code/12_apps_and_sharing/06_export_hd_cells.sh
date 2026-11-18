#!/bin/bash
#SBATCH -p katun
#SBATCH --mem=40G
#SBATCH --job-name=06_export_hd_cells
#SBATCH -c 4
#SBATCH -t 1-00:00:00
#SBATCH -o ../../processed-data/12_apps_and_sharing/logs/06_export_hd_cells.txt
#SBATCH -e ../../processed-data/12_apps_and_sharing/logs/06_export_hd_cells.txt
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

## Load the R module
module load conda_R/4.6

## List current modules for reproducibility
module list

Rscript prep_hd_sfe.R --export-cells

echo "**** Job ends ****"
date

## This script was made using slurmjobs version 1.5.0
## available from http://research.libd.org/slurmjobs/
