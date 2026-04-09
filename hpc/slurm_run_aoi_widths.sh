#!/bin/bash
#SBATCH --job-name=channel_width
#SBATCH --comment="Channel width extraction – high-memory job"
#SBATCH --export=ALL
#SBATCH --account=none
#SBATCH --partition=smp                 # <-- Use the CPU+ nodes
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=30              # You can increase to 64 if needed
#SBATCH --mem=900G                      # Leave some headroom under 1 TB
#SBATCH --time=72:00:00                 # Extended time for large rasters
#SBATCH --output=/users/2830351s/Desktop/R_work/Channel_WidthsVegetation/Parallization/Test/AOI_shapefile_function_scripts/Script3.3_WidthAOI/Job_report/AOI_%j.out
#SBATCH --error=/users/2830351s/Desktop/R_work/Channel_WidthsVegetation/Parallization/Test/AOI_shapefile_function_scripts/Script3.3_WidthAOI/Job_report/AOI_%j.err

# --------------------------------------------
# Load modules
# --------------------------------------------
module load apps/R/4.4.1
module load libs/openblas/0.3.28/gcc-8.5.0

echo "===== Job started on $(date) ====="
echo "Running on node(s): $SLURM_NODELIST"
echo "CPUs allocated: $SLURM_CPUS_PER_TASK"
echo "Memory allocated: $SLURM_MEM_PER_NODE MB"
echo "Partition: $SLURM_JOB_PARTITION"

# --------------------------------------------
# Run the R script
# --------------------------------------------
Rscript /users/2830351s/Desktop/R_work/Channel_WidthsVegetation/Parallization/Test/AOI_shapefile_function_scripts/Script3.3_WidthAOI/AOI_OnlyScript3.3_WidthsAOI_fixed.R

# --------------------------------------------
# Resource efficiency report
# --------------------------------------------
echo "===== Job finished on $(date) ====="
seff $SLURM_JOBID
