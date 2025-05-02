#!/bin/bash
#SBATCH --partition=largemem
#SBATCH --job-name=nb_clusters
#SBATCH --output=neighborhood_analysis_%j.out
#SBATCH --error=neighborhood_analysis_%j.err
#SBATCH --time=7-00:00:00  # 7 days
#SBATCH --mem=3000G
#SBATCH --cpus-per-task=16
#SBATCH --gres=lscratch:3000
#SBATCH --exclusive

# Load the necessary modules
module load R/4.3.2
module load gcc/11.3.0

# Call the R script
Rscript /gpfs/gsfs12/users/lopezperezd2/CODEX_data/neighborhood_analysis_clusters2.R
