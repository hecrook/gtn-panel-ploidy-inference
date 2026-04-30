#!/bin/bash
#SBATCH --job-name=gtn-purity-ploidy-abc
#SBATCH --partition=smp
#SBATCH --ntasks=1
#SBATCH --mem-per-cpu=16000
#SBATCH --time=72:00:00
#SBATCH --array=0-64
#SBATCH --mail-user=hannah.crook@icr.ac.uk
#SBATCH --mail-type=ALL

source ~/.bashrc
module load Mamba
mamba activate pur_pl_env

# Script to run all samples through abc rejection of polyploid simulations to determine cellularity/ploidy
BASE_DIR=$(dirname `pwd`)
vcfs=(/data/scratch/DMP/UCEC/EVOLIMMU/hcrook/gestational_tmb/results/sol1_germvars/*/*.vcf.gz)
sampleid=$(dirname ${vcfs[$SLURM_ARRAY_TASK_ID]} | xargs basename)_TMB

${BASE_DIR}/bin/gtn_ploidy_purity_inference.r ${sampleid} ${vcfs[$SLURM_ARRAY_TASK_ID]} ${BASE_DIR}/results/ploidy_purity_inference/sol1_germvars/${sampleid}
