i#!/bin/bash
#$ -N scarlink_bacth
#$ -o $JOB_NAME.o$JOB_ID.$TASK_ID
#$ -e $JOB_NAME.e$JOB_ID.$TASK_ID
#$ -V
#$ -t 1-1000
#$ -P chengcancer
#$ -pe omp 32
#$ -l h_rt=24:00:00

module load miniconda
conda activate /rprojectnb/chengcancer/cwijesin/.conda/envs/scarlink-env-new
scarlink -o multiome_out -g hg38  -p $SGE_TASK_ID -np 1000 --sparsity 0.9995 -c disease
#scarlink_tiles -o multiome_out -c disease
