#!/bin/bash
##### Amount of cores per task
#SBATCH --cpus-per-task=8
##### Partition name
#SBATCH -p cpu
##### Name of job in queuing system
#SBATCH --job-name=Plots
##### name of output file
#SBATCH --output="output.out"
##### name of error file
#SBATCH --error="error.err"

source /opt/miniconda3/etc/profile.d/conda.sh
conda activate SC

jupyter nbconvert --to notebook --execute \
--ExecutePreprocessor.timeout=-1 \
--output interactiveAnalyze_executed.ipynb \
/home/czarnecki/LAO-STO/Analyzer/interactiveAnalyze.ipynb