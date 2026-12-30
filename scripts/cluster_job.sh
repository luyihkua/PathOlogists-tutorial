#!/bin/bash
# Template of a job script that runs the whole tutorial on a cluster.
# Submit it from the folder of the tutorial, for example with SLURM:
#     sbatch scripts/cluster_job.sh
#
# The lines with #SBATCH are for SLURM. For another scheduler, replace them by its own lines,
# for example #PBS or #$ (Grid Engine). Your cluster may also ask for a partition or an account.
#
#SBATCH --job-name=pathologist
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=01:00:00

# Python environment with numpy, scipy and matplotlib; change this line if yours is elsewhere
if [ -f PathOlogist/python/venv/bin/activate ]; then
    source PathOlogist/python/venv/bin/activate
fi

# PathOlogist uses the CPUs of the job
python3 scripts/run_tutorial.py
