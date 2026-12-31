#!/bin/bash
# Template of a job script for a cluster. Change it for your cluster and your data.
#
# The lines with #SBATCH are for SLURM. For another scheduler, replace them by its own lines,
# for example #PBS or #$ (Grid Engine). Your cluster may also ask for a partition or an account.
#
#SBATCH --job-name=pathologist
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=16G
#SBATCH --time=02:00:00

# Make MATLAB available first if your cluster needs it. Submit the script from the folder
# PathOlogist:  sbatch examples/cluster_job_matlab.sh
# PathOlogist uses the CPUs of the job if the Parallel Computing Toolbox is there.
PACKAGE="${PATHOLOGIST_HOME:-$PWD}"
matlab -batch "run('$PACKAGE/examples/run_example.m')"
