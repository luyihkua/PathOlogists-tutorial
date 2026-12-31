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
#SBATCH --time=01:00:00

# Folder PathOlogist, and the Python environment with numpy, scipy and matplotlib
PACKAGE="${PATHOLOGIST_HOME:-$PWD}"
if [ -f "$PACKAGE/python/venv/bin/activate" ]; then
    source "$PACKAGE/python/venv/bin/activate"
fi
export PYTHONPATH="$PACKAGE/python"

# PathOlogist uses the CPUs of the job. Submit the script from the folder PathOlogist:
#     sbatch examples/cluster_job_python.sh
python3 -m pathologist run \
    --counts "$PACKAGE/examples/simulated_counts.txt" \
    --samples "$PACKAGE/examples/simulated_metadata.csv" --condition Arm \
    --group1 treated --group2 control \
    --qc --gsea --tests class \
    --save qc_pca deg scatter_deg gsea dotplot_activated dotplot_suppressed \
           activity_result consistency_result \
    --out results_cluster
