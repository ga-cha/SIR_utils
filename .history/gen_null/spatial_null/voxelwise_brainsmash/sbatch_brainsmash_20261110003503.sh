#!/bin/bash
#SBATCH --job-name=brainsmash
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=13
#SBATCH --time=12:00:00
#SBATCH --output=logs/brainsmash_%A_%a.log
#SBATCH --mail-type=FAIL
#SBATCH --mail-user=gabriella.chan@monash.edu

py_sir=/fs03/kg98/gchan/conda_envs/sir/bin/python

# ---- Submit mode: run directly with `bash sbatch_brainsmash.sh` ----
if [ -z "$SLURM_ARRAY_TASK_ID" ]; then
    total=${TOTAL:-1000}
    chunk=${CHUNK:-50}
    mkdir -p logs

    for ((start=1; start<=total; start+=chunk)); do
        end=$((start + chunk - 1))
        (( end > total )) && end=$total
        sbatch --array=${start}-${end} --job-name="bs_${start}-${end}" "$0"
    done
    exit 0
fi

# ---- Task mode: executed by SLURM for each array index ----
$py_sir voxelwise_brainsmash.py "$SLURM_ARRAY_TASK_ID"


# #!/bin/bash

# out=sbatch_out.log
# py_sir=/fs03/kg98/gchan/conda_envs/sir/bin/python

# for i in {1..999}
# do
#     sbatch --job-name="$i brainsmash" --output="$out" <<EOL
# #!/bin/bash
# #SBATCH --nodes=1
# #SBATCH --ntasks-per-node=13
# #SBATCH --time=12:00:00
# #SBATCH --mail-type=ALL
# #SBATCH --mail-user=gabriella.chan@monash.edu

# $py_sir voxelwise_brainsmash.py $i
# EOL
# done