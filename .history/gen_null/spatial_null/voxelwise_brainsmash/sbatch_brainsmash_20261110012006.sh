#!/bin/bash
#SBATCH --job-name=brainsmash
#SBATCH --array=1-500
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=13
#SBATCH --time=6:00:00
#SBATCH --output=logs/brainsmash_%A.log
#SBATCH --mail-type=FAIL,ARRAY_TASKS
#SBATCH --mail-user=gabriella.chan@monash.edu

if [ -z "$SLURM_ARRAY_TASK_ID" ]; then
    echo "Run with: sbatch $0" >&2
    exit 1
fi

py_sir=/fs04/kg98/gchan/SIR_SCZ/SIR_utils/.venv/bin/python


$py_sir voxelwise_brainsmash.py $SLURM_ARRAY_TASK_ID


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
# #SBATCH --mail-type=ALLand 
# #SBATCH --mail-user=gabriella.chan@monash.edu

# $py_sir voxelwise_brainsmash.py $i
# EOL
# done