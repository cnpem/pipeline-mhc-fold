#!/bin/sh

#SBATCH --array=1-89%89
#SBATCH --job-name=gaps_aln
#SBATCH --ntasks=1
# SBATCH --gpus=1
#SBATCH --mem-per-cpu=1G
#SBATCH --time=0-01:00:00
#SBATCH --output=slurm-%A_%a.out
#SBATCH --cpus-per-task=1
#SBATCH --partition=short-cpu
# SBATCH --gres=gpu:1g.5gb:1
# SBATCH --partition=short-gpu-big
# SBATCH --gres=gpu:a100:1
#SBATCH --error=slurm-%A_%a.err

#module load boltz

i=$SLURM_ARRAY_TASK_ID
var=$(awk -v a="$i" -F, 'NR==a {print$1}' pdbs_with_gaps_chain_info.csv)
c=$(awk -v a="$i" -F, 'NR==a {print$2}' pdbs_with_gaps_chain_info.csv)
p=${var,,}
mkdir $p
cp -r job_scripts/* $p
cd $p
sh run_up-to-aln.sh $p $c
