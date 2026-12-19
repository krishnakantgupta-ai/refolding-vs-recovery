#!/bin/bash
#SBATCH --job-name=boltz_full
#SBATCH --partition=braf
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --output=full_%j.out
#SBATCH --error=full_%j.err

source $(conda info --base)/etc/profile.d/conda.sh
conda activate boltz

echo "host: $(hostname)"; date
nvidia-smi --query-gpu=name,memory.total --format=csv

export BOLTZ_CACHE=/scratch/$USER/.boltz
cd /scratch/$USER/boltz_refold

boltz predict yaml/ \
  --out_dir out \
  --accelerator gpu \
  --devices 1 \
  --diffusion_samples 5 \
  --recycling_steps 3 \
  --output_format pdb

date
echo "complexes written:"; ls out/boltz_results_*/predictions 2>/dev/null | wc -l
