#!/bin/bash
#SBATCH --job-name=boltz_smoke
#SBATCH --partition=braf
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=smoke_%j.out
#SBATCH --error=smoke_%j.err

source $(conda info --base)/etc/profile.d/conda.sh
conda activate boltz

echo "host: $(hostname)"
nvidia-smi
echo "--- internet from compute node? ---"
curl -sI --max-time 10 https://pypi.org | head -1 || echo "NO INTERNET"
python - << 'PY'
import torch
print("torch", torch.__version__)
print("device:", torch.cuda.get_device_name(0))
print("capability:", torch.cuda.get_device_capability(0))
print("bf16 supported:", torch.cuda.is_bf16_supported())
PY

export BOLTZ_CACHE=/scratch/kkant/.boltz
cd /scratch/$USER/boltz_refold
boltz predict yaml/6SYI_native.yaml --out_dir out_smoke \
  --accelerator gpu --devices 1 --diffusion_samples 1 --output_format pdb --override
