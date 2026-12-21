#!/bin/bash
#SBATCH --job-name=boltz6syi
#SBATCH --partition=braf
#SBATCH --gres=gpu:1
#SBATCH --time=03:30:00
#SBATCH --output=boltz-%j.log

set -euo pipefail

source ~/miniconda3/etc/profile.d/conda.sh
conda activate boltz

boltz predict inputs/ \
  --out_dir results \
  --diffusion_samples 5 \
  --use_msa_server false \
  --output_format pdb
