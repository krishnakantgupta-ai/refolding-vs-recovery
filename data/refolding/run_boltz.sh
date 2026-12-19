#!/bin/bash
# Refold every distinct 6SYI design in complex with the PA C-terminal domain.
# 79 complexes (78 distinct designs + the crystal peptide control),
# 5 diffusion samples each, single-sequence mode as in the paper.
#
# On one V100 this took ~1.8 min per complex in the original run,
# so budget roughly 2.5 hours.

#SBATCH --job-name=boltz-6syi
#SBATCH --gres=gpu:1
#SBATCH --time=06:00:00
#SBATCH --output=boltz-%j.log

set -euo pipefail

boltz predict inputs/ \
  --out_dir results \
  --diffusion_samples 5 \
  --use_msa_server false \
  --output_format pdb
