[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25404580.svg)](https://doi.org/10.5281/zenodo.25404580)

# Refolding vs sequence recovery in inverse-folded peptide designs

Data and code for:

> Elumalai, E.; Gupta, K. K. Sequence Recovery and Best-of-N Confidence Certify
> Peptide Designs That Do Not Reproduce the Target Pose: A Controlled Refolding
> Study at Two Influenza Protein–Protein Interfaces. *Submitted.*

Inverse-folding designs were generated for peptide backbones at two influenza
protein–protein interfaces and assessed two ways: by sequence recovery against
the crystal peptide, and by refolding the complex and measuring peptide Cα RMSD
to the crystal pose. The crystal peptides were carried through refolding under
identical settings as internal controls.

**Main finding.** The two metrics disagree. Recovery was highest (70%) on the
backbone where every design missed the target pose, and near-average (37%) on
the backbone where all designs succeeded. Reporting the best of several
diffusion samples, rather than their mean, placed 6 of 10 failed designs above
the crystal peptide they were designed from.

## Repository layout

```
code/        analysis and plotting scripts
data/
  designs/     ProteinMPNN and SolubleMPNN sequences, with per-design metrics
  pockets/     fpocket output for the six candidate sites
  refolding/   per-sample ipTM and peptide RMSD for all predicted structures
figures/     figure panels as published
structures/  predicted complexes (PDB/CIF)
```

## Reproducing the design step

Backbones are taken directly from the PDB; no local copies are redistributed.

```bash
# fetch a backbone
curl -O https://files.rcsb.org/download/6SYI.pdb

# ProteinMPNN, peptide chain B redesigned, target chain A held as context
python protein_mpnn_run.py \
  --pdb_path 6SYI.pdb --pdb_path_chains "B" \
  --out_folder out --model_name v_48_020 \
  --num_seq_per_target 128 --sampling_temp "0.1 0.2 0.3" \
  --seed 37

# SolubleMPNN: the same command with --use_soluble_model
```

ProteinMPNN was used at commit `8907e667`. Designs are reproducible from the
seed above.

## Reproducing the refolding step

Each design and each crystal peptide was refolded in complex with its target
chain using Boltz-2, from sequence alone with an empty MSA, five diffusion
samples per complex. Input YAMLs are in `data/refolding/inputs/`.

```bash
boltz predict data/refolding/inputs/ --diffusion_samples 5 --use_msa_server false
```

Peptide RMSD is computed after superposing target Cα atoms within 10 Å of the
crystal peptide, then measured over peptide Cα atoms without further
superposition, so it reports placement in the site rather than internal
conformation. See `code/rmsd.py`.

## Structures used

| PDB | Role |
|---|---|
| 5VLI | HA receptor-binding site, 40-residue designed mini-protein HB1.6928.2.3 |
| 9E55 | HA receptor-binding site, cyclic peptide iHA-100 (excluded before refolding) |
| 6SYI | PA–PB1 groove, decapeptide PB1-11 |
| 3CM8 | PA–PB1 groove, PB1-derived peptide |
| 2HU4, 3C9J, 3R2X, 4IRY | pocket characterisation only |

## Software

| Tool | Version |
|---|---|
| ProteinMPNN / SolubleMPNN | commit 8907e667 |
| Boltz-2 | see `code/environment.yml` |
| fpocket | 4.x |
| CD-HIT | 4.8.1 |

## Citing

If you use this repository, please cite the paper above and the underlying
methods: ProteinMPNN (Dauparas et al., *Science* 2022), SolubleMPNN (Goverde et
al., *Nature* 2024) and Boltz-2 (Passaro et al., *bioRxiv* 2025).

## Licence

Code is released under the MIT Licence (see `LICENSE`). Data files are released
under CC BY 4.0.
