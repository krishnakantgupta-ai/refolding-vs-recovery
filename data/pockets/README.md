# fpocket characterisation of six candidate influenza sites

Regenerated with fpocket 4.0, default parameters.

## Preparation, which matters

For the two complexes whose binder is a protein chain (5VLI, 6SYI) the binder was
removed before running fpocket; otherwise it occupies the site and the groove is
not detected. The apo inputs used are included (`*_apo.pdb`). For the remaining
structures fpocket strips HETATM ligands itself, so the files were used as
downloaded from the PDB.

## Reproducibility notes

fpocket estimates pocket volume by Monte Carlo (300 iterations by default), so
volumes vary between identical runs. Three repeat runs of 6SYI apo gave 1234.2,
1231.8 and 1259.0 A^3 for the same pocket, a spread of about 2%. Druggability and
hydrophobicity were identical across those runs.

`table1_reproduction.csv` compares regenerated values with those published.
