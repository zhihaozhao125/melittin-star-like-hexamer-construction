# Melittin star-like hexamer construction

Two Python scripts construct the Conf.I and Conf.III initial melittin arrangements by orienting one peptide and generating six copies around the z-axis. Only rigid-body rotations and translations are applied; the input peptide conformation is preserved.

## Conf.I — `Conf_I_hexamer.py`

1. Translate the peptide so that the C-alpha atom of residue 13 is at the origin.
2. Fit the C-alpha coordinates of the C-terminal helix (residues 13–26) to obtain its principal axis, and align this axis with +x in the direction of increasing residue number.
3. Rotate the peptide around x so that the N-terminal helix (residues 1–10) lies on the negative-z side.
4. Translate the peptide along x until the residue 1 C-alpha atom has x = 7.5 Å. Generate six copies by rotations of 0°, 60°, 120°, 180°, 240°, and 300° around z, assigning chain IDs A–F.

## Conf.III — `Conf_III_hexamer.py`

1. Translate the peptide so that residue 1 C-alpha atom is at the origin.
2. Fit the C-alpha coordinates of the N-terminal helix (residues 1–10) to obtain its principal axis, and align this axis with +x in the direction of increasing residue number.
3. Rotate the peptide around x so that the C-terminal helix (residues 13–26) lies on the positive-z side.
4. Translate the peptide along x until the residue 1 C-alpha atom has x = 7.5 Å, then generate six copies at 60° intervals around z, assigning chain IDs A–F.

## Requirements and input

- Python 3, NumPy, and MDAnalysis.
- A PDB containing one melittin peptide only. Name it `Melittin.pdb` and place it in the directory from which the script is run.

Run the corresponding script from its directory:

python Conf_I_hexamer.py

or

python Conf_III_hexamer.py

Each script writes `melittin_oriented.pdb`, `melittin_shifted.pdb`, and `melittin_hexamer.pdb`. Run the two scripts in separate working directories because their output filenames are identical and existing outputs will be overwritten. These scripts generate peptide arrangements only.
