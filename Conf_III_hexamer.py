#!/usr/bin/env python3
"""Build the C6-symmetric melittin hexamer for Conf. III.

Requires NumPy and MDAnalysis. Run in a directory containing a single-chain
PDB with residue IDs 1-26, named melittin.pdb or Melittin.pdb. Writes
melittin_oriented.pdb, melittin_shifted.pdb, and melittin_hexamer.pdb there.
Use a separate working directory for each conformation.
"""

from pathlib import Path

import MDAnalysis as mda
import numpy as np


def rotation_to_x(axis):
    """Return the Rodrigues rotation that aligns an axis with +x."""
    source = axis / np.linalg.norm(axis)
    target = np.array([1.0, 0.0, 0.0])
    cross = np.cross(source, target)
    cosine = np.dot(source, target)
    sine = np.linalg.norm(cross)
    if sine < 1e-10:
        return np.eye(3) if cosine > 0 else np.diag([-1.0, 1.0, -1.0])

    skew = np.array([
        [0, -cross[2], cross[1]],
        [cross[2], 0, -cross[0]],
        [-cross[1], cross[0], 0],
    ])
    return np.eye(3) + skew + skew @ skew * ((1 - cosine) / sine**2)


def rotation_about_z(angle_deg):
    angle = np.radians(angle_deg)
    cosine, sine = np.cos(angle), np.sin(angle)
    return np.array([
        [cosine, -sine, 0],
        [sine, cosine, 0],
        [0, 0, 1],
    ])


def main():
    input_pdb = Path("melittin.pdb")
    if not input_pdb.is_file():
        input_pdb = Path("Melittin.pdb")
    universe = mda.Universe(str(input_pdb))
    atoms = universe.atoms
    helix_1 = universe.select_atoms("resid 1:10 and name CA")
    helix_2 = universe.select_atoms("resid 13:26 and name CA")

    pivot = universe.select_atoms("resid 1 and name CA").positions[0].copy()
    atoms.translate(-pivot)

    # Fit the C-alpha axis by SVD and orient it toward increasing residue IDs.
    coords = helix_1.positions.copy()
    _, _, right_vectors = np.linalg.svd(coords - coords.mean(axis=0))
    axis = right_vectors[0]
    if np.dot(axis, coords[-1] - coords[0]) < 0:
        axis = -axis
    atoms.positions = (rotation_to_x(axis) @ atoms.positions.T).T

    # Place the helix 2 C-alpha centroid in the xz plane on the +z side.
    centroid = helix_2.positions.mean(axis=0)
    angle = np.arctan2(centroid[1], centroid[2])
    cosine, sine = np.cos(angle), np.sin(angle)
    rotation = np.array([
        [1, 0, 0],
        [0, cosine, -sine],
        [0, sine, cosine],
    ])
    atoms.positions = (rotation @ atoms.positions.T).T
    if helix_2.positions.mean(axis=0)[2] < 0:
        flip = np.diag([1.0, -1.0, -1.0])
        atoms.positions = (flip @ atoms.positions.T).T
    atoms.write("melittin_oriented.pdb")

    reference_atom = universe.select_atoms("resid 1 and name CA")[0]
    atoms.translate(np.array([7.5 - reference_atom.position[0], 0.0, 0.0]))
    atoms.write("melittin_shifted.pdb")

    # Use the shifted PDB coordinates at their written precision.
    with open("melittin_shifted.pdb") as shifted_pdb:
        atom_records = [
            record for record in shifted_pdb
            if record.startswith(("ATOM", "HETATM"))
        ]

    with open("melittin_hexamer.pdb", "w") as hexamer_pdb:
        serial = 1
        for index, chain_id in enumerate("ABCDEF"):
            rotation = rotation_about_z(60 * index)
            for record in atom_records:
                x = float(record[30:38])
                y = float(record[38:46])
                z = float(record[46:54])
                x_new, y_new, z_new = rotation @ np.array([x, y, z])
                hexamer_pdb.write(
                    f"{record[:6]}{serial:5d}{record[11:21]}{chain_id}"
                    f"{record[22:30]}{x_new:8.3f}{y_new:8.3f}{z_new:8.3f}"
                    f"{record[54:]}"
                )
                serial += 1
            hexamer_pdb.write("TER\n")
        hexamer_pdb.write("END\n")


if __name__ == "__main__":
    main()
