"""Phi and psi backbone angles, and the classic Ramachandran scatter plot."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
from Bio.PDB.vectors import calc_dihedral


def phi_psi_angles(structure):
    """(label, phi, psi) in degrees for every residue that has both neighbours."""
    angles = []
    for chain in next(structure.get_models()):
        residues = [residue for residue in chain if residue.id[0] == " "]
        for index in range(1, len(residues) - 1):
            previous, current, following = residues[index - 1], residues[index], residues[index + 1]
            try:
                phi = calc_dihedral(
                    previous["C"].get_vector(),
                    current["N"].get_vector(),
                    current["CA"].get_vector(),
                    current["C"].get_vector(),
                )
                psi = calc_dihedral(
                    current["N"].get_vector(),
                    current["CA"].get_vector(),
                    current["C"].get_vector(),
                    following["N"].get_vector(),
                )
            except KeyError:
                continue  # a residue missing backbone atoms: skip it
            angles.append(
                (
                    f"{chain.id}:{current.get_resname()}{current.id[1]}",
                    phi * 57.29577951308232,
                    psi * 57.29577951308232,
                )
            )
    return angles


def plot_ramachandran(angles, path, title=None):
    """Scatter phi against psi. The classic plot; no reference contours are drawn."""
    figure, axes = plt.subplots(figsize=(6, 6))
    phis = [phi for _, phi, _ in angles]
    psis = [psi for _, _, psi in angles]
    axes.scatter(phis, psis, s=18, alpha=0.75, edgecolors="none")
    axes.axhline(0, color="0.6", linewidth=0.8)
    axes.axvline(0, color="0.6", linewidth=0.8)
    axes.set_xlim(-180, 180)
    axes.set_ylim(-180, 180)
    axes.set_xlabel("phi (degrees)")
    axes.set_ylabel("psi (degrees)")
    axes.set_title(title or f"Ramachandran plot, {len(angles)} residues")
    axes.grid(color="0.9", linewidth=0.6)
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)
    return path
