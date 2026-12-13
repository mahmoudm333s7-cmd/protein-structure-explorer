"""Ramachandran angles and the plot."""

from pathlib import Path

from pdb_explorer.ramachandran import phi_psi_angles, plot_ramachandran
from pdb_explorer.structure import load_structure

DATA = Path(__file__).resolve().parents[1] / "data" / "1crn.pdb"


def test_every_angle_is_a_real_angle():
    structure = load_structure(str(DATA))
    angles = phi_psi_angles(structure)
    assert len(angles) == 44  # 46 residues, the two ends have no neighbour
    for label, phi, psi in angles:
        assert -180.0 <= phi <= 180.0
        assert -180.0 <= psi <= 180.0
        assert ":" in label


def test_plot_is_written(tmp_path):
    structure = load_structure(str(DATA))
    angles = phi_psi_angles(structure)
    path = plot_ramachandran(angles, str(tmp_path / "rama.png"), title="1CRN")
    assert Path(path).stat().st_size > 5000
