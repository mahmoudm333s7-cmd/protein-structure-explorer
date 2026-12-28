"""Tests for conservative salt-bridge candidate screening."""
import numpy as np
import pytest
from Bio.PDB import Atom, Chain, Model, Residue, Structure
from pdb_explorer.interactions import salt_bridge_candidates

def _atom(name, coord, serial, element):
    return Atom.Atom(name, np.array(coord, dtype=float), 1.0, 1.0, " ", f"{name:>4}", serial, element=element)

def _charged_pair():
    structure = Structure.Structure("test")
    model = Model.Model(0)
    chain = Chain.Chain("A")
    arg = Residue.Residue((" ", 1, " "), "ARG", " ")
    arg.add(_atom("NH1", (0, 0, 0), 1, "N"))
    asp = Residue.Residue((" ", 8, " "), "ASP", " ")
    asp.add(_atom("OD1", (3.0, 0, 0), 2, "O"))
    chain.add(arg)
    chain.add(asp)
    model.add(chain)
    structure.add(model)
    return structure

def test_finds_oppositely_charged_sidechain_atoms():
    rows = salt_bridge_candidates(_charged_pair(), cutoff=4.0)
    assert len(rows) == 1
    assert rows[0]["min_distance"] == pytest.approx(3.0)
    assert rows[0]["residue_1"] == "A:ARG1"
    assert rows[0]["residue_2"] == "A:ASP8"

def test_cutoff_excludes_distant_pair():
    assert salt_bridge_candidates(_charged_pair(), cutoff=2.9) == []

@pytest.mark.parametrize("cutoff", [0, -1, float("nan"), float("inf")])
def test_rejects_invalid_cutoff(cutoff):
    with pytest.raises(ValueError, match="finite positive"):
        salt_bridge_candidates(_charged_pair(), cutoff=cutoff)

def test_neutral_atoms_are_not_treated_as_salt_bridge_partners():
    structure = _charged_pair()
    chain = next(structure.get_chains())
    neutral = Residue.Residue((" ", 9, " "), "ALA", " ")
    neutral.add(_atom("N", (0.5, 0, 0), 3, "N"))
    chain.add(neutral)
    rows = salt_bridge_candidates(structure, cutoff=4.0)
    assert len(rows) == 1
