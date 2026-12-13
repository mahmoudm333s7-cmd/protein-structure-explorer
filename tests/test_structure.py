"""Tests on the bundled entry 1CRN (crambin): no network needed."""

from pathlib import Path

import pytest

from pdb_explorer.structure import load_structure, protein_residues, summary

DATA = Path(__file__).resolve().parents[1] / "data" / "1crn.pdb"


@pytest.fixture(scope="module")
def structure():
    return load_structure(str(DATA))


def test_headline_numbers(structure):
    report = summary(structure)
    assert report["id"] == "1CRN"
    assert report["resolution"] == pytest.approx(1.5)
    assert report["models"] == 1
    assert report["protein_residues"] == 46
    assert report["atoms"] == 327


def test_one_chain_with_46_residues(structure):
    report = summary(structure)
    assert len(report["chains"]) == 1
    assert report["chains"][0]["id"] == "A"
    assert report["chains"][0]["protein_residues"] == 46


def test_protein_residues_are_all_amino_acids(structure):
    residues = protein_residues(structure)
    assert len(residues) == 46
    assert {residue.get_resname() for residue in residues} >= {"CYS", "PHE", "THR"}


def test_missing_file_is_reported():
    with pytest.raises(FileNotFoundError):
        load_structure("does/not/exist.pdb")
