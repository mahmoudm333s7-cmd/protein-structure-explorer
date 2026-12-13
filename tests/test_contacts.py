"""Contact finding, checked against the three disulfides crambin is famous for."""

from pathlib import Path

import pytest

from pdb_explorer.contacts import contacts_per_residue, residue_contacts, write_contacts_tsv
from pdb_explorer.structure import load_structure

DATA = Path(__file__).resolve().parents[1] / "data" / "1crn.pdb"


@pytest.fixture(scope="module")
def structure():
    return load_structure(str(DATA))


def test_disulfides_are_the_closest_contacts(structure):
    contacts = residue_contacts(structure, cutoff=4.0)
    closest_three = {tuple(contact["pair"]) for contact in contacts[:3]}
    assert closest_three == {
        ("A:CYS3", "A:CYS40"),
        ("A:CYS32", "A:CYS4"),
        ("A:CYS16", "A:CYS26"),
    }
    for contact in contacts[:3]:
        assert 1.9 <= contact["min_distance"] <= 2.1


def test_peptide_bond_neighbours_are_skipped_by_default(structure):
    contacts = residue_contacts(structure, cutoff=4.0)
    for contact in contacts:
        first, second = contact["pair"]
        chain_a, rest_a = first.split(":")
        chain_b, rest_b = second.split(":")
        if chain_a != chain_b:
            continue
        number_a = int("".join(character for character in rest_a if character.isdigit()))
        number_b = int("".join(character for character in rest_b if character.isdigit()))
        assert abs(number_a - number_b) != 1


def test_including_bonded_neighbours_adds_pairs(structure):
    without = residue_contacts(structure, cutoff=4.0)
    with_bonded = residue_contacts(structure, cutoff=4.0, include_bonded=True)
    assert len(with_bonded) > len(without)


def test_a_tighter_cutoff_finds_fewer_contacts(structure):
    wide = residue_contacts(structure, cutoff=5.0)
    narrow = residue_contacts(structure, cutoff=3.5)
    assert len(narrow) < len(wide)


def test_most_connected_residue_is_reported(structure):
    contacts = residue_contacts(structure, cutoff=4.0)
    ranked = contacts_per_residue(contacts)
    assert ranked[0][0].startswith("A:")
    assert ranked[0][1] >= ranked[-1][1]


def test_contacts_are_written_as_tsv(structure, tmp_path):
    contacts = residue_contacts(structure, cutoff=4.0)
    path = write_contacts_tsv(contacts, str(tmp_path / "contacts.tsv"))
    lines = Path(path).read_text().strip().split("\n")
    assert lines[0] == "residue_1\tresidue_2\tmin_distance_A\tatom_pairs"
    assert len(lines) == len(contacts) + 1
