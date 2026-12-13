"""End-to-end run on the bundled entry."""

from pathlib import Path

from pdb_explorer.cli import main

DATA = Path(__file__).resolve().parents[1] / "data" / "1crn.pdb"


def test_full_report(tmp_path, capsys):
    prefix = str(tmp_path / "1crn")
    assert main(["--pdb", str(DATA), "--out-prefix", prefix]) == 0

    printed = capsys.readouterr().out
    assert "resolution: 1.50 A" in printed
    assert "46 protein residues" in printed
    assert "closest pair: A:CYS3 - A:CYS40" in printed
    assert "ramachandran: 44 residues" in printed

    assert Path(prefix + "_contacts.tsv").exists()
    assert Path(prefix + "_ramachandran.png").stat().st_size > 5000
