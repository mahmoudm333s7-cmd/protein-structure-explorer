# protein-structure-explorer

Read a protein structure file and answer the questions you usually open a
viewer for: which chains are there, how good is the model, which residues touch
each other, and what do the backbone angles look like.

## What it does

Given a `.pdb` (or `.cif`) file, or a PDB ID to download from RCSB, it reports:

- **Chains** with their protein residue counts, hetero residue counts and atom
  counts.
- **Experimental method and resolution**, read from the file header.
- **Residue contacts**: every pair of residues with atoms closer than a cutoff
  (4.0 Å by default), with the closest atom-to-atom distance and how many atom
  pairs are inside the cutoff. Residues joined by a peptide bond are skipped,
  because their atoms are always close and they hide the interesting pairs.
- **The busiest residues**: which residues have the most contact partners.
- **A Ramachandran plot**: phi against psi for every residue that has both
  backbone neighbours, drawn as a PNG.
- **A contacts table**: the same contact list as TSV, for spreadsheets.

## Install and run

```bash
python -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt

# the bundled entry, crambin (1CRN)
python -m pdb_explorer --pdb data/1crn.pdb --out-prefix out/1crn

# anything from the Protein Data Bank, downloaded on the fly
python -m pdb_explorer --id 4HHB --cutoff 3.5 --out-prefix out/4hhb
```

Example output, exactly as printed for the bundled entry:

```
$ python -m pdb_explorer --pdb data/1crn.pdb --out-prefix out/1crn
structure: 1CRN  plant protein
method: x-ray diffraction   resolution: 1.50 A   models: 1
atoms: 327   protein residues: 46
  chain A: 46 protein residues, 0 hetero residues, 327 atoms
contacts within 4.0 A: 127 residue pairs
  closest pair: A:CYS3 - A:CYS40 at 2.00 A
  most connected: A:PHE13 (12), A:ARG10 (10), A:CYS26 (10)
ramachandran: 44 residues with both backbone angles
wrote out/1crn_contacts.tsv
wrote out/1crn_ramachandran.png
```

The three closest pairs are the three disulfide bonds crambin is known for:
Cys3-Cys40, Cys4-Cys32 and Cys16-Cys26, all at about 2.0 Å. That is the check
that the contact code is measuring what it claims to measure.

## What the output means

- **Resolution** (Å) is how sharp the experimental data was. Smaller is better:
  under about 2.0 Å side chains are usually placed reliably, above about 3.0 Å
  treat side-chain detail with care.
- **Contacts** are non-covalent neighbourhoods, not bonds. A contact at 2.0 Å
  between two cysteines is a disulfide bond; contacts at 3-4 Å are the usual
  packing between side chains.
- **The Ramachandran plot** shows the two backbone dihedral angles per residue.
  Most residues land in a few clusters (alpha helix around phi -60, psi -45;
  beta sheet around phi -120, psi +130). Residues in the empty regions are worth
  a look. This plot draws points only; it does not draw the favoured-region
  contours, so judge clusters, not boundaries.
- `*_contacts.tsv` is the contact list: residue 1, residue 2, closest distance
  in Å, number of atom pairs within the cutoff.

## Options

| Option | Meaning |
| --- | --- |
| `--pdb FILE` | a local `.pdb` or `.cif` file |
| `--id ID` | a PDB ID to download from RCSB (e.g. `1CRN`) |
| `--cutoff A` | contact distance in angstrom (default `4.0`) |
| `--include-hetero` | also count waters and ligands as partners |
| `--include-bonded` | also count residues joined by a peptide bond |
| `--out-prefix PATH` | prefix for the `.tsv` and `.png` files |

## Tests

```bash
python -m pytest -q
```

13 tests, no network needed. They check the parsed header, the chain and
residue counts, that the three disulfide bonds come out as the closest
contacts, that peptide-bond neighbours are skipped, that a tighter cutoff finds
fewer contacts, the angle ranges, the plot, and a full command-line run.

## Data provenance

`data/1crn.pdb` is PDB entry **1CRN** (crambin, 1.5 Å X-ray structure),
downloaded from RCSB on 2026-12-13 from
`https://files.rcsb.org/download/1CRN.pdb`. The file's own header carries the
citation (Teeter & Hendrickson, 1981).

## Caveat

This is a learning tool, not a structural bioinformatics pipeline. It reads the
first model only, does not repair or validate the model, does not handle
alternate conformations beyond Biopython's defaults, and its Ramachandran plot
has no reference contours. For real work use MolProbity, DSSP, PyMOL or
ChimeraX.

## Salt-bridge candidate screening

Use `--salt-bridges` to write a distance-based list of possible contacts between charged Arg/Lys and Asp/Glu side-chain atoms:

```bash
python -m pdb_explorer --pdb data/1crn.pdb --salt-bridges --salt-bridge-cutoff 4.0 --out-prefix out/1crn
```

This writes `*_salt_bridge_candidates.tsv`. It is a geometric candidate screen only: protonation state, solvent, hydrogen positions, side-chain orientation and local environment are not modeled. Do not interpret each listed pair as a confirmed salt bridge.

