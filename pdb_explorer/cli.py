"""Command line interface.

Examples
--------
On the bundled entry:

    python -m pdb_explorer --pdb data/1crn.pdb --out-prefix out/1crn

Fetch an entry from RCSB instead:

    python -m pdb_explorer --id 4HHB --out-prefix out/4hhb
"""

import argparse
import os
import sys

from .contacts import contacts_per_residue, residue_contacts, write_contacts_tsv\nfrom .interactions import salt_bridge_candidates, write_salt_bridges_tsv
from .ramachandran import phi_psi_angles, plot_ramachandran
from .structure import download_structure, load_structure, summary


def build_parser():
    parser = argparse.ArgumentParser(
        prog="pdb_explorer",
        description="Report chains, resolution, residue contacts and a Ramachandran plot.",
    )
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--pdb", help="path to a .pdb or .cif file")
    source.add_argument("--id", help="PDB ID to download from RCSB, e.g. 1CRN")
    parser.add_argument("--cutoff", type=float, default=4.0, help="contact distance in angstrom (default 4.0)")
    parser.add_argument("--include-hetero", action="store_true", help="count waters and ligands as contact partners")
    parser.add_argument(
        "--include-bonded",
        action="store_true",
        help="also count residues joined by a peptide bond (skipped by default)",
    )
    parser.add_argument("--out-prefix", default="out/structure", help="prefix for the output files")\n    parser.add_argument("--salt-bridges", action="store_true", help="write distance-based Arg/Lys–Asp/Glu salt-bridge candidates")\n    parser.add_argument("--salt-bridge-cutoff", type=float, default=4.0, help="candidate atom-distance cutoff in angstrom (default 4.0)")
    return parser


def main(argv=None):
    args = build_parser().parse_args(argv)

    path = args.pdb
    if args.id:
        path = download_structure(args.id, target_dir=os.path.dirname(args.out_prefix) or ".")

    structure = load_structure(path)
    report = summary(structure)

    print(f"structure: {report['id']}  {report['title'][:60]}")
    resolution = f"{report['resolution']:.2f} A" if report["resolution"] else "not stated"
    print(f"method: {report['method']}   resolution: {resolution}   models: {report['models']}")
    print(f"atoms: {report['atoms']}   protein residues: {report['protein_residues']}")
    for chain in report["chains"]:
        print(
            f"  chain {chain['id']}: {chain['protein_residues']} protein residues, "
            f"{chain['hetero_residues']} hetero residues, {chain['atoms']} atoms"
        )

    contacts = residue_contacts(
        structure,
        cutoff=args.cutoff,
        include_hetero=args.include_hetero,
        include_bonded=args.include_bonded,
    )
    print(f"contacts within {args.cutoff:.1f} A: {len(contacts)} residue pairs")
    if contacts:
        closest = contacts[0]
        print(f"  closest pair: {closest['pair'][0]} - {closest['pair'][1]} at {closest['min_distance']:.2f} A")
        busiest = contacts_per_residue(contacts)[:3]
        print("  most connected: " + ", ".join(f"{label} ({count})" for label, count in busiest))

    if args.salt_bridges:\n        candidates = salt_bridge_candidates(structure, cutoff=args.salt_bridge_cutoff)\n        salt_path = write_salt_bridges_tsv(candidates, args.out_prefix + "_salt_bridge_candidates.tsv")\n        print(f"salt-bridge candidates: {len(candidates)} (distance screen only; not chemically validated)")\n        print(f"wrote {salt_path}")\n\n    angles = phi_psi_angles(structure)
    print(f"ramachandran: {len(angles)} residues with both backbone angles")

    out_dir = os.path.dirname(os.path.abspath(args.out_prefix))
    os.makedirs(out_dir, exist_ok=True)
    contacts_path = write_contacts_tsv(contacts, args.out_prefix + "_contacts.tsv")
    plot_path = plot_ramachandran(angles, args.out_prefix + "_ramachandran.png", title=report["id"])
    print(f"wrote {contacts_path}")
    print(f"wrote {plot_path}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
