"""Keep only chains A and B in one mmCIF file or all files in a directory."""

import argparse
from pathlib import Path

from Bio.PDB import MMCIFParser, MMCIFIO, Select


class ChainsAB(Select):
    def accept_chain(self, chain):
        return chain.id in {"A", "B"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i", "--input", required=True, type=Path, help="Input .cif file or directory (files edited in place)")
    args = parser.parse_args()
    if args.input.is_file():
        cif_paths = [args.input] if args.input.suffix.lower() == ".cif" else []
    elif args.input.is_dir():
        cif_paths = sorted(args.input.glob("*.cif"))
    else:
        parser.error(f"Path not found: {args.input}")
    if not cif_paths:
        parser.error(f"No .cif files found at: {args.input}")

    for cif_path in cif_paths:
        structure = MMCIFParser(QUIET=True).get_structure(cif_path.stem, str(cif_path))
        writer = MMCIFIO()
        writer.set_structure(structure)
        writer.save(str(cif_path), ChainsAB())
        print(f"Kept chains A and B in {cif_path}")


if __name__ == "__main__":
    main()
