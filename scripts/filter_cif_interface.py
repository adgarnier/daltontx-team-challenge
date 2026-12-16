"""Write interface-only CIF files for structures in a folder."""

import argparse
import ast
import json
from pathlib import Path

import pandas as pd
from Bio.PDB import MMCIFIO, MMCIFParser, Select

from constants import INTERFACE_BURIED_PAIRS


def interface_key(chain, residue_number, residue_name):
    """Normalize a residue key to chain, author number, and residue name."""
    return str(chain).strip(), str(residue_number).strip(), str(residue_name).strip().upper()


def cif_residue_key(chain, residue):
    """Build the matching key from a Bio.PDB residue, including insertion codes."""
    number = str(residue.id[1])
    insertion_code = str(residue.id[2]).strip()
    if insertion_code:
        number += insertion_code
    return interface_key(chain.id, number, residue.resname)


def load_interface_results(path):
    """Load interface rows from the pair workflow's pickle, JSONL, or CSV output."""
    suffix = path.suffix.lower()
    if suffix in {".pickle", ".pkl"}:
        return pd.read_pickle(path)
    if suffix == ".json":
        with path.open() as source:
            return pd.DataFrame(json.loads(line) for line in source if line.strip())
    if suffix == ".csv":
        return pd.read_csv(path)
    raise ValueError(f"Unsupported interface results format: {path.suffix}")


def parse_residue_list(value):
    """Accept residue lists stored as Python objects or serialized CSV strings."""
    if isinstance(value, str):
        value = ast.literal_eval(value)
    return value


class InterfaceResidueSelect(Select):
    def __init__(self, interface_residues, chains):
        self.interface_residues = interface_residues
        self.chains = chains

    def accept_chain(self, chain):
        return chain.id in self.chains

    def accept_residue(self, residue):
        return cif_residue_key(residue.get_parent(), residue) in self.interface_residues


def write_interface_cif(cif_path, output_path, idcode, chain_a, chain_b, row):
    """Write a CIF containing only the indexed interface residues for one pair."""
    interface_residues = {
        interface_key(*residue)
        for column in ("chain_a_interface_residues", "chain_b_interface_residues")
        for residue in parse_residue_list(row[column])
    }
    chains = {chain_a, chain_b}
    structure = MMCIFParser(
        QUIET=True, auth_chains=True, auth_residues=True
    ).get_structure(idcode, str(cif_path))
    found_residues = {
        cif_residue_key(chain, residue)
        for model in structure
        for chain in model
        for residue in chain
        if chain.id in chains
    }
    selected_residues = interface_residues & found_residues
    if not selected_residues:
        raise ValueError(
            f"No interface residues from {idcode} chains {chain_a}/{chain_b} "
            "matched the source CIF."
        )

    output_path.parent.mkdir(parents=True, exist_ok=True)
    writer = MMCIFIO()
    writer.set_structure(structure)
    writer.save(str(output_path), select=InterfaceResidueSelect(selected_residues, chains))

    atom_count = sum(
        1
        for model in structure
        for chain in model
        for residue in chain
        if cif_residue_key(chain, residue) in selected_residues
        for _ in residue.get_atoms()
    )
    print(
        f"{cif_path.name} chains {chain_a}/{chain_b}: "
        f"{len(selected_residues)} residues, {atom_count} atoms -> {output_path}"
    )


def main():
    parser = argparse.ArgumentParser(
        description="Write interface-only CIFs for structures in a folder."
    )
    parser.add_argument("-i", "--input", required=True, type=Path, help="Folder containing source CIF files (top level only)")
    parser.add_argument("--interfaces", type=Path, default=INTERFACE_BURIED_PAIRS, help=f"Pair results file (.pickle, .json, or .csv; default: {INTERFACE_BURIED_PAIRS})")
    parser.add_argument("-o", "--output", type=Path, help="Output folder (default: <cif_dir>/interface)")
    args = parser.parse_args()

    cif_dir = args.input.expanduser().resolve()
    interface_path = args.interfaces.expanduser()
    interface_path = interface_path.resolve()
    output_dir = args.output or (cif_dir / "interface")
    output_dir = output_dir.expanduser().resolve()

    if not cif_dir.is_dir():
        raise FileNotFoundError(f"CIF folder not found: {cif_dir}")
    if not interface_path.is_file():
        raise FileNotFoundError(f"Interface results not found: {interface_path}")

    df = load_interface_results(interface_path)
    required_columns = {
        "idcode",
        "chain_a",
        "chain_b",
        "chain_a_interface_residues",
        "chain_b_interface_residues",
    }
    missing_columns = required_columns - set(df.columns)
    if missing_columns:
        raise ValueError(
            "Interface CSV is missing required columns: "
            + ", ".join(sorted(missing_columns))
        )

    cif_paths = sorted(cif_dir.glob("*.cif"))
    if not cif_paths:
        raise FileNotFoundError(f"No CIF files found in {cif_dir}")

    written = 0
    unmatched = []
    for cif_path in cif_paths:
        idcode = cif_path.stem.split("_", 1)[0]
        rows = df[df["idcode"].astype(str).str.casefold() == idcode.casefold()]
        if rows.empty:
            unmatched.append(cif_path.name)
            continue

        for _, row in rows.iterrows():
            chain_a = str(row["chain_a"]).strip()
            chain_b = str(row["chain_b"]).strip()
            output_path = output_dir / f"{idcode}_{chain_a}_{chain_b}_interface.cif"
            write_interface_cif(
                cif_path, output_path, idcode, chain_a, chain_b, row
            )
            written += 1

    print(f"Interface CIFs written: {written}")
    if unmatched:
        print(f"CIFs with no interface CSV row: {len(unmatched)}")
        for name in unmatched:
            print(f"  {name}")
    print(f"Output folder: {output_dir}")


if __name__ == "__main__":
    main()
