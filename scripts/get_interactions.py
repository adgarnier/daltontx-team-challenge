"""Calculate pairwise direct, hydrogen-bond, and water-mediated interactions."""
# Adapted from https://github.com/concept-lab/AbAgInterface

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

from constants import EXPOSED_DIR, INTERFACE_BURIED_PAIRS, PROJECT_ROOT
from utils import read_pdb_line


def read_atoms(path):
    """Read atom identity and coordinates from a PDB/PQR coordinate file."""
    atoms = []
    with path.open() as source:
        for line in source:
            if line.startswith("ATOM "):
                chain, (resname, resnum), (name, number), coord = read_pdb_line(line)
                atoms.append({"chain": chain.strip(), "resname": resname,
                              "resnum": resnum.strip(), "name": name,
                              "number": number, "coord": coord})
    return atoms


def pairs_within(atoms_a, atoms_b, distances, cutoff, atom_filter=None, lower_bound=0):
    """Return atom pairs in the requested distance range, optionally filtered by atom type."""
    pairs = []
    for i, atom_a in enumerate(atoms_a):
        if atom_filter and not atom_filter(atom_a):
            continue
        in_range = (distances[i] < cutoff) & (distances[i] > lower_bound)
        for j in np.flatnonzero(in_range):
            atom_b = atoms_b[j]
            if atom_filter and not atom_filter(atom_b):
                continue
            pairs.append({"chain_a_residue": [atom_a["resnum"], atom_a["resname"]],
                          "chain_a_atom": atom_a["name"],
                          "chain_b_residue": [atom_b["resnum"], atom_b["resname"]],
                          "chain_b_atom": atom_b["name"],
                          "distance_angstrom": round(float(distances[i, j]), 2)})
    return pairs


def analyze_pair(row):
    """Calculate interactions for the two chains in one pair-index row."""
    pdb_id = str(row["idcode"])
    chain_a, chain_b = str(row["chain_a"]).strip(), str(row["chain_b"]).strip()
    work = Path(EXPOSED_DIR) / pdb_id
    prefix = f"{pdb_id}_paircomplex_{chain_a}_{chain_b}"
    pqr_path, exposed_path = work / f"{prefix}.pqr", work / f"{prefix}_exposed.txt"
    if not pqr_path.is_file() or not exposed_path.is_file():
        print(f"SKIPPING {pdb_id} {chain_a}/{chain_b}: missing pair surface files")
        return None

    atoms = read_atoms(pqr_path)
    # Exposed indices are zero-based positions in the complete PQR atom list.
    exposed_indices = {int(line.strip()) for line in exposed_path.read_text().splitlines() if line.strip()}
    if any(i < 0 or i >= len(atoms) for i in exposed_indices):
        raise ValueError(f"Exposed atom index outside PQR atom list for {pdb_id}")
    a_atoms = [atom for atom in atoms if atom["chain"] == chain_a]
    b_atoms = [atom for atom in atoms if atom["chain"] == chain_b]
    if not a_atoms or not b_atoms:
        print(f"SKIPPING {pdb_id} {chain_a}/{chain_b}: one or both chains have no atoms")
        return None

    # Keep indices tied to PQR atom numbers so exposed status matches the surface output.
    exposed = {tuple((atoms[i]["chain"], atoms[i]["number"])) for i in exposed_indices}
    exposed_atoms = lambda atom: (atom["chain"], atom["number"]) in exposed
    coords_a = np.asarray([atom["coord"] for atom in a_atoms])
    coords_b = np.asarray([atom["coord"] for atom in b_atoms])
    distances = cdist(coords_a, coords_b)
    polar = lambda atom: atom["name"][:1] in {"N", "O", "S"}
    # These geometric cutoffs reproduce the original script's direct and H-bond screens.
    # Water-mediated candidates are polar atom pairs 6–8 Å apart where
    # both atoms are marked exposed by NanoShaper for the complex.
    result = {
        "idcode": pdb_id, "chain_a": chain_a, "chain_b": chain_b,
        "direct_interactions": pairs_within(a_atoms, b_atoms, distances, 5.0),
        "hydrogen_bonds": pairs_within(a_atoms, b_atoms, distances, 3.5, polar),
        "water_mediated_candidates": pairs_within(
            a_atoms, b_atoms, distances, 8.0,
            lambda atom: polar(atom) and exposed_atoms(atom),
            lower_bound=6.0,
        ),
    }
    print(
        f"  Results: {len(result['direct_interactions'])} direct, "
        f"{len(result['hydrogen_bonds'])} hydrogen bonds, "
        f"{len(result['water_mediated_candidates'])} water-mediated candidates"
    )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-r", "--run", action="store_true", required=True, help="Run interaction calculations for the interface pairs")
    parser.add_argument("-i", "--input", type=Path, default=INTERFACE_BURIED_PAIRS, help="Interface pair JSONL or pickle")
    parser.add_argument("-o", "--output", type=Path, default=PROJECT_ROOT / "data" / "interactions.pickle", help="Output pickle path")
    args = parser.parse_args()
    if not args.input.is_file():
        parser.error(f"Input file not found: {args.input}")
    if args.input.suffix.lower() == ".json":
        pairs = pd.read_json(args.input, orient="records", lines=True)
    else:
        pairs = pd.read_pickle(args.input)
    print(f"Loaded {len(pairs)} structure pairs from {args.input}")
    results = []
    for index, (_, row) in enumerate(pairs.iterrows(), start=1):
        print(f"[{index}/{len(pairs)}] {row['idcode']} chains {row['chain_a']}/{row['chain_b']}")
        result = analyze_pair(row)
        if result is not None:
            results.append(result)
    output = args.output.expanduser().resolve()
    output.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(results).to_pickle(output)
    print(f"Saved interactions for {len(results)} structure pairs to {output}")


if __name__ == "__main__":
    main()
