"""Calulates interface residue pKa values and shifts with PypKa."""
# Adapted from https://github.com/concept-lab/AbAgInterface

import argparse
import traceback
from pathlib import Path

import pandas as pd
from pypka import Titration

from constants import INTERFACE_BURIED_PAIRS_JSON, PKAS_DIR, PROJECT_ROOT

TITRABLE_RESIDUES = ("GLU", "ASP", "HIS", "TYR", "CYS", "LYS")
PKAS_MOD = {
    "ASP": 3.94,
    "GLU": 4.25,
    "HIS": 6.54,
    "CYS": 8.55,
    "LYS": 10.40,
    "TYR": 9.84,
}

def titrate(interface_sites, interface_chains, pdbfname, cache_id):
    """Titrate interface sites using the pair's converted PDB structure."""
    PKAS_DIR.mkdir(parents=True, exist_ok=True)
    newpdbfname = PKAS_DIR / f"{cache_id}.pdb"
    pkasfname = PKAS_DIR / f"{cache_id}_pkas.txt"
    if pkasfname.is_file():
        cached = read_pkas(pkasfname)
        if cached:
            return cached
        # An earlier failed run may have left a traceback or an incompatible
        # output file at this path; remove it so the calculation can be retried.
        pkasfname.unlink()

    params = {
        "structure": newpdbfname,
        "ncpus": 32,
        "epsin": 15,
        "ionicstr": 0.1,
        "pbc_dimensions": 0,
        # `output` is the PypKa file containing the Chain/Site/Name/pK table.
        "output": str(pkasfname),
    }

    sites = {}
    for site in interface_sites:
        chain, resnumb, _ = site
        if chain not in sites:
            sites[chain] = []
        sites[chain].append(resnumb)

    new_pdb_content = ""
    with open(pdbfname) as f:
        for line in f:
            if not line.startswith("ATOM "):
                continue
            atom_chain = line[21]
            if atom_chain in interface_chains:
                new_pdb_content += line
    with open(newpdbfname, "w") as fnew:
        fnew.write(new_pdb_content)

    try:
        titration = Titration(params, sites=sites)
    except Exception:
        with open(pkasfname, "w") as ferr:
            traceback.print_exc(file=ferr)
        return {}

    # Read values from the returned API object instead of depending on the
    # optional text output file; PypKa exposes each calculated site's pK.
    pkas = {}
    for site in titration:
        value = site.pK
        if value is not None:
            pkas[(site.molecule.chain, str(site.getResNumber()), site.res_name)] = float(value)
    if pkas:
        with open(pkasfname, "w") as output:
            for (chain, number, name), value in pkas.items():
                output.write(f"{chain} {number} {name} {value:.4f}\n")
    return pkas


def read_pkas(fname):
    """Read PypKa's output table (Chain, Site, Name, pK)."""
    pkas = {}
    with open(fname) as f:
        for line in f:
            fields = line.split()
            if len(fields) != 4 or fields[0].lower() == "chain":
                continue
            chain, resnumb, resname, pka = fields
            try:
                pka = float(pka)
            except ValueError:
                continue
            pkas[(chain, resnumb, resname)] = pka
    return pkas


def calc_diff(pkas):
    diffs = {}
    for site, pka in pkas.items():
        if pka is not None:
            diffs[site] = pka - PKAS_MOD[site[2]]

    return diffs


def normalize_sites(residues):
    """Keep titratable interface residues with normalized chain and residue IDs."""
    sites = set()
    for chain, number, name in residues:
        name = str(name).strip().upper()
        if name in TITRABLE_RESIDUES:
            sites.add((str(chain).strip(), str(number).strip(), name))
    return sites


def run_workflow(data_path, output_path, structure_dir):
    """Calculate pKa values and shifts for both chains in each interface pair."""
    if data_path.suffix.lower() == ".json":
        pairs = pd.read_json(data_path, orient="records", lines=True)
    else:
        pairs = pd.read_pickle(data_path)

    results = []
    for index, (_, row) in enumerate(pairs.iterrows(), start=1):
        pdb_id = str(row["idcode"])
        chain_a, chain_b = str(row["chain_a"]).strip(), str(row["chain_b"]).strip()
        cif_path = Path(str(row["cif_path"]))
        if not cif_path.is_absolute():
            cif_path = PROJECT_ROOT / cif_path
        if not cif_path.is_file():
            cif_path = structure_dir / cif_path.name
        pdb_path = cif_path.parent / "pdb" / f"{cif_path.stem}.pdb"
        pair_id = f"{pdb_id}_{chain_a}_{chain_b}"
        print(f"[{index}/{len(pairs)}] {pair_id}: preparing interface titration")
        if not pdb_path.is_file():
            print(f"  SKIP: converted PDB not found: {pdb_path}")
            continue

        sites_a = normalize_sites(row["chain_a_interface_residues"])
        sites_b = normalize_sites(row["chain_b_interface_residues"])
        sites = sites_a | sites_b
        if not sites:
            print("  SKIP: no titratable interface residues")
            continue
        print(f"  Titratable residues: chain {chain_a} {len(sites_a)}, chain {chain_b} {len(sites_b)}")
        pkas = titrate(sites, {chain_a, chain_b}, pdb_path, pair_id)
        if not pkas:
            print("  SKIP: PypKa did not return titration values")
            continue

        shifts = calc_diff(pkas)
        results.append({
            "idcode": pdb_id,
            "chain_a": chain_a,
            "chain_b": chain_b,
            "chain_a_pkas": {"|".join(map(str, site)): value for site, value in pkas.items() if site != "pHs" and site[0] == chain_a},
            "chain_b_pkas": {"|".join(map(str, site)): value for site, value in pkas.items() if site != "pHs" and site[0] == chain_b},
            "chain_a_pka_shifts": {"|".join(map(str, site)): value for site, value in shifts.items() if site[0] == chain_a},
            "chain_b_pka_shifts": {"|".join(map(str, site)): value for site, value in shifts.items() if site[0] == chain_b},
        })
        print(f"  Calculated pKa shifts for {len(shifts)} residues")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(results).to_pickle(output_path)
    print(f"Saved pKa results for {len(results)} structures to {output_path}")

def main():
    parser = argparse.ArgumentParser(description="Calculate interface residue pKa values for generic chain pairs.")
    parser.add_argument("-i", "--input", type=Path, required=True, help="Directory containing source CIF structures")
    parser.add_argument("--data", type=Path, default=INTERFACE_BURIED_PAIRS_JSON, help="Interface results JSONL or pickle")
    parser.add_argument("-o", "--output", type=Path, default=PROJECT_ROOT / "data" / "interface_pkas.pickle", help="Output pickle path")
    cli = parser.parse_args()
    if not cli.input.is_dir():
        parser.error(f"Structure directory not found: {cli.input}")
    if not cli.data.is_file():
        parser.error(f"Interface data file not found: {cli.data}")
    run_workflow(cli.data, cli.output.resolve(), cli.input.expanduser().resolve())

if __name__ == "__main__":
    main()
