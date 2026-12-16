"""Calculates interface charge results with PypKa."""
# Adapted from https://github.com/concept-lab/AbAgInterface

import numpy as np
import pandas as pd
import os
import argparse
import traceback
from pathlib import Path

from pypka import Titration

from constants import INTERFACE_BURIED_PAIRS_JSON, PROJECT_ROOT, PKAS_DIR


TITRABLE_RESIDUES = ("GLU", "ASP", "HIS", "TYR", "CYS", "LYS")


def get_interface_charge(tit_res, chains, args, tits, missing_sites=None):
    charge = {chain: np.zeros(len(tits["pHs"])) for chain in chains}
    for res in tit_res:
        chain, resnumb, resname = res

        if resname in TITRABLE_RESIDUES:
            res = (chain, str(resnumb), resname)
            if res in tits:
                charge[chain] += tits[res]
            elif resname != "CYS":
                site = (chain, str(resnumb), resname)
                print(
                    "WARNING: PypKa returned no titration for "
                    f"{chain} {resnumb} {resname}; excluding it from this charge estimate."
                )
                if missing_sites is not None:
                    missing_sites.append(site)

    for arg in args:
        arg_chain, _ = arg
        charge[arg_chain] += 1

    ph_i = tits["pHs"].index(7.2)
    physiological_charge = 0
    total_charge = np.zeros(len(tits["pHs"]))
    for chain in chains:
        physiological_charge += charge[chain][ph_i]
        # Preserve the charge at every pH here; the scalar above is only the pH 7.2 value.
        total_charge += charge[chain]
    physiological_charge = round(physiological_charge, 1)

    return total_charge, physiological_charge


def titrate(idcode, interface_sites, interface_chains, label, pdbfname, cache_id):
    """Titrate interface residues using the pair workflow's converted structure."""
    PKAS_DIR.mkdir(parents=True, exist_ok=True)
    newpdbfname = str(PKAS_DIR / f"{cache_id}.pdb")
    pkasfname = str(PKAS_DIR / f"{cache_id}_tits_{label}.txt")

    if os.path.isfile(pkasfname):
        titration = read_tit(pkasfname)
        if not titration:
            print(f"SKIPPING invalid or failed PypKa output: {pkasfname}")
        return titration

    params = {
        "structure": newpdbfname,
        "ncpus": 8,
        "epsin": 15,
        "ionicstr": 0.1,
        "pbc_dimensions": 0,
        "pH": "6.0,8.0",
        "pHstep": 0.2,
        "titration_output": pkasfname,
    }

    sites = {}
    for site in interface_sites:
        chain, resnumb, _ = site
        if chain not in sites:
            sites[chain] = []
        sites[chain].append(str(resnumb).strip())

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
        Titration(params, sites=sites)
    except Exception:
        with open(pkasfname, "w") as ferr:
            traceback.print_exc(file=ferr)
        return False

    return read_tit(pkasfname)


def read_tit(fname):
    tits = {}
    tmp_tits = []
    with open(fname) as f:
        content = f.readlines()

        # Failed PypKa runs save a traceback instead of a titration table.
        if not content or not content[0].split() or content[0].split()[0] != "#pH":
            return False

        try:
            for i in content[0].split():
                tmp_tits.append([])

            for line in content[1:]:
                for i, col in enumerate(line.split()):
                    tmp_tits[i].append(float(col))
        except (ValueError, IndexError):
            return False

        tits["pHs"] = tmp_tits[0]
        for i, res in enumerate(content[0].split()[1:]):
            resnumb, chain, resname = res.split("_")

            res_charge = np.array(tmp_tits[i + 1])
            if resname in ("ASP", "GLU", "TYR", "CYS"):
                res_charge -= 1
            tits[(chain, resnumb, resname)] = res_charge

    return tits


def normalize_interface_residues(residues):
    """Convert generic pickle residue tuples to the form used by PypKa."""
    normalized = set()
    for chain, resnumb, resname in residues:
        resname = str(resname).strip().upper()
        if resname in TITRABLE_RESIDUES:
            normalized.add((str(chain).strip(), str(resnumb).strip(), resname))
        elif resname == "ARG":
            normalized.add((str(chain).strip(), str(resnumb).strip(), resname))
    return normalized


def run_pair_workflow(data_path, output_path, structure_dir):
    """Titrate both interface partners in isolation and in the bound complex."""
    data_path = Path(data_path)
    # JSON Lines is portable between the Mac NumPy 2 environment and older Docker images.
    if data_path.suffix.lower() == ".json":
        pairs = pd.read_json(data_path, orient="records", lines=True)
    else:
        try:
            pairs = pd.read_pickle(data_path)
        except ModuleNotFoundError as exc:
            if "numpy._core" in str(exc):
                raise RuntimeError(
                    f"{data_path} is a NumPy 2 pickle and cannot be read in this "
                    "Docker environment. Pass the JSON file instead, for example "
                    "--data ../data/interface_buried_pairs.json."
                ) from exc
            raise
    required = {
        "idcode", "chain_a", "chain_b", "cif_path",
        "chain_a_interface_residues", "chain_b_interface_residues",
    }
    missing = required.difference(pairs.columns)
    if missing:
        raise ValueError(f"Input pickle is missing columns: {sorted(missing)}")

    results = []
    for _, row in pairs.iterrows():
        idcode = str(row["idcode"])
        chain_a, chain_b = str(row["chain_a"]).strip(), str(row["chain_b"]).strip()
        pair_id = f"{idcode}_{chain_a}_{chain_b}"
        cif_path = Path(str(row["cif_path"]))
        if not cif_path.is_file():
            # Pair indexes can carry host-specific absolute paths; resolve the
            # indexed filename in the caller-supplied mounted CIF directory.
            cif_path = Path(structure_dir).expanduser().resolve() / cif_path.name
        pdb_path = cif_path.parent / "pdb" / f"{cif_path.stem}.pdb"
        if not pdb_path.is_file():
            print(f"SKIPPING {pair_id}: converted PDB not found at {pdb_path}")
            continue

        residues_a = normalize_interface_residues(row["chain_a_interface_residues"])
        residues_b = normalize_interface_residues(row["chain_b_interface_residues"])
        chains_a = {chain_a}
        chains_b = {chain_b}
        args_a = {(chain, resnumb) for chain, resnumb, resname in residues_a if resname == "ARG"}
        args_b = {(chain, resnumb) for chain, resnumb, resname in residues_b if resname == "ARG"}
        titrable_a = {res for res in residues_a if res[2] in TITRABLE_RESIDUES}
        titrable_b = {res for res in residues_b if res[2] in TITRABLE_RESIDUES}
        if not titrable_a and not args_a and not titrable_b and not args_b:
            print(f"SKIPPING {pair_id}: no titratable interface residues")
            continue

        print(pair_id, f'  titratable A: {len(titrable_a)} res', f'  titratable A: {len(titrable_b)} res')
        bound = titrate(
            pair_id,
            titrable_a | titrable_b,
            chains_a | chains_b,
            "bound",
            pdb_path,
            pair_id,
        )
        if not bound:
            print(f"SKIPPING {pair_id}: PypKa run failed")
            continue

        # A partner with only ARGs has a fixed +1 contribution and needs no PypKa run.
        unbound_a = (
            titrate(pair_id, titrable_a, chains_a, "a_unbound", pdb_path, pair_id)
            if titrable_a else {"pHs": bound["pHs"]}
        )
        unbound_b = (
            titrate(pair_id, titrable_b, chains_b, "b_unbound", pdb_path, pair_id)
            if titrable_b else {"pHs": bound["pHs"]}
        )
        if not unbound_a or not unbound_b:
            print(f"SKIPPING {pair_id}: PypKa run failed")
            continue

        missing_sites = {}

        def calculate_charge(label, residues, chains, args, titration):
            missing = []
            result = get_interface_charge(
                residues, chains, args, titration, missing_sites=missing
            )
            missing_sites[label] = [list(site) for site in missing]
            return result

        _, charge_a_unbound = calculate_charge(
            "chain_a_unbound", titrable_a, chains_a, args_a, unbound_a
        )
        _, charge_b_unbound = calculate_charge(
            "chain_b_unbound", titrable_b, chains_b, args_b, unbound_b
        )
        charge_a_curve, charge_a_bound = calculate_charge(
            "chain_a_bound", titrable_a, chains_a, args_a, bound
        )
        charge_b_curve, charge_b_bound = calculate_charge(
            "chain_b_bound", titrable_b, chains_b, args_b, bound
        )
        print("chain A (unbound/bound)", charge_a_unbound, charge_a_bound)
        print("chain B (unbound/bound)", charge_b_unbound, charge_b_bound)
        results.append({
            "idcode": idcode,
            "chain_a": chain_a,
            "chain_b": chain_b,
            "chain_a_charge_unbound_ph7.2": charge_a_unbound,
            "chain_a_charge_bound_ph7.2": charge_a_bound,
            "chain_b_charge_unbound_ph7.2": charge_b_unbound,
            "chain_b_charge_bound_ph7.2": charge_b_bound,
            "pHs": bound["pHs"],
            "chain_a_charge_curve_bound": charge_a_curve,
            "chain_b_charge_curve_bound": charge_b_curve,
            "pypka_missing_sites": missing_sites,
        })

    output_path = Path(output_path)
    if not output_path.is_absolute():
        output_path = PROJECT_ROOT / output_path
    output_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(results).to_pickle(output_path)
    print(f"Saved {len(results)} pair charge results to {output_path}")


def main():
    parser = argparse.ArgumentParser(
        description="Estimate charges for antibody-antigen or generic interfaces."
    )
    parser.add_argument("-i", "--input", type=Path, required=True, help="Directory containing source CIF structures")
    parser.add_argument("--data", type=Path, default=INTERFACE_BURIED_PAIRS_JSON, help=f"Interface results JSON or pickle (default: {INTERFACE_BURIED_PAIRS_JSON})")
    parser.add_argument("-o", "--output", default="data/interface_pair_charges.pickle", help="Output pickle for generic pair results")
    cli_args = parser.parse_args()

    if not cli_args.input.is_dir():
        parser.error(f"Structure directory not found: {cli_args.input}")
    if not cli_args.data.is_file():
        parser.error(f"Interface data file not found: {cli_args.data}")
    run_pair_workflow(cli_args.data, cli_args.output, cli_args.input)


if __name__ == "__main__":
    main()
