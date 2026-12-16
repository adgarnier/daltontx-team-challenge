"""Classify interface residue exposedness using SES probe radii from Reis et al."""
# Adapted from https://github.com/concept-lab/AbAgInterface

import argparse
import json
import re
import shutil
import subprocess
import tempfile
from pathlib import Path

import pandas as pd

from constants import EXPOSED_DIR, INTERFACE_BURIED_PAIRS, INTERFACE_EXPOSEDNESS, PROJECT_ROOT
from get_exposed import get_pair_systems
from utils import read_pdb_line


PROBE_RADII = (1.4, 9.0, 100.0)


def residue_key(chain, residue_number, residue_name):
    return str(chain).strip(), str(residue_number).strip(), str(residue_name).strip().upper()


def write_probe_config(template, xyzr_name, probe_radius, output_path):
    config = template.replace("__XYZRFILENAME__", xyzr_name)
    config, count = re.subn(
        r"(?m)^Probe_Radius\s*=\s*[^\s#]+",
        f"Probe_Radius = {probe_radius:g}",
        config,
    )
    if count != 1:
        raise ValueError("Expected exactly one Probe_Radius entry in template.prm")
    # Large SES probes need a larger self-intersection grid than the 1.4 Å
    # surface configuration. NanoShaper otherwise exits with "Too big probe".
    grid_coefficient = max(5.0, probe_radius / 10.0)
    config, count = re.subn(
        r"(?m)^Self_Intersections_Grid_Coefficient\s*=\s*[^\s#]+",
        f"Self_Intersections_Grid_Coefficient = {grid_coefficient:g}",
        config,
    )
    if count != 1:
        raise ValueError(
            "Expected exactly one Self_Intersections_Grid_Coefficient entry "
            "in template.prm"
        )
    output_path.write_text(config)


def exposed_residues_for_probe(nanoshaper, template, xyzr_lines, atom_residues, radius, work_dir):
    """Run NanoShaper on one isolated chain and return exposed residue keys."""
    run_dir = work_dir / f"probe_{radius:g}"
    run_dir.mkdir()
    xyzr_name = "chain.xyzr"
    (run_dir / xyzr_name).write_text("".join(xyzr_lines))
    config_path = run_dir / "conf.prm"
    write_probe_config(template, xyzr_name, radius, config_path)
    # print(f"  Probe {radius:g} Å")
    try:
        subprocess.run(
            [nanoshaper, "conf.prm"],
            cwd=run_dir,
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
        )
    except subprocess.CalledProcessError as exc:
        details = exc.stdout.strip() if exc.stdout else "NanoShaper returned no diagnostic output."
        raise RuntimeError(
            f"NanoShaper failed at probe radius {radius:g} Å in {run_dir} "
            f"(exit {exc.returncode}):\n{details}"
        ) from exc

    exposed_path = run_dir / "exposedIndices.txt"
    if not exposed_path.is_file():
        raise FileNotFoundError(
            f"NanoShaper did not create exposedIndices.txt for probe {radius:g} Å"
        )
    exposed_indices = {
        int(line.strip())
        for line in exposed_path.read_text().splitlines()
        if line.strip()
    }
    invalid_indices = [i for i in exposed_indices if i < 0 or i >= len(atom_residues)]
    if invalid_indices:
        raise ValueError(
            f"NanoShaper returned atom indices outside the {len(atom_residues)}-atom "
            f"XYZR list at probe {radius:g} Å: {invalid_indices[:5]}"
        )
    exposed_residues = {atom_residues[i] for i in exposed_indices}
    print(
        f"    Probe {radius:.1f} Å    exposed output: {len(exposed_indices)} atoms, "
        f"{len(exposed_residues)} residues"
    )
    return exposed_residues


def exposedness_classes(interface_residues, exposed_by_radius):
    """Assign interface residues to deep, intermediate, superficial, or unexposed."""
    exposed_1_4 = exposed_by_radius[1.4]
    exposed_9 = exposed_by_radius[9.0]
    exposed_100 = exposed_by_radius[100.0]

    classes = {
        "deep": interface_residues & (exposed_1_4 - exposed_9),
        "intermediate": interface_residues & (exposed_9 - exposed_100),
        "superficial": interface_residues & exposed_100,
        "not_exposed_at_1_4": interface_residues - exposed_1_4,
    }
    return classes


def analyze_pair(pair, nanoshaper, template, structure_dir=None):
    idcode = str(pair["idcode"])
    chain_a, chain_b = str(pair["chain_a"]).strip(), str(pair["chain_b"]).strip()
    if structure_dir is None:
        cif_path = Path(pair["cif_path"])
        if not cif_path.is_absolute():
            cif_path = PROJECT_ROOT / cif_path
    else:
        matches = [
            path
            for path in structure_dir.glob("*.cif")
            if path.stem.casefold() == idcode.casefold()
        ]
        if len(matches) != 1:
            raise FileNotFoundError(
                f"Expected one full-structure CIF for {idcode} in {structure_dir}; "
                f"found {len(matches)}"
            )
        cif_path = matches[0]

    prot_dir = Path(EXPOSED_DIR) / idcode
    prot_dir.mkdir(parents=True, exist_ok=True)
    complex_system, partner_a, partner_b, pdb2pqr_error, _ = get_pair_systems(
        idcode, chain_a, chain_b, cif_path
    )
    if pdb2pqr_error:
        raise RuntimeError(f"PDB2PQR failed for {idcode} {chain_a}/{chain_b}: {pdb2pqr_error}")

    partner_data = []
    for chain, system, column in (
        (chain_a, partner_a, "chain_a_interface_residues"),
        (chain_b, partner_b, "chain_b_interface_residues"),
    ):
        interface_residues = {
            residue_key(*residue) for residue in pair[column]
        }
        xyzr_lines = []
        atom_residues = []
        with open(complex_system.fpqr) as pqr:
            for line in pqr:
                if not line.startswith("ATOM "):
                    continue
                atom_chain, (resname, resnum), _, (x, y, z), radius = read_pdb_line(
                    line, pqr=True
                )
                if atom_chain != chain:
                    continue
                xyzr_lines.append(f"{x} {y} {z} {radius.strip()}\n")
                atom_residues.append(residue_key(atom_chain, resnum, resname))

        if not atom_residues:
            raise ValueError(f"No PQR atoms found for chain {chain} in {idcode}")
        if not interface_residues:
            raise ValueError(f"No interface residues supplied for chain {chain} in {idcode}")

        with tempfile.TemporaryDirectory(prefix=f"{idcode}_{chain}_exposedness_") as tmp:
            work_dir = Path(tmp)
            print(f"  Chain {chain}: input has {len(atom_residues)} atoms")
            exposed_by_radius = {
                radius: exposed_residues_for_probe(
                    nanoshaper,
                    template,
                    xyzr_lines,
                    atom_residues,
                    radius,
                    work_dir,
                )
                for radius in PROBE_RADII
            }

        classes = exposedness_classes(interface_residues, exposed_by_radius)
        total = len(interface_residues)
        record = {
            "idcode": idcode,
            "chain": chain,
            "partner_chain": chain_b if chain == chain_a else chain_a,
            "cif_path": str(cif_path.relative_to(PROJECT_ROOT))
            if cif_path.is_relative_to(PROJECT_ROOT)
            else str(cif_path),
            "interface_residue_count": total,
            "probe_radii_angstrom": list(PROBE_RADII),
        }
        for name, residues in classes.items():
            record[f"{name}_residues"] = [list(residue) for residue in sorted(residues)]
            record[f"{name}_count"] = len(residues)
            record[f"{name}_fraction"] = len(residues) / total if total else 0.0
        for radius, residues in exposed_by_radius.items():
            relevant = interface_residues & residues
            label = str(radius).replace(".", "_")
            record[f"exposed_at_{label}_residues"] = [
                list(residue) for residue in sorted(relevant)
            ]
            record[f"exposed_at_{label}_count"] = len(relevant)
        partner_data.append(record)
    return partner_data


def main():
    parser = argparse.ArgumentParser(
        description="Classify interface residue exposedness with 1.4, 9, and 100 Å SES probes."
    )
    parser.add_argument("-i", "--input", required=True, type=Path, help="Directory containing full-structure CIF files")
    parser.add_argument("--interfaces", type=Path, default=INTERFACE_BURIED_PAIRS, help="Interface-results pickle")
    parser.add_argument("-o", "--output", type=Path, default=INTERFACE_EXPOSEDNESS, help="Output pickle or JSONL path")
    parser.add_argument("--template", type=Path, default=PROJECT_ROOT / "scripts" / "template.prm")
    parser.add_argument(
        "--use-row-cif",
        action="store_true",
        help="Use each row's cif_path instead of a full-structure CIF",
    )
    args = parser.parse_args()

    structure_dir = args.input.expanduser().resolve()
    if not structure_dir.is_dir():
        parser.error(f"Structure directory not found: {structure_dir}")
    input_path = args.interfaces.expanduser().resolve()
    output_path = args.output.expanduser()
    if not output_path.is_absolute():
        output_path = PROJECT_ROOT / output_path
    template_path = args.template.expanduser()
    if not template_path.is_absolute():
        template_path = PROJECT_ROOT / template_path
    if args.use_row_cif:
        structure_dir = None

    pairs = pd.read_pickle(input_path)
    required = {
        "idcode", "chain_a", "chain_b", "cif_path",
        "chain_a_interface_residues", "chain_b_interface_residues",
    }
    missing = required - set(pairs.columns)
    if missing:
        raise ValueError(f"Input is missing required columns: {sorted(missing)}")

    nanoshaper = shutil.which("NanoShaper") or shutil.which("nanoshaper")
    if not nanoshaper:
        raise RuntimeError("NanoShaper executable not found on PATH")
    template = template_path.read_text()
    records = []
    for _, pair in pairs.iterrows():
        print(f"Classifying {pair['idcode']} chains {pair['chain_a']}/{pair['chain_b']}")
        records.extend(analyze_pair(pair, nanoshaper, template, structure_dir))

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output = pd.DataFrame(records)
    if output_path.suffix.lower() == ".json":
        with output_path.open("w") as stream:
            for record in records:
                json.dump(record, stream, separators=(",", ":"))
                stream.write("\n")
    else:
        output.to_pickle(output_path)
    structure_count = output["idcode"].nunique() if not output.empty else 0
    print(f"Wrote exposedness for {structure_count} structures to {output_path}")


if __name__ == "__main__":
    main()
