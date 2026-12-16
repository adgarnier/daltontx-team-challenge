"""Download mmCIF files for PDB IDs listed in full_structures/pdb_list.txt."""

import argparse
from pathlib import Path
from urllib.error import HTTPError, URLError
from urllib.request import urlopen


RCSB_CIF_URL = "https://files.rcsb.org/download/{pdb_id}.cif"


def read_pdb_ids(list_path: Path) -> list[str]:
    """Read IDs, ignoring blank lines and comments; remove duplicates."""
    ids = []
    seen = set()
    for line_number, line in enumerate(list_path.read_text().splitlines(), start=1):
        pdb_id = line.split("#", 1)[0].strip().lower()
        if not pdb_id:
            continue
        if len(pdb_id) != 4 or not pdb_id.isalnum():
            raise ValueError(f"Invalid PDB ID on line {line_number}: {pdb_id!r}")
        if pdb_id not in seen:
            ids.append(pdb_id)
            seen.add(pdb_id)
    return ids


def download_cif(pdb_id: str, output_dir: Path, overwrite: bool = False) -> bool:
    destination = output_dir / f"{pdb_id}.cif"
    if destination.exists() and not overwrite:
        print(f"SKIP {pdb_id}: already exists")
        return True
    try:
        with urlopen(RCSB_CIF_URL.format(pdb_id=pdb_id), timeout=30) as response:
            content = response.read()
        if not content.strip():
            raise ValueError("empty response")
        destination.write_bytes(content)
        print(f"Downloaded {pdb_id} -> {destination}")
        return True
    except (HTTPError, URLError, TimeoutError, ValueError, OSError) as error:
        print(f"ERROR {pdb_id}: {error}")
        return False


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-i", "--input", required=True, type=Path, help="Text file containing one PDB ID per line")
    parser.add_argument("-o", "--output", type=Path, help="Directory for downloaded .cif files (defaults to the input file's folder)")
    parser.add_argument("--overwrite", action="store_true", help="Replace existing CIF files")
    args = parser.parse_args()

    if not args.input.is_file():
        parser.error(f"PDB ID list not found: {args.input}")
    pdb_ids = read_pdb_ids(args.input)
    output_dir = args.output if args.output is not None else args.input.parent
    output_dir.mkdir(parents=True, exist_ok=True)
    failures = [pdb_id for pdb_id in pdb_ids if not download_cif(pdb_id, output_dir, args.overwrite)]
    print(f"Finished: {len(pdb_ids) - len(failures)}/{len(pdb_ids)} succeeded")
    return 1 if failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
