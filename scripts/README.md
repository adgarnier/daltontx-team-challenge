# Scripts

## Scripts detailed:
`cif_to_pdb.py` `constants.py` `download_cifs.py` `filter_cif_interface.py` `get_charge.py` `get_cif_pairs.py` `get_exposed.py` 
`get_exposedness.py` `get_interactions.py` `get_pkas.py` `keep_cif_chains_ab.py` `read_pickle.py` `template.prm` `utils.py`

### Structure preparation

- `download_cifs.py` — downloads mmCIF (.cif) structure files from a PDB ID list.
- `keep_cif_chains_ab.py` — retains chains A and B of .cif files, temporary solution for multimers.
- `cif_to_pdb.py` — converts .cif to .pdb as .pdb is used by NanoShaper and PypKa.
- `get_cif_pairs.py` — indexes .cif files containing exactly two protein chains, could be generalize to multiple pairs.

### Interface analysis (NanoShaper needed)

- `get_exposed.py` — calculates inter-chain contacts (5Å) and NanoShaper burial then writes interface pair results.
- `filter_cif_interface.py` — writes new .cif files containing only indexed interface residues.
- `get_exposedness.py` — classifies interface residues by exposure at multiple NanoShaper probe radii (1.4Å, 9.0Å, and 100Å).
- `get_interactions.py` — records distance-based direct contacts, hydrogen-bond candidates, and water-mediated candidates (i.e. atom pairs under 5 Å for direct contacts, N/O/S pairs under 3.5 Å for hydrogen-bond candidates, and exposed N/O/S pairs 6–8 Å apart for water-mediated candidates).
                        
### Charge and pKa analysis (Docker needed)

- `get_charge.py` — calculates interface charge results with PypKa.
- `get_pkas.py` — calculates interface residue pKa values and shifts with PypKa.

### Utilities and shared code

- `read_pickle.py` — exports a pickle file to CSV.
- `constants.py` — shared project paths and default input/output locations.
- `utils.py` — shared parsing and structure-processing helpers.

### Other
- `template.prm` - parameters used by NanoShaper.

### Notes
- Use `--help` on a script to see its available options.
- [NanoShaper](https://gitlab.iit.it/SDecherchi/nanoshaper) must be installed and available on your local `PATH` before running interface analyses.
- Some scripts in this folder are adapted from [AbAgInterface](https://github.com/concept-lab/AbAgInterface). See the individual scripts for details.

