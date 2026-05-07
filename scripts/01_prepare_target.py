#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
from pathlib import Path
from typing import Dict, List

from pdbfixer import PDBFixer
from openmm.app import PDBFile


def parse_args():
    parser = argparse.ArgumentParser(
        description="Prepare target PDB files following the stage-0 workflow."
    )
    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Input PDB file path, e.g. 1BRS.pdb"
    )
    parser.add_argument(
        "-c", "--chains",
        default="A,D",
        help="Comma-separated chain IDs to keep, default: A,D"
    )
    parser.add_argument(
        "-o", "--outdir",
        default=".",
        help="Output directory, default: current directory"
    )
    parser.add_argument(
        "--header",
        default="HEADER    TARGET COMPLEX",
        help='Header line for target_complex.pdb'
    )
    parser.add_argument(
        "--skip-fixer",
        action="store_true",
        help="Skip the PDBFixer step"
    )
    return parser.parse_args()


def validate_input_pdb(pdb_path: Path) -> None:
    if not pdb_path.exists():
        raise FileNotFoundError(f"Input file not found: {pdb_path}")
    if not pdb_path.is_file():
        raise ValueError(f"Input path is not a file: {pdb_path}")


def extract_atom_lines_by_chain(pdb_path: Path, chain_ids: List[str]) -> Dict[str, List[str]]:
    chain_to_lines = {chain_id: [] for chain_id in chain_ids}

    with pdb_path.open("r", encoding="utf-8", errors="ignore") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue

            if len(line) < 22:
                continue

            chain_id = line[21].strip()
            if chain_id in chain_to_lines:
                chain_to_lines[chain_id].append(line)

    return chain_to_lines


def write_target_complex(output_path: Path, header: str, selected_lines: List[str]) -> None:
    with output_path.open("w", encoding="utf-8") as f:
        f.write(header.rstrip() + "\n")
        for line in selected_lines:
            f.write(line)
        f.write("END\n")


def write_target_clean(target_complex_path: Path, target_clean_path: Path) -> None:
    with target_complex_path.open("r", encoding="utf-8", errors="ignore") as fin, \
         target_clean_path.open("w", encoding="utf-8") as fout:
        for line in fin:
            if "HOH" in line:
                continue
            fout.write(line)


def write_chain_file(output_path: Path, lines: List[str]) -> None:
    with output_path.open("w", encoding="utf-8") as f:
        for line in lines:
            f.write(line)
        f.write("END\n")


def run_pdbfixer(input_pdb: Path, output_pdb: Path) -> None:
    fixer = PDBFixer(filename=str(input_pdb))
    fixer.findMissingResidues()
    fixer.findMissingAtoms()

    missing_atoms_summary = {
        str(res): [atom.name for atom in atoms]
        for res, atoms in fixer.missingAtoms.items()
    }

    print("=== PDBFixer Missing Atoms ===")
    if missing_atoms_summary:
        for residue, atoms in missing_atoms_summary.items():
            print(f"{residue}: {', '.join(atoms)}")
    else:
        print("No missing atoms detected.")

    fixer.addMissingAtoms()

    with output_pdb.open("w", encoding="utf-8") as f:
        PDBFile.writeFile(fixer.topology, fixer.positions, f)


def main():
    args = parse_args()

    input_pdb = Path(args.input).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    chain_ids = [c.strip() for c in args.chains.split(",") if c.strip()]
    if not chain_ids:
        raise ValueError("No valid chain IDs were provided.")

    validate_input_pdb(input_pdb)

    chain_to_lines = extract_atom_lines_by_chain(input_pdb, chain_ids)

    for chain_id in chain_ids:
        if len(chain_to_lines[chain_id]) == 0:
            raise ValueError(
                f"No ATOM records found for chain '{chain_id}' in {input_pdb.name}"
            )

    selected_lines = []
    for chain_id in chain_ids:
        selected_lines.extend(chain_to_lines[chain_id])

    target_complex = outdir / "target_complex.pdb"
    target_clean = outdir / "target_clean.pdb"
    target_fixed = outdir / "target_fixed.pdb"

    write_target_complex(target_complex, args.header, selected_lines)
    write_target_clean(target_complex, target_clean)

    for chain_id in chain_ids:
        chain_file = outdir / f"chain_{chain_id}.pdb"
        write_chain_file(chain_file, chain_to_lines[chain_id])

    if not args.skip_fixer:
        run_pdbfixer(target_clean, target_fixed)

    print("=== Target Preparation Summary ===")
    print(f"Input PDB        : {input_pdb}")
    print(f"Output directory : {outdir}")
    print(f"Chains kept      : {', '.join(chain_ids)}")
    print(f"target_complex   : {target_complex.name}")
    print(f"target_clean     : {target_clean.name}")
    for chain_id in chain_ids:
        print(f"chain_{chain_id}         : chain_{chain_id}.pdb")
    if args.skip_fixer:
        print("target_fixed     : skipped")
    else:
        print(f"target_fixed     : {target_fixed.name}")


if __name__ == "__main__":
    main()
