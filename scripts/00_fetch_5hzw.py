#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path
import requests
from Bio.PDB import PDBParser, is_aa

PDB_ID = "5HZW"
OUT = Path("targets/eng") / f"{PDB_ID}.pdb"
OUT.parent.mkdir(parents=True, exist_ok=True)

print(f"[INFO] Output path: {OUT}")

if not OUT.exists():
    url = f"https://files.rcsb.org/download/{PDB_ID}.pdb"
    print(f"[INFO] Downloading from: {url}")
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    OUT.write_bytes(r.content)
    print(f"[OK] Downloaded: {OUT}")
else:
    print(f"[OK] Already exists: {OUT}")

parser = PDBParser(QUIET=True)
structure = parser.get_structure(PDB_ID, str(OUT))[0]

print("\n=== Chain summary ===")
for chain in structure:
    residues = [r for r in chain if is_aa(r, standard=True)]
    if not residues:
        continue
    ids = [r.id[1] for r in residues]
    names = sorted(set(r.resname for r in residues))
    print(
        f"chain={chain.id}  n_res={len(residues)}  "
        f"range={min(ids)}-{max(ids)}  "
        f"first_res={residues[0].resname}{residues[0].id[1]}  "
        f"last_res={residues[-1].resname}{residues[-1].id[1]}"
    )

print("\n=== Header check ===")
with open(OUT, "r", encoding="utf-8", errors="ignore") as f:
    for i, line in enumerate(f):
        if i >= 20:
            break
        if line.startswith(("HEADER", "TITLE", "COMPND")):
            print(line.rstrip())
