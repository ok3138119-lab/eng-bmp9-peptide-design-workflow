#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path
from collections import defaultdict

inp = Path("targets/eng/5HZW.pdb")
out = Path("targets/eng/eng_bmp9_renumbered.pdb")
out.parent.mkdir(parents=True, exist_ok=True)

if not inp.exists():
    raise FileNotFoundError(f"Cannot find {inp}. Please run scripts/00_fetch_5hzw.py first.")

kept = []
res_seen = defaultdict(set)

with inp.open("r", encoding="utf-8", errors="ignore") as f:
    for line in f:
        if not line.startswith("ATOM"):
            continue

        chain = line[21]
        resname = line[17:20].strip()

        try:
            resseq = int(line[22:26])
        except ValueError:
            continue

        # Chain A contains MBP + ENG.
        # In 5HZW header:
        # A 56-422 = MBP
        # A 426-737 = human ENG, and ENG numbering = PDB numbering - 400
        if chain == "A" and 426 <= resseq <= 737:
            new_resseq = resseq - 400
            newline = line[:22] + f"{new_resseq:4d}" + line[26:]
            kept.append(newline)
            res_seen["A"].add(new_resseq)

        # Chain B is BMP9. Keep original numbering.
        elif chain == "B":
            kept.append(line)
            res_seen["B"].add(resseq)

with out.open("w", encoding="utf-8") as w:
    w.write("HEADER    ENG-BMP9 COMPLEX FROM 5HZW; MBP REMOVED; ENG RENUMBERED\n")
    w.write("REMARK    Chain A: human ENG orphan region, renumbered as PDB_residue - 400\n")
    w.write("REMARK    Chain B: BMP9, original numbering retained\n")
    for line in kept:
        w.write(line)
    w.write("TER\nEND\n")

print(f"[OK] Saved: {out}")
for ch in sorted(res_seen):
    ids = sorted(res_seen[ch])
    print(f"chain={ch}  n_res={len(ids)}  range={ids[0]}-{ids[-1]}")

if "A" not in res_seen or "B" not in res_seen:
    raise RuntimeError("Extraction failed: chain A or B missing.")

if min(res_seen["A"]) < 20 or max(res_seen["A"]) > 400:
    raise RuntimeError("Unexpected ENG renumbering range. Please check extraction.")

print("[OK] Extraction finished.")
print("[NOTE] ENG hotspots can now be written as A268, A270, A271, A278, A282.")
