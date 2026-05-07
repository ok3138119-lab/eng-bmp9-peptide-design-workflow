#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
根据 5HZW 中清理后的 ENG-BMP9 结构定义 ENG 真实生物活性热点。

核心思想：
1. 不再使用 MD 接触频率作为主热点来源；
2. 直接从真实 ENG-BMP9 复合物界面提取 ENG 接触残基；
3. 再手动并入文献/图示/功能相关位点；
4. 输出给后续 Proteina-Complexa 作为 hotspot residues。
"""

import argparse
import json
from pathlib import Path
import numpy as np
from Bio.PDB import PDBParser, is_aa


def heavy_atoms(residue):
    """返回非氢原子。"""
    return [a for a in residue if getattr(a, "element", "") != "H"]


def residue_label(chain_id, residue):
    return f"{chain_id}{residue.id[1]}"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", required=True, help="cleaned ENG-BMP9 pdb")
    parser.add_argument("--eng-chain", default="A")
    parser.add_argument("--bmp9-chain", default="B")
    parser.add_argument("--cutoff", type=float, default=4.5)
    parser.add_argument(
        "--manual",
        nargs="*",
        type=int,
        default=[268, 270, 271, 278, 282],
        help="manually added functional residues on ENG numbering"
    )
    parser.add_argument("-o", "--outdir", default="outputs/eng_bioactive_hotspots")
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    structure = PDBParser(QUIET=True).get_structure("eng_bmp9", args.input)[0]

    if args.eng_chain not in structure:
        raise ValueError(f"ENG chain {args.eng_chain} not found in {args.input}")
    if args.bmp9_chain not in structure:
        raise ValueError(f"BMP9 chain {args.bmp9_chain} not found in {args.input}")

    eng = structure[args.eng_chain]
    bmp9 = structure[args.bmp9_chain]

    eng_residues = [r for r in eng if is_aa(r, standard=True)]
    bmp9_residues = [r for r in bmp9 if is_aa(r, standard=True)]

    eng_ids = {r.id[1] for r in eng_residues}

    contact_residues = set()
    contact_pairs = []

    for r_eng in eng_residues:
        eng_atoms = heavy_atoms(r_eng)
        for r_bmp in bmp9_residues:
            bmp_atoms = heavy_atoms(r_bmp)

            min_dist = 999.0
            for a in eng_atoms:
                for b in bmp_atoms:
                    d = np.linalg.norm(a.coord - b.coord)
                    if d < min_dist:
                        min_dist = d

            if min_dist <= args.cutoff:
                contact_residues.add(r_eng.id[1])
                contact_pairs.append({
                    "eng_residue": f"{args.eng_chain}{r_eng.id[1]}",
                    "eng_resname": r_eng.resname,
                    "bmp9_residue": f"{args.bmp9_chain}{r_bmp.id[1]}",
                    "bmp9_resname": r_bmp.resname,
                    "min_distance": round(float(min_dist), 3)
                })

    manual_residues = set(args.manual)
    missing_manual = sorted([x for x in manual_residues if x not in eng_ids])

    final_residues = sorted(contact_residues.union(manual_residues))

    hotspot_txt = outdir / "eng_bioactive_hotspots.txt"
    config_json = outdir / "eng_bioactive_hotspot_config.json"
    contact_json = outdir / "eng_bmp9_native_contact_pairs.json"

    with hotspot_txt.open("w", encoding="utf-8") as f:
        for resid in final_residues:
            f.write(f"{args.eng_chain}{resid}\n")

    with config_json.open("w", encoding="utf-8") as f:
        json.dump(
            {
                "strategy": "bioactive_site_guided_not_md_contact_frequency",
                "input_pdb": args.input,
                "eng_chain": args.eng_chain,
                "bmp9_chain": args.bmp9_chain,
                "cutoff_angstrom": args.cutoff,
                "native_contact_residues": sorted(contact_residues),
                "manual_functional_residues": sorted(manual_residues),
                "missing_manual_residues": missing_manual,
                "final_hotspot_residues": final_residues
            },
            f,
            indent=2,
            ensure_ascii=False
        )

    with contact_json.open("w", encoding="utf-8") as f:
        json.dump(contact_pairs, f, indent=2, ensure_ascii=False)

    print("===== ENG-BMP9 Bioactive Hotspot Summary =====")
    print(f"Input PDB                  : {args.input}")
    print(f"ENG chain                  : {args.eng_chain}")
    print(f"BMP9 chain                 : {args.bmp9_chain}")
    print(f"Distance cutoff            : {args.cutoff} Å")
    print(f"Native contact residues    : {sorted(contact_residues)}")
    print(f"Manual functional residues : {sorted(manual_residues)}")
    print(f"Missing manual residues    : {missing_manual}")
    print(f"Final hotspot residues     : {final_residues}")
    print("")
    print(f"[OK] Saved hotspot txt     : {hotspot_txt}")
    print(f"[OK] Saved config json     : {config_json}")
    print(f"[OK] Saved contact pairs   : {contact_json}")


if __name__ == "__main__":
    main()
