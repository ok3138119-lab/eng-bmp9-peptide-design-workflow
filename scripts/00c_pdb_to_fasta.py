#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
从 PDB 文件中提取指定链的氨基酸序列，并保存为 FASTA。
这里主要用于：
1. 生成 ENG orphan region 的 fasta；
2. 生成 BMP9 的 fasta，方便后续检查。
"""

import argparse
from pathlib import Path
from Bio.PDB import PDBParser, is_aa
from Bio.SeqUtils import seq1


def chain_to_sequence(chain):
    residues = [r for r in chain if is_aa(r, standard=True)]
    seq = ""
    ids = []

    for r in residues:
        try:
            aa = seq1(r.resname)
        except Exception:
            aa = "X"
        seq += aa
        ids.append(r.id[1])

    return seq, ids


def write_fasta(path, name, seq, line_width=80):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)

    with path.open("w", encoding="utf-8") as f:
        f.write(f">{name}\n")
        for i in range(0, len(seq), line_width):
            f.write(seq[i:i + line_width] + "\n")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", required=True, help="input pdb")
    parser.add_argument("--chain", required=True, help="chain ID")
    parser.add_argument("-o", "--output", required=True, help="output fasta")
    parser.add_argument("--name", default="", help="fasta record name")
    args = parser.parse_args()

    structure = PDBParser(QUIET=True).get_structure("x", args.input)[0]

    if args.chain not in structure:
        raise ValueError(f"Chain {args.chain} not found in {args.input}")

    chain = structure[args.chain]
    seq, ids = chain_to_sequence(chain)

    if not seq:
        raise RuntimeError(f"No amino-acid sequence extracted from chain {args.chain}")

    name = args.name or f"{Path(args.input).stem}_chain_{args.chain}"
    write_fasta(args.output, name, seq)

    print("===== PDB to FASTA Summary =====")
    print(f"Input PDB : {args.input}")
    print(f"Chain     : {args.chain}")
    print(f"Residues  : {len(ids)}")
    print(f"Range     : {ids[0]}-{ids[-1]}")
    print(f"Seq length: {len(seq)}")
    print(f"Output    : {args.output}")
    print("")
    print(seq)


if __name__ == "__main__":
    main()
