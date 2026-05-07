#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
07_decode_sequences.py
======================
将 Proteina-Complexa 输出的 aatype 数字编码解码为氨基酸序列，
并计算每条候选多肽的基本物化性质（长度、净电荷、疏水比例）。

输入：Proteina-Complexa 生成的 CSV 文件（含 aatype 列）
输出：decoded_sequences.csv（含序列字符串和性质统计）

Proteina-Complexa aatype 编码对照：
    0=ALA, 1=ARG, 2=ASN, 3=ASP, 4=CYS, 5=GLN, 6=GLU, 7=GLY,
    8=HIS, 9=ILE, 10=LEU, 11=LYS, 12=MET, 13=PHE, 14=PRO,
    15=SER, 16=THR, 17=TRP, 18=TYR, 19=VAL
"""

import argparse
import csv
import json
from pathlib import Path


# ──────────────────────────────────────────────
# 氨基酸编码表与性质表
# ──────────────────────────────────────────────

# Proteina-Complexa 的标准 aatype 编码（20种标准氨基酸）
AATYPE_TO_AA = {
    0: "A",  # ALA
    1: "R",  # ARG
    2: "N",  # ASN
    3: "D",  # ASP
    4: "C",  # CYS
    5: "Q",  # GLN
    6: "E",  # GLU
    7: "G",  # GLY
    8: "H",  # HIS
    9: "I",  # ILE
    10: "L", # LEU
    11: "K", # LYS
    12: "M", # MET
    13: "F", # PHE
    14: "P", # PRO
    15: "S", # SER
    16: "T", # THR
    17: "W", # TRP
    18: "Y", # TYR
    19: "V", # VAL
}

# 在 pH 7.4 下的净电荷贡献（简化模型，用于快速筛选）
# 正电荷：ARG(+1), LYS(+1), HIS(+0.1)
# 负电荷：ASP(-1), GLU(-1)
CHARGE_AT_PH7 = {
    "R": +1.0, "K": +1.0, "H": +0.1,
    "D": -1.0, "E": -1.0,
}

# 疏水性氨基酸（用于计算疏水比例，判断多肽是否适合水溶液环境）
HYDROPHOBIC = set("AILMFWYVP")


def parse_args():
    parser = argparse.ArgumentParser(
        description="Decode Proteina-Complexa aatype sequences to amino acid strings."
    )
    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Input CSV file from Proteina-Complexa (must contain an 'aatype' column)"
    )
    parser.add_argument(
        "-o", "--output",
        required=True,
        help="Output CSV file path, e.g. outputs/decoded_sequences.csv"
    )
    parser.add_argument(
        "--aatype-col",
        default="aatype",
        help="Column name containing aatype data, default: aatype"
    )
    parser.add_argument(
        "--score-col",
        default="score",
        help="Column name for design score (optional), default: score"
    )
    parser.add_argument(
        "--min-length",
        type=int,
        default=8,
        help="Minimum peptide length to keep, default: 8"
    )
    parser.add_argument(
        "--max-length",
        type=int,
        default=80,
        help="Maximum peptide length to keep, default: 80"
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=0,
        help="Keep only top N sequences by score; 0 means keep all, default: 0"
    )
    return parser.parse_args()


def decode_aatype(aatype_str: str) -> str:
    """
    将 aatype 字符串解码为氨基酸序列。

    Proteina-Complexa 可能输出以下几种格式：
      - 逗号分隔的整数列表：  "0,1,19,6,11"
      - 空格分隔的整数：      "0 1 19 6 11"
      - JSON 数组格式：       "[0, 1, 19, 6, 11]"
      - 纯数字字符串（单个）： "19"

    本函数会依次尝试这些格式，直到解码成功。
    """
    aatype_str = aatype_str.strip()

    # 尝试 JSON 数组格式
    if aatype_str.startswith("["):
        try:
            indices = json.loads(aatype_str)
        except json.JSONDecodeError:
            # 容错：去掉括号再解析
            aatype_str = aatype_str.strip("[]")
            indices = [int(x) for x in aatype_str.split(",") if x.strip()]
    elif "," in aatype_str:
        indices = [int(x.strip()) for x in aatype_str.split(",") if x.strip()]
    elif " " in aatype_str:
        indices = [int(x) for x in aatype_str.split() if x]
    else:
        # 单个数字或连续数字字符串（极少见）
        indices = [int(aatype_str)]

    # 将每个数字映射到氨基酸字母
    seq = ""
    for idx in indices:
        aa = AATYPE_TO_AA.get(idx)
        if aa is None:
            raise ValueError(
                f"Unknown aatype index: {idx}. "
                f"Valid range is 0–19 for standard amino acids."
            )
        seq += aa

    return seq


def calc_charge(seq: str) -> float:
    """计算序列在 pH 7.4 下的净电荷（简化模型）。"""
    return sum(CHARGE_AT_PH7.get(aa, 0.0) for aa in seq)


def calc_hydrophobic_fraction(seq: str) -> float:
    """计算序列中疏水性氨基酸的比例。"""
    if not seq:
        return 0.0
    return sum(1 for aa in seq if aa in HYDROPHOBIC) / len(seq)


def main():
    args = parse_args()

    input_path = Path(args.input).resolve()
    output_path = Path(args.output).resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)

    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    print(f"Reading: {input_path}")

    # 读取输入 CSV
    with input_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        fieldnames = reader.fieldnames or []

    if args.aatype_col not in fieldnames:
        raise ValueError(
            f"Column '{args.aatype_col}' not found in CSV. "
            f"Available columns: {fieldnames}"
        )

    print(f"Total rows in input: {len(rows)}")

    # 解码序列
    results = []
    skipped = 0

    for i, row in enumerate(rows):
        raw = row.get(args.aatype_col, "").strip()
        if not raw:
            skipped += 1
            continue

        try:
            seq = decode_aatype(raw)
        except Exception as e:
            print(f"  [WARN] Row {i}: decode failed — {e}")
            skipped += 1
            continue

        length = len(seq)

        # 按长度过滤
        if not (args.min_length <= length <= args.max_length):
            skipped += 1
            continue

        charge = calc_charge(seq)
        hydro_frac = calc_hydrophobic_fraction(seq)
        score = row.get(args.score_col, "")

        results.append({
            "index": i,
            "sequence": seq,
            "length": length,
            "charge_ph7": round(charge, 2),
            "hydrophobic_fraction": round(hydro_frac, 3),
            "score": score,
            **{k: v for k, v in row.items()
               if k not in (args.aatype_col, args.score_col)},
        })

    print(f"Decoded: {len(results)} sequences  |  Skipped: {skipped}")

    # 按得分排序（如果有得分列）
    if args.score_col in fieldnames and results:
        try:
            results.sort(
                key=lambda r: float(r["score"]) if r["score"] else 0.0,
                reverse=True
            )
        except ValueError:
            pass  # 得分列不是数字时跳过排序

    # 取 Top N
    if args.top_n > 0:
        results = results[:args.top_n]
        print(f"Keeping top {args.top_n} sequences by score.")

    # 写出结果
    out_fields = [
        "index", "sequence", "length",
        "charge_ph7", "hydrophobic_fraction", "score"
    ]

    with output_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=out_fields, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(results)

    print(f"\nSaved: {output_path}")
    print(f"\nTop sequences preview:")
    print(f"  {'#':<4} {'Sequence':<25} {'Len':>4} {'Charge':>7} {'Hydro':>6} {'Score':>8}")
    print("  " + "-" * 60)
    for rank, r in enumerate(results[:10], start=1):
        print(
            f"  {rank:<4} {r['sequence']:<25} "
            f"{r['length']:>4} {r['charge_ph7']:>7.1f} "
            f"{r['hydrophobic_fraction']:>6.2f} {r['score']:>8}"
        )


if __name__ == "__main__":
    main()
