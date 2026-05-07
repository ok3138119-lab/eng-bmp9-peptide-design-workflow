#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
08_esmfold_predict.py
=====================
对候选多肽序列调用 ESMFold API 进行结构预测，
提取每条序列的平均 pLDDT 置信度分数，
用于在 AF2-Multimer 深度评分之前做快速初筛。

输入：decoded_sequences.csv（07_decode_sequences.py 的输出）
输出：esmfold_results/
        ├── {seq_id}.pdb       每条序列的预测结构
        └── esmfold_summary.csv 汇总的 pLDDT 分数

API：https://api.esmatlas.com/foldSequence/v1/pdb/
     （Meta ESM Atlas 公开接口，无需注册，有速率限制）
"""

import argparse
import csv
import time
import urllib.request
import urllib.error
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description="Predict peptide structures using ESMFold API."
    )
    parser.add_argument(
        "-i", "--input",
        required=True,
        help="Input CSV from 07_decode_sequences.py (must have 'sequence' column)"
    )
    parser.add_argument(
        "-o", "--outdir",
        required=True,
        help="Output directory for PDB files and summary CSV"
    )
    parser.add_argument(
        "--seq-col",
        default="sequence",
        help="Column name containing sequences, default: sequence"
    )
    parser.add_argument(
        "--id-col",
        default="index",
        help="Column name for sequence ID, default: index"
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=0,
        help="Only predict top N sequences (by CSV order); 0 means all, default: 0"
    )
    parser.add_argument(
        "--min-plddt",
        type=float,
        default=0.0,
        help="Filter output: only save sequences with mean pLDDT >= this value, default: 0"
    )
    parser.add_argument(
        "--sleep",
        type=float,
        default=2.0,
        help="Seconds to wait between API calls to avoid rate limiting, default: 2.0"
    )
    parser.add_argument(
        "--dry-run",
        action="store_true",
        help="Print what would be done without making API calls (for testing)"
    )
    return parser.parse_args()


ESM_API_URL = "https://api.esmatlas.com/foldSequence/v1/pdb/"


def call_esmfold_api(sequence: str, timeout: int = 60) -> str:
    """
    调用 ESMFold API，返回 PDB 格式的预测结构字符串。

    ESMFold API 接受 POST 请求，请求体直接是氨基酸序列字符串。
    返回值是 PDB 格式的文本，其中 B-factor 列存储的是逐残基的 pLDDT 分数。
    """
    data = sequence.encode("utf-8")
    req = urllib.request.Request(
        ESM_API_URL,
        data=data,
        headers={"Content-Type": "application/x-www-form-urlencoded"},
        method="POST",
    )
    with urllib.request.urlopen(req, timeout=timeout) as response:
        return response.read().decode("utf-8")


def extract_plddt_from_pdb(pdb_text: str) -> list:
    """
    从 PDB 文本中提取逐残基的 pLDDT 分数。

    ESMFold 的 PDB 输出把 pLDDT 存在 B-factor（温度因子）列，
    即 PDB 格式第 61-66 列。每个 CA 原子对应一个残基的 pLDDT。
    """
    plddt_values = []
    for line in pdb_text.splitlines():
        # 只读取 CA 原子行，每个残基只有一个 CA
        if line.startswith("ATOM") and line[12:16].strip() == "CA":
            try:
                bfactor = float(line[60:66].strip())
                plddt_values.append(bfactor)
            except (ValueError, IndexError):
                continue
    return plddt_values


def main():
    args = parse_args()

    input_path = Path(args.input).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    if not input_path.exists():
        raise FileNotFoundError(f"Input file not found: {input_path}")

    # 读取候选序列
    with input_path.open("r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
        fieldnames = reader.fieldnames or []

    if args.seq_col not in fieldnames:
        raise ValueError(
            f"Column '{args.seq_col}' not found. Available: {fieldnames}"
        )

    if args.top_n > 0:
        rows = rows[:args.top_n]

    print(f"Sequences to predict: {len(rows)}")
    print(f"Output directory: {outdir}")
    if args.dry_run:
        print("[DRY RUN] No API calls will be made.\n")

    summary_rows = []

    for i, row in enumerate(rows, start=1):
        seq = row.get(args.seq_col, "").strip()
        seq_id = row.get(args.id_col, str(i))
        score = row.get("score", "")

        if not seq:
            print(f"  [{i}/{len(rows)}] ID={seq_id}: empty sequence, skipped.")
            continue

        print(f"  [{i}/{len(rows)}] ID={seq_id}  seq={seq}  len={len(seq)}")

        if args.dry_run:
            summary_rows.append({
                "seq_id": seq_id,
                "sequence": seq,
                "length": len(seq),
                "mean_plddt": "DRY_RUN",
                "min_plddt": "DRY_RUN",
                "score": score,
                "pdb_file": "DRY_RUN",
            })
            continue

        # 调用 ESMFold API
        try:
            pdb_text = call_esmfold_api(seq)
        except urllib.error.HTTPError as e:
            print(f"    [ERROR] HTTP {e.code}: {e.reason}")
            summary_rows.append({
                "seq_id": seq_id, "sequence": seq, "length": len(seq),
                "mean_plddt": "ERROR", "min_plddt": "ERROR",
                "score": score, "pdb_file": "",
            })
            time.sleep(args.sleep)
            continue
        except Exception as e:
            print(f"    [ERROR] {e}")
            summary_rows.append({
                "seq_id": seq_id, "sequence": seq, "length": len(seq),
                "mean_plddt": "ERROR", "min_plddt": "ERROR",
                "score": score, "pdb_file": "",
            })
            time.sleep(args.sleep)
            continue

        # 提取 pLDDT
        plddt_values = extract_plddt_from_pdb(pdb_text)
        if not plddt_values:
            print(f"    [WARN] No CA atoms found in PDB output, skipping.")
            time.sleep(args.sleep)
            continue

        mean_plddt = sum(plddt_values) / len(plddt_values)
        min_plddt = min(plddt_values)

        print(f"    mean_pLDDT={mean_plddt:.1f}  min_pLDDT={min_plddt:.1f}")

        # 按 pLDDT 过滤
        if mean_plddt < args.min_plddt:
            print(f"    pLDDT below threshold ({args.min_plddt}), skipped.")
            time.sleep(args.sleep)
            continue

        # 保存 PDB 文件
        pdb_path = outdir / f"{seq_id}.pdb"
        pdb_path.write_text(pdb_text, encoding="utf-8")

        summary_rows.append({
            "seq_id": seq_id,
            "sequence": seq,
            "length": len(seq),
            "mean_plddt": round(mean_plddt, 2),
            "min_plddt": round(min_plddt, 2),
            "score": score,
            "pdb_file": str(pdb_path),
        })

        # 避免触发 API 速率限制
        if i < len(rows):
            time.sleep(args.sleep)

    # 写出汇总 CSV，按 mean_pLDDT 降序排列
    summary_rows_sorted = sorted(
        [r for r in summary_rows if r["mean_plddt"] not in ("ERROR", "DRY_RUN", "")],
        key=lambda r: float(r["mean_plddt"]),
        reverse=True,
    )
    summary_rows_sorted += [
        r for r in summary_rows
        if r["mean_plddt"] in ("ERROR", "DRY_RUN", "")
    ]

    summary_path = outdir / "esmfold_summary.csv"
    with summary_path.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["seq_id", "sequence", "length",
                         "mean_plddt", "min_plddt", "score", "pdb_file"]
        )
        writer.writeheader()
        writer.writerows(summary_rows_sorted)

    print(f"\nSaved summary: {summary_path}")
    print(f"Total processed: {len(summary_rows)}  |  Saved PDBs: "
          f"{sum(1 for r in summary_rows if r.get('pdb_file') and r['pdb_file'] not in ('', 'DRY_RUN'))}")


if __name__ == "__main__":
    main()
