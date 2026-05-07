#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import subprocess
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(
        description="Extract a frame from trajectory using gmx trjconv."
    )
    parser.add_argument(
        "-s", "--topology",
        required=True,
        help="Topology file, e.g. md.tpr"
    )
    parser.add_argument(
        "-f", "--trajectory",
        required=True,
        help="Trajectory file, e.g. md.xtc"
    )
    parser.add_argument(
        "-o", "--output",
        required=True,
        help="Output PDB file, e.g. design_input.pdb"
    )
    parser.add_argument(
        "--dump-time",
        type=float,
        default=-1.0,
        help="Time point to dump in ps; use -1 for the last frame (default: -1)"
    )
    parser.add_argument(
        "--group",
        default="1",
        help='Group index passed to gmx trjconv, default: "1"'
    )
    return parser.parse_args()


def main():
    args = parse_args()

    topology = Path(args.topology).resolve()
    trajectory = Path(args.trajectory).resolve()
    output = Path(args.output).resolve()
    output.parent.mkdir(parents=True, exist_ok=True)

    if not topology.exists():
        raise FileNotFoundError(f"Topology file not found: {topology}")
    if not trajectory.exists():
        raise FileNotFoundError(f"Trajectory file not found: {trajectory}")

    cmd = [
        "gmx", "trjconv",
        "-s", str(topology),
        "-f", str(trajectory),
        "-o", str(output),
        "-dump", str(args.dump_time),
    ]

    print("Running command:")
    print(" ".join(cmd))
    print(f"Selection group: {args.group}")

    result = subprocess.run(
        cmd,
        input=f"{args.group}\n",
        text=True,
        capture_output=True,
    )

    print(result.stdout)
    if result.returncode != 0:
        print(result.stderr)
        raise RuntimeError(f"gmx trjconv failed with exit code {result.returncode}")

    if not output.exists():
        raise FileNotFoundError(f"Expected output was not created: {output}")

    print(f"Saved extracted frame to: {output}")


if __name__ == "__main__":
    main()
