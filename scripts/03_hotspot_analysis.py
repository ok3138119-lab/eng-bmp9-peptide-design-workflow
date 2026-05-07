#!/usr/bin/env python3
# -*- coding: utf-8 -*-

import argparse
import json
from collections import Counter
from pathlib import Path

import MDAnalysis as mda
import numpy as np


def parse_args():
    parser = argparse.ArgumentParser(
        description="Analyze interface hotspot contacts from MD trajectory."
    )
    parser.add_argument(
        "-s", "--topology",
        required=True,
        help="Topology file, e.g. md.tpr"
    )
    parser.add_argument(
        "-f", "--trajectory",
        required=True,
        help="Trajectory file, e.g. md.xtc or md_fit2.xtc"
    )
    parser.add_argument(
        "--chain-a",
        default="A",
        help="Preferred chain ID for partner A, default: A"
    )
    parser.add_argument(
        "--chain-b",
        default="D",
        help="Preferred chain ID for partner B, default: D"
    )
    parser.add_argument(
        "--cutoff",
        type=float,
        default=4.5,
        help="Contact cutoff in Angstrom, default: 4.5"
    )
    parser.add_argument(
        "--skip-fraction",
        type=float,
        default=0.2,
        help="Fraction of initial trajectory to skip, default: 0.2"
    )
    parser.add_argument(
        "--stride",
        type=int,
        default=1,
        help="Analyze every Nth frame, default: 1"
    )
    parser.add_argument(
        "--top-n",
        type=int,
        default=20,
        help="Number of top residue pairs to print/plot, default: 20"
    )
    parser.add_argument(
        "-o", "--outdir",
        default=".",
        help="Output directory, default: current directory"
    )
    return parser.parse_args()


def choose_chain_groups(u, chain_a: str, chain_b: str):
    strategies = [
        (f"protein and chainID {chain_a}", f"protein and chainID {chain_b}", f"Using protein+chainID selection: {chain_a}, {chain_b}"),
        (f"protein and segid {chain_a}", f"protein and segid {chain_b}", f"Using protein+segid selection: {chain_a}, {chain_b}"),
        (f"chainID {chain_a}", f"chainID {chain_b}", f"Using chainID selection: {chain_a}, {chain_b}"),
        (f"segid {chain_a}", f"segid {chain_b}", f"Using segid selection: {chain_a}, {chain_b}"),
    ]

    for sel_a, sel_b, msg in strategies:
        try:
            cA = u.select_atoms(sel_a)
            cB = u.select_atoms(sel_b)
            if cA.n_atoms > 0 and cB.n_atoms > 0:
                print(msg)
                return cA, cB
        except Exception:
            pass

    protein = u.select_atoms("protein")
    protein_residues = protein.residues
    n_protein_res = len(protein_residues)
    if n_protein_res < 2:
        raise ValueError("Could not identify two protein groups for hotspot analysis.")

    mid = n_protein_res // 2
    cA = protein_residues[:mid].atoms
    cB = protein_residues[mid:].atoms
    print("chainID/segid selection unavailable, fallback to protein-only residue split.")
    return cA, cB


def get_resid(label: str) -> str:
    return "".join(c for c in label.split(":")[1] if c.isdigit())


def main():
    args = parse_args()

    topology = Path(args.topology).resolve()
    trajectory = Path(args.trajectory).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    if not topology.exists():
        raise FileNotFoundError(f"Topology file not found: {topology}")
    if not trajectory.exists():
        raise FileNotFoundError(f"Trajectory file not found: {trajectory}")
    if args.stride < 1:
        raise ValueError("--stride must be >= 1")
    if not (0.0 <= args.skip_fraction < 1.0):
        raise ValueError("--skip-fraction must be in [0, 1)")

    print("Loading trajectory...")
    u = mda.Universe(str(topology), str(trajectory))
    print(f"System: {len(u.atoms)} atoms, {len(u.trajectory)} frames")

    cA, cB = choose_chain_groups(u, args.chain_a, args.chain_b)
    print(f"Chain A group: {cA.residues.n_residues} residues")
    print(f"Chain B group: {cB.residues.n_residues} residues")

    start = int(len(u.trajectory) * args.skip_fraction)
    frame_indices = list(range(start, len(u.trajectory), args.stride))
    if len(frame_indices) == 0:
        raise ValueError("No frames selected. Adjust --skip-fraction or --stride.")

    pair_counts = Counter()

    print(f"Analyzing {len(frame_indices)} frames...")
    for idx, frame_index in enumerate(frame_indices, start=1):
        u.trajectory[frame_index]

        if idx == 1 or idx % 100 == 0 or idx == len(frame_indices):
            print(f"  Progress: {idx}/{len(frame_indices)}")

        for rA in cA.residues:
            for rB in cB.residues:
                d = np.min(
                    mda.lib.distances.distance_array(
                        rA.atoms.positions,
                        rB.atoms.positions,
                        box=u.dimensions
                    )
                )
                if d < args.cutoff:
                    pair_counts[(f"{args.chain_a}:{rA.resname}{rA.resid}", f"{args.chain_b}:{rB.resname}{rB.resid}")] += 1

    freqs = {pair: count / len(frame_indices) for pair, count in pair_counts.items()}
    sorted_contacts = sorted(freqs.items(), key=lambda x: x[1], reverse=True)

    hsA = Counter()
    hsB = Counter()

    print("\n" + "=" * 60)
    print("TOP INTERFACE HOTSPOT PAIRS")
    print("=" * 60)
    for rank, (pair, freq) in enumerate(sorted_contacts[:args.top_n], start=1):
        star = "***" if freq > 0.8 else "**" if freq > 0.5 else "*"
        print(f"{rank:3}. {pair[0]:15} - {pair[1]:15} freq={freq:.3f} {star}")
        hsA[pair[0]] += freq
        hsB[pair[1]] += freq

    print("\nChain A hotspots:")
    for r, s in hsA.most_common(10):
        print(f"  {r}: {s:.2f}")

    print("\nChain B hotspots:")
    for r, s in hsB.most_common(10):
        print(f"  {r}: {s:.2f}")

    hotspot_config = {
        "hotspot_1": {
            "chain": args.chain_a,
            "residues": [get_resid(r) for r, _ in hsA.most_common(10)]
        },
        "hotspot_2": {
            "chain": args.chain_b,
            "residues": [get_resid(r) for r, _ in hsB.most_common(10)]
        },
        "hotspot_1_names": [r for r, _ in hsA.most_common(10)],
        "hotspot_2_names": [r for r, _ in hsB.most_common(10)],
    }

    pair_json = [
        {"pair": [pair[0], pair[1]], "frequency": freq}
        for pair, freq in sorted_contacts
    ]

    hotspot_config_path = outdir / "hotspot_config.json"
    hotspot_pairs_path = outdir / "hotspot_contacts.json"
    hotspot_plot_path = outdir / "hotspot_contacts.png"

    with hotspot_config_path.open("w", encoding="utf-8") as f:
        json.dump(hotspot_config, f, indent=2, ensure_ascii=False)

    with hotspot_pairs_path.open("w", encoding="utf-8") as f:
        json.dump(pair_json, f, indent=2, ensure_ascii=False)

    top_contacts = sorted_contacts[:args.top_n]
    names = [f"{pair[0]} - {pair[1]}" for pair, _ in top_contacts]
    vals = [freq for _, freq in top_contacts]
    colors = [
        "darkred" if v > 0.8 else "coral" if v > 0.5 else "lightsalmon"
        for v in vals
    ]

    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        fig, ax = plt.subplots(figsize=(12, 8))
        ax.barh(range(len(vals)), vals, color=colors)
        ax.set_yticks(range(len(vals)))
        ax.set_yticklabels(names, fontsize=7)
        ax.set_xlabel("Contact frequency")
        ax.set_title("Top interface contacts from MD")
        ax.invert_yaxis()
        plt.tight_layout()
        plt.savefig(hotspot_plot_path, dpi=150)

        print(f"\nSaved: {hotspot_config_path}")
        print(f"Saved: {hotspot_pairs_path}")
        print(f"Saved: {hotspot_plot_path}")
    except Exception as e:
        print(f"\nSaved: {hotspot_config_path}")
        print(f"Saved: {hotspot_pairs_path}")
        print(f"Plot skipped due to matplotlib issue: {e}")


if __name__ == "__main__":
    main()
