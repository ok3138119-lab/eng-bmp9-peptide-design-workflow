#!/usr/bin/env python3
# -*- coding: utf-8 -*-

from pathlib import Path
from collections import defaultdict
import pandas as pd
import shutil

PROJECT_DIR = Path(__file__).resolve().parents[1]
COMPLEXA_DIR = Path("/root/autodl-tmp/Proteina-Complexa")

AA3_TO_AA1 = {
    "ALA":"A","ARG":"R","ASN":"N","ASP":"D","CYS":"C",
    "GLN":"Q","GLU":"E","GLY":"G","HIS":"H","ILE":"I",
    "LEU":"L","LYS":"K","MET":"M","PHE":"F","PRO":"P",
    "SER":"S","THR":"T","TRP":"W","TYR":"Y","VAL":"V",
    "SEC":"U","PYL":"O"
}

def extract_chain_sequences(pdb_path: Path):
    chains = defaultdict(dict)
    with pdb_path.open("r", errors="ignore") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue
            chain = line[21].strip() or "_"
            resname = line[17:20].strip()
            try:
                resid = int(line[22:26])
            except ValueError:
                continue
            if resid not in chains[chain]:
                chains[chain][resid] = resname

    result = {}
    for chain, residues in chains.items():
        ids = sorted(residues)
        seq = "".join(AA3_TO_AA1.get(residues[i], "X") for i in ids)
        result[chain] = {
            "n_res": len(ids),
            "range": f"{ids[0]}-{ids[-1]}",
            "sequence": seq,
        }
    return result

def collect_one_length(length: int):
    run_name = f"ENG_BMP9_L{length}_N5_nsteps400"
    run_dir = COMPLEXA_DIR / "inference" / f"search_binder_local_pipeline_ENG_BMP9_L{length}_DEMO_{run_name}"
    out_dir = PROJECT_DIR / "outputs" / f"complexa_eng_L{length}_N5_nsteps400"
    pdb_dir = out_dir / "pdbs"
    out_dir.mkdir(parents=True, exist_ok=True)
    pdb_dir.mkdir(exist_ok=True)

    reward_src = run_dir / "rewards_search_binder_local_pipeline_0.csv"
    timing_src = run_dir / "timing_0.csv"

    if not reward_src.exists():
        raise FileNotFoundError(reward_src)

    shutil.copy2(reward_src, out_dir / f"rewards_L{length}_N5.csv")
    if timing_src.exists():
        shutil.copy2(timing_src, out_dir / f"timing_L{length}_N5.csv")

    pdb_files = sorted(run_dir.glob("**/*.pdb"))
    if not pdb_files:
        raise FileNotFoundError(f"No PDB files found in {run_dir}")

    for pdb in pdb_files:
        parent = pdb.parent.name
        shutil.copy2(pdb, pdb_dir / f"{parent}.pdb")

    records = []
    fasta_lines = []

    for i, pdb_path in enumerate(sorted(pdb_dir.glob("*.pdb")), start=1):
        seqs = extract_chain_sequences(pdb_path)

        binder_chain = None
        for ch, info in sorted(seqs.items()):
            if info["n_res"] == length:
                binder_chain = ch
                break

        if binder_chain is None:
            candidates = [(ch, info) for ch, info in seqs.items() if ch != "A"]
            binder_chain = sorted(candidates, key=lambda x: x[1]["n_res"])[0][0] if candidates else sorted(seqs.keys())[-1]

        binder = seqs[binder_chain]
        sample_id = pdb_path.stem

        records.append({
            "candidate_id": f"L{length}_candidate_{i:03d}",
            "pdb_file": str(pdb_path),
            "binder_chain": binder_chain,
            "binder_length": binder["n_res"],
            "binder_range": binder["range"],
            "binder_sequence": binder["sequence"],
            "pdb_basename": sample_id,
        })

        fasta_lines.append(f">L{length}_candidate_{i:03d}|chain_{binder_chain}|len_{binder['n_res']}|{sample_id}")
        fasta_lines.append(binder["sequence"])

    seq_df = pd.DataFrame(records)
    rewards = pd.read_csv(out_dir / f"rewards_L{length}_N5.csv")
    rewards["pdb_basename"] = rewards["pdb_path"].apply(lambda x: Path(str(x)).parent.name if pd.notna(x) else "")

    merged = seq_df.merge(rewards, on="pdb_basename", how="left")

    sort_cols = []
    ascending = []
    for col, asc in [
        ("total_reward", False),
        ("af2folding_i_pae", True),
        ("af2folding_i_ptm_log", False),
        ("af2folding_plddt", False),
    ]:
        if col in merged.columns:
            sort_cols.append(col)
            ascending.append(asc)

    if sort_cols:
        merged = merged.sort_values(sort_cols, ascending=ascending)

    keep_cols = [
        "candidate_id", "binder_chain", "binder_length", "binder_sequence",
        "total_reward", "af2folding_i_pae", "af2folding_plddt",
        "af2folding_i_ptm_log", "af2folding_pae", "af2folding_rmsd", "pdb_file"
    ]
    keep_cols = [c for c in keep_cols if c in merged.columns]
    summary = merged[keep_cols]

    summary.to_csv(out_dir / f"L{length}_N5_ranked_candidates.csv", index=False)
    seq_df.drop(columns=["pdb_basename"]).to_csv(out_dir / f"L{length}_N5_sequences_only.csv", index=False)
    (out_dir / f"L{length}_N5_candidates.fasta").write_text("\n".join(fasta_lines) + "\n")

    return summary.assign(length_group=f"L{length}")

def main():
    summaries = []
    for length in [30, 40, 50]:
        print(f"===== Collect L{length} =====")
        summaries.append(collect_one_length(length))

    all_df = pd.concat(summaries, ignore_index=True)

    sort_cols = []
    ascending = []
    for col, asc in [
        ("total_reward", False),
        ("af2folding_i_pae", True),
        ("af2folding_i_ptm_log", False),
        ("af2folding_plddt", False),
    ]:
        if col in all_df.columns:
            sort_cols.append(col)
            ascending.append(asc)

    ranked = all_df.sort_values(sort_cols, ascending=ascending).reset_index(drop=True)
    ranked.insert(0, "overall_rank", range(1, len(ranked) + 1))

    final_dir = PROJECT_DIR / "outputs" / "complexa_eng_all_lengths_summary"
    final_dir.mkdir(parents=True, exist_ok=True)
    top_pdb_dir = final_dir / "top_pdbs"
    top_pdb_dir.mkdir(exist_ok=True)

    keep_cols = [
        "overall_rank", "length_group", "candidate_id", "binder_length",
        "binder_sequence", "total_reward", "af2folding_i_pae",
        "af2folding_plddt", "af2folding_i_ptm_log", "af2folding_pae",
        "af2folding_rmsd", "pdb_file"
    ]
    keep_cols = [c for c in keep_cols if c in ranked.columns]
    summary = ranked[keep_cols]

    summary.to_csv(final_dir / "ENG_all_lengths_ranked_candidates.csv", index=False)
    summary.head(5).to_csv(final_dir / "ENG_top5_candidates.csv", index=False)

    for _, row in summary.head(5).iterrows():
        src = Path(row["pdb_file"])
        if src.exists():
            dst = top_pdb_dir / f"rank{int(row['overall_rank']):02d}_{row['length_group']}_{row['candidate_id']}.pdb"
            shutil.copy2(src, dst)

    fasta_lines = []
    for _, row in summary.iterrows():
        fasta_lines.append(f">rank{int(row['overall_rank']):02d}|{row['length_group']}|{row['candidate_id']}|len_{row['binder_length']}")
        fasta_lines.append(row["binder_sequence"])
    (final_dir / "ENG_all_lengths_candidates.fasta").write_text("\n".join(fasta_lines) + "\n")

    md = []
    md.append("# ENG-BMP9 Bioactive Hotspot Peptide Binder Design Summary\n")
    md.append("## Workflow\n")
    md.append("5HZW structure → ENG chain extraction → bioactive hotspot definition → Proteina-Complexa binder generation → AF2 reward-based screening.\n")
    md.append("## Candidate generation\n")
    md.append("- L30: 5 candidates")
    md.append("- L40: 5 candidates")
    md.append("- L50: 5 candidates")
    md.append("- Total: 15 candidates\n")
    md.append("## Top 5 candidates\n")
    md.append(summary.head(5).to_markdown(index=False))
    md.append("\n## Note\n")
    md.append("These are computational first-round candidates. They should be further checked by structural visualization, interface contact analysis, and additional validation before any experimental conclusion.")
    (final_dir / "meeting_summary.md").write_text("\n".join(md) + "\n")

    print("===== Overall ranked candidates =====")
    print(summary.to_string(index=False))
    print("\nSaved to:", final_dir)

if __name__ == "__main__":
    main()
