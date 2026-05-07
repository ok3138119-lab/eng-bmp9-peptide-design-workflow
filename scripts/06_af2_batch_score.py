#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import argparse, csv, json, time, urllib.request, urllib.error
from pathlib import Path

COLABFOLD_SUBMIT = "https://api.colabfold.com/ticket/msa"
COLABFOLD_RESULT = "https://api.colabfold.com/ticket"
MAX_COMPLEX_LENGTH = 1400

def parse_args():
    p = argparse.ArgumentParser(description="Batch AF2-Multimer scoring via ColabFold API.")
    p.add_argument("-i", "--input",   required=True, help="Input CSV from 07_decode_sequences.py")
    p.add_argument("-o", "--outdir",  required=True, help="Output directory")
    tgt = p.add_mutually_exclusive_group(required=True)
    tgt.add_argument("--target-seq",   help="Target protein sequence string")
    tgt.add_argument("--target-fasta", help="Target protein FASTA file")
    p.add_argument("--seq-col",       default="sequence")
    p.add_argument("--id-col",        default="index")
    p.add_argument("--top-n",         type=int,   default=0)
    p.add_argument("--min-iptm",      type=float, default=0.0)
    p.add_argument("--poll-interval", type=float, default=30.0)
    p.add_argument("--timeout",       type=float, default=1800.0)
    p.add_argument("--dry-run",       action="store_true")
    return p.parse_args()

def load_target(args):
    if args.target_seq:
        seq = args.target_seq.strip().upper()
        print(f"[Target] direct input, length={len(seq)}")
        return seq
    fp = Path(args.target_fasta)
    if not fp.exists():
        raise FileNotFoundError(fp)
    seq = ""
    with fp.open() as f:
        for line in f:
            line = line.strip()
            if line.startswith(">"):
                if seq: break
                continue
            seq += line.upper()
    print(f"[Target] loaded from {fp}, length={len(seq)}")
    return seq

def submit_job(target_seq, peptide_seq):
    payload = json.dumps({"q": f"{target_seq}:{peptide_seq}", "mode": "alphafold2-multimer-v3"}).encode()
    req = urllib.request.Request(COLABFOLD_SUBMIT, data=payload,
          headers={"Content-Type": "application/json"}, method="POST")
    with urllib.request.urlopen(req, timeout=30) as r:
        data = json.loads(r.read())
    tid = data.get("id") or data.get("ticket_id")
    if not tid:
        raise ValueError(f"No ticket ID: {data}")
    return tid

def poll_result(tid, interval, timeout):
    elapsed = 0.0
    while elapsed < timeout:
        try:
            with urllib.request.urlopen(f"{COLABFOLD_RESULT}/{tid}", timeout=30) as r:
                data = json.loads(r.read())
        except Exception as e:
            print(f"    [WARN] {e}, retry in {interval}s")
            time.sleep(interval); elapsed += interval; continue
        status = data.get("status", "UNKNOWN")
        if status == "COMPLETE": return data
        if status == "ERROR": raise RuntimeError(data.get("error", "unknown"))
        print(f"    status={status} queue={data.get('queue_position','?')} elapsed={elapsed:.0f}s")
        time.sleep(interval); elapsed += interval
    raise TimeoutError(f"Job {tid} timed out")

def extract_scores(result):
    iptm = result.get("iptm") or result.get("ipTM") or result.get("metrics",{}).get("iptm")
    ptm  = result.get("ptm")  or result.get("pTM")  or result.get("metrics",{}).get("ptm")
    return (float(iptm) if iptm is not None else None,
            float(ptm)  if ptm  is not None else None)

def main():
    args = parse_args()
    outdir = Path(args.outdir); outdir.mkdir(parents=True, exist_ok=True)
    input_path = Path(args.input)
    if not input_path.exists():
        raise FileNotFoundError(input_path)
    target_seq = load_target(args)
    with input_path.open(encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)
    if args.seq_col not in (reader.fieldnames or []):
        raise ValueError(f"Column '{args.seq_col}' not found")
    if args.top_n > 0:
        rows = rows[:args.top_n]
    print(f"Peptides: {len(rows)}  Target length: {len(target_seq)}")
    if args.dry_run: print("[DRY RUN]\n")
    summary = []
    for i, row in enumerate(rows, 1):
        peptide = row.get(args.seq_col, "").strip()
        sid     = row.get(args.id_col, str(i))
        dscore  = row.get("score", "")
        clen    = len(target_seq) + len(peptide)
        print(f"\n  [{i}/{len(rows)}] id={sid} pep={peptide} complex={clen}")
        if not peptide: continue
        if clen > MAX_COMPLEX_LENGTH:
            print(f"    [SKIP] too long ({clen})")
            summary.append({"seq_id":sid,"sequence":peptide,"length":len(peptide),"complex_length":clen,"iptm":"SKIP","ptm":"SKIP","design_score":dscore,"ticket_id":""})
            continue
        if args.dry_run:
            print(f"    would submit {target_seq[:15]}...:{peptide}")
            summary.append({"seq_id":sid,"sequence":peptide,"length":len(peptide),"complex_length":clen,"iptm":"DRY_RUN","ptm":"DRY_RUN","design_score":dscore,"ticket_id":"DRY_RUN"})
            continue
        try:
            tid = submit_job(target_seq, peptide)
            print(f"    submitted ticket={tid}")
        except Exception as e:
            print(f"    [ERROR] submit: {e}")
            summary.append({"seq_id":sid,"sequence":peptide,"length":len(peptide),"complex_length":clen,"iptm":"SUBMIT_ERROR","ptm":"SUBMIT_ERROR","design_score":dscore,"ticket_id":""})
            continue
        try:
            result = poll_result(tid, args.poll_interval, args.timeout)
            iptm, ptm = extract_scores(result)
            print(f"    ipTM={iptm:.3f} pTM={ptm:.3f}" if iptm else "    scores not found")
        except Exception as e:
            print(f"    [ERROR] poll: {e}")
            summary.append({"seq_id":sid,"sequence":peptide,"length":len(peptide),"complex_length":clen,"iptm":"POLL_ERROR","ptm":"POLL_ERROR","design_score":dscore,"ticket_id":tid})
            continue
        if iptm is not None and iptm < args.min_iptm:
            print(f"    below threshold {args.min_iptm}, skip")
            continue
        summary.append({"seq_id":sid,"sequence":peptide,"length":len(peptide),"complex_length":clen,
                        "iptm":round(iptm,4) if iptm else "","ptm":round(ptm,4) if ptm else "",
                        "design_score":dscore,"ticket_id":tid})
    numeric = sorted([r for r in summary if isinstance(r["iptm"],float)], key=lambda r:r["iptm"], reverse=True)
    others  = [r for r in summary if not isinstance(r["iptm"],float)]
    summary = numeric + others
    out = outdir/"af2_summary.csv"
    with out.open("w",encoding="utf-8",newline="") as f:
        w = csv.DictWriter(f, fieldnames=["seq_id","sequence","length","complex_length","iptm","ptm","design_score","ticket_id"])
        w.writeheader(); w.writerows(summary)
    print(f"\nSaved: {out}  Total: {len(summary)}")
    top = [r for r in summary if isinstance(r["iptm"],float)][:10]
    if top:
        print(f"\nTop by ipTM:")
        print(f"  {'#':<4} {'Sequence':<25} {'Len':>4} {'ipTM':>6} {'pTM':>6}")
        for rank,r in enumerate(top,1):
            print(f"  {rank:<4} {r['sequence']:<25} {r['length']:>4} {r['iptm']:>6.3f} {r['ptm']:>6.3f}")

if __name__ == "__main__":
    main()
