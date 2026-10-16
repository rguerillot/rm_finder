#!/usr/bin/env python3
import argparse
import subprocess
import statistics
from pathlib import Path
from collections import defaultdict
from Bio import SeqIO

def load_fasta(path: Path):
    records = {}
    for rec in SeqIO.parse(path, "fasta"):
        records[rec.id] = {
            "id": rec.id,
            "header": rec.description,
            "seq": str(rec.seq),
            "len": len(rec.seq),
            "rm_type": rec.description.split("|")[1] if "|" in rec.description else "Unknown",
            "rm_subunit": rec.description.split("|")[2] if "|" in rec.description and len(rec.description.split("|")) > 2 else "Unknown",
            "is_putative": rec.description.lower().startswith("putative_"),
            "recseq": None
        }
    return records

def group_key(r):
    return (r["rm_type"], r["rm_subunit"])

def compute_size_model(records, n_min_seed=15):
    groups = defaultdict(list)
    for r in records.values():
        if not r["is_putative"]:
            groups[group_key(r)].append(r["len"])

    bounds = {}
    for g, lens in groups.items():
        conf = "high" if len(lens) >= n_min_seed else "low"
        if len(lens) >= 5:
            m = statistics.median(lens)
            q1, q3 = statistics.quantiles(lens, n=4)[0], statistics.quantiles(lens, n=4)[2]
            iqr = q3 - q1 or max(1.0, 0.05*m)
            lo = max(60.0, m - 1.5*iqr)
            hi = m + 1.5*iqr
            bounds[g] = (lo, hi, conf)
        else:
            m = statistics.median(lens)
            lo = max(60.0, m * 0.6)
            hi = m * 1.6
            bounds[g] = (lo, hi, "low")

    for r in records.values():
        g = group_key(r)
        if g not in bounds:
            if r["is_putative"]:
                donor_key = (r["rm_type"].replace("putative_", "", 1), r["rm_subunit"])
                if donor_key in bounds:
                    bounds[g] = bounds[donor_key]
                    continue
            m = statistics.median([rec["len"] for rec in records.values() if group_key(rec) == g]) if any(group_key(rec) == g for rec in records.values()) else 0
            lo = max(60.0, m * 0.6)
            hi = m * 1.6
            bounds[g] = (lo, hi, "low")
    return bounds

def flag_sequences(records, bounds):
    flags = {}
    for rid, r in records.items():
        lo, hi, _ = bounds[group_key(r)]
        if r["len"] < lo:
            flags[rid] = "possibly_truncated"
        elif r["len"] > hi:
            flags[rid] = "possibly_extended"
        else:
            flags[rid] = ""
    return flags

def run_cdhit(in_faa: Path, out_prefix: Path, identity: float, threads: int):
    subprocess.run([
        "cd-hit",
        "-i", str(in_faa),
        "-o", str(out_prefix),
        "-c", str(identity),
        "-n", "5",
        "-M", "16000",
        "-T", str(threads),
        "-d", "0"  # keep full ID up to first space
    ], check=True)

def parse_clstr(clstr_file: Path):
    clusters = []
    current = []
    with open(clstr_file) as f:
        for line in f:
            if line.startswith(">Cluster"):
                if current:
                    clusters.append(current)
                    current = []
            else:
                parts = line.strip().split(">")
                if len(parts) > 1:
                    seq_id = parts[1].split("...")[0]
                    current.append(seq_id)
        if current:
            clusters.append(current)
    return clusters

def choose_representatives(clusters, records, flags, log_path: Path):
    reps = []
    with open(log_path, "w") as log:
        log.write("cluster_id\tchosen_id\tscore\tflag\tlen\tis_putative\thas_recseq\treason\n")
        for idx, members in enumerate(clusters, start=1):
            scored = []
            for mid in members:
                if mid not in records:
                    continue
                r = records[mid]
                score = 0
                if not r["is_putative"]:
                    score += 1
                    if r["recseq"]:
                        score += 2
                scored.append((score, flags[mid] == "", r["len"], mid, r["is_putative"], bool(r["recseq"])))
            if not scored:
                continue
            scored.sort(key=lambda x: (-x[0], not x[1], -x[2], x[3]))
            chosen = scored[0]
            reason_parts = []
            reason_parts.append(f"score={chosen[0]}")
            reason_parts.append("unflagged" if chosen[1] else "flagged")
            reason_parts.append(f"len={chosen[2]}")
            reason = ";".join(reason_parts)
            for s in scored:
                log.write(f"{idx}\t{chosen[3]}\t{s[0]}\t{'' if s[1] else 'flagged'}\t{s[2]}\t{s[4]}\t{s[5]}\t{reason}\n")
            reps.append(records[chosen[3]])
    return reps

def write_fasta(path: Path, reps, flags):
    with open(path, "w") as out:
        for r in reps:
            rid = r["id"]
            flag_str = flags.get(rid, "")
            header = f"{r['header']} | size_flag={flag_str}" if flag_str else r["header"]
            out.write(f">{header}\n")
            seq = r["seq"]
            for i in range(0, len(seq), 60):
                out.write(seq[i:i+60] + "\n")

def main():
    ap = argparse.ArgumentParser(description="Curate REBASE protein FASTA")
    ap.add_argument("--in_faa", type=Path, required=True)
    ap.add_argument("--out_faa", type=Path, required=True)
    ap.add_argument("--logs", type=Path, required=True)
    ap.add_argument("--cdhit_id", type=float, default=1.0)
    ap.add_argument("--threads", type=int, default=4)
    args = ap.parse_args()

    args.logs.mkdir(parents=True, exist_ok=True)

    print(f"[INFO] Loading FASTA from {args.in_faa} ...")
    records = load_fasta(args.in_faa)
    print(f"[INFO] Loaded {len(records)} sequences")

    print("[INFO] Computing size bounds...")
    bounds = compute_size_model(records)
    print("[INFO] Flagging abnormal sizes...")
    flags = flag_sequences(records, bounds)

    print(f"[INFO] Running CD-HIT at identity {args.cdhit_id} ...")
    cdhit_prefix = args.logs / "cdhit_tmp"
    run_cdhit(args.in_faa, cdhit_prefix, args.cdhit_id, args.threads)

    print("[INFO] Parsing CD-HIT clusters...")
    clusters = parse_clstr(Path(str(cdhit_prefix) + ".clstr"))

    print("[INFO] Choosing representatives...")
    reps = choose_representatives(clusters, records, flags, args.logs / "cluster_decisions.tsv")

    print(f"[INFO] Writing curated FASTA to {args.out_faa} ...")
    write_fasta(args.out_faa, reps, flags)

if __name__ == "__main__":
    main()

