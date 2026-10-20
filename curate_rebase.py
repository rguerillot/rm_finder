#!/usr/bin/env python3
import argparse
import re
import subprocess
import statistics
from pathlib import Path
from collections import defaultdict
from Bio import SeqIO


def normalise_rm_type(rm_type: str) -> str:
    if not isinstance(rm_type, str):
        return "Other"
    s = re.sub(r"^\s*putative[\s_-]*", "", rm_type.strip().lower(), flags=re.IGNORECASE)
    m = re.search(r"type[\s_-]*(iig|iv|iii|ii|i)", s, flags=re.IGNORECASE)
    if m:
        return f"Type{m.group(1).upper()}"
    if "control_protein" in s or "control protein" in s:
        return "Other:ControlProtein"
    if "homing_endonuclease" in s or "homing endonuclease" in s:
        return "Other:HomingEndonuclease"
    if "orphan_methyltransferase" in s or "orphan methyltransferase" in s:
        return "Other:OrphanMethyltransferase"
    return "Other"


def normalise_subunit(raw_subunit: str) -> str:
    if not raw_subunit or raw_subunit.strip().lower() in {"unknown", "na"}:
        return "Unknown"
    text = re.sub(r"\bputative\b", "", raw_subunit.lower()).strip()
    text = re.sub(r"\b(enzyme|protein|subunit)\b", "", text).strip()
    roles = set()
    if "restriction enzyme/methyltransferase" in text:
        roles.update({"Restriction", "Methyltransferase"})
    if "methyl-directed restriction" in text:
        roles.add("MethylDirectedRestriction")
        roles.add("Restriction")
    if "methyl-directed methyltransferase" in text:
        roles.add("MethylDirectedMethyltransferase")
        roles.add("Methyltransferase")
    if "restriction" in text:
        roles.add("Restriction")
    if "methyltransferase" in text:
        roles.add("Methyltransferase")
    if "specificity" in text:
        roles.add("Specificity")
    if "helicase" in text:
        roles.add("Helicase")
    if "nicking endonuclease" in text:
        roles.add("NickingEndonuclease")
    if "control protein" in text:
        roles.add("ControlProtein")
    if "homing endonuclease" in text:
        roles.add("HomingEndonuclease")
    if "orphan methyltransferase" in text:
        roles.add("OrphanMethyltransferase")
    return "/".join(sorted(roles)) if roles else "Unknown"


def parse_header_metadata(desc: str):
    if "|" in desc and not desc.startswith("REBASE:"):
        parts = desc.split("|")
        raw_type = parts[1] if len(parts) > 1 else "Unknown"
        raw_sub = parts[2] if len(parts) > 2 else "Unknown"
        rm_type = normalise_rm_type(raw_type)
        rm_subunit = normalise_subunit(raw_sub)
        is_putative = "putative" in desc.lower()
        m_rec = re.search(r"RecSeq:([^\s|]+)", desc)
        return rm_type, rm_subunit, is_putative, (m_rec.group(1) if m_rec else None)

    enztype_match = re.search(r"EnzType:([^\t]+?)(?:\s+GenBank:|\s+SeqLength:|$)", desc)
    if enztype_match:
        enztype_str = re.sub(r"\s+", " ", enztype_match.group(1).strip())
        enztype_no_rec = re.sub(r"\bRecSeq:[^\s|]+", "", enztype_str).strip()
        type_match = re.search(r"(?:putative\s+)?Type[-\s]*(?:IIG|IV|III|II|I)\b", enztype_no_rec, re.IGNORECASE)
        if type_match:
            rm_type_orig = type_match.group(0).strip()
            rm_subunit_orig = enztype_no_rec[type_match.end():].strip()
        else:
            rm_type_orig = enztype_no_rec
            rm_subunit_orig = enztype_no_rec
        rm_type = normalise_rm_type(rm_type_orig)
        rm_subunit = normalise_subunit(rm_subunit_orig)
    else:
        rm_type = "Other"
        rm_subunit = "Unknown"

    is_putative = "putative" in desc.lower()
    m_rec = re.search(r"RecSeq:([^\s|]+)", desc)
    recseq = m_rec.group(1) if m_rec else None
    return rm_type, rm_subunit, is_putative, recseq


def load_fasta(path: Path):
    records = {}
    for rec in SeqIO.parse(path, "fasta"):
        rm_type, rm_subunit, is_putative, recseq = parse_header_metadata(rec.description)
        records[rec.id] = {
            "id": rec.id,
            "header": rec.description,
            "seq": str(rec.seq),
            "len": len(rec.seq),
            "rm_type": rm_type,
            "rm_subunit": rm_subunit,
            "is_putative": is_putative,
            "recseq": recseq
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
            iqr = q3 - q1 or max(1.0, 0.05 * m)
            lo = max(60.0, m - 1.5 * iqr)
            hi = m + 1.5 * iqr
            bounds[g] = (lo, hi, conf)
        else:
            m = statistics.median(lens)
            lo = max(60.0, m * 0.6)
            hi = m * 1.6
            bounds[g] = (lo, hi, "low")

    all_by_group = defaultdict(list)
    for r in records.values():
        all_by_group[group_key(r)].append(r["len"])

    for g, lens in all_by_group.items():
        if g not in bounds:
            m = statistics.median(lens) if lens else 0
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


def run_cdhit(in_faa: Path, out_prefix: Path, identity: float, coverage: float, threads: int):
    subprocess.run([
        "cd-hit",
        "-i", str(in_faa),
        "-o", str(out_prefix),
        "-c", str(identity),
        "-aL", str(coverage),
        "-aS", str(coverage),
        "-n", "5",
        "-M", "16000",
        "-T", str(threads),
        "-d", "0"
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


def score_member(r, flag_str: str) -> int:
    is_type1_rm_motor = (r["rm_type"] == "TypeI" and "Specificity" not in r["rm_subunit"])
    has_rec = False if is_type1_rm_motor else bool(r["recseq"])
    if not r["is_putative"] and has_rec:
        return 4
    if not r["is_putative"] and not has_rec:
        return 3
    if r["is_putative"] and has_rec:
        return 2
    return 1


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
                sc = score_member(r, flags[mid])
                unflagged = (flags[mid] == "")
                scored.append((sc, unflagged, r["len"], mid, r["is_putative"], bool(r["recseq"])))
            if not scored:
                continue

            # Sort: prefer unflagged, higher 4-tier score, longer sequence, ID
            scored.sort(key=lambda x: (not x[1], -x[0], -x[2], x[3]))
            primary = scored[0]
            primary_rec = records[primary[3]]

            # Inspect cluster-wide RecSeq and RM type/subunit consistency
            char_recseqs = sorted({records[m[3]]["recseq"] for m in scored if not m[4] and records[m[3]]["recseq"]})
            all_recseqs = sorted({records[m[3]]["recseq"] for m in scored if records[m[3]]["recseq"]})
            effective_recseqs = char_recseqs if char_recseqs else all_recseqs

            rm_types = sorted({records[m[3]]["rm_type"] for m in scored if records[m[3]]["rm_type"] != "Other"})
            is_type1_rm_motor = (
                primary_rec["rm_type"] == "TypeI"
                and "Specificity" not in primary_rec["rm_subunit"]
            )

            cluster_flags = []
            if len(rm_types) > 1:
                cluster_flags.append(f"conflicting_type({'|'.join(rm_types)})")

            if is_type1_rm_motor:
                # Type I restriction (HsdR) and methyltransferase (HsdM) subunits do not dictate
                # recognition sequence specificity (which is determined solely by HsdS).
                rep_copy = dict(primary_rec)
                rep_copy["effective_recseq"] = ""
                rep_copy["cluster_flag"] = ";".join(cluster_flags)
                reps.append(rep_copy)
            else:
                if len(effective_recseqs) <= 1:
                    rep_copy = dict(primary_rec)
                    if len(effective_recseqs) == 1:
                        rep_copy["effective_recseq"] = effective_recseqs[0]
                        if not primary_rec["recseq"]:
                            cluster_flags.append("recseq_cluster_inferred")
                    else:
                        rep_copy["effective_recseq"] = primary_rec["recseq"] or ""
                    rep_copy["cluster_flag"] = ";".join(cluster_flags)
                    reps.append(rep_copy)
                else:
                    # Specificity-bearing cluster with multiple distinct RecSeq motifs:
                    # Keep the best representative for each distinct RecSeq (and distinct sequence)
                    conflict_tag = f"alt_recseq_at_98pct({'|'.join(effective_recseqs)})"
                    base_flags = cluster_flags + [conflict_tag]
                    seen_recseqs = set()
                    seen_seqs = set()
                    valid_recseqs = set(effective_recseqs)
                    for m in scored:
                        r_mem = records[m[3]]
                        rec_val = r_mem["recseq"]
                        if rec_val in valid_recseqs and rec_val not in seen_recseqs and r_mem["seq"] not in seen_seqs:
                            seen_recseqs.add(rec_val)
                            seen_seqs.add(r_mem["seq"])
                            rep_copy = dict(r_mem)
                            rep_copy["effective_recseq"] = rec_val
                            rep_copy["cluster_flag"] = ";".join(base_flags)
                            reps.append(rep_copy)

            reason = f"score={primary[0]};{'unflagged' if primary[1] else 'flagged'};len={primary[2]}"
            for s in scored:
                log.write(f"{idx}\t{primary[3]}\t{s[0]}\t{'' if s[1] else 'flagged'}\t{s[2]}\t{s[4]}\t{s[5]}\t{reason}\n")
    return reps


def write_fasta(path: Path, reps, flags):
    with open(path, "w") as out:
        for r in reps:
            rid = r["id"]
            flag_str = flags.get(rid, "")
            cluster_flag = r.get("cluster_flag", "")
            eff_recseq = r.get("effective_recseq", r.get("recseq") or "")

            header = r["header"]
            # Synchronise header RecSeq with effective_recseq
            if eff_recseq:
                if "RecSeq:" in header:
                    header = re.sub(r"RecSeq:[^\s|]+", f"RecSeq:{eff_recseq}", header)
                else:
                    header = f"{header} RecSeq:{eff_recseq}"
            else:
                header = re.sub(r"\s*RecSeq:[^\s|]+", "", header)

            combined_flags = [f for f in (flag_str, cluster_flag) if f]
            if combined_flags:
                header = f"{header} | size_flag={';'.join(combined_flags)}"

            out.write(f">{header}\n")
            seq = r["seq"]
            for i in range(0, len(seq), 60):
                out.write(seq[i:i+60] + "\n")


def main():
    ap = argparse.ArgumentParser(description="Curate REBASE protein FASTA")
    ap.add_argument("--in_faa", type=Path, required=True)
    ap.add_argument("--out_faa", type=Path, required=True)
    ap.add_argument("--logs", type=Path, required=True)
    ap.add_argument("--cdhit_id", type=float, default=0.98)
    ap.add_argument("--cdhit_cov", type=float, default=0.98)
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

    print(f"[INFO] Running CD-HIT at identity {args.cdhit_id} (mutual coverage {args.cdhit_cov}) ...")
    cdhit_prefix = args.logs / "cdhit_tmp"
    run_cdhit(args.in_faa, cdhit_prefix, args.cdhit_id, args.cdhit_cov, args.threads)

    print("[INFO] Parsing CD-HIT clusters...")
    clusters = parse_clstr(Path(str(cdhit_prefix) + ".clstr"))

    print("[INFO] Choosing representatives...")
    reps = choose_representatives(clusters, records, flags, args.logs / "cluster_decisions.tsv")

    print(f"[INFO] Writing {len(reps)} curated sequences to {args.out_faa} ...")
    write_fasta(args.out_faa, reps, flags)


if __name__ == "__main__":
    main()
