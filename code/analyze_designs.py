#!/usr/bin/env python3
"""Summarise a ProteinMPNN FASTA: distinct sequences, recovery, composition.

Usage:
    python analyze_designs.py out/seqs/6syi.fa [--csv designs.csv]

The first record in a ProteinMPNN FASTA is the input sequence; every record
after it is a design, with score, global_score and seq_recovery in its header.
"""
import argparse
import csv
import re
from collections import Counter

KD = {  # Kyte-Doolittle hydropathy
    "A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
    "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
    "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2,
}
ALIPHATIC = set("ILVFM")
CHARGE = {"D": -1, "E": -1, "K": 1, "R": 1}


def read_fasta(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            line = line.rstrip()
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(buf)
                name, buf = line[1:], []
            elif line:
                buf.append(line)
    if name is not None:
        yield name, "".join(buf)


def parse_header(header):
    out = {}
    for key in ("score", "global_score", "seq_recovery", "T", "sample"):
        m = re.search(rf"{key}=([-\d.]+)", header)
        if m:
            out[key] = float(m.group(1))
    return out


def gravy(seq):
    return sum(KD.get(c, 0.0) for c in seq) / len(seq) if seq else 0.0


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fasta")
    ap.add_argument("--csv", help="write a per-design table here")
    args = ap.parse_args()

    records = list(read_fasta(args.fasta))
    if not records:
        raise SystemExit("empty FASTA")

    native = records[0][1].split("/")[0]
    designs = []
    for header, seq in records[1:]:
        seq = seq.split("/")[0]
        row = parse_header(header)
        row["sequence"] = seq
        row["gravy"] = round(gravy(seq), 3)
        row["net_charge"] = sum(CHARGE.get(c, 0) for c in seq)
        row["aliphatic_frac"] = round(
            sum(c in ALIPHATIC for c in seq) / len(seq), 3)
        designs.append(row)

    counts = Counter(d["sequence"] for d in designs)
    print(f"native            : {native}  ({len(native)} aa)")
    print(f"designs           : {len(designs)}")
    print(f"distinct sequences: {len(counts)}")
    if designs and "seq_recovery" in designs[0]:
        rec = [d["seq_recovery"] for d in designs if "seq_recovery" in d]
        print(f"mean recovery     : {sum(rec)/len(rec):.3f}")

    by_t = {}
    for d in designs:
        by_t.setdefault(d.get("T"), []).append(d["sequence"])
    for t in sorted(by_t, key=lambda x: (x is None, x)):
        seqs = by_t[t]
        print(f"  T={t}: {len(seqs)} designs, {len(set(seqs))} distinct")

    print("\nmost frequent designs:")
    for seq, n in counts.most_common(10):
        print(f"  {seq}  x{n}")

    if args.csv:
        fields = ["sequence", "T", "score", "global_score", "seq_recovery",
                  "gravy", "net_charge", "aliphatic_frac"]
        with open(args.csv, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=fields, extrasaction="ignore")
            w.writeheader()
            w.writerows(designs)
        print(f"\nwrote {args.csv}")


if __name__ == "__main__":
    main()
