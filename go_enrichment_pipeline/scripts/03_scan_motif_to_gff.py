#!/usr/bin/env python3
"""Scan FASTA records for a motif and write simple GFF hits."""

from __future__ import annotations

import argparse
import re
import sys


def fasta_records(path: str):
    name = None
    chunks: list[str] = []

    with open(path, "r") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if not line:
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, "".join(chunks)
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())

    if name is not None:
        yield name, "".join(chunks)


def motif_to_regex(motif: str) -> re.Pattern[str]:
    parts = []
    for char in motif.upper():
        if char == ".":
            parts.append("[ACGTN]")
        elif char in {"A", "C", "G", "T", "N"}:
            parts.append(char)
        else:
            raise ValueError(f"Unsupported motif character: {char!r}")
    return re.compile(f"(?=({''.join(parts)}))", re.IGNORECASE)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--fasta", required=True)
    parser.add_argument("--motif", required=True)
    parser.add_argument("--out-gff", required=True)
    args = parser.parse_args()

    pattern = motif_to_regex(args.motif)
    hit_count = 0
    sequence_count = 0

    with open(args.out_gff, "w") as out:
        out.write("##gff-version 3\n")
        for seqid, sequence in fasta_records(args.fasta):
            sequence_count += 1
            for match in pattern.finditer(sequence):
                motif_hit = match.group(1).upper()
                start = match.start(1) + 1
                end = match.end(1)
                hit_count += 1
                attributes = f"ID=motif_hit_{hit_count};pattern={args.motif};sequence={motif_hit}"
                fields = [
                    seqid,
                    "python_motif_scan",
                    "nucleotide_motif",
                    str(start),
                    str(end),
                    ".",
                    "+",
                    ".",
                    attributes,
                ]
                out.write("\t".join(fields) + "\n")

    print(
        f"Scanned {sequence_count} promoter sequences and wrote {hit_count} motif hits to {args.out_gff}",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
