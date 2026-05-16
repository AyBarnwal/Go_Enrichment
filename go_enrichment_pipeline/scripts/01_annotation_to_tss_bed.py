#!/usr/bin/env python3
"""Convert the human gene annotation table to one-base TSS BED records."""

from __future__ import annotations

import argparse
import csv
import gzip
import sys


def normalize_chromosome(chromosome: str) -> str:
    chromosome = chromosome.strip()
    if chromosome in {"MT", "M"}:
        return "chrM"
    if chromosome.startswith("chr"):
        return chromosome
    return f"chr{chromosome}"


def normalize_strand(strand: str) -> str:
    strand = strand.strip()
    if strand in {"1", "+", "+1"}:
        return "+"
    if strand in {"-1", "-"}:
        return "-"
    raise ValueError(f"Unknown strand value: {strand!r}")


def open_text(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", newline="")
    return open(path, "rt", newline="")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--annotation", required=True, help="human_gene_annotation.tsv.gz")
    parser.add_argument("--out-bed", required=True, help="Output TSS BED file")
    parser.add_argument(
        "--drop-nonstandard",
        action="store_true",
        help="Keep only chr1-22, chrX, chrY, and chrM.",
    )
    args = parser.parse_args()

    standard = {f"chr{i}" for i in range(1, 23)} | {"chrX", "chrY", "chrM"}
    seen: set[tuple[str, int, str, str]] = set()
    rows_written = 0

    with open_text(args.annotation) as handle, open(args.out_bed, "w", newline="") as out:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {
            "chromosome_name",
            "strand",
            "external_gene_name",
            "transcription_start_site",
        }
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise SystemExit(f"Missing required columns: {', '.join(sorted(missing))}")

        writer = csv.writer(out, delimiter="\t", lineterminator="\n")
        for row in reader:
            gene = row["external_gene_name"].strip()
            if not gene:
                gene = row.get("ensembl_gene_id", "").strip()
            if not gene:
                continue

            chrom = normalize_chromosome(row["chromosome_name"])
            if args.drop_nonstandard and chrom not in standard:
                continue

            start = int(row["transcription_start_site"])
            end = start + 1
            strand = normalize_strand(row["strand"])
            key = (chrom, start, strand, gene)
            if key in seen:
                continue
            seen.add(key)

            name = f"{chrom}@{start}-{end}|{gene}"
            writer.writerow([chrom, start, end, name, ".", strand])
            rows_written += 1

    print(f"Wrote {rows_written} TSS BED records to {args.out_bed}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
