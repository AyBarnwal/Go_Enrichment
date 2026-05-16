#!/usr/bin/env python3
"""Extract gene symbols from DREG GFF hits produced on promoter FASTA records."""

from __future__ import annotations

import argparse
import csv
import re
import sys


PROMOTER_NAME_RE = re.compile(r"^(?P<locus>[^|]+)\|(?P<gene>[^|]+)")


def parse_gene(seqid: str) -> str:
    match = PROMOTER_NAME_RE.match(seqid)
    if not match:
        raise ValueError(f"Cannot parse gene symbol from sequence id: {seqid!r}")
    gene = match.group("gene").split("::", 1)[0]
    return gene.split("(", 1)[0]


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--dreg-gff", required=True, help="DREG output in GFF format")
    parser.add_argument("--out-tsv", required=True, help="TSV table of motif hits and genes")
    parser.add_argument("--out-genes", required=True, help="Unique gene symbols, one per line")
    args = parser.parse_args()

    genes: set[str] = set()
    hit_count = 0

    with open(args.dreg_gff, "r", newline="") as gff, open(args.out_tsv, "w", newline="") as table:
        writer = csv.writer(table, delimiter="\t", lineterminator="\n")
        writer.writerow(["gene_symbol", "promoter_id", "motif_start", "motif_end", "strand", "attributes"])

        for line in gff:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 9:
                continue

            seqid, _source, _feature, start, end, _score, strand, _phase, attributes = fields[:9]
            gene = parse_gene(seqid)
            genes.add(gene)
            hit_count += 1
            writer.writerow([gene, seqid, start, end, strand, attributes])

    with open(args.out_genes, "w", newline="") as out:
        for gene in sorted(genes):
            out.write(f"{gene}\n")

    print(f"Parsed {hit_count} DREG hits across {len(genes)} genes", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
