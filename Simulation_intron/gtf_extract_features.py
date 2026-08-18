#!/usr/bin/env python3

import argparse
import gzip
import re
import sys
from collections import defaultdict

ATTR_RE = re.compile(r'(?:^|;)\s*(\S+)\s+"?([^";]+)"?')


def parse_attributes(attr_string):
    return dict(ATTR_RE.findall(attr_string))


def open_gtf(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)


def iter_gtf(path, wanted_features):
    with open_gtf(path) as handle:
        for line in handle:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 9 or fields[2] not in wanted_features:
                continue
            yield fields


def emit(chrom, start, end, name, score, strand):
    print(chrom, start, end, name, score, strand, sep="\t")


def do_intron(gtf, biotype):
    exons = defaultdict(list)
    meta = {}
    for fields in iter_gtf(gtf, {"exon"}):
        attrs = parse_attributes(fields[8])
        if attrs.get("transcript_type") != biotype:
            continue
        tx = attrs.get("transcript_id")
        if tx is None:
            continue
        exons[tx].append((int(fields[3]), int(fields[4])))
        meta[tx] = (fields[0], fields[6], attrs.get("gene_name", "NA"))

    for tx, tx_exons in exons.items():
        tx_exons = sorted(set(tx_exons))
        chrom, strand, gene = meta[tx]
        introns = []
        for (a_start, a_end), (b_start, b_end) in zip(tx_exons[:-1], tx_exons[1:]):
            bed_start, bed_end = a_end, b_start - 1
            if bed_start < bed_end:
                introns.append((bed_start, bed_end))
        n = len(introns)
        for i, (start, end) in enumerate(introns):
            num = i + 1 if strand == "+" else n - i
            emit(chrom, start, end, f"{gene}|{tx}|intron_{num}", 0, strand)


def do_cds(gtf):
    for fields in iter_gtf(gtf, {"CDS"}):
        attrs = parse_attributes(fields[8])
        emit(
            fields[0], int(fields[3]) - 1, int(fields[4]),
            f"{attrs.get('gene_name', 'NA')}|{attrs.get('transcript_id', 'NA')}",
            0, fields[6],
        )


def do_exon1_cds(gtf):
    # First *coding* exon per transcript = lowest exon_number among that
    # transcript's CDS records (not necessarily exon_number == 1, since the
    # CDS often starts a few exons into the transcript, after a 5' UTR exon).
    best = {}
    for fields in iter_gtf(gtf, {"CDS"}):
        attrs = parse_attributes(fields[8])
        tx = attrs.get("transcript_id")
        num_str = attrs.get("exon_number")
        if tx is None or num_str is None:
            continue
        num = int(num_str)
        if tx not in best or num < best[tx][0]:
            best[tx] = (num, fields, attrs.get("gene_name", "NA"))

    for tx, (num, fields, gene) in best.items():
        emit(
            fields[0], int(fields[3]) - 1, int(fields[4]),
            f"{gene}|{tx}|cds_exon_{num}", 0, fields[6],
        )


def do_rna_exon(gtf):
    # Exons belonging to transcripts that are NOT protein_coding (lncRNA,
    # miRNA, snoRNA, etc). Note this also sweeps in protein-coding-gene
    # transcript_types other than the exact "protein_coding" label
    # (nonsense_mediated_decay, retained_intron, ...) -- same convention
    # gtf_to_introns.py already used for the protein-coding intron set.
    for fields in iter_gtf(gtf, {"exon"}):
        attrs = parse_attributes(fields[8])
        if attrs.get("transcript_type") == "protein_coding":
            continue
        emit(
            fields[0], int(fields[3]) - 1, int(fields[4]),
            f"{attrs.get('gene_name', 'NA')}|{attrs.get('transcript_id', 'NA')}|{attrs.get('transcript_type', 'NA')}",
            0, fields[6],
        )


def do_utr(gtf, which):
    utrs = defaultdict(list)
    cds_bounds = {}
    meta = {}
    for fields in iter_gtf(gtf, {"UTR", "CDS"}):
        attrs = parse_attributes(fields[8])
        if attrs.get("transcript_type") != "protein_coding":
            continue
        tx = attrs.get("transcript_id")
        if tx is None:
            continue
        start, end = int(fields[3]), int(fields[4])
        meta[tx] = (fields[0], fields[6], attrs.get("gene_name", "NA"))
        if fields[2] == "UTR":
            utrs[tx].append((start, end))
        else:
            lo, hi = cds_bounds.get(tx, (start, end))
            cds_bounds[tx] = (min(lo, start), max(hi, end))

    for tx, segs in utrs.items():
        if tx not in cds_bounds:
            continue
        chrom, strand, gene = meta[tx]
        cds_lo, cds_hi = cds_bounds[tx]
        for start, end in segs:
            upstream_of_cds = end <= cds_lo
            downstream_of_cds = start >= cds_hi
            if strand == "+":
                label = "UTR5" if upstream_of_cds else "UTR3" if downstream_of_cds else None
            else:
                label = "UTR3" if upstream_of_cds else "UTR5" if downstream_of_cds else None
            if label == which:
                emit(chrom, start - 1, end, f"{gene}|{tx}", 0, strand)


def do_promoter(gtf, upstream, downstream):
    for fields in iter_gtf(gtf, {"transcript"}):
        attrs = parse_attributes(fields[8])
        chrom, strand = fields[0], fields[6]
        start, end = int(fields[3]), int(fields[4])
        tss = start if strand == "+" else end
        if strand == "+":
            p_start, p_end = tss - upstream, tss + downstream
        else:
            p_start, p_end = tss - downstream, tss + upstream
        emit(
            chrom, max(p_start - 1, 0), p_end,
            f"{attrs.get('gene_name', 'NA')}|{attrs.get('transcript_id', 'NA')}",
            0, strand,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gtf")
    parser.add_argument(
        "--feature", required=True,
        choices=["intron", "cds", "exon1_cds", "rna_exon", "utr5", "utr3", "promoter"],
    )
    parser.add_argument("--biotype", default="protein_coding", help="for --feature intron")
    parser.add_argument("--upstream", type=int, default=2000, help="for --feature promoter")
    parser.add_argument("--downstream", type=int, default=500, help="for --feature promoter")
    args = parser.parse_args()

    if args.feature == "intron":
        do_intron(args.gtf, args.biotype)
    elif args.feature == "cds":
        do_cds(args.gtf)
    elif args.feature == "exon1_cds":
        do_exon1_cds(args.gtf)
    elif args.feature == "rna_exon":
        do_rna_exon(args.gtf)
    elif args.feature == "utr5":
        do_utr(args.gtf, "UTR5")
    elif args.feature == "utr3":
        do_utr(args.gtf, "UTR3")
    elif args.feature == "promoter":
        do_promoter(args.gtf, args.upstream, args.downstream)


if __name__ == "__main__":
    main()
