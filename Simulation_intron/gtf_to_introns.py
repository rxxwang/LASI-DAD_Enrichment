#!/usr/bin/env python3

import gzip
import re
import sys
from collections import defaultdict

gtf_file = sys.argv[1]

def get_attribute(attributes, key):
    match = re.search(r'(?:^|;\s*)' + re.escape(key) + r' "([^"]+)"', attributes)
    return match.group(1) if match else None

open_gtf = gzip.open if gtf_file.endswith(".gz") else open

exons = defaultdict(list)
metadata = {}

with open_gtf(gtf_file, "rt") as handle:
    for line in handle:
        if line.startswith("#"):
            continue

        fields = line.rstrip().split("\t")
        if len(fields) != 9 or fields[2] != "exon":
            continue

        attributes = fields[8]

        # Introns of transcripts explicitly classified as protein_coding
        if get_attribute(attributes, "transcript_type") != "protein_coding":
            continue

        transcript_id = get_attribute(attributes, "transcript_id")
        gene_name = get_attribute(attributes, "gene_name") or "NA"

        if transcript_id is None:
            continue

        chrom = fields[0]
        start = int(fields[3])   # GTF: 1-based inclusive
        end = int(fields[4])
        strand = fields[6]

        exons[transcript_id].append((start, end))
        metadata[transcript_id] = (chrom, strand, gene_name)

for transcript_id, transcript_exons in exons.items():
    transcript_exons = sorted(set(transcript_exons))
    chrom, strand, gene_name = metadata[transcript_id]

    introns = []

    for left_exon, right_exon in zip(
        transcript_exons[:-1], transcript_exons[1:]
    ):
        # Convert the gap between GTF exons to BED coordinates
        bed_start = left_exon[1]
        bed_end = right_exon[0] - 1

        if bed_start < bed_end:
            introns.append((bed_start, bed_end))

    for genomic_index, (start, end) in enumerate(introns):
        # Number introns in 5'-to-3' transcript order
        if strand == "+":
            intron_number = genomic_index + 1
        else:
            intron_number = len(introns) - genomic_index

        name = (
            f"{gene_name}|{transcript_id}|intron_{intron_number}"
        )

        print(
            chrom,
            start,
            end,
            name,
            0,
            strand,
            sep="\t"
        )