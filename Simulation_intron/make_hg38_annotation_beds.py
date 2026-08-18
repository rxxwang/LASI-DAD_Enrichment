#!/usr/bin/env python3
"""Create BED3 annotation sets from a GENCODE GTF.

Outputs:
  protein_coding_intron.bed  introns of protein_coding transcripts
  lncRNA_intron.bed          introns of lncRNA transcripts
  exon1_CDS.bed              CDS portions annotated as transcript exon 1
  CDS.bed                    CDS portions of protein_coding transcripts, excluding exon 1
  RNA_exon.bed               exons of non-protein_coding transcripts
  UTR5.bed                   5-prime UTR of protein_coding transcripts
  UTR3.bed                   3-prime UTR of protein_coding transcripts
  Promoter.bed               transcript TSS windows (all transcript types)
  Enhancer.bed               normalized external enhancer BED, when supplied

All outputs are 0-based, half-open, sorted, and duplicate-free BED3 files.
"""

from __future__ import annotations

import argparse
import gzip
import os
from pathlib import Path
import sqlite3
import subprocess
import tempfile


CATEGORIES = (
    "protein_coding_intron",
    "lncRNA_intron",
    "exon1_CDS",
    "CDS",
    "RNA_exon",
    "UTR5",
    "UTR3",
    "Promoter",
    "Enhancer",
)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Generate hg38 BED3 annotation files from a GENCODE GTF."
    )
    parser.add_argument("gtf", type=Path, help="GENCODE GTF or GTF.gz")
    parser.add_argument(
        "--chrom-sizes",
        required=True,
        type=Path,
        help="BEDTools/UCSC chromosome sizes file for the same assembly",
    )
    parser.add_argument(
        "--outdir", type=Path, default=Path("annotation_beds"), help="Output directory"
    )
    parser.add_argument(
        "--promoter-upstream",
        type=int,
        default=2000,
        help="Bases upstream of each transcript TSS (default: 2000)",
    )
    parser.add_argument(
        "--promoter-downstream",
        type=int,
        default=200,
        help="Bases downstream of each transcript TSS (default: 200)",
    )
    parser.add_argument(
        "--enhancer-bed",
        type=Path,
        help="Optional hg38 enhancer BED/BED.gz; its first 3 columns become Enhancer.bed",
    )
    return parser.parse_args()


def open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")
    return path.open("rt")


def parse_attributes(text: str) -> dict[str, str]:
    attributes: dict[str, str] = {}
    for item in text.strip().rstrip(";").split(";"):
        item = item.strip()
        if not item:
            continue
        fields = item.split(None, 1)
        if len(fields) == 2:
            attributes[fields[0]] = fields[1].strip().strip('"')
    return attributes


def load_chrom_sizes(path: Path) -> dict[str, int]:
    sizes: dict[str, int] = {}
    with path.open() as handle:
        for line in handle:
            if not line.strip() or line.startswith("#"):
                continue
            chrom, size, *_ = line.split()
            sizes[chrom] = int(size)
    if not sizes:
        raise ValueError(f"No chromosome sizes found in {path}")
    return sizes


def write_bed(handle, chrom: str, start: int, end: int) -> None:
    if start < end:
        handle.write(f"{chrom}\t{start}\t{end}\n")


def finish_bed(source: Path, destination: Path) -> None:
    """Use system sort so large annotation files do not have to fit in RAM."""
    env = os.environ.copy()
    env["LC_ALL"] = "C"
    subprocess.run(
        [
            "sort",
            "-u",
            "-k1,1",
            "-k2,2n",
            "-k3,3n",
            str(source),
            "-o",
            str(destination),
        ],
        check=True,
        env=env,
    )


def emit_introns(connection: sqlite3.Connection, handles: dict[str, object]) -> None:
    cursor = connection.execute(
        """
        SELECT transcript_id, chrom, start0, end0, strand, biotype
        FROM exons
        ORDER BY transcript_id, start0, end0
        """
    )

    previous_tid = None
    previous_chrom = None
    previous_end = None
    previous_biotype = None

    for tid, chrom, start0, end0, strand, biotype in cursor:
        if tid == previous_tid and chrom == previous_chrom:
            category = (
                "protein_coding_intron"
                if biotype == "protein_coding"
                else "lncRNA_intron"
            )
            write_bed(handles[category], chrom, previous_end, start0)

        previous_tid = tid
        previous_chrom = chrom
        previous_end = end0
        previous_biotype = biotype


def emit_utrs(connection: sqlite3.Connection, handles: dict[str, object]) -> None:
    cursor = connection.execute(
        """
        SELECT u.chrom, u.start0, u.end0, u.strand, u.transcript_id,
               b.min_cds_start0, b.max_cds_end0
        FROM utrs AS u
        JOIN cds_bounds AS b USING (transcript_id)
        """
    )

    for chrom, start0, end0, strand, tid, min_cds_start0, max_cds_end0 in cursor:
        if end0 <= min_cds_start0:
            category = "UTR5" if strand == "+" else "UTR3"
        elif start0 >= max_cds_end0:
            category = "UTR3" if strand == "+" else "UTR5"
        else:
            raise ValueError(
                f"UTR overlaps CDS boundaries for transcript {tid}: "
                f"{chrom}:{start0}-{end0}"
            )
        write_bed(handles[category], chrom, start0, end0)


def normalize_enhancers(
    enhancer_bed: Path | None,
    chrom_sizes: dict[str, int],
    handle,
) -> None:
    if enhancer_bed is None:
        return
    with open_text(enhancer_bed) as source:
        for line_number, line in enumerate(source, start=1):
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            fields = line.rstrip().split("\t")
            if len(fields) < 3:
                raise ValueError(
                    f"Enhancer BED line {line_number} has fewer than 3 columns"
                )
            chrom = fields[0]
            if chrom not in chrom_sizes:
                continue
            start0, end0 = int(fields[1]), int(fields[2])
            start0 = max(0, start0)
            end0 = min(chrom_sizes[chrom], end0)
            write_bed(handle, chrom, start0, end0)


def main() -> None:
    args = parse_args()
    if args.promoter_upstream < 0 or args.promoter_downstream < 0:
        raise ValueError("Promoter distances must be non-negative")

    chrom_sizes = load_chrom_sizes(args.chrom_sizes)
    args.outdir.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="gencode_bed_") as temporary_directory:
        tempdir = Path(temporary_directory)
        raw_paths = {category: tempdir / f"{category}.unsorted.bed" for category in CATEGORIES}
        handles = {category: path.open("wt") for category, path in raw_paths.items()}

        database = sqlite3.connect(tempdir / "features.sqlite")
        database.executescript(
            """
            PRAGMA synchronous = OFF;
            PRAGMA journal_mode = OFF;
            CREATE TABLE exons (
                transcript_id TEXT,
                chrom TEXT,
                start0 INTEGER,
                end0 INTEGER,
                strand TEXT,
                biotype TEXT
            );
            CREATE TABLE utrs (
                transcript_id TEXT,
                chrom TEXT,
                start0 INTEGER,
                end0 INTEGER,
                strand TEXT
            );
            CREATE TABLE cds_bounds (
                transcript_id TEXT PRIMARY KEY,
                min_cds_start0 INTEGER,
                max_cds_end0 INTEGER
            );
            """
        )

        with open_text(args.gtf) as gtf:
            for line_number, line in enumerate(gtf, start=1):
                if not line.strip() or line.startswith("#"):
                    continue
                fields = line.rstrip("\n").split("\t")
                if len(fields) != 9:
                    raise ValueError(f"Malformed GTF line {line_number}")

                chrom, _, feature, start, end, _, strand, _, attribute_text = fields
                if chrom not in chrom_sizes:
                    continue
                if 'tag "basic"' not in attribute_text:
                    continue

                start0 = int(start) - 1
                end0 = int(end)
                attributes = parse_attributes(attribute_text)
                tid = attributes.get("transcript_id")
                transcript_type = attributes.get("transcript_type")

                if feature == "transcript" and tid:
                    if strand == "+":
                        tss = start0
                        promoter_start = tss - args.promoter_upstream
                        promoter_end = tss + args.promoter_downstream
                    elif strand == "-":
                        tss = end0
                        promoter_start = tss - args.promoter_downstream
                        promoter_end = tss + args.promoter_upstream
                    else:
                        continue
                    promoter_start = max(0, promoter_start)
                    promoter_end = min(chrom_sizes[chrom], promoter_end)
                    write_bed(handles["Promoter"], chrom, promoter_start, promoter_end)

                elif feature == "exon" and tid:
                    if transcript_type in {"protein_coding", "lncRNA"}:
                        database.execute(
                            "INSERT INTO exons VALUES (?, ?, ?, ?, ?, ?)",
                            (tid, chrom, start0, end0, strand, transcript_type),
                        )
                    if transcript_type != "protein_coding":
                        write_bed(handles["RNA_exon"], chrom, start0, end0)

                elif feature == "CDS" and tid and transcript_type == "protein_coding":
                    if attributes.get("exon_number") == "1":
                        write_bed(handles["exon1_CDS"], chrom, start0, end0)
                    else:
                        write_bed(handles["CDS"], chrom, start0, end0)
                    database.execute(
                        """
                        INSERT INTO cds_bounds VALUES (?, ?, ?)
                        ON CONFLICT(transcript_id) DO UPDATE SET
                            min_cds_start0 = min(min_cds_start0, excluded.min_cds_start0),
                            max_cds_end0 = max(max_cds_end0, excluded.max_cds_end0)
                        """,
                        (tid, start0, end0),
                    )

                elif feature == "UTR" and tid and transcript_type == "protein_coding":
                    database.execute(
                        "INSERT INTO utrs VALUES (?, ?, ?, ?, ?)",
                        (tid, chrom, start0, end0, strand),
                    )

        database.commit()
        database.execute("CREATE INDEX exon_order ON exons(transcript_id, start0, end0)")
        database.execute("CREATE INDEX utr_tid ON utrs(transcript_id)")
        database.commit()

        emit_introns(database, handles)
        emit_utrs(database, handles)
        normalize_enhancers(args.enhancer_bed, chrom_sizes, handles["Enhancer"])
        database.close()

        for handle in handles.values():
            handle.close()

        for category in CATEGORIES:
            if category == "Enhancer" and args.enhancer_bed is None:
                continue
            finish_bed(raw_paths[category], args.outdir / f"{category}.bed")

    print(f"Wrote BED3 files to {args.outdir.resolve()}")


if __name__ == "__main__":
    main()
