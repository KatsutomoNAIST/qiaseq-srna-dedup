#!/usr/bin/env python3

from __future__ import annotations

import argparse
import contextlib
import gzip
import json
import shutil
import sqlite3
import subprocess
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterator

import pysam


@dataclass
class FastqRecord:
    name: str
    sequence: str
    quality: str


@dataclass
class PipelinePaths:
    workdir: Path
    logs: Path
    trimmed: Path
    synthetic: Path
    temporary: Path
    extracted_fastq: Path
    unsorted_bam: Path
    sorted_bam: Path
    dedup_bam: Path
    sqlite_database: Path


def open_fastq(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt")

    return path.open("rt", encoding="utf-8")


def read_fastq(path: Path) -> Iterator[FastqRecord]:
    with open_fastq(path) as handle:
        while True:
            header = handle.readline()

            if not header:
                break

            sequence = handle.readline().rstrip("\r\n")
            plus = handle.readline().rstrip("\r\n")
            quality = handle.readline().rstrip("\r\n")
            header = header.rstrip("\r\n")

            if not quality:
                raise RuntimeError(f"Truncated FASTQ record in {path}")

            if not header.startswith("@"):
                raise RuntimeError(f"Invalid FASTQ header: {header}")

            if not plus.startswith("+"):
                raise RuntimeError(f"Invalid FASTQ plus line for {header}")

            if len(sequence) != len(quality):
                raise RuntimeError(
                    f"Sequence/quality length mismatch for {header}: "
                    f"{len(sequence)} versus {len(quality)}"
                )

            yield FastqRecord(
                name=header[1:].split()[0],
                sequence=sequence.upper(),
                quality=quality,
            )


def count_fastq_reads(path: Path) -> int:
    lines = 0

    with open_fastq(path) as handle:
        for _ in handle:
            lines += 1

    if lines % 4 != 0:
        raise RuntimeError(
            f"FASTQ line count is not divisible by four: {path}"
        )

    return lines // 4


def require_executable(name: str) -> str:
    executable = shutil.which(name)

    if executable is None:
        raise RuntimeError(
            f"Required executable is not available in PATH: {name}"
        )

    return executable


def run_logged(
    command: list[str],
    log_path: Path,
) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)

    with log_path.open("ab") as log:
        log.write(
            ("COMMAND: " + " ".join(command) + "\n").encode()
        )

        subprocess.run(
            command,
            check=True,
            stdout=log,
            stderr=log,
        )


def remove_sqlite_files(database_path: Path) -> None:
    for suffix in ("", "-wal", "-shm"):
        candidate = Path(str(database_path) + suffix)

        if candidate.exists():
            candidate.unlink()


def create_sqlite_database(
    connection: sqlite3.Connection,
) -> None:
    connection.execute("PRAGMA journal_mode=WAL")
    connection.execute("PRAGMA synchronous=NORMAL")
    connection.execute("PRAGMA temp_store=FILE")

    connection.execute(
        """
        CREATE TABLE sequence_positions (
            sequence TEXT PRIMARY KEY,
            synthetic_start INTEGER NOT NULL
        )
        """
    )


def assign_synthetic_coordinates(
    connection: sqlite3.Connection,
    input_fastq: Path,
    spacing: int,
) -> tuple[int, int]:
    total_reads = 0
    unique_sequences = 0

    sql = """
    INSERT OR IGNORE INTO sequence_positions(
        sequence,
        synthetic_start
    )
    VALUES (?, ?)
    """

    for record in read_fastq(input_fastq):
        synthetic_start = unique_sequences * spacing

        cursor = connection.execute(
            sql,
            (
                record.sequence,
                synthetic_start,
            ),
        )

        if cursor.rowcount == 1:
            unique_sequences += 1

        total_reads += 1

        if total_reads % 100000 == 0:
            connection.commit()

            print(
                f"First pass: {total_reads:,} reads; "
                f"{unique_sequences:,} unique insert sequences",
                file=sys.stderr,
                flush=True,
            )

    connection.commit()

    return total_reads, unique_sequences


def write_synthetic_bam(
    connection: sqlite3.Connection,
    input_fastq: Path,
    output_bam: Path,
    reference_length: int,
) -> int:
    bam_header = {
        "HD": {
            "VN": "1.6",
            "SO": "unsorted",
        },
        "SQ": [
            {
                "SN": "synthetic_insert_reference",
                "LN": reference_length,
            }
        ],
    }

    lookup = connection.cursor()
    records_written = 0

    with pysam.AlignmentFile(
        str(output_bam),
        "wb",
        header=bam_header,
    ) as bam_output:
        for record in read_fastq(input_fastq):
            result = lookup.execute(
                """
                SELECT synthetic_start
                FROM sequence_positions
                WHERE sequence = ?
                """,
                (record.sequence,),
            ).fetchone()

            if result is None:
                raise RuntimeError(
                    "Synthetic coordinate lookup failed for sequence: "
                    f"{record.sequence}"
                )

            alignment = pysam.AlignedSegment()
            alignment.query_name = record.name
            alignment.query_sequence = record.sequence
            alignment.flag = 0
            alignment.reference_id = 0
            alignment.reference_start = result[0]
            alignment.mapping_quality = 255
            alignment.cigar = [(0, len(record.sequence))]
            alignment.query_qualities = (
                pysam.qualitystring_to_array(record.quality)
            )

            bam_output.write(alignment)

            records_written += 1

            if records_written % 100000 == 0:
                print(
                    f"Second pass: wrote "
                    f"{records_written:,} BAM records",
                    file=sys.stderr,
                    flush=True,
                )

    return records_written


def make_synthetic_bam(
    input_fastq: Path,
    output_bam: Path,
    database_path: Path,
    spacing: int,
    log_path: Path,
) -> tuple[int, int]:
    if spacing <= 30:
        raise ValueError(
            "Synthetic-coordinate spacing must be greater "
            "than the maximum retained insert length"
        )

    remove_sqlite_files(database_path)

    connection = sqlite3.connect(str(database_path))

    try:
        create_sqlite_database(connection)

        with log_path.open("w") as log:
            with contextlib.redirect_stderr(log):
                input_reads, unique_sequences = (
                    assign_synthetic_coordinates(
                        connection,
                        input_fastq,
                        spacing,
                    )
                )

                reference_length = (
                    unique_sequences * spacing
                    + spacing
                )

                records_written = write_synthetic_bam(
                    connection,
                    input_fastq,
                    output_bam,
                    reference_length,
                )

                print(
                    f"Number of input reads\t{input_reads}",
                    file=sys.stderr,
                )

                print(
                    "Number of unique insert sequences\t"
                    f"{unique_sequences}",
                    file=sys.stderr,
                )

                print(
                    f"Synthetic coordinate spacing\t{spacing}",
                    file=sys.stderr,
                )

                print(
                    "Synthetic reference length\t"
                    f"{reference_length}",
                    file=sys.stderr,
                )

                print(
                    "Number of BAM records written\t"
                    f"{records_written}",
                    file=sys.stderr,
                )

    finally:
        connection.close()
        remove_sqlite_files(database_path)

    if records_written != input_reads:
        raise RuntimeError(
            "FASTQ-to-BAM record-count mismatch: "
            f"{input_reads} input reads versus "
            f"{records_written} BAM records"
        )

    return input_reads, unique_sequences


def extract_umi_and_filter(
    raw_fastq: Path,
    output_fastq: Path,
    log_path: Path,
    adapter: str,
    adapter_substitutions: int,
    umi_length: int,
    min_length: int,
    max_length: int,
) -> None:
    regex = (
        f".+(?P<discard_1>{adapter})"
        f"{{s<={adapter_substitutions}}}"
        f"(?P<umi_1>.{{{umi_length}}})"
        f"(?P<discard_2>.*)"
    )

    output_fastq.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with log_path.open("wb") as log:
        umi_process = subprocess.Popen(
            [
                "umi_tools",
                "extract",
                "--extract-method=regex",
                "--log2stderr",
                f"--bc-pattern={regex}",
                f"--stdin={raw_fastq}",
                "--stdout=/dev/stdout",
            ],
            stdout=subprocess.PIPE,
            stderr=log,
        )

        if umi_process.stdout is None:
            raise RuntimeError(
                "Failed to create UMI-tools output pipe"
            )

        cutadapt_process = subprocess.Popen(
            [
                "cutadapt",
                "-m",
                str(min_length),
                "-M",
                str(max_length),
                "-o",
                str(output_fastq),
                "-",
            ],
            stdin=umi_process.stdout,
            stdout=log,
            stderr=log,
        )

        umi_process.stdout.close()

        cutadapt_returncode = cutadapt_process.wait()
        umi_returncode = umi_process.wait()

    if umi_returncode != 0:
        raise subprocess.CalledProcessError(
            umi_returncode,
            "umi_tools extract",
        )

    if cutadapt_returncode != 0:
        raise subprocess.CalledProcessError(
            cutadapt_returncode,
            "cutadapt",
        )


def convert_bam_to_fastq(
    input_bam: Path,
    output_fastq: Path,
    threads: int,
    log_path: Path,
) -> None:
    output_fastq.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    with output_fastq.open("wb") as output_handle:
        gzip_process = subprocess.Popen(
            ["gzip"],
            stdin=subprocess.PIPE,
            stdout=output_handle,
        )

        if gzip_process.stdin is None:
            raise RuntimeError("Failed to create gzip input pipe")

        with log_path.open("wb") as log:
            samtools_process = subprocess.Popen(
                [
                    "samtools",
                    "fastq",
                    "-@",
                    str(threads),
                    str(input_bam),
                ],
                stdout=gzip_process.stdin,
                stderr=log,
            )

            samtools_returncode = samtools_process.wait()

        gzip_process.stdin.close()
        gzip_returncode = gzip_process.wait()

    if samtools_returncode != 0:
        raise subprocess.CalledProcessError(
            samtools_returncode,
            "samtools fastq",
        )

    if gzip_returncode != 0:
        raise subprocess.CalledProcessError(
            gzip_returncode,
            "gzip",
        )


def build_paths(
    workdir: Path,
    sample: str,
    min_length: int,
    max_length: int,
) -> PipelinePaths:
    logs = workdir / "logs"
    trimmed = workdir / "trimmed"
    synthetic = workdir / "synthetic"
    temporary = workdir / "tmp"

    for directory in (
        workdir,
        logs,
        trimmed,
        synthetic,
        temporary,
    ):
        directory.mkdir(
            parents=True,
            exist_ok=True,
        )

    return PipelinePaths(
        workdir=workdir,
        logs=logs,
        trimmed=trimmed,
        synthetic=synthetic,
        temporary=temporary,
        extracted_fastq=(
            trimmed
            / f"{sample}.qiaseq.umi."
            f"{min_length}-{max_length}.fq.gz"
        ),
        unsorted_bam=(
            synthetic
            / f"{sample}.synthetic.unsorted.bam"
        ),
        sorted_bam=(
            synthetic
            / f"{sample}.synthetic.sorted.bam"
        ),
        dedup_bam=(
            synthetic
            / f"{sample}.synthetic.dedup.bam"
        ),
        sqlite_database=(
            temporary
            / f"{sample}.synthetic.sqlite"
        ),
    )


def run_pipeline(args: argparse.Namespace) -> dict:
    for executable in (
        "umi_tools",
        "cutadapt",
        "samtools",
        "java",
        "gzip",
    ):
        require_executable(executable)

    input_fastq = args.input.resolve()
    output_fastq = args.output.resolve()
    umicollapse_jar = args.umicollapse_jar.resolve()
    workdir = args.workdir.resolve()

    if not input_fastq.exists():
        raise FileNotFoundError(
            f"Input FASTQ does not exist: {input_fastq}"
        )

    if not umicollapse_jar.exists():
        raise FileNotFoundError(
            "UMICollapse JAR does not exist: "
            f"{umicollapse_jar}"
        )

    if args.min_length > args.max_length:
        raise ValueError(
            "--min-length cannot exceed --max-length"
        )

    if args.spacing <= args.max_length:
        raise ValueError(
            "--spacing must exceed --max-length"
        )

    paths = build_paths(
        workdir,
        args.sample,
        args.min_length,
        args.max_length,
    )

    output_fastq.parent.mkdir(
        parents=True,
        exist_ok=True,
    )

    print("Extracting UMI and filtering insert lengths...")

    extract_umi_and_filter(
        raw_fastq=input_fastq,
        output_fastq=paths.extracted_fastq,
        log_path=(
            paths.logs
            / f"{args.sample}.extract_filter.log"
        ),
        adapter=args.adapter,
        adapter_substitutions=args.adapter_substitutions,
        umi_length=args.umi_length,
        min_length=args.min_length,
        max_length=args.max_length,
    )

    extracted_reads = count_fastq_reads(
        paths.extracted_fastq
    )

    print(
        f"Retained {extracted_reads:,} reads "
        "after extraction and length filtering"
    )

    print("Assigning exact insert sequences to synthetic coordinates...")

    synthetic_input_reads, unique_sequences = (
        make_synthetic_bam(
            input_fastq=paths.extracted_fastq,
            output_bam=paths.unsorted_bam,
            database_path=paths.sqlite_database,
            spacing=args.spacing,
            log_path=(
                paths.logs
                / f"{args.sample}.synthetic_bam.log"
            ),
        )
    )

    if synthetic_input_reads != extracted_reads:
        raise RuntimeError(
            "Extracted FASTQ and synthetic-BAM input "
            "counts do not match"
        )

    print(
        f"Assigned {unique_sequences:,} unique "
        "insert sequences to synthetic coordinates"
    )

    print("Sorting synthetic BAM...")

    run_logged(
        [
            "samtools",
            "sort",
            "-@",
            str(args.threads),
            "-m",
            args.samtools_memory,
            "-T",
            str(
                paths.temporary
                / f"{args.sample}.synthetic.sort"
            ),
            "-o",
            str(paths.sorted_bam),
            str(paths.unsorted_bam),
        ],
        paths.logs
        / f"{args.sample}.samtools_sort.log",
    )

    print("Running UMICollapse...")

    run_logged(
        [
            "java",
            "-Xms4G",
            f"-Xmx{args.java_heap_gb}G",
            f"-Xss{args.java_stack}",
            "--enable-native-access=ALL-UNNAMED",
            "-jar",
            str(umicollapse_jar),
            "bam",
            "--two-pass",
            "-i",
            str(paths.sorted_bam),
            "-o",
            str(paths.dedup_bam),
        ],
        paths.logs
        / f"{args.sample}.umicollapse.log",
    )

    print("Converting deduplicated BAM to FASTQ...")

    convert_bam_to_fastq(
        input_bam=paths.dedup_bam,
        output_fastq=output_fastq,
        threads=args.threads,
        log_path=(
            paths.logs
            / f"{args.sample}.bam_to_fastq.log"
        ),
    )

    deduplicated_reads = count_fastq_reads(
        output_fastq
    )

    summary = {
        "sample": args.sample,
        "input_fastq": str(input_fastq),
        "output_fastq": str(output_fastq),
        "raw_reads": count_fastq_reads(input_fastq),
        "umi_extracted_length_filtered_reads": (
            extracted_reads
        ),
        "unique_insert_sequences": unique_sequences,
        "deduplicated_reads": deduplicated_reads,
        "reads_removed_by_deduplication": (
            extracted_reads - deduplicated_reads
        ),
        "deduplication_retention_fraction": (
            deduplicated_reads / extracted_reads
            if extracted_reads
            else 0
        ),
        "adapter": args.adapter,
        "adapter_substitutions": (
            args.adapter_substitutions
        ),
        "umi_length": args.umi_length,
        "minimum_insert_length": args.min_length,
        "maximum_insert_length": args.max_length,
        "synthetic_coordinate_spacing": args.spacing,
    }

    summary_path = (
        paths.workdir
        / f"{args.sample}.summary.json"
    )

    summary_path.write_text(
        json.dumps(
            summary,
            indent=2,
        )
        + "\n"
    )

    if not args.keep_intermediates:
        for path in (
            paths.unsorted_bam,
            paths.sorted_bam,
            paths.dedup_bam,
        ):
            if path.exists():
                path.unlink()

    print(
        json.dumps(
            summary,
            indent=2,
        )
    )

    return summary


def create_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="qiaseq-srna-dedup",
        description=(
            "Extract QIAseq small-RNA UMIs and deduplicate "
            "by exact insert sequence using synthetic BAM "
            "coordinates and UMICollapse."
        ),
    )

    parser.add_argument(
        "-i",
        "--input",
        required=True,
        type=Path,
        help="Raw single-end FASTQ or FASTQ.GZ",
    )

    parser.add_argument(
        "-o",
        "--output",
        required=True,
        type=Path,
        help="Output deduplicated FASTQ.GZ",
    )

    parser.add_argument(
        "--sample",
        required=True,
        help="Sample identifier used for logs and intermediates",
    )

    parser.add_argument(
        "--workdir",
        required=True,
        type=Path,
        help="Working directory for logs and intermediates",
    )

    parser.add_argument(
        "--umicollapse-jar",
        required=True,
        type=Path,
        help="Path to the UMICollapse JAR",
    )

    parser.add_argument(
        "--adapter",
        default="AACTGTAGGCACCATCAAT",
        help="QIAseq adapter sequence",
    )

    parser.add_argument(
        "--adapter-substitutions",
        type=int,
        default=2,
        help="Maximum adapter substitutions accepted",
    )

    parser.add_argument(
        "--umi-length",
        type=int,
        default=12,
        help="Length of the UMI following the adapter",
    )

    parser.add_argument(
        "--min-length",
        type=int,
        default=18,
        help="Minimum retained insert length",
    )

    parser.add_argument(
        "--max-length",
        type=int,
        default=30,
        help="Maximum retained insert length",
    )

    parser.add_argument(
        "--spacing",
        type=int,
        default=100,
        help=(
            "Distance between synthetic coordinates; "
            "must exceed maximum insert length"
        ),
    )

    parser.add_argument(
        "--threads",
        type=int,
        default=8,
        help="Number of samtools threads",
    )

    parser.add_argument(
        "--samtools-memory",
        default="2G",
        help="Memory per samtools sort thread",
    )

    parser.add_argument(
        "--java-heap-gb",
        type=int,
        default=28,
        help="Maximum Java heap size in GB",
    )

    parser.add_argument(
        "--java-stack",
        default="128M",
        help="Java thread stack size",
    )

    parser.add_argument(
        "--keep-intermediates",
        action="store_true",
        help="Retain synthetic BAM files",
    )

    return parser


def main() -> None:
    parser = create_parser()
    args = parser.parse_args()

    try:
        run_pipeline(args)

    except Exception as error:
        print(
            f"ERROR: {error}",
            file=sys.stderr,
        )

        raise SystemExit(1) from error


if __name__ == "__main__":
    main()
