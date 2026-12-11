#!/usr/bin/env python3
"""Parse FASTA sequence files and report length, GC content, and composition."""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
import sys
from typing import Iterator, Sequence, TextIO


CANONICAL_DNA_BASES = ("A", "C", "G", "T")


@dataclass(frozen=True)
class SequenceRecord:
    """A single parsed FASTA record."""

    seq_id: str
    description: str
    sequence: str


@dataclass(frozen=True)
class SequenceStats:
    """Summary metrics computed for one sequence or an aggregate."""

    seq_id: str
    description: str
    length: int
    gc_count: int
    gc_percent: float
    composition: dict[str, int]


def parse_fasta(handle: TextIO) -> Iterator[SequenceRecord]:
    """Yield SequenceRecord entries from an open FASTA text stream.

    Handles multi-line sequences, blank lines, and Windows/Unix line endings.
    Normalizes sequence characters to uppercase and strips internal whitespace.
    """
    seq_id: str | None = None
    description = ""
    chunks: list[str] = []

    for line_num, raw_line in enumerate(handle, start=1):
        line = raw_line.strip()
        if not line:
            continue

        if line.startswith(">"):
            if seq_id is not None:
                yield SequenceRecord(
                    seq_id=seq_id,
                    description=description,
                    sequence="".join(chunks),
                )
            header = line[1:].strip()
            if not header:
                raise ValueError(f"Line {line_num}: empty FASTA header '>'")
            parts = header.split(maxsplit=1)
            seq_id = parts[0]
            description = parts[1] if len(parts) > 1 else ""
            chunks = []
        else:
            if seq_id is None:
                raise ValueError(
                    f"Line {line_num}: sequence data encountered before first '>' header"
                )
            cleaned = "".join(line.split()).upper()
            chunks.append(cleaned)

    if seq_id is not None:
        yield SequenceRecord(
            seq_id=seq_id,
            description=description,
            sequence="".join(chunks),
        )


def compute_stats(seq_id: str, description: str, sequence: str) -> SequenceStats:
    """Compute length, GC content, and base composition for a sequence."""
    normalized = sequence.upper()
    counts = Counter(normalized)
    length = len(normalized)
    gc_count = counts.get("G", 0) + counts.get("C", 0)
    gc_percent = (gc_count / length * 100.0) if length > 0 else 0.0

    composition: dict[str, int] = {base: counts.get(base, 0) for base in CANONICAL_DNA_BASES}
    for symbol in sorted(counts):
        if symbol not in composition:
            composition[symbol] = counts[symbol]

    return SequenceStats(
        seq_id=seq_id,
        description=description,
        length=length,
        gc_count=gc_count,
        gc_percent=gc_percent,
        composition=composition,
    )


def analyze_fasta_file(path: Path) -> tuple[list[SequenceStats], SequenceStats]:
    """Parse a FASTA file and return per-sequence stats plus overall summary."""
    with path.open("r", encoding="utf-8") as handle:
        records = list(parse_fasta(handle))

    if not records:
        raise ValueError(f"No FASTA records found in '{path}'")

    per_sequence = [
        compute_stats(record.seq_id, record.description, record.sequence)
        for record in records
    ]

    total_counts: Counter[str] = Counter()
    total_length = 0
    for stats in per_sequence:
        total_length += stats.length
        total_counts.update(stats.composition)

    total_gc = total_counts.get("G", 0) + total_counts.get("C", 0)
    total_gc_pct = (total_gc / total_length * 100.0) if total_length > 0 else 0.0
    total_composition: dict[str, int] = {
        base: total_counts.get(base, 0) for base in CANONICAL_DNA_BASES
    }
    for symbol in sorted(total_counts):
        if symbol not in total_composition and total_counts[symbol] > 0:
            total_composition[symbol] = total_counts[symbol]

    summary = SequenceStats(
        seq_id="TOTAL",
        description=f"{len(per_sequence)} sequence(s)",
        length=total_length,
        gc_count=total_gc,
        gc_percent=total_gc_pct,
        composition=total_composition,
    )
    return per_sequence, summary


def _format_composition(stats: SequenceStats) -> str:
    """Format base counts and percentages on readable lines."""
    lines = []
    for base, count in stats.composition.items():
        pct = (count / stats.length * 100.0) if stats.length > 0 else 0.0
        lines.append(f"    {base}: {count:>8,d} ({pct:6.2f}%)")
    return "\n".join(lines)


def format_report(
    source_name: str,
    per_sequence: Sequence[SequenceStats],
    summary: SequenceStats,
) -> str:
    """Render a human-readable report for the analyzed FASTA file."""
    out: list[str] = [
        f"FASTA Sequence Report: {source_name}",
        "=" * 72,
        f"Sequences found: {len(per_sequence)}",
        "",
    ]

    for idx, stats in enumerate(per_sequence, start=1):
        header = f"[{idx}] {stats.seq_id}"
        if stats.description:
            header = f"{header} - {stats.description}"
        out.append(header)
        out.append(f"  Length     : {stats.length:,d} bp")
        out.append(f"  GC content : {stats.gc_percent:.2f}% ({stats.gc_count:,d} G+C)")
        out.append("  Composition:")
        out.append(_format_composition(stats))
        out.append("")

    out.append("-" * 72)
    out.append(f"Summary ({summary.description})")
    out.append(f"  Total length : {summary.length:,d} bp")
    out.append(
        f"  Overall GC   : {summary.gc_percent:.2f}% ({summary.gc_count:,d} G+C)"
    )
    out.append("  Composition  :")
    out.append(_format_composition(summary))
    return "\n".join(out) + "\n"


def build_arg_parser() -> argparse.ArgumentParser:
    """Construct the CLI argument parser."""
    parser = argparse.ArgumentParser(
        description="Report sequence length, GC content, and base composition for a FASTA file."
    )
    parser.add_argument(
        "fasta_file",
        type=Path,
        help="Path to the input FASTA file (.fasta, .fa, .fna, etc.)",
    )
    parser.add_argument(
        "-o",
        "--output",
        type=Path,
        default=None,
        help="Optional path to write the report (prints to stdout if omitted).",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """CLI entrypoint."""
    parser = build_arg_parser()
    args = parser.parse_args(argv)

    if not args.fasta_file.is_file():
        print(f"Error: file not found: {args.fasta_file}", file=sys.stderr)
        return 1

    try:
        per_sequence, summary = analyze_fasta_file(args.fasta_file)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1

    report = format_report(args.fasta_file.name, per_sequence, summary)
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(report, encoding="utf-8")
    else:
        sys.stdout.write(report)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
