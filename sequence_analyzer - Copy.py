#!/usr/bin/env python3
"""DNA Sequence Analyzer.

Reads one or more DNA sequences in FASTA format and reports, for each record:
sequence length, nucleotide composition (A, T, G, C), ambiguous-base count
and GC content.

Usage:
    python sequence_analyzer.py data/sequence.fasta
    python sequence_analyzer.py data/sequence.fasta --output results/report.txt
"""
from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

__version__ = "1.0.0"

#: Canonical DNA bases.
CANONICAL_BASES = "ATGC"

#: Canonical bases plus IUPAC ambiguity codes (R, Y, S, W, K, M, B, D, H, V, N).
VALID_DNA = frozenset("ACGTRYSWKMBDHVN")


def read_fasta(path: Path) -> list[tuple[str, str]]:
    """Read one or more FASTA records from ``path``.

    Args:
        path: Location of a FASTA file.

    Returns:
        A list of ``(header, sequence)`` tuples, one per record. Headers have
        the leading ``>`` removed; sequences are upper-cased with whitespace
        stripped and multi-line records joined.

    Raises:
        ValueError: If the file cannot be read, is not valid FASTA, has an
            empty header or record, or contains non-IUPAC DNA symbols.
    """
    records: list[tuple[str, str]] = []
    header: str | None = None
    chunks: list[str] = []

    try:
        lines = Path(path).read_text(encoding="utf-8").splitlines()
    except (OSError, UnicodeDecodeError) as exc:
        raise ValueError(f"Cannot read input file '{path}': {exc}") from exc

    for line_number, raw_line in enumerate(lines, start=1):
        line = raw_line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(chunks)))
            header = line[1:].strip()
            if not header:
                raise ValueError(f"Empty FASTA header at line {line_number}.")
            chunks = []
        else:
            if header is None:
                raise ValueError(
                    f"Sequence data found before the first FASTA header (line {line_number})."
                )
            chunks.append("".join(line.split()).upper())

    if header is not None:
        records.append((header, "".join(chunks)))
    if not records:
        raise ValueError("No FASTA records found. Check that the file uses FASTA format.")

    for record_header, sequence in records:
        if not sequence:
            raise ValueError(f"Record '{record_header}' contains no sequence.")
        invalid = sorted(set(sequence) - VALID_DNA)
        if invalid:
            raise ValueError(
                f"Record '{record_header}' contains unsupported symbols: {', '.join(invalid)}"
            )
    return records


def analyze_sequence(sequence: str) -> dict[str, object]:
    """Compute length, base counts, ambiguity count and GC content.

    Args:
        sequence: An upper-case DNA/IUPAC string.

    Returns:
        A dictionary with the keys ``length``, ``canonical_length``,
        ``ambiguous_count``, ``counts`` (a :class:`~collections.Counter`),
        ``gc_count`` and ``gc_percent``.
    """
    counts = Counter(sequence)
    canonical_length = sum(counts[base] for base in CANONICAL_BASES)
    gc_count = counts["G"] + counts["C"]
    gc_percent = gc_count / canonical_length * 100 if canonical_length else 0.0
    return {
        "length": len(sequence),
        "canonical_length": canonical_length,
        "ambiguous_count": len(sequence) - canonical_length,
        "counts": counts,
        "gc_count": gc_count,
        "gc_percent": gc_percent,
    }


def build_report(records: list[tuple[str, str]], source: str) -> str:
    """Format analysis results for all ``records`` as a plain-text report."""
    lines = [
        "DNA SEQUENCE ANALYSIS REPORT",
        "=" * 30,
        f"Input file: {source}",
        f"Number of FASTA records: {len(records)}",
        "",
    ]
    for index, (header, sequence) in enumerate(records, start=1):
        result = analyze_sequence(sequence)
        counts = result["counts"]
        lines.extend(
            [
                f"Record {index}: {header}",
                f"Total sequence length: {result['length']} bp",
                f"Canonical bases (A/T/G/C): {result['canonical_length']} bp",
                f"Ambiguous bases: {result['ambiguous_count']} bp",
                f"A: {counts['A']}",
                f"T: {counts['T']}",
                f"G: {counts['G']}",
                f"C: {counts['C']}",
                f"GC count: {result['gc_count']}",
                f"GC content: {result['gc_percent']:.2f}%",
                "",
            ]
        )
    lines.extend(
        [
            "Method note:",
            "GC content = (G + C) / (A + T + G + C) x 100.",
            "Ambiguous IUPAC symbols are included in total length but excluded",
            "from the GC percentage denominator.",
        ]
    )
    return "\n".join(lines) + "\n"


def build_parser() -> argparse.ArgumentParser:
    """Create the command-line argument parser."""
    parser = argparse.ArgumentParser(
        prog="sequence_analyzer",
        description="Calculate DNA sequence length, nucleotide composition and GC content from FASTA.",
    )
    parser.add_argument("input_fasta", type=Path, help="path to an input FASTA file")
    parser.add_argument("-o", "--output", type=Path, help="optional path for saving the report")
    parser.add_argument("-V", "--version", action="version", version=f"%(prog)s {__version__}")
    return parser


def main() -> int:
    """Run the command-line interface. Returns a process exit code."""
    args = build_parser().parse_args()
    try:
        records = read_fasta(args.input_fasta)
        report = build_report(records, str(args.input_fasta))
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    print(report, end="")
    if args.output:
        try:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            args.output.write_text(report, encoding="utf-8")
            print(f"Report saved to: {args.output}")
        except OSError as exc:
            print(f"ERROR: Could not save report: {exc}", file=sys.stderr)
            return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
