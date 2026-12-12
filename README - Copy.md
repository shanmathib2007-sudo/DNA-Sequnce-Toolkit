# 🧬 DNA Sequence Analyzer

[![CI](https://github.com/<your-username>/<your-repo>/actions/workflows/ci.yml/badge.svg)](https://github.com/<your-username>/<your-repo>/actions/workflows/ci.yml)
![Python](https://img.shields.io/badge/python-3.9%2B-blue)
![Dependencies](https://img.shields.io/badge/dependencies-none-brightgreen)
![License](https://img.shields.io/badge/license-MIT-green)

A lightweight, dependency-free Python command-line tool that reads DNA sequences in **FASTA** format and reports **sequence length**, **nucleotide composition (A, T, G, C)**, **ambiguous-base count** and **GC content**.

## Table of Contents

- [Features](#features)
- [Project Structure](#project-structure)
- [Getting Started](#getting-started)
- [Usage](#usage)
- [Sample Output](#sample-output)
- [Methodology](#methodology)
- [Input Validation](#input-validation)
- [Dataset](#dataset)
- [Testing](#testing)
- [Using as a Python Module](#using-as-a-python-module)
- [Roadmap](#roadmap)
- [License](#license)

## Features

- Parses single- and multi-record FASTA files (multi-line sequences, blank lines and lowercase are handled)
- Counts A, T, G and C and calculates GC content per record
- Supports IUPAC ambiguity codes (`R Y S W K M B D H V N`) without distorting GC%
- Clear error messages for malformed input; non-zero exit code on failure
- Optional report export to a text file
- Pure Python standard library, with unit tests and CI

## Project Structure

```text
.
├── sequence_analyzer.py        # Analyzer script / importable module
├── data/
│   └── sequence.fasta          # Sample input (140 nt, NCBI RefSeq excerpt)
├── results/
│   └── sample_report.txt       # Report generated from the sample input
├── tests/
│   └── test_sequence_analyzer.py
├── .github/workflows/ci.yml    # Automated tests on every push / PR
├── LICENSE
└── README.md
```

## Getting Started

**Requirements:** Python 3.9 or newer. No third-party packages are needed.

```bash
git clone https://github.com/<your-username>/<your-repo>.git
cd <your-repo>
```

## Usage

```bash
python sequence_analyzer.py <input.fasta> [--output <report.txt>]
```

| Argument | Description |
|----------|-------------|
| `input_fasta` | Path to the input FASTA file (required) |
| `-o`, `--output` | Save the report to this path (parent folders are created if needed) |
| `-V`, `--version` | Show the version and exit |
| `-h`, `--help` | Show help and exit |

**Examples**

```bash
# Print the report to the terminal
python sequence_analyzer.py data/sequence.fasta

# Also save the report to a file
python sequence_analyzer.py data/sequence.fasta --output results/sample_report.txt

# Analyze your own FASTA file
python sequence_analyzer.py my_genes.fasta -o results/my_genes_report.txt
```

## Sample Output

```text
DNA SEQUENCE ANALYSIS REPORT
==============================
Input file: data/sequence.fasta
Number of FASTA records: 1

Record 1: NC_012920.1_sample Homo sapiens mitochondrion; first 140 nucleotides of RefSeq record
Total sequence length: 140 bp
Canonical bases (A/T/G/C): 140 bp
Ambiguous bases: 0 bp
A: 28
T: 39
G: 36
C: 37
GC count: 73
GC content: 52.14%
```

The full report is stored in [`results/sample_report.txt`](results/sample_report.txt).

## Methodology

| Metric | Definition |
|--------|------------|
| Total length | Number of nucleotide symbols in the record |
| Base counts | Occurrences of A, T, G and C |
| Ambiguous bases | Valid IUPAC symbols other than A, T, G, C (e.g. `N`, `R`) |
| GC content | `(G + C) / (A + T + G + C) × 100` |

Ambiguous symbols count toward total length but are **excluded from the GC denominator**, so unknown bases do not bias the result. If a record has no canonical bases, GC content is reported as `0.00%`.

## Input Validation

The analyzer stops with a descriptive `ERROR:` message (exit code `1`) when it finds:

- an unreadable or missing file
- no FASTA records
- sequence data before the first `>` header
- an empty header or a record without sequence
- symbols outside the DNA/IUPAC alphabet (e.g. `X`, `U`, digits)

## Dataset

`data/sequence.fasta` is a 140-nucleotide excerpt from the beginning of the human mitochondrial reference sequence **NC_012920.1** (*Homo sapiens* mitochondrion, complete genome) from NCBI RefSeq.

- NCBI record: <https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1>
- FASTA view: <https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1?report=fasta>

The excerpt is a lightweight demonstration dataset, not the complete genome. Any other DNA FASTA file can be analyzed with the same script.

## Testing

```bash
python -m unittest discover -s tests -v
```

The suite covers base counting, GC calculation, ambiguous bases, multi-record and multi-line parsing, error handling, and the bundled sample dataset. Tests also run automatically through GitHub Actions on Python 3.9–3.12.

## Using as a Python Module

```python
from pathlib import Path
from sequence_analyzer import read_fasta, analyze_sequence

for header, sequence in read_fasta(Path("data/sequence.fasta")):
    result = analyze_sequence(sequence)
    print(header, f"{result['gc_percent']:.2f}% GC")
```

## Roadmap

- [ ] Reverse complement and transcription helpers
- [ ] Sliding-window GC content plot
- [ ] Dinucleotide / k-mer frequency analysis
- [ ] CSV / JSON report output
- [ ] Protein FASTA support

## License

Released under the [MIT License](LICENSE).
