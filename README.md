# Sequence Handling — FASTA Analyzer

A lightweight, dependency-free Python CLI tool that parses FASTA files and reports per-sequence and aggregate **length**, **GC content**, and **base composition**.

## Public Dataset

The sample dataset in [`data/human_globin_mrna.fasta`](data/human_globin_mrna.fasta) was retrieved from the public [NCBI RefSeq](https://www.ncbi.nlm.nih.gov/refseq/) nucleotide database via E-utilities (`nuccore`) and contains four human hemoglobin mRNA sequences:

- `NM_000518.5` — *Homo sapiens* hemoglobin subunit beta (`HBB`), 628 bp
- `NM_000558.5` — *Homo sapiens* hemoglobin subunit alpha 1 (`HBA1`), 577 bp
- `NM_000519.4` — *Homo sapiens* hemoglobin subunit delta (`HBD`), 620 bp
- `NM_000559.3` — *Homo sapiens* hemoglobin subunit gamma 1 (`HBG1`), 587 bp

The generated report for this dataset is saved at [`output/human_globin_mrna_report.txt`](output/human_globin_mrna_report.txt).

## Requirements

- Python 3.10+ (uses only the Python standard library; no third-party packages required)

## How to Run

Run the script against any FASTA file (`.fasta`, `.fa`, `.fna`, etc.):

```bash
python fasta_stats.py data/human_globin_mrna.fasta
```

To write the report to a file instead of standard output:

```bash
python fasta_stats.py path/to/your_sequences.fasta --output output/report.txt
```

## Example Output

```text
FASTA Sequence Report: human_globin_mrna.fasta
========================================================================
Sequences found: 4

[1] NM_000518.5 - Homo sapiens hemoglobin subunit beta (HBB), mRNA
  Length     : 628 bp
  GC content : 51.27% (322 G+C)
  Composition:
    A:      139 ( 22.13%)
    C:      157 ( 25.00%)
    G:      165 ( 26.27%)
    T:      167 ( 26.59%)
...
------------------------------------------------------------------------
Summary (4 sequence(s))
  Total length : 2,412 bp
  Overall GC   : 54.27% (1,309 G+C)
  Composition  :
    A:      530 ( 21.97%)
    C:      671 ( 27.82%)
    G:      638 ( 26.45%)
    T:      573 ( 23.76%)
```

## Design Decisions

- **Standard library only:** Implemented with Python's built-in modules (`argparse`, `collections.Counter`, `dataclasses`, `pathlib`) so anyone can clone and run it immediately without installing dependencies.
- **Streaming FASTA parser:** `parse_fasta` reads line by line as a generator, handles multi-line sequences, blank lines, and mixed line endings, and raises clear errors if sequence data appears before a `>` header or if a header is empty.
- **General FASTA compatibility:** Sequences are normalized to uppercase with whitespace stripped. Canonical bases (`A`, `C`, `G`, `T`) are always listed, and any additional characters present (e.g., `N`, `U`, or IUPAC ambiguity codes) are automatically included in the composition breakdown.
- **GC percentage:** Computed as `(G + C) / length * 100` (or `0.00%` for empty sequences).

## Running Tests

```bash
python -m unittest discover -s tests -v
```

## Project Structure

```text
.
├── data/
│   └── human_globin_mrna.fasta
├── output/
│   └── human_globin_mrna_report.txt
├── tests/
│   └── test_fasta_stats.py
├── fasta_stats.py
└── README.md
```
