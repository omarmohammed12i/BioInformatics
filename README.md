# BioKit (biotoolkit)

BioKit is an integrated Python 3.10+ toolkit for DNA analysis, restriction mapping, motif search, and genome rearrangements. Runtime code uses only the Python standard library. All algorithms live in the shared `biotoolkit` modules and are called by the REPL, CLI, pipeline, and optional Tkinter visualizer.

## Install and launch

From this directory:

```powershell
python -m pip install -e .
biotoolkit
toolkit --help
```

The package also supports repository-local launch without installation:

```powershell
python -m biotoolkit
python -m biotoolkit.cli --help
```

The `biotoolkit` command opens the interactive REPL. The `toolkit` command provides subcommands for FASTA summaries, translation, mutation classification, digestion, PDP, motif search, reversal sorting, and the integrated pipeline.

## Examples

```powershell
toolkit fasta data/example.fasta --window 20
toolkit translate ATGCGTTAGC
toolkit digest ATGAATTCC GAATTC --cut-offset 1
toolkit pipeline --fasta data/example.fasta --enzyme GAATTC --motif-len 4 --window 20
```

The pipeline writes its deterministic report to `report.txt` by default and prints the same report to the terminal. Select a different report destination with `--output`. The pipeline accepts FASTA text in its Python API and accepts a basename as the report label; it does not place absolute paths in report content.

The REPL keeps variables between commands and accepts literals and registered function calls:

```text
biotoolkit> set dna = "ATGCGTTAGC"
biotoolkit> reverse_complement(dna)
biotoolkit> gc_content(dna)
biotoolkit> help find_sites
biotoolkit> pipeline data/example.fasta GAATTC --motif-len 4
biotoolkit> quit
```

Expressions are parsed through a safe literal and function allowlist. Arbitrary attribute access and dynamic Python execution are rejected.
The REPL `pipeline <fasta-file> <enzyme>` command reads FASTA text, calls the same report function as the CLI, and writes `report.txt` in the current directory.

## Bonus A: parallel searches

The PDP brute-force, motif-search, and reversal-distance commands accept `--jobs K`. `K=1` uses the existing serial algorithm; `K>1` uses `ProcessPoolExecutor` with deterministic partitions. If you omit the sample inputs, these commands use the included regression fixtures:

```powershell
toolkit pdp-brute --jobs 4
toolkit motif-search --jobs 4
toolkit reversals --jobs 4
```

You can still pass explicit positional inputs, for example `toolkit pdp-brute 2 2 3 3 4 5 6 7 8 10 --jobs 4` or `toolkit reversals 6 1 2 3 4 5 --jobs 4`. The motif command also accepts `--motif-len` and an optional FASTA path. Invalid worker counts (less than 1 or non-integers) are rejected.

Run the reproducible workload definitions and collect local timing/parity results with:

```powershell
python benchmarks/benchmark_parallel.py
```

The benchmark checks a 9-site PDP, 5-sequence length-6 motif search, and n=7 reversal BFS at 1, 2, 4, and 8 workers. Small PDP and BFS runs can be slower in parallel because process startup and result transfer cost more than their serial work; motif search benefits more as its start-vector space grows. The measured implementation run is recorded in [benchmark_results.md](benchmarks/benchmark_results.md).

## Project layout

The installable package is in `src/biotoolkit/`. The required lab modules are `lab1_dna.py` through `lab7_rearrangements.py`; `pipeline.py` generates the six-section report. `data/` contains the sample FASTA, motif fallback, and permutation fixture. The package carries the two pipeline fallback fixtures alongside the source so they remain available in a wheel installation.

## Tests

Run the standard library suite from the repository root:

```powershell
python -m unittest discover -s tests -v
```

Tests use concrete regression outputs from the attached practical manual and final-project specification. No third-party runtime or test dependencies are required.

## Optional GUI

Launch the Tkinter visualizer with:

```powershell
python -m biotoolkit.gui
```

It shows a scaled restriction map, sliding-window GC plot, motif profile logo, and reversal-sort permutation diagram. Tkinter must be available in the local Python distribution.
