# BioKit API and Behavior Contract

This file documents the implemented public surface. Python is 3.10+; runtime dependencies are standard-library only. PDP distances use `collections.Counter` wherever multiplicity matters. Randomness is not used by the core.

## Team component owners

The attached project files require a named primary owner and reviewer for every component, but no team roster was supplied with the request. These role assignments are explicit placeholders for the team to replace before submission; they do not claim student ownership:

| Component | Primary owner | Reviewer |
| --- | --- | --- |
| Labs 1-2 (`lab1_dna`, `lab2_ops`) | Team member to assign | Team member to assign |
| Labs 3-4 (`lab3_pdp_brute`, `lab4_pdp_bb`) | Team member to assign | Team member to assign |
| Labs 5-6 (`lab5_motif_score`, `lab6_motif_search`) | Team member to assign | Team member to assign |
| Lab 7 (`lab7_rearrangements`) | Team member to assign | Team member to assign |
| Pipeline, CLI, REPL, packaging, tests, docs | Team member to assign | Team member to assign |
| GUI bonus | Team member to assign / N/A | Team member to assign / N/A |

## Public functions and coordinates

### Lab 1: `biotoolkit.lab1_dna`

- `complement(seq) -> str`, `reverse_complement(seq) -> str`
- `gc_content(seq) -> float`, `hydrogen_bonds(seq) -> int`
- `is_palindromic_site(site) -> bool`
- `find_sites(seq, site) -> list[int]`: overlapping starts, 1-based.
- `most_gc_rich_window(seq, w=20) -> tuple[int, str, float]`: 0-based start; first maximum wins.
- `parse_fasta(text) -> dict[str, str]`: insertion order; first header token; uppercase sequence.
- `storage_mb(n_bases, bits=2) -> float`: decimal MB.

### Lab 2: `biotoolkit.lab2_ops`

- `transcribe(dna) -> str`: uppercase RNA output.
- `translate(mrna) -> str`: accepts DNA or RNA alphabet, starts at the first start codon, stops at the first stop, ignores incomplete trailing codons.
- `classify(orig, mut) -> str`: `Frameshift`, `Silent`, `Nonsense`, or `Missense` in supplied model-solution order.
- `pcr_copies(cycles, efficiency=1.0) -> float`; `cycles_needed(target, efficiency=1.0) -> int`.
- `digest(seq, site, cut_offset) -> list[str]`: fragment strings in sequence order; offset is a boundary from the recognition site's first base, so 1 cuts after that first base.
- `copy_sequential(s, n) -> tuple[list[str], int]`; `copy_doubling(s, n) -> tuple[list[str], int]`.

### Lab 3: `biotoolkit.lab3_pdp_brute`

- `delta_multiset(X) -> Counter[int]`
- `n_from_len(m) -> int | None`
- `brute_force_pdp(L) -> list[list[int]]`: all valid maps, each sorted, result lexicographically sorted.
- `mirror(X) -> list[int]`

### Lab 4: `biotoolkit.lab4_pdp_bb`

- `distances(y, X) -> Counter[int]`
- `partial_digest(L) -> tuple[list[list[int]], dict[str, int]]`: stats keys `calls`, `tested`.
- `place(L, X, w, sols, stats) -> None`: recursive helper mutating output and counters.
- `spdp(gamma, lam) -> tuple[int, list[tuple[int, int]], list[list[int]]]`

### Lab 5: `biotoolkit.lab5_motif_score`

- `profile(motifs) -> dict[str, list[int]]`; bases in `A,C,G,T` order.
- `consensus(motifs) -> str`; column ties follow first encountered base.
- `score(motifs) -> int`; `info_content(counts) -> float`.
- `consensus_score(dna, starts, l) -> int`: start positions are 1-based.
- `greedy_motif_search(dna, l) -> list[str]`.
- `brute_force_motif(dna, l) -> tuple[tuple[int, ...], int]`: 1-based start vector and best score.

### Lab 6: `biotoolkit.lab6_motif_search`

- `hamming(a, b) -> int`: unequal lengths raise `ValueError`.
- `total_distance(w, dna) -> int`.
- `brute_force_median(dna, l) -> tuple[str, int]`.
- `nearest_windows(v, dna) -> list[int]`: 1-based starts; first tie wins.
- `median_string_bb(dna, l) -> tuple[str, int, int, int]`: median, distance, visited vertices, leaves examined.

### Lab 7: `biotoolkit.lab7_rearrangements`

- `reverse(p, i, j) -> tuple[int, ...]`: 1-based inclusive endpoints.
- `simple_reversal_sort(p) -> list[tuple[tuple[int, int], tuple[int, ...]]]`.
- `bfs_distances(n, prefix_only=False) -> dict[tuple[int, ...], int]`.
- `pancake_sort(p) -> list[int]`: prefix flip lengths.

### Pipeline and interfaces

`run_pipeline(fasta_text: str, enzyme: str, cut_offset: int = 1, motif_len: int = 4, window: int = 20, permutation: tuple[int, ...] | None = None, input_label: str = "input.fasta") -> str`

The pipeline returns a deterministic report with six sections, and uses the shared Lab 1-7 functions. `input_label` is restricted to a plain display filename. With no permutation it reads the bundled permutation fixture. For motif analysis, it uses usable input FASTA records when at least two are available; otherwise it uses the five-sequence fallback fixture. Digest fragments are presented by length.

CLI entry point: `toolkit`; REPL entry point: `biotoolkit`; module launch: `python -m biotoolkit`. The REPL `pipeline <fasta-file> <enzyme> [--cut-offset N] [--motif-len N] [--window N]` command and CLI pipeline both pass file contents to `run_pipeline` and write its returned report to `report.txt` in the current directory.

Bonus A helpers live in `biotoolkit.parallel` and do not change the serial APIs:

- `parallel_brute_force_pdp(L, jobs=2) -> list[list[int]]`
- `parallel_brute_force_motif(dna, l, jobs=2) -> tuple[tuple[int, ...], int]`
- `parallel_bfs_distances(n, prefix_only=False, jobs=2) -> dict[tuple[int, ...], int]`

Each helper validates `jobs` as a positive integer. PDP partitions combinations by their first selected coordinate and preserves Counter equality. Motif search partitions vectors by first-sequence start and resolves equal scores with the serial lexicographic first-vector rule. Reversal search runs a level-synchronous BFS: workers return per-chunk deduplicated neighbors while the parent owns the visited map and commits each level in sorted order. Top-level worker functions support Windows process spawning.

## Validation and edge cases

- DNA/RNA inputs are case-normalized. Functions requiring canonical bases reject other symbols with `ValueError`.
- Empty GC content is `0.0`; empty complement, reverse complement, transcription, and translation are `""`; empty site search is `[]`; empty digest is `[]`.
- Empty/nonpositive GC window lengths and windows longer than the sequence raise `ValueError`.
- FASTA ignores blank lines, rejects sequence before a header and duplicate identifiers, and permits empty records.
- Missing enzyme sites yield `[]` from `find_sites`; digest returns `[seq]` for nonempty sequence and `[]` for empty sequence.
- Digest offsets must be integers from 1 through the recognition-site length.
- Empty PDP inputs return empty solutions; Lab 4 counters are zero. Invalid triangular distance counts produce no maps / `None` from `n_from_len`.
- Empty or malformed motif collections and too-short sequences raise `ValueError`.
- Invalid permutations raise `ValueError`; length-one sorting and pancake results are empty, and `bfs_distances(1)` is `{(1,): 0}`.
- The report uses a ratio of `1.0` if both simple-sort and exact distances are zero.
- REPL expressions are restricted to literals, bound variable names, and allowlisted positional function calls. No unrestricted `eval`/`exec` or attribute access is used.

## Source-document alignment

The Final Project PDF's example report has two internal inconsistencies: its header says motif length 4 while its shown five-position vector and consensus are for length-8 motifs, and it reports the motif fallback even though the included example FASTA has two sequences. The implementation follows the explicit stage-input rule and API contract: it uses the supplied FASTA when at least two usable records exist and the requested motif length is valid; otherwise it uses the bundled fallback. All six section headings and stable report ordering are retained.

## Tests executed

Executed `python -m unittest discover -s tests -v`: 17 tests passed, including REPL-to-CLI report parity and parallel parity at 1, 2, 4, and 8 workers. Also verified `python -m pip install -e .`, repository-local `python -m biotoolkit`, both console entry points from a different working directory, wheel construction, CLI parity at 1, 2, 4, and 8 workers, and deterministic report hashes across two CLI runs. `python benchmarks/benchmark_parallel.py` was executed; the measured table and environment are recorded in `benchmarks/benchmark_results.md`. The suite is stored in `tests/test_labs.py`, `tests/test_pipeline.py`, and `tests/test_parallel.py`.
