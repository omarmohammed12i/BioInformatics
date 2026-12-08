# Bonus A benchmark results

Measured by `python benchmarks/benchmark_parallel.py` on Windows 11, Python 3.14.6, 12 logical CPUs. Times are wall-clock seconds for the workloads in that script; results matched the serial implementation for every row.

| Algorithm | Workers | Execution time (s) | Speedup | Results match |
| --- | ---: | ---: | ---: | --- |
| PDP (9 sites) | 1 | 0.3833 | 1.00x | Yes |
| PDP (9 sites) | 2 | 0.4938 | 0.78x | Yes |
| PDP (9 sites) | 4 | 0.4556 | 0.84x | Yes |
| PDP (9 sites) | 8 | 0.6564 | 0.58x | Yes |
| Motif (5 seq, l=6) | 1 | 12.6079 | 1.00x | Yes |
| Motif (5 seq, l=6) | 2 | 7.3732 | 1.71x | Yes |
| Motif (5 seq, l=6) | 4 | 5.2991 | 2.38x | Yes |
| Motif (5 seq, l=6) | 8 | 4.2010 | 3.00x | Yes |
| Reversal BFS (n=7) | 1 | 0.2779 | 1.00x | Yes |
| Reversal BFS (n=7) | 2 | 0.4905 | 0.57x | Yes |
| Reversal BFS (n=7) | 4 | 0.5460 | 0.51x | Yes |
| Reversal BFS (n=7) | 8 | 0.7368 | 0.38x | Yes |

This run shows a 3.00x speedup at 8 workers for motif search. The smaller PDP and n=7 BFS workloads were slower in parallel because process startup, task dispatch, and result transfer outweighed their computation. Larger cases may benefit more; rerun the script on the demo laptop before selecting a worker count.
