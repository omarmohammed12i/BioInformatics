"""Measure Bonus A serial/parallel runtimes and exact result parity.

Run with ``python benchmarks/benchmark_parallel.py`` from the repository root.
The workload fixtures are deterministic and use no randomness.
"""
from pathlib import Path
import sys
from time import perf_counter

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/"src"))

from biotoolkit.lab3_pdp_brute import brute_force_pdp,delta_multiset
from biotoolkit.lab5_motif_score import brute_force_motif
from biotoolkit.lab7_rearrangements import bfs_distances
from biotoolkit.parallel import parallel_brute_force_pdp,parallel_brute_force_motif,parallel_bfs_distances

WORKERS=(1,2,4,8)
def _timed(fn):
    started=perf_counter();result=fn();return result,perf_counter()-started
def _benchmark(name,serial,parallel):
    reference,baseline=_timed(serial)
    rows=[]
    for jobs in WORKERS:
        if jobs==1:result,elapsed=reference,baseline
        else:result,elapsed=_timed(lambda:parallel(jobs))
        rows.append((name,jobs,elapsed,baseline/elapsed if elapsed else 0,result==reference))
    return rows
def main():
    points=[0,8,19,27,38,46,57,69,80]
    pdp=sorted(delta_multiset(points).elements())
    motif_sequences=[
        "ACGTTGCACCGATGCTAA",
        "TACGTTGCATGCTAACCG",
        "GACGTTACACGATGCTTA",
        "CCGTTGCACCGATGATAC",
        "ACGCTGCACCGTTGCTAA",
    ]
    workloads=[
        ("PDP (9 sites)",lambda:brute_force_pdp(pdp),lambda jobs:parallel_brute_force_pdp(pdp,jobs)),
        ("Motif (5 seq, l=6)",lambda:brute_force_motif(motif_sequences,6),lambda jobs:parallel_brute_force_motif(motif_sequences,6,jobs)),
        ("Reversal BFS (n=7)",lambda:bfs_distances(7),lambda jobs:parallel_bfs_distances(7,jobs=jobs)),
    ]
    rows=[]
    for name,serial,parallel in workloads:rows.extend(_benchmark(name,serial,parallel))
    print(f"{'Algorithm':<24} {'Workers':>7} {'Execution Time (s)':>19} {'Speedup':>9} {'Results Match':>14}")
    print("-"*79)
    for name,jobs,elapsed,speedup,match in rows:
        print(f"{name:<24} {jobs:>7} {elapsed:>18.4f} {speedup:>8.2f}x {str(match):>14}")
    if not all(match for *_,match in rows):raise SystemExit("parallel result parity check failed")
if __name__=="__main__":main()
