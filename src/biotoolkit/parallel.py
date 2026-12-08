"""Deterministic ProcessPoolExecutor variants for Bonus A search workloads.

Each helper keeps the serial public API intact. Candidate spaces are partitioned in
stable order and worker callables are module-level so Windows can pickle them.
"""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from itertools import combinations, product

from .lab3_pdp_brute import _counter, delta_multiset, n_from_len, brute_force_pdp
from .lab5_motif_score import _validate_search, consensus_score, brute_force_motif
from .lab7_rearrangements import reverse, bfs_distances

def _jobs_count(jobs):
    if not isinstance(jobs,int) or isinstance(jobs,bool) or jobs<1:
        raise ValueError("jobs must be a positive integer")
    return jobs

def _pdp_first_worker(args):
    first, tail, choose, width, target_items = args
    target=Counter(dict(target_items)); found=[]
    for rest in combinations(tail,choose-1):
        points=sorted((0,width,first,*rest))
        if delta_multiset(points)==target: found.append(points)
    return found

def parallel_brute_force_pdp(L:list[int]|Counter,jobs:int=2)->list[list[int]]:
    """Enumerate the Lab 3 point maps using deterministic first-coordinate partitions."""
    jobs=_jobs_count(jobs)
    if jobs==1:return brute_force_pdp(L)
    target=_counter(L)
    if not target:return []
    n=n_from_len(sum(target.values()))
    if n is None:return []
    width=max(target)
    if target[width]!=1:return []
    choose=n-2
    candidates=sorted(x for x in target if x<width)
    if choose==0:
        points=[0,width]
        return [points] if delta_multiset(points)==target else []
    if len(candidates)<choose:return []
    items=tuple(sorted(target.items()))
    tasks=[(first,tuple(x for x in candidates if x>first),choose,width,items)
           for first in candidates if len(candidates)-candidates.index(first)>=choose]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        groups=pool.map(_pdp_first_worker,tasks)
        solutions=[tuple(points) for group in groups for points in group]
    return [list(points) for points in sorted(set(solutions))]

def _motif_first_worker(args):
    first,dna,motif_len=args
    best=None;best_score=-1
    ranges=[range(1,len(s)-motif_len+2) for s in dna[1:]]
    for tail in product(*ranges):
        starts=(first,*tail)
        score=consensus_score(dna,starts,motif_len)
        if score>best_score:best,best_score=starts,score
    return best,best_score

def parallel_brute_force_motif(dna:list[str],l:int,jobs:int=2)->tuple[tuple[int,...],int]:
    """Search motif start vectors in deterministic chunks by first-sequence start."""
    jobs=_jobs_count(jobs)
    seqs=_validate_search(dna,l)
    if jobs==1:return brute_force_motif(seqs,l)
    tasks=[(start,tuple(seqs),l) for start in range(1,len(seqs[0])-l+2)]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        outcomes=list(pool.map(_motif_first_worker,tasks))
    best_score=max(score for _,score in outcomes)
    # Product order is lexicographic; choosing the minimum vector preserves the
    # serial implementation's strict-greater-than tie handling.
    best=min(starts for starts,score in outcomes if score==best_score)
    return best,best_score

def _bfs_expand_worker(args):
    frontier_chunk,n,prefix_only=args
    generated=set()
    for perm in frontier_chunk:
        for i in ([1] if prefix_only else range(1,n)):
            for j in range(i+1,n+1):generated.add(reverse(perm,i,j))
    return sorted(generated)

def parallel_bfs_distances(n:int,prefix_only:bool=False,jobs:int=2)->dict[tuple[int,...],int]:
    """Run level-synchronous parallel BFS and return serial-equivalent distances.

    Only the current frontier is dispatched. Workers return deduplicated neighbor
    sets per chunk; the parent owns the visited map and commits each level once.
    """
    jobs=_jobs_count(jobs)
    if jobs==1:return bfs_distances(n,prefix_only)
    if not isinstance(n,int) or isinstance(n,bool) or n<1:raise ValueError("n must be a positive integer")
    identity=tuple(range(1,n+1));dist={identity:0};frontier=[identity];depth=0
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        while frontier:
            chunk_size=max(1,(len(frontier)+jobs-1)//jobs)
            chunks=[tuple(frontier[i:i+chunk_size]) for i in range(0,len(frontier),chunk_size)]
            batches=pool.map(_bfs_expand_worker,((chunk,n,prefix_only) for chunk in chunks))
            next_nodes=set()
            for batch in batches:
                next_nodes.update(node for node in batch if node not in dist)
            frontier=sorted(next_nodes)
            depth+=1
            for node in frontier:dist[node]=depth
    return dist
