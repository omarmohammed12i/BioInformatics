"""Brute-force partial digest reconstruction using distance multisets."""
from collections import Counter
from itertools import combinations
from math import isqrt

def _counter(L):
    c=Counter(L)
    if any(not isinstance(x,int) or isinstance(x,bool) or x<=0 or not isinstance(n,int) or isinstance(n,bool) or n<0 for x,n in c.items()):raise ValueError("distances and multiplicities must be nonnegative integers (distances positive)")
    return c
def delta_multiset(X: list[int])->Counter[int]:
    """Count all pairwise absolute distances, preserving multiplicity."""
    return Counter(abs(a-b) for a,b in combinations(X,2))
def n_from_len(m: int)->int|None:
    """Return point count implied by triangular distance count, or None."""
    if not isinstance(m,int) or isinstance(m,bool) or m<0:return None
    n=(1+isqrt(1+8*m))//2
    return n if n*(n-1)//2==m else None
def brute_force_pdp(L: list[int]|Counter)->list[list[int]]:
    """Enumerate all sorted point maps matching a distance multiset."""
    target=_counter(L)
    if not target:return []
    n=n_from_len(sum(target.values()))
    if n is None:return []
    w=max(target)
    if target[w]!=1:return []
    cand=sorted(x for x in target if x<w)
    sols=[sorted((0,w,*inner)) for inner in combinations(cand,n-2) if delta_multiset((0,w,*inner))==target]
    return sorted(sols)
def mirror(X: list[int])->list[int]:
    """Reflect coordinates across their maximum width."""
    if not X:return []
    w=max(X)
    return sorted(w-x for x in X)
