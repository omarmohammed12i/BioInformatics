"""Sort permutations by reversals; reversal endpoints are 1-based inclusive."""
from collections import deque

def _perm(p):
    p=tuple(p)
    if any(not isinstance(x,int) or isinstance(x,bool) for x in p): raise ValueError("permutation labels must be integers")
    if sorted(p)!=list(range(1,len(p)+1)): raise ValueError("input must be a permutation of 1..n")
    return p
def reverse(p:tuple[int,...]|list[int],i:int,j:int)->tuple[int,...]:
    """Reverse the 1-based inclusive segment i..j."""
    p=_perm(p)
    if not (isinstance(i,int) and not isinstance(i,bool) and isinstance(j,int) and not isinstance(j,bool) and 1<=i<=j<=len(p)): raise ValueError("reversal endpoints must satisfy 1 <= i <= j <= n")
    return p[:i-1]+p[i-1:j][::-1]+p[j:]
def simple_reversal_sort(p:tuple[int,...]|list[int])->list[tuple[tuple[int,int],tuple[int,...]]]:
    """Return greedy reversal moves and resulting permutations."""
    p=_perm(p);steps=[]
    for k in range(1,len(p)+1):
        if p[k-1]!=k:
            j=p.index(k)+1;p=reverse(p,k,j);steps.append(((k,j),p))
    return steps
def bfs_distances(n:int,prefix_only:bool=False)->dict[tuple[int,...],int]:
    """Return reversal distances from identity; prefix_only restricts moves to start 1."""
    if not isinstance(n,int) or isinstance(n,bool) or n<1: raise ValueError("n must be a positive integer")
    ident=tuple(range(1,n+1));dist={ident:0};q=deque([ident])
    while q:
        p=q.popleft()
        for i in ([1] if prefix_only else range(1,n)):
            for j in range(i+1,n+1):
                r=reverse(p,i,j)
                if r not in dist: dist[r]=dist[p]+1;q.append(r)
    return dist
def pancake_sort(p:tuple[int,...]|list[int])->list[int]:
    """Return prefix-flip lengths used to sort a permutation."""
    p=_perm(p);flips=[]
    for size in range(len(p),1,-1):
        m=p.index(size)+1
        if m==size: continue
        if m!=1: p=reverse(p,1,m);flips.append(m)
        p=reverse(p,1,size);flips.append(size)
    return flips
