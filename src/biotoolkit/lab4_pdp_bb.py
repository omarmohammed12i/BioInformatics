"""Branch-and-bound partial digest algorithms backed by Counter multisets."""
from collections import Counter
from itertools import product
from math import isqrt

def distances(y:int,X:list[int])->Counter[int]:
    """Return the multiset of distances from candidate y to existing points."""
    return Counter(abs(y-x) for x in X)
def place(L:Counter[int],X:list[int],w:int,sols:list[list[int]],stats:dict[str,int])->None:
    """Recursively place points; mutates sols and stats; tested counts candidates."""
    stats["calls"]+=1
    if not L:sols.append(sorted(X));return
    y=max(L)
    for c in sorted({y,w-y},reverse=True):
        stats["tested"]+=1; d=distances(c,X)
        if all(L[k]>=v for k,v in d.items()):place(L-d,X+[c],w,sols,stats)
def partial_digest(L:list[int]|Counter)->tuple[list[list[int]],dict[str,int]]:
    """Return lexicographically sorted maps and recursive search counters."""
    rem=Counter(L); stats={"calls":0,"tested":0}
    if not rem:return [],stats
    if any(not isinstance(x,int) or isinstance(x,bool) or x<=0 or not isinstance(n,int) or isinstance(n,bool) or n<0 for x,n in rem.items()):raise ValueError("distances and multiplicities must be nonnegative integers (distances positive)")
    w=max(rem)
    m=sum(rem.values()); n=(1+isqrt(1+8*m))//2
    if n*(n-1)//2!=m or rem[w]!=1:return [],stats
    rem[w]-=1
    if rem[w]==0:del rem[w]
    sols=[];place(rem,[0,w],w,sols,stats)
    unique=sorted(set(tuple(x) for x in sols))
    return [list(x) for x in unique],stats
def spdp(gamma:list[int],lam:list[int])->tuple[int,list[tuple[int,int]],list[list[int]]]:
    """Solve the simplified partial digest problem by paired-coordinate enumeration."""
    g=sorted(gamma)
    if not g:return 0,[],[]
    if len(g)%2:raise ValueError("gamma must contain an even number of distances")
    if any(not isinstance(x,int) or isinstance(x,bool) or x<0 for x in g):raise ValueError("gamma values must be nonnegative integers")
    lam=list(lam)
    if any(not isinstance(x,int) or isinstance(x,bool) or x<=0 for x in lam):raise ValueError("lambda values must be positive integers")
    N=len(g)//2;w=g[0]+g[-1];pairs=[(g[i],g[-1-i]) for i in range(N)];out=[]
    for ch in product(*pairs):
        pts=sorted((0,w,*ch))
        if Counter(b-a for a,b in zip(pts,pts[1:]))==Counter(lam):out.append(pts)
    unique=sorted(set(tuple(x) for x in out))
    return w,pairs,[list(x) for x in unique]
