"""Median-string motif search with exhaustive and branch-and-bound methods."""
from itertools import product
from .lab1_dna import _dna

_ALPHABET="ACGT"
def hamming(a:str,b:str)->int:
    """Count mismatches between equal-length strings."""
    if len(a)!=len(b): raise ValueError("Hamming distance requires equal-length strings")
    return sum(x!=y for x,y in zip(a,b))
def _validate(dna,l):
    if not dna: raise ValueError("DNA collection must not be empty")
    if not isinstance(l,int) or isinstance(l,bool) or l<=0: raise ValueError("motif length must be positive")
    seqs=[_dna(s) for s in dna]
    if any(len(s)<l for s in seqs): raise ValueError("motif length exceeds a DNA sequence length")
    return seqs
def total_distance(w:str,dna:list[str])->int:
    """Sum each sequence's closest Hamming distance to a same-length window."""
    w=_dna(w);seqs=_validate(dna,len(w))
    return sum(min(hamming(w,s[i:i+len(w)]) for i in range(len(s)-len(w)+1)) for s in seqs)
def brute_force_median(dna:list[str],l:int)->tuple[str,int]:
    """Return lexicographically first median string and its total distance."""
    dna=_validate(dna,l);best=None;bd=float("inf")
    for chars in product(_ALPHABET,repeat=l):
        w="".join(chars);d=total_distance(w,dna)
        if d<bd: best,bd=w,d
    return best,int(bd)
def nearest_windows(v:str,dna:list[str])->list[int]:
    """Return 1-based positions of nearest windows; ties keep first occurrence."""
    v=_dna(v);seqs=_validate(dna,len(v));out=[]
    for s in seqs:
        ds=[hamming(v,s[i:i+len(v)]) for i in range(len(s)-len(v)+1)];out.append(ds.index(min(ds))+1)
    return out
def median_string_bb(dna:list[str],l:int)->tuple[str,int,int,int]:
    """Return median, distance, visited vertices, and examined leaves."""
    dna=_validate(dna,l);best=[None,float("inf")];visited=[0];leaves=[0]
    def visit(prefix):
        visited[0]+=1
        if prefix and total_distance(prefix,dna)>=best[1]: return
        if len(prefix)==l:
            leaves[0]+=1;best[:]=[prefix,total_distance(prefix,dna)];return
        for c in _ALPHABET: visit(prefix+c)
    visit("")
    return best[0],int(best[1]),visited[0],leaves[0]
