"""Motif profiles, scoring, and exhaustive/greedy searches."""
from collections import Counter
from itertools import product
from math import log2
from .lab1_dna import _dna

def _motifs(motifs):
    if not motifs: raise ValueError("motif collection must not be empty")
    seqs=[_dna(s) for s in motifs]
    if any(not s for s in seqs): raise ValueError("motifs must be nonempty")
    if len({len(s) for s in seqs})!=1: raise ValueError("all motifs must have equal lengths")
    return seqs
def profile(motifs:list[str])->dict[str,list[int]]:
    """Return per-column counts for A, C, G, and T."""
    seqs=_motifs(motifs); return {b:[sum(s[i]==b for s in seqs) for i in range(len(seqs[0]))] for b in "ACGT"}
def consensus(motifs:list[str])->str:
    """Return most frequent base at each column; ties follow input encounter order."""
    seqs=_motifs(motifs); return "".join(Counter(s[i] for s in seqs).most_common(1)[0][0] for i in range(len(seqs[0])))
def score(motifs:list[str])->int:
    """Return the sum of maximum base counts in each column."""
    p=profile(motifs); return sum(max(p[b][i] for b in "ACGT") for i in range(len(next(iter(p.values())))))
def info_content(counts:list[int])->float:
    """Return information content in bits for one column of base counts."""
    if not counts or any(not isinstance(c,int) or isinstance(c,bool) or c<0 for c in counts): raise ValueError("counts must be a nonempty list of nonnegative integers")
    total=sum(counts)
    if total==0: raise ValueError("counts must have a positive total")
    return 2+sum((c/total)*log2(c/total) for c in counts if c)
def consensus_score(dna:list[str],starts:tuple[int,...]|list[int],l:int)->int:
    """Score l-mers at 1-based starts in corresponding DNA strings."""
    seqs=[_dna(s) for s in dna]
    if len(seqs)!=len(starts) or not seqs: raise ValueError("provide one start for each DNA sequence")
    if not isinstance(l,int) or isinstance(l,bool) or l<=0: raise ValueError("motif length must be positive")
    if any(not isinstance(p,int) or isinstance(p,bool) or p<1 or p+l-1>len(s) for s,p in zip(seqs,starts)): raise ValueError("motif start is outside its sequence")
    return score([s[p-1:p-1+l] for s,p in zip(seqs,starts)])
def _windows(s,l): return [s[i:i+l] for i in range(len(s)-l+1)]
def _validate_search(dna,l):
    if not isinstance(l,int) or isinstance(l,bool) or l<=0: raise ValueError("motif length must be positive")
    if not dna: raise ValueError("DNA collection must not be empty")
    seqs=[_dna(s) for s in dna]
    if any(len(s)<l for s in seqs): raise ValueError("motif length exceeds a DNA sequence length")
    return seqs
def greedy_motif_search(dna:list[str],l:int)->list[str]:
    """Return one motif per sequence using the supplied pair-seeded greedy search."""
    dna=_validate_search(dna,l)
    if len(dna)<2: raise ValueError("greedy motif search requires at least two sequences")
    best=None;best_score=-1
    for a in _windows(dna[0],l):
        for b in _windows(dna[1],l):
            cur=[a,b];sc=score(cur)
            if sc>best_score: best,best_score=cur,sc
    for s in dna[2:]: best.append(max(_windows(s,l),key=lambda w:score(best+[w])))
    return best
def brute_force_motif(dna:list[str],l:int)->tuple[tuple[int,...],int]:
    """Return the optimal 1-based start vector and its consensus score."""
    dna=_validate_search(dna,l);best=None;bs=-1
    for starts in product(*(range(1,len(s)-l+2) for s in dna)):
        sc=consensus_score(dna,starts,l)
        if sc>bs: best,bs=starts,sc
    return best,bs
