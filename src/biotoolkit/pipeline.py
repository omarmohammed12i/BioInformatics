"""Deterministic six-stage report assembled from the shared Lab 1-7 functions."""
from itertools import combinations
from math import comb
from pathlib import Path
from . import lab1_dna as l1, lab2_ops as l2, lab3_pdp_brute as l3, lab4_pdp_bb as l4
from . import lab5_motif_score as l5, lab6_motif_search as l6, lab7_rearrangements as l7

_DATA=Path(__file__).resolve().parents[2]/"data"

def _fixture(name):
    path=_DATA/name
    if not path.is_file(): path=Path(__file__).resolve().parent/"data"/name
    return path.read_text(encoding="utf-8")
def _safe_label(label):
    if not isinstance(label,str) or not label or Path(label).is_absolute() or "/" in label or "\\" in label or ":" in label or label in {".",".."}:
        raise ValueError("input_label must be a display-only filename, not a path")
    return label
def run_pipeline(fasta_text:str,enzyme:str,cut_offset:int=1,motif_len:int=4,window:int=20,permutation:tuple[int,...]|None=None,input_label:str="input.fasta")->str:
    """Run six deterministic analysis stages and return the complete report text."""
    label=_safe_label(input_label)
    records=l1.parse_fasta(fasta_text)
    if not records: raise ValueError("FASTA input contains no records")
    if not enzyme: raise ValueError("enzyme recognition site must not be empty")
    enzyme=enzyme.upper()
    # Validate enzyme and offset even when no site occurs.
    l1.find_sites(next(iter(records.values())),enzyme)
    if not isinstance(cut_offset,int) or isinstance(cut_offset,bool) or not 1<=cut_offset<=len(enzyme): raise ValueError("cut_offset must be from 1 through enzyme length")
    if not isinstance(motif_len,int) or isinstance(motif_len,bool) or motif_len<=0: raise ValueError("motif_len must be positive")
    name,seq=next(iter(records.items()))
    sites=l1.find_sites(seq,enzyme)
    fragments=l2.digest(seq,enzyme,cut_offset)
    X=[0,*sites,len(seq)]
    L=sorted(l3.delta_multiset(X).elements())
    brute=l3.brute_force_pdp(L)
    bb,stats=l4.partial_digest(L)
    candidates=sorted(set(x for x in L if x<max(L))) if L else []
    n=l3.n_from_len(len(L))
    tested=comb(len(candidates),n-2) if n is not None and n>=2 and len(candidates)>=n-2 else 0
    usable=[s for s in records.values() if s and len(s)>=motif_len]
    source_label="input FASTA"
    if len(usable)<2:
        fallback=l1.parse_fasta(_fixture("motif_example.txt"))
        usable=list(fallback.values());source_label="data/motif_example.txt"
    if any(len(s)<motif_len for s in usable): raise ValueError("motif length exceeds a DNA sequence length")
    starts,motif_score=l5.brute_force_motif(usable,motif_len)
    motif_score_at=l5.consensus_score(usable,starts,motif_len)
    greedy=l5.greedy_motif_search(usable,motif_len)
    greedy_score=l5.score(greedy)
    best_median,median_dist,vertices,leaves=l6.median_string_bb(usable,motif_len)
    if permutation is None:
        ptext=_fixture("permutation.txt").strip().replace(","," ").replace("(","").replace(")","")
        permutation=tuple(int(x) for x in ptext.split())
        perm_label="data/permutation.txt"
    else: permutation=tuple(permutation);perm_label="explicit input"
    trace=l7.simple_reversal_sort(permutation)
    distances=l7.bfs_distances(len(permutation))
    exact=distances[permutation]
    ratio=(len(trace)/exact) if exact else (1.0 if not trace else float("inf"))
    gc_rows="\n".join(f"{rid} {len(s)} {l1.gc_content(s):.3f}" for rid,s in records.items())
    recovered="yes" if X in bb or l3.mirror(X) in bb else "no"
    lines=[
      "BioKit report", "=============", f"input: {label}", f"enzyme={enzyme} cut_offset={cut_offset} motif_len={motif_len} window={window}", f"records: {len(records)}",
      "[1] FASTA summary", "name length GC", gc_rows,
      "[2] Restriction sites (1-based)", f"sequence: {name}", f"enzyme: {enzyme}", f"positions: {sites}",
      "[3] Digest fragments", f"lengths: {[len(x) for x in fragments]}",
      "[4] Partial digest reconstruction", f"sites X (from [2]): {X}", f"L = sorted Delta X: {L}", "brute_force_pdp", f"candidates tested: {tested}", f"solutions: {brute}", "partial_digest", f"recursive calls: {stats['calls']}", f"candidates tested: {stats['tested']}", f"solutions: {bb}", f"reconstructed: {recovered} (X is among the solutions)",
      "[5] Motif analysis", f"source: {source_label} ({len(usable)} sequences)", f"start vector: {tuple(starts)}", f"consensus: {l5.consensus([s[p-1:p-1+motif_len] for s,p in zip(usable,starts)])}", f"consensus score: {motif_score_at}", f"greedy score: {greedy_score}", f"brute-force score: {motif_score}", f"median string: {best_median}", f"total distance: {median_dist}", f"vertices visited: {vertices} / {(4**(motif_len+1)-1)//3}", f"leaves examined: {leaves} / {4**motif_len}",
      "[6] Rearrangement demo", f"source: {perm_label}", f"permutation: {permutation}", f"BFS exact distance: {exact}", "simple_reversal_sort:", " ".join(f"p({i},{j})" for (i,j),_ in trace), f"steps: {len(trace)}", f"approximation ratio: {len(trace)} / {exact} = {ratio:g}", f"pancake_sort((3,1,4,2)): {l7.pancake_sort((3,1,4,2))}", "end of report"]
    return "\n".join(lines)+"\n"
