"""DNA operations and the genetic code."""
from math import ceil, log
from .lab1_dna import _dna

_CODE = {
 'TTT':'F','TTC':'F','TTA':'L','TTG':'L','TCT':'S','TCC':'S','TCA':'S','TCG':'S','TAT':'Y','TAC':'Y','TAA':'*','TAG':'*','TGT':'C','TGC':'C','TGA':'*','TGG':'W',
 'CTT':'L','CTC':'L','CTA':'L','CTG':'L','CCT':'P','CCC':'P','CCA':'P','CCG':'P','CAT':'H','CAC':'H','CAA':'Q','CAG':'Q','CGT':'R','CGC':'R','CGA':'R','CGG':'R',
 'ATT':'I','ATC':'I','ATA':'I','ATG':'M','ACT':'T','ACC':'T','ACA':'T','ACG':'T','AAT':'N','AAC':'N','AAA':'K','AAG':'K','AGT':'S','AGC':'S','AGA':'R','AGG':'R',
 'GTT':'V','GTC':'V','GTA':'V','GTG':'V','GCT':'A','GCC':'A','GCA':'A','GCG':'A','GAT':'D','GAC':'D','GAA':'E','GAG':'E','GGT':'G','GGC':'G','GGA':'G','GGG':'G'}
def _rna(s: str) -> str:
    if not isinstance(s,str): raise TypeError("sequence must be a string")
    s=s.upper()
    if any(c not in "ACGU" for c in s): raise ValueError("sequence must contain only A, C, G, and U")
    return s
def transcribe(dna: str) -> str:
    """Transcribe DNA to RNA, accepting either input case."""
    return _dna(dna).replace("T","U")
def translate(mrna: str) -> str:
    """Translate from the first AUG through the first stop or final full codon."""
    if not isinstance(mrna,str): raise TypeError("sequence must be a string")
    sequence=mrna.upper()
    if any(c not in "ACGTU" for c in sequence) or ("T" in sequence and "U" in sequence): raise ValueError("sequence must contain DNA or RNA nucleotide symbols")
    dna=sequence.replace("U","T"); start=dna.find("ATG")
    if start<0:return ""
    aa=[]
    for i in range(start,len(dna)-2,3):
        value=_CODE[dna[i:i+3]]
        if value=="*":break
        aa.append(value)
    return "".join(aa)
def classify(orig: str, mut: str) -> str:
    """Classify the translated effect of a supplied DNA or RNA sequence change."""
    po,pm=translate(orig),translate(mut)
    if len(orig)!=len(mut) and (len(mut)-len(orig))%3:return "Frameshift"
    if po==pm:return "Silent"
    if len(pm)<len(po) and po.startswith(pm):return "Nonsense"
    return "Missense"
def pcr_copies(cycles: int, efficiency: float=1.0) -> float:
    """Return idealized PCR copies relative to one starting copy."""
    if not isinstance(cycles,int) or isinstance(cycles,bool) or cycles<0:raise ValueError("cycles must be a nonnegative integer")
    if efficiency<0:raise ValueError("efficiency must be nonnegative")
    return (1+efficiency)**cycles
def cycles_needed(target: float, efficiency: float=1.0) -> int:
    """Return the smallest nonnegative cycle count reaching target copies."""
    if target<=0:raise ValueError("target must be positive")
    if efficiency<0:raise ValueError("efficiency must be nonnegative")
    if target<=1:return 0
    if efficiency==0:raise ValueError("zero efficiency cannot reach a target above one")
    return max(0,ceil(log(target,1+efficiency)-1e-12))
def digest(seq: str, site: str, cut_offset: int) -> list[str]:
    """Cut at each overlapping recognition site; cut offsets are boundary offsets from its first base."""
    seq,site=_dna(seq),_dna(site)
    if not site:raise ValueError("site must not be empty")
    if not isinstance(cut_offset,int) or isinstance(cut_offset,bool) or not 1<=cut_offset<=len(site):raise ValueError("cut_offset must be from 1 through the recognition-site length")
    if not seq:return []
    starts=[i for i in range(len(seq)-len(site)+1) if seq[i:i+len(site)]==site]
    cuts=sorted({i+cut_offset for i in starts if 0<i+cut_offset<len(seq)})
    points=[0,*cuts,len(seq)]
    return [seq[a:b] for a,b in zip(points,points[1:])]
def copy_sequential(s: str,n: int)->tuple[list[str],int]:
    if not isinstance(n,int) or isinstance(n,bool) or n<0:raise ValueError("n must be a nonnegative integer")
    return [s for _ in range(2**n)],2**n
def copy_doubling(s: str,n: int)->tuple[list[str],int]:
    if not isinstance(n,int) or isinstance(n,bool) or n<0:raise ValueError("n must be a nonnegative integer")
    pool=[s]
    for _ in range(n):pool=pool+pool
    return pool,n
