"""DNA string utilities. Site positions are 1-based; GC-window starts are 0-based."""

_COMP = str.maketrans("ACGT", "TGCA")

def _dna(seq: str) -> str:
    if not isinstance(seq, str): raise TypeError("sequence must be a string")
    seq = seq.upper()
    if any(b not in "ACGT" for b in seq): raise ValueError("sequence must contain only A, C, G, and T")
    return seq

def complement(seq: str) -> str:
    """Return the Watson-Crick complement of a DNA sequence."""
    return _dna(seq).translate(_COMP)

def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return complement(seq)[::-1]

def gc_content(seq: str) -> float:
    """Return the G/C fraction; an empty sequence has fraction 0.0."""
    seq = _dna(seq)
    return (seq.count("G") + seq.count("C")) / len(seq) if seq else 0.0

def hydrogen_bonds(seq: str) -> int:
    """Return the number of A-T (2) and G-C (3) hydrogen bonds."""
    return sum(2 if b in "AT" else 3 for b in _dna(seq))

def is_palindromic_site(site: str) -> bool:
    """Return whether a site equals its reverse complement."""
    site = _dna(site)
    return site == reverse_complement(site)

def find_sites(seq: str, site: str) -> list[int]:
    """Return all overlapping site starts using 1-based coordinates."""
    seq, site = _dna(seq), _dna(site)
    if not site: raise ValueError("site must not be empty")
    return [i + 1 for i in range(len(seq) - len(site) + 1) if seq[i:i + len(site)] == site]

def most_gc_rich_window(seq: str, w: int = 20) -> tuple[int, str, float]:
    """Return (0-based start, window, GC fraction); ties keep the first window."""
    seq = _dna(seq)
    if not isinstance(w, int) or isinstance(w, bool) or w <= 0: raise ValueError("window length must be a positive integer")
    if w > len(seq): raise ValueError("window length cannot exceed sequence length")
    best_i = max(range(len(seq) - w + 1), key=lambda i: gc_content(seq[i:i+w]))
    part = seq[best_i:best_i+w]
    return best_i, part, gc_content(part)

def parse_fasta(text: str) -> dict[str, str]:
    """Parse multiline FASTA into insertion-ordered ID-to-uppercase-sequence records."""
    if not isinstance(text, str): raise TypeError("FASTA input must be a string")
    records: dict[str, str] = {}
    name = None
    chunks: list[str] = []
    def save() -> None:
        if name is not None: records[name] = _dna("".join(chunks))
    for raw in text.splitlines():
        line = raw.strip()
        if not line: continue
        if line.startswith(">"):
            save()
            header = line[1:].strip()
            if not header: raise ValueError("FASTA header must include an identifier")
            name = header.split()[0]
            if name in records: raise ValueError(f"duplicate FASTA identifier: {name}")
            chunks = []
        else:
            if name is None: raise ValueError("FASTA sequence data found before first header")
            chunks.append("".join(line.split()))
    save()
    return records

def storage_mb(n_bases: int, bits: int = 2) -> float:
    """Return decimal megabytes required for a fixed-width encoding."""
    if not isinstance(n_bases, int) or isinstance(n_bases, bool) or n_bases < 0: raise ValueError("n_bases must be a nonnegative integer")
    if not isinstance(bits, int) or isinstance(bits, bool) or bits < 0: raise ValueError("bits must be a nonnegative integer")
    return n_bases * bits / 8 / 1e6
