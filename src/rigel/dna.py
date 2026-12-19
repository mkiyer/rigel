"""DNA ambiguity codes shared by reference reporting and simulation."""

IUPAC_BASES = b"ACGTRYSWKMBDHVNacgtryswkmbdhvn"
_COMPLEMENTS = b"TGCAYRSWMKVHDBNtgcayrswmkvhdbn"
_NORMAL_BASE = bytes(i if i in IUPAC_BASES else ord("N") for i in range(256))
DNA_COMPLEMENT = _NORMAL_BASE.translate(bytes.maketrans(IUPAC_BASES, _COMPLEMENTS))


def reference_bases(seq: str) -> bytes:
    """Map reference characters outside the DNA ambiguity alphabet to an unknown base."""
    return seq.encode("ascii", errors="replace").translate(_NORMAL_BASE)


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    return seq.encode("ascii", errors="replace").translate(DNA_COMPLEMENT)[::-1].decode("ascii")
