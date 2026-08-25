"""Sliding-window iteration shared by the per-residue profile groups.

Convention (Das-Pappu style, documented rather than hidden): windows are
truncated at the termini, not zero-padded. Position i gets
seq[max(0, i-half) : i+half+1], so the first and last half-window residues
are averaged over fewer than `size` residues. Every per-residue profile in
the pipeline uses this same convention; localCIDER's linear profiles do NOT
(they zero-pad), which is why NCPR/hydropathy stay hand-rolled.
"""


def sliding_windows(seq: str, size: int):
    """Yield one window per residue of seq, truncated at the termini.

    len(list(sliding_windows(seq, size))) == len(seq) always; profile
    builders can rely on that for the length == sequence invariant.
    """
    half = size // 2
    n = len(seq)
    for i in range(n):
        yield seq[max(0, i - half):min(n, i + half + 1)]
