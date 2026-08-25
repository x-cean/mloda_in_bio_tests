from bio_plugins._windows import sliding_windows


def test_one_window_per_residue():
    seq = "ACDEFGHIKLMNPQRSTVWY" * 3
    assert len(list(sliding_windows(seq, 21))) == len(seq)


def test_termini_are_truncated_not_padded():
    seq = "ACDEFGHIKLMNPQRSTVWYACDEF"
    windows = list(sliding_windows(seq, 21))
    # First residue: no left half, so 1 center + 10 right = 11.
    assert windows[0] == seq[:11]
    assert windows[-1] == seq[-11:]
    # Interior residue has the full window.
    assert windows[12] == seq[2:23]
    assert len(windows[12]) == 21


def test_sequence_shorter_than_window():
    seq = "ACDEF"
    windows = list(sliding_windows(seq, 21))
    assert len(windows) == 5
    assert all(w == seq for w in windows)
