"""The figure: profile-length validation (9A) and the absence annotations
that replace the old fabricated curve."""

import matplotlib.pyplot as plt
import pytest

from bio_plugins.visualize import (
    ROW_INDEX,
    ProfileLengthError,
    build_figure,
)

N = 40
SEQ = "MASNDYTQQATQSYGAYPTQPGQGYSQQSSQPYGQQSYSG"[:N]


def _row(**overrides):
    row = {
        "gene_id": "FUS",
        "protein_sequence": SEQ,
        "protein_name": "RNA-binding protein FUS",
        "organism_name": "Homo sapiens",
        "reviewed": True,
        "uniprot_id": "P35637",
        "domain_track": [
            {"type": "Domain", "start": 10, "end": 25, "description": "RRM"},
            {"type": "Region", "start": 1, "end": 9, "description": "Disordered"},
        ],
        "idr_profile": [0.8] * N,
        "idr_profile_iupred": [0.6] * N,
        "pipi_profile": [3.7] * N,
        "pipi_edge_mask": [True] * 5 + [False] * (N - 10) + [True] * 5,
        "pscore_whole": 13.96,
        "pld_profile": [0.9] * N,
        "ncpr_profile": [0.1] * N,
        "fcr_profile": [0.3] * N,
        "hydrophobicity_profile": [-1.0] * N,
        "entropy_profile": [0.7] * N,
        "seg_regions": [[2, 8]],
        "plddt_folded_regions": [[12, 24]],
        "phase_separation_curated": ["phasepro"],
        "kappa_score": 0.1436,
        "omega_score": 0.3999,
        "fcr_score": 0.1673,
        "phase_plot_region": 1,
    }
    row.update(overrides)
    return row


def _close(fig):
    plt.close(fig)


def _panel(fig, profile_name):
    """Axes for a profile, looked up by name so a reorder cannot silently
    point a test at the wrong panel."""
    return fig.axes[ROW_INDEX[profile_name]]


def test_builds_track_and_seven_shared_x_rows():
    """The whole-protein scatter was replaced by the per-residue FCR row, so
    every axes on the figure now shares the residue axis."""
    from bio_plugins.visualize import TRACE_ROWS
    fig = build_figure(_row())
    assert len(fig.axes) == 1 + len(TRACE_ROWS) == 8
    track = fig.axes[0]
    for ax in fig.axes[1:]:
        assert ax.get_shared_x_axes().joined(ax, track)
    _close(fig)


def test_residue_axis_keeps_its_tick_labels():
    """Regression: blanking the track's labels used to blank every shared row,
    leaving the figure with no residue numbers anywhere."""
    fig = build_figure(_row())
    fig.canvas.draw()  # tick labels are not populated until a draw
    bottom_row = fig.axes[-1]  # last trace row
    assert bottom_row.get_xlabel() == "Residue position"
    labels = bottom_row.get_xticklabels()
    assert labels and labels[0].get_visible()
    assert any(t.get_text() for t in labels)
    # ...and the track above it stays unlabelled.
    assert not any(t.get_visible() and t.get_text()
                   for t in fig.axes[0].get_xticklabels())
    _close(fig)


def test_long_track_labels_are_truncated_to_their_bar():
    fig = build_figure(_row(domain_track=[
        {"type": "Domain", "start": 10, "end": 14,
         "description": "A very long domain description"},
    ]))
    label = [t.get_text() for t in fig.axes[0].texts]
    assert all(len(t) <= 4 for t in label), label
    _close(fig)


def test_length_mismatch_names_the_offender():
    with pytest.raises(ProfileLengthError, match="ncpr_profile has 5 values"):
        build_figure(_row(ncpr_profile=[0.1] * 5))


def test_missing_iupred_is_annotated_not_faked():
    fig = build_figure(_row(idr_profile_iupred=None))
    texts = [t.get_text() for ax in fig.axes for t in ax.texts]
    assert "IUPred3 unavailable" in texts
    _close(fig)


def test_missing_consensus_states_the_reason():
    fig = build_figure(_row(idr_profile=None))
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "MobiDB consensus unavailable" in texts
    _close(fig)


def test_missing_pscore_and_plaac_state_reasons():
    fig = build_figure(_row(pipi_profile=None, pld_profile=None))
    texts = " ".join(t.get_text() for ax in fig.axes for t in ax.texts)
    assert "PScore unavailable" in texts
    assert "PLAAC unavailable" in texts
    _close(fig)


def test_header_carries_identity_and_scores():
    fig = build_figure(_row())
    title = fig._suptitle.get_text()
    for fragment in ["P35637", "Homo sapiens", "reviewed", "40 aa",
                     "0.144", "0.400", "13.96", "phasepro"]:
        assert fragment in title
    _close(fig)


def test_undefined_kappa_renders_undefined_not_minus_one():
    fig = build_figure(_row(kappa_score=None, omega_score=None))
    title = fig._suptitle.get_text()
    assert "undefined" in title and "-1" not in title
    _close(fig)


def test_nonstandard_sequence_header_says_undefined():
    """localCIDER cannot score U/X/B, so the header must say so rather than
    print a sentinel or a stale number."""
    fig = build_figure(_row(kappa_score=None, omega_score=None,
                            fcr_score=None, phase_plot_region=None))
    title = fig._suptitle.get_text()
    assert "Das-Pappu region undefined" in title
    assert title.count("undefined") >= 4
    _close(fig)


def test_panel_order():
    """Disorder frames it, the two LLPS predictors follow, then the charge
    pair read together, then hydropathy, then complexity."""
    from bio_plugins.visualize import TRACE_ROWS
    names = [n for n, _, _ in TRACE_ROWS]
    assert names == [
        "idr_profile", "pld_profile", "pipi_profile",
        "ncpr_profile", "fcr_profile",
        "hydrophobicity_profile", "entropy_profile",
    ]
    # NCPR and FCR must stay adjacent: they are read against each other.
    assert ROW_INDEX["fcr_profile"] == ROW_INDEX["ncpr_profile"] + 1


def test_hydropathy_and_ncpr_render_as_bars_not_lines():
    fig = build_figure(_row())
    hydro_ax = _panel(fig, "hydrophobicity_profile")
    ncpr_ax = _panel(fig, "ncpr_profile")
    for ax in (hydro_ax, ncpr_ax):
        assert ax.containers, "expected a BarContainer"
        assert len(ax.containers[0]) == N
        assert not ax.lines or all(
            len(ln.get_xdata()) == 2 for ln in ax.lines
        ), "only the zero baseline may be a line"
    _close(fig)


def test_signed_bars_are_colored_by_sign():
    from bio_plugins.visualize import HYDRO_COLORS
    import matplotlib.colors as mcolors
    profile = [-2.0] * (N // 2) + [1.5] * (N - N // 2)
    fig = build_figure(_row(hydrophobicity_profile=profile))
    bars = _panel(fig, "hydrophobicity_profile").containers[0]
    hydrophobic = mcolors.to_rgba(HYDRO_COLORS[0])
    hydrophilic = mcolors.to_rgba(HYDRO_COLORS[1])
    assert bars[0].get_facecolor() == hydrophilic   # negative -> water
    assert bars[-1].get_facecolor() == hydrophobic  # positive -> oil
    _close(fig)


def test_bar_panels_carry_a_direction_key():
    fig = build_figure(_row())
    texts = " ".join(
        t.get_text()
        for t in _panel(fig, "hydrophobicity_profile").texts
        + _panel(fig, "ncpr_profile").texts
    )
    for fragment in ["hydrophobic", "hydrophilic", "basic", "acidic"]:
        assert fragment in texts
    _close(fig)


def test_fcr_panel_is_single_color_bars_with_thresholds():
    """FCR is never negative, so it gets one color, not a diverging pair,
    plus the Das-Pappu FCR isolines the removed scatter used to draw."""
    import matplotlib.colors as mcolors
    from bio_plugins.visualize import FCR_COLOR, FCR_THRESHOLDS
    fig = build_figure(_row())
    fcr_ax = _panel(fig, "fcr_profile")
    bars = fcr_ax.containers[0]
    assert len(bars) == N
    expected = mcolors.to_rgba(FCR_COLOR)
    assert all(b.get_facecolor() == expected for b in bars)
    drawn = {round(ln.get_ydata()[0], 3) for ln in fcr_ax.lines}
    assert set(FCR_THRESHOLDS) <= drawn
    assert fcr_ax.get_ylim()[0] == 0
    _close(fig)


def test_fcr_exposes_charge_that_ncpr_cancels():
    """The point of the panel: a charge-balanced stretch reads as zero on
    NCPR but high on FCR, and must not look like an uncharged stretch."""
    balanced = [0.0] * N          # net zero everywhere
    mixed = [0.0] * 20 + [0.6] * 20   # first half uncharged, second half charged
    fig = build_figure(_row(ncpr_profile=balanced, fcr_profile=mixed))
    fcr_bars = _panel(fig, "fcr_profile").containers[0]
    assert fcr_bars[0].get_height() == 0.0
    assert fcr_bars[-1].get_height() == 0.6
    _close(fig)


def test_header_carries_fcr_and_region():
    fig = build_figure(_row())
    title = fig._suptitle.get_text()
    assert "FCR 0.167" in title
    assert "Das-Pappu region 1" in title
    assert "weak polyampholyte" in title
    _close(fig)
