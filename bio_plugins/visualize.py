"""The infographic sink.

Pipeline shape (every arrow resolved by mloda, not wired here):

    gene_id
      |
      v
    ProteinSequenceFeatureGroup ....... protein_sequence, uniprot_id,
      |                                 protein_name, organism_name,
      |                                 reviewed, uniprot_features
      +--> DomainTrackFeatureGroup .... domain_track          (track, row 0)
      +--> MolPhaseFeaturesFeatureGroup idr_profile (MobiDB consensus),
      |                                 idr_profile_iupred,   (row 1)
      |                                 ncpr_profile,         (row 4)
      |                                 fcr_profile,          (row 5)
      |                                 entropy_profile,      (row 7)
      |                                 plddt_folded_regions, seg_regions,
      |                                 phase_separation_curated
      +--> PScoreFeatureGroup ......... pipi_profile, pipi_edge_mask,
      |                                 pscore_whole           (row 3)
      +--> PlaacFeatureGroup .......... pld_profile            (row 2)
      +--> InteractionsFeatureGroup ... hydrophobicity_profile (row 6)
      +--> ChargePatternFeatureGroup .. kappa_score, omega_score,
      |                                 fcr_score, phase_plot_region (header)
      v
    InfographicFeatureGroup ........... protein_profile_infographic (PNG)

build_figure() is pure (returns a Figure, touches no disk) so tests can
assert on the layout; calculate_feature() saves it.
"""

import re

import matplotlib
import pandas as pd
from mloda.provider import FeatureGroup

matplotlib.use("Agg")  # headless: no display on this machine
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402

from .interactions import HYDRO_WINDOW  # noqa: E402
from .molphase_features import ENTROPY_WINDOW, NCPR_WINDOW  # noqa: E402

# Order: disorder sets the frame, then the two published phase-separation
# predictors (the drivers), then the charge pair NCPR/FCR read together,
# then hydropathy, then complexity.
TRACE_ROWS = [
    ("idr_profile", "Disorder", "firebrick"),
    ("pld_profile", "PLD\n(PLAAC)", "darkorange"),
    ("pipi_profile", "Pi-Pi\n(PScore)", "cornflowerblue"),
    ("ncpr_profile", f"NCPR\n(w={NCPR_WINDOW})", None),
    ("fcr_profile", f"FCR\n(w={NCPR_WINDOW})", None),
    ("hydrophobicity_profile",
     f"Hydropathy\n(Kyte-Doolittle, w={HYDRO_WINDOW})", None),
    ("entropy_profile", f"Entropy\n(Shannon, w={ENTROPY_WINDOW})",
     "mediumseagreen"),
]

# Row index of a profile on the figure (0 is the feature track).
ROW_INDEX = {name: i + 1 for i, (name, _, _) in enumerate(TRACE_ROWS)}

# Diverging bar palettes. Hydropathy deliberately does NOT reuse NCPR's
# blue/red: same colors would imply the same meaning. Oil-vs-water instead.
HYDRO_COLORS = ("darkgoldenrod", "darkcyan")   # hydrophobic, hydrophilic
NCPR_COLORS = ("royalblue", "indianred")       # basic (+), acidic (-)

# FCR counts both signs, so it is never negative and gets a single color:
# purple, i.e. NCPR's blue and red combined. Same mnemonic as the maths.
FCR_COLOR = "rebeccapurple"

# Das & Pappu's region boundaries are FCR isolines, which is what the old
# scatter panel's diagonals were. Drawn here as horizontal thresholds so the
# classification survives per-residue instead of as one whole-protein dot.
FCR_THRESHOLDS = (0.25, 0.35)

# Feature-track lanes: (UniProt feature type, color, y-offset)
LANES = [
    ("Domain", "steelblue"),
    ("Zinc finger", "darkslateblue"),
    ("Region", "darkgoldenrod"),
    ("Compositional bias", "olivedrab"),
]

FOLDED_TYPES = ("Domain", "Zinc finger")

TRACK_LABEL_SIZE = 6
# Below this many characters an abbreviation carries no information ("B…"),
# so the bar is left unlabelled and its color/lane still identify it.
MIN_TRACK_LABEL_CHARS = 3

# Short forms for the header line; the scatter panel that spelled these out
# in full was replaced by the per-residue FCR panel.
DAS_PAPPU_REGIONS = {
    1: "weak polyampholyte, globule/tadpole",
    2: "boundary",
    3: "strong polyampholyte, coil/hairpin",
    4: "acidic strong polyelectrolyte, swollen coil",
    5: "basic strong polyelectrolyte, swollen coil",
}


class ProfileLengthError(ValueError):
    """A per-residue profile does not match the sequence length."""


def _validate_profiles(row, sequence):
    """Every present per-residue profile must be exactly len(sequence).

    A mismatch used to surface as matplotlib's "x and y must have same
    first dimension" deep inside the plot call; this names the offender.
    """
    n = len(sequence)
    checked = [name for name, _, _ in TRACE_ROWS] + [
        "idr_profile_iupred", "pipi_edge_mask"
    ]
    for name in checked:
        profile = row.get(name)
        if profile is None:
            continue
        if len(profile) != n:
            raise ProfileLengthError(
                f"{name} has {len(profile)} values but the sequence has {n} "
                f"residues ({row.get('uniprot_id')})."
            )


def _header_text(row):
    curated = row.get("phase_separation_curated")

    def num(value, fmt="{:.3f}"):
        return "undefined" if value is None else fmt.format(value)

    review = "reviewed (Swiss-Prot)" if row.get("reviewed") else "unreviewed (TrEMBL)"
    line1 = (
        f"{row.get('protein_name', '?')}  |  {row.get('uniprot_id', '?')}  |  "
        f"{row.get('organism_name', '?')}  |  {review}  |  "
        f"{len(row['protein_sequence'])} aa"
    )

    region = row.get("phase_plot_region")
    region_text = (
        f"Das-Pappu region {region} ({DAS_PAPPU_REGIONS.get(region, '?')})"
        if region is not None else "Das-Pappu region undefined"
    )
    line2 = (
        f"kappa {num(row.get('kappa_score'))}   "
        f"omega {num(row.get('omega_score'))}   "
        f"FCR {num(row.get('fcr_score'))}   {region_text}"
    )
    line3 = (
        f"PScore (whole protein) {num(row.get('pscore_whole'), '{:.2f}')}   "
        f"curated phase separation: "
        f"{', '.join(curated) if curated else 'not curated'}"
    )
    return line1, line2, line3


def _text_data_width(ax, text, fontsize):
    """Width of `text` in residues, measured on the real renderer.

    The predecessor guessed with a hardcoded 1.8 residues per character. That
    is pure axes geometry, so it is only right at one sequence length: it was
    calibrated near 430 aa, overflowed by 1.2x at FUS's 526 (adjacent
    C-terminal labels overprinted into an unreadable smear) and by 4.3x at
    BRCA1's 1863, while over-truncating short proteins. It also ignored the
    string: at 6pt the axes fit ~240 characters of "Basic and acidic residues"
    but only ~150 of "RRM", because uppercase glyphs are far wider. Measuring
    removes both errors and needs no constant.
    """
    artist = ax.text(0, 0, text, fontsize=fontsize)
    box = artist.get_window_extent(renderer=ax.figure.canvas.get_renderer())
    artist.remove()
    to_data = ax.transData.inverted().transform
    return to_data((box.x1, 0))[0] - to_data((box.x0, 0))[0]


def _fit_label(ax, label, width, fontsize=None):
    """Longest prefix of `label` that fits inside a `width`-residue bar.

    Returns "" when even a single character plus the ellipsis would spill,
    which is the honest outcome for a 3-residue compositional-bias span: no
    label at all beats a label bleeding over its neighbours.
    """
    fontsize = TRACK_LABEL_SIZE if fontsize is None else fontsize
    if _text_data_width(ax, label, fontsize) <= width:
        return label
    # Binary search the prefix length; the ellipsis rides along so the
    # measurement covers what is actually drawn.
    low, high = 0, len(label)
    while low < high:
        mid = (low + high + 1) // 2
        if _text_data_width(ax, label[:mid] + "…", fontsize) <= width:
            low = mid
        else:
            high = mid - 1
    return label[:low] + "…" if low >= MIN_TRACK_LABEL_CHARS else ""


def _draw_track(ax, track, n_residues):
    ax.set_xlim(1, n_residues)
    ax.set_ylim(0, len(LANES))
    ax.set_yticks([i + 0.5 for i in range(len(LANES))])
    ax.set_yticklabels([label for label, _ in LANES], fontsize=7)
    ax.tick_params(axis="y", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    if not track:
        ax.text(0.5, 0.5, "no curated UniProt features", ha="center",
                va="center", transform=ax.transAxes, fontsize=7, color="gray")
        return

    lane_index = {label: i for i, (label, _) in enumerate(LANES)}
    for span in track:
        i = lane_index.get(span["type"])
        if i is None:
            continue
        color = dict(LANES)[span["type"]]
        width = span["end"] - span["start"] + 1
        ax.broken_barh([(span["start"], width)], (i + 0.15, 0.7),
                       facecolors=color, alpha=0.75)
        label = _fit_label(ax, span["description"] or span["type"], width)
        if label:
            ax.text(span["start"] + width / 2, i + 0.5, label,
                    ha="center", va="center", fontsize=TRACK_LABEL_SIZE,
                    color="white", clip_on=True)


def _shade_folded(ax, track, plddt_regions):
    """Shade folded domains through a trace row, so peaks read as in/out."""
    for span in track or []:
        if span["type"] in FOLDED_TYPES:
            ax.axvspan(span["start"], span["end"], color="steelblue", alpha=0.12,
                       linewidth=0)
    for start, end in plddt_regions or []:
        ax.axvspan(start, end, color="gray", alpha=0.06, linewidth=0)


def _signed_bars(ax, x, profile, positive_color, negative_color):
    """Diverging bars for a signed quantity, colored by sign.

    A line would hide the zero crossing, which is the whole point for both
    hydropathy and net charge: which stretches are above it and which below.
    """
    ax.bar(x, profile, width=1.0,
           color=[positive_color if v > 0 else negative_color for v in profile])
    ax.axhline(0, color="gray", linewidth=0.5)


def _sign_key(ax, positive_label, negative_label, positive_color, negative_color):
    """Tiny inline key so each bar panel says what its two directions mean."""
    ax.text(0.005, 0.94, f"▲ {positive_label}", transform=ax.transAxes,
            fontsize=6, color=positive_color, va="top", ha="left")
    ax.text(0.005, 0.06, f"▼ {negative_label}", transform=ax.transAxes,
            fontsize=6, color=negative_color, va="bottom", ha="left")


def build_figure(row):
    """Build the infographic for one row. Pure: no disk, no pyplot state."""
    sequence = row["protein_sequence"]
    _validate_profiles(row, sequence)

    n = len(sequence)
    x = range(1, n + 1)
    track = row.get("domain_track")
    plddt = row.get("plddt_folded_regions")

    # One track plus N shared-x trace rows. Everything on the figure now
    # shares the residue axis; the whole-protein scatter panel was replaced
    # by the per-residue FCR row.
    fig = plt.figure(figsize=(11, 14))
    grid = GridSpec(
        1 + len(TRACE_ROWS), 1, figure=fig,
        height_ratios=[0.9] + [1.0] * len(TRACE_ROWS),
        hspace=0.35, left=0.11, right=0.97, top=0.90, bottom=0.06,
    )

    line1, line2, line3 = _header_text(row)
    fig.suptitle(
        f"Phase-separation profile: {row.get('gene_id', '?')}\n"
        f"{line1}\n{line2}\n{line3}",
        fontsize=10, y=0.982,
    )

    track_ax = fig.add_subplot(grid[0])
    _draw_track(track_ax, track, n)
    # labelbottom, NOT set_xticklabels([]): with sharex the formatter is
    # shared, so blanking labels here would blank the residue axis on every
    # row below.
    track_ax.tick_params(labelbottom=False)

    axes = []
    for i, (name, label, color) in enumerate(TRACE_ROWS):
        ax = fig.add_subplot(grid[i + 1], sharex=track_ax)
        axes.append(ax)
        profile = row.get(name)
        _shade_folded(ax, track, plddt)
        ax.set_ylabel(label, fontsize=8)
        ax.tick_params(labelsize=7)
        if i < len(TRACE_ROWS) - 1:
            ax.tick_params(labelbottom=False)
        for side in ("top", "right"):
            ax.spines[side].set_visible(False)

        if profile is None:
            ax.text(0.5, 0.5, _absence_reason(name, row), ha="center",
                    va="center", transform=ax.transAxes, fontsize=8,
                    color="firebrick")
            continue

        if name == "idr_profile":
            ax.plot(x, profile, color="firebrick", linewidth=1.2,
                    label="MobiDB-lite consensus")
            iupred = row.get("idr_profile_iupred")
            if iupred is not None:
                ax.plot(x, iupred, color="black", linestyle="--", linewidth=0.9,
                        label="IUPred3 long")
                ax.fill_between(x, profile, iupred, color="firebrick",
                                alpha=0.15, linewidth=0)
            else:
                ax.text(0.99, 0.05, "IUPred3 unavailable", ha="right",
                        va="bottom", transform=ax.transAxes, fontsize=7,
                        color="firebrick")
            ax.axhline(0.5, color="gray", linestyle="--", linewidth=0.5)
            ax.set_ylim(-0.05, 1.05)
            # Above the axes: the curves themselves live in the top-right
            # corner for disordered proteins, which is most of them here.
            ax.legend(fontsize=6, ncol=2, frameon=False,
                      loc="lower right", bbox_to_anchor=(1.0, 1.0))

        elif name == "pipi_profile":
            mask = row.get("pipi_edge_mask") or [False] * n
            # Edge residues carry the program's constant filler; draw faint.
            interior = [v if not m else None for v, m in zip(profile, mask)]
            edge = [v if m else None for v, m in zip(profile, mask)]
            ax.plot(x, edge, color="cornflowerblue", alpha=0.3, linewidth=0.9)
            ax.plot(x, interior, color="cornflowerblue", linewidth=1.2)

        elif name == "pld_profile":
            ax.plot(x, profile, color="darkorange", linewidth=1.2)
            ax.axhline(0.5, color="gray", linestyle="--", linewidth=0.5)
            ax.set_ylim(-0.05, 1.05)

        elif name == "hydrophobicity_profile":
            _signed_bars(ax, x, profile, *HYDRO_COLORS)
            _sign_key(ax, "hydrophobic", "hydrophilic", *HYDRO_COLORS)

        elif name == "ncpr_profile":
            _signed_bars(ax, x, profile, *NCPR_COLORS)
            _sign_key(ax, "basic (+)", "acidic (−)", *NCPR_COLORS)

        elif name == "fcr_profile":
            # Always >= 0, so a single color rather than a diverging pair.
            ax.bar(x, profile, width=1.0, color=FCR_COLOR)
            ax.set_ylim(0, max(max(profile), FCR_THRESHOLDS[-1]) * 1.1)
            for threshold in FCR_THRESHOLDS:
                ax.axhline(threshold, color="gray", linestyle=":", linewidth=0.7)
            ax.text(0.005, 0.94,
                    f"Das-Pappu thresholds {FCR_THRESHOLDS[0]} / "
                    f"{FCR_THRESHOLDS[1]}",
                    transform=ax.transAxes, fontsize=6, color="gray",
                    va="top", ha="left")

        elif name == "entropy_profile":
            ax.plot(x, profile, color="mediumseagreen", linewidth=1.2)
            for start, end in row.get("seg_regions") or []:
                ax.axvspan(start, end, color="mediumseagreen", alpha=0.15,
                           linewidth=0)

        else:
            ax.plot(x, profile, color=color, linewidth=1.2)

    axes[-1].set_xlabel("Residue position", fontsize=9)

    caption = (
        f"Windowed profiles are truncated at the termini, never zero-padded: "
        f"NCPR w={NCPR_WINDOW} (Das-Pappu convention; even, so 4 before / 5 "
        f"after), hydropathy w={HYDRO_WINDOW}, entropy w={ENTROPY_WINDOW}. "
        "NCPR is net charge (cancels out); FCR is total charge (never "
        "cancels), so a stretch with NCPR near zero is uncharged only if FCR "
        "is also low. Entropy is Shannon entropy as an "
        "LCR proxy; green bands are curated SEG low-complexity regions. PScore's "
        "per-residue curve is the authors' unvalidated extrapolation of a "
        "whole-protein score; faint segments are its constant-filler edges. "
        "Blue shading marks UniProt folded domains, gray marks AlphaFold "
        "high-pLDDT regions."
    )
    fig.text(0.5, 0.012, caption, ha="center", va="bottom", fontsize=6,
             color="dimgray", wrap=True)

    return fig


def _absence_reason(name, row):
    if name == "idr_profile":
        return "MobiDB consensus unavailable (IUPred3 shown alone below)"
    if name == "pipi_profile":
        return "PScore unavailable for this sequence"
    if name == "pld_profile":
        return "PLAAC unavailable for this sequence"
    return f"{name} unavailable"


class InfographicFeatureGroup(FeatureGroup):
    """
    Renders the phase-separation infographic: a curated feature track, six
    per-residue rows, and the Das-Pappu diagram of states.
    """

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name == "protein_profile_infographic"

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {
            Feature(name="gene_id"),
            Feature(name="protein_sequence"),
            Feature(name="protein_name"),
            Feature(name="organism_name"),
            Feature(name="reviewed"),
            Feature(name="uniprot_id"),
            Feature(name="domain_track"),
            Feature(name="idr_profile"),
            Feature(name="idr_profile_iupred"),
            Feature(name="pipi_profile"),
            Feature(name="pipi_edge_mask"),
            Feature(name="pscore_whole"),
            Feature(name="pld_profile"),
            Feature(name="ncpr_profile"),
            Feature(name="fcr_profile"),
            Feature(name="hydrophobicity_profile"),
            Feature(name="entropy_profile"),
            Feature(name="seg_regions"),
            Feature(name="plddt_folded_regions"),
            Feature(name="phase_separation_curated"),
            Feature(name="kappa_score"),
            Feature(name="omega_score"),
            Feature(name="fcr_score"),
            Feature(name="phase_plot_region"),
        }

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        results = []

        for _, row in data.iterrows():
            fig = build_figure(row)
            # gene_id can be user input; keep the filename filesystem-safe.
            safe_id = re.sub(r"[^A-Za-z0-9._-]", "_", str(row["gene_id"]))
            output_path = f"{safe_id}_molphase_profile.png"
            fig.savefig(output_path, dpi=200)
            plt.close(fig)
            results.append(f"Saved infographic as {output_path}")

        return pd.Series(results, index=data.index)
