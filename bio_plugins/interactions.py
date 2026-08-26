import pandas as pd
from localcider.sequenceParameters import SequenceParameters
from mloda.provider import FeatureGroup

from ._windows import sliding_windows

from ._alphabet import nonstandard_residues

HYDRO_WINDOW = 21  # Kyte-Doolittle's own paper uses 7-21; 21 for structure


class ChargePatternFeatureGroup(FeatureGroup):
    """
    Whole-sequence charge patterning via localCIDER (Holehouse et al. 2017):
    - kappa_score: charge asymmetry vs a permuted-sequence ensemble
      (Das & Pappu 2013)
    - omega_score: patterning of proline AND charged residues
      (Martin et al. 2016) — a different parameter, computed separately
    - phase_plot_region: Das-Pappu diagram-of-states class (1-5)
    - fraction_positive / fraction_negative: the diagram's coordinates

    localCIDER's -1 sentinel (no charged residues) is stored as None so the
    figure renders "undefined", never the number -1.
    """

    PROVIDES = [
        "kappa_score",
        "omega_score",
        "phase_plot_region",
        "fraction_positive",
        "fraction_negative",
    ]

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name in cls.PROVIDES

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {Feature(name="protein_sequence")}

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        results = {name: [] for name in cls.PROVIDES}

        for seq in data["protein_sequence"]:
            if not isinstance(seq, str) or len(seq) == 0:
                raise ValueError(
                    "Empty sequence reached the charge-pattern group; "
                    "the sequence group should have raised earlier."
                )

            nonstandard = nonstandard_residues(seq)
            if nonstandard:
                print(
                    f"Warning: sequence contains non-standard residues "
                    f"{nonstandard}; charge patterning skipped "
                    f"(localCIDER cannot score them)."
                )
                for name in cls.PROVIDES:
                    results[name].append(None)
                continue

            params = SequenceParameters(seq)

            kappa = params.get_kappa()
            if kappa == -1:
                print("Note: kappa undefined for this sequence "
                      "(localCIDER sentinel; e.g. no charged residues).")
                kappa = None

            omega = params.get_Omega()
            if omega == -1:
                print("Note: omega undefined for this sequence "
                      "(localCIDER sentinel).")
                omega = None

            results["kappa_score"].append(kappa)
            results["omega_score"].append(omega)
            results["phase_plot_region"].append(params.get_phasePlotRegion())
            results["fraction_positive"].append(params.get_fraction_positive())
            results["fraction_negative"].append(params.get_fraction_negative())

        for name, values in results.items():
            data[name] = values
        return data

class InteractionsFeatureGroup(FeatureGroup):
    """
    Kyte-Doolittle hydropathy (1982 scale, raw values, window 21). The old
    pipi_profile (Y/F/W/R fraction heuristic) moved to PScoreFeatureGroup,
    which runs the real Vernon et al. predictor.
    """

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name == "hydrophobicity_profile"

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {Feature(name="protein_sequence")}

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        window_size = HYDRO_WINDOW

        # Kyte-Doolittle scale
        kd_scale = {
            'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5,
            'Q': -3.5, 'E': -3.5, 'G': -0.4, 'H': -3.2, 'I': 4.5,
            'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6,
            'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2
        }

        results_hydro = []

        for seq in data["protein_sequence"]:
            if not isinstance(seq, str) or len(seq) == 0:
                raise ValueError(
                    "Empty sequence reached the hydropathy group; "
                    "the sequence group should have raised earlier."
                )

            hydro_arr = []
            for window in sliding_windows(seq, window_size):
                hydro_sum = sum(kd_scale.get(aa, 0) for aa in window)
                hydro_arr.append(hydro_sum / len(window))
            results_hydro.append(hydro_arr)

        data["hydrophobicity_profile"] = results_hydro
        return data
