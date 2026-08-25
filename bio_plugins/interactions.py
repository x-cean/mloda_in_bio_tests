import pandas as pd
from localcider.sequenceParameters import SequenceParameters
from mloda.provider import FeatureGroup

from ._windows import sliding_windows

# localCIDER raises SequenceException on anything outside the standard 20
# (real reviewed human proteins do contain U/X/B: P49908 has 10 U), so the
# alphabet is checked up front and the whole panel is skipped with a reason
# instead of crashing the run.
STANDARD_AAS = frozenset("ACDEFGHIKLMNPQRSTVWY")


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

            nonstandard = set(seq) - STANDARD_AAS
            if nonstandard:
                print(
                    f"Warning: sequence contains non-standard residues "
                    f"{sorted(nonstandard)}; charge patterning skipped "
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
    Computes Pi-Pi interaction profiles and Hydrophobicity.
    """

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name in ["pipi_profile", "hydrophobicity_profile"]

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {Feature(name="protein_sequence")}

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        window_size = 21

        # Kyte-Doolittle scale
        kd_scale = {
            'A': 1.8, 'R': -4.5, 'N': -3.5, 'D': -3.5, 'C': 2.5,
            'Q': -3.5, 'E': -3.5, 'G': -0.4, 'H': -3.2, 'I': 4.5,
            'L': 3.8, 'K': -3.9, 'M': 1.9, 'F': 2.8, 'P': -1.6,
            'S': -0.8, 'T': -0.7, 'W': -0.9, 'Y': -1.3, 'V': 4.2
        }
        
        # Pi-interacting amino acids (Tyrosine, Phenylalanine, Tryptophan, Arginine)
        pi_aas = set(['Y', 'F', 'W', 'R'])

        results_hydro = []
        results_pipi = []

        for seq in data["protein_sequence"]:
            if not isinstance(seq, str) or len(seq) == 0:
                results_hydro.append(None)
                results_pipi.append(None)
                continue

            hydro_arr = []
            pipi_arr = []

            for window in sliding_windows(seq, window_size):
                window_len = len(window)

                # Hydrophobicity
                hydro_sum = sum(kd_scale.get(aa, 0) for aa in window)
                hydro_arr.append(hydro_sum / window_len)

                # Pi-Pi interactions (Frequency of Pi AAs)
                pipi_count = sum(1 for aa in window if aa in pi_aas)
                pipi_arr.append(pipi_count / window_len)

            results_hydro.append(hydro_arr)
            results_pipi.append(pipi_arr)

        data["hydrophobicity_profile"] = results_hydro
        data["pipi_profile"] = results_pipi
        return data
