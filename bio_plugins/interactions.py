import pandas as pd
from mloda.provider import FeatureGroup

class ChargePatternFeatureGroup(FeatureGroup):
    """
    Computes Kappa and Omega charge patterns for the entire sequence (single score per protein).
    Kappa: Degree of mixing of charged amino acids along the sequence.
    Omega: Degree of mixing of charged residues plus proline.
    """

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name in ["kappa_score", "omega_score"]

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {Feature(name="protein_sequence")}

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        print(f"[{cls.__name__}] Recieved data type: {type(data)}")
        # For simplicity in this demo, we'll return a mock calculated score since the true 
        # Kappa/Omega calculation algorithm is complex and involves comparing to 
        # sequence permuted ensembles (Das and Pappu, 2013).
        results = []
        for seq in data["protein_sequence"]:
            if not isinstance(seq, str) or len(seq) == 0:
                results.append(None)
                continue
                
            # Mock value - higher means more localized charge blocks
            # We assign to all features requested (usually just kappa or omega)
            results.append(0.35)
                
        data["kappa_score"] = results
        data["omega_score"] = results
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
        print(f"[{cls.__name__}] Recieved data type: {type(data)}")
        window_size = 21
        half_window = window_size // 2
        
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

            for i in range(len(seq)):
                start = max(0, i - half_window)
                end = min(len(seq), i + half_window + 1)
                window = seq[start:end]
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
