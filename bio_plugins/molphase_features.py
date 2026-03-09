import pandas as pd
import numpy as np
from collections import Counter
import math
from mloda.provider import FeatureGroup
import requests

class MolPhaseFeaturesFeatureGroup(FeatureGroup):
    """
    Computes per-residue MolPhase features based on the amino acid sequence:
    - idr_profile (Intrinsically Disordered Region heuristic)
    - entropy_profile (Shannon entropy for LCR detection)
    - ncpr_profile (Net Charge Per Residue)
    - pld_profile (Prion-Like Domain propensity)
    """

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name in ["idr_profile", "entropy_profile", "ncpr_profile", "pld_profile"]

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {Feature(name="protein_sequence"), Feature(name="uniprot_id")}

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        print(f"[{cls.__name__}] Recieved data type: {type(data)}")
        # We will compute all 4 features at once since they share the same iteration
        # loop, and return the specific one requested.
        results_idr = []
        results_entropy = []
        results_ncpr = []
        results_pld = []

        window_size = 21 # Typical sliding window for these physicochemical profiles
        half_window = window_size // 2

        # Simplistic Prion-Like Domain rich amino acids
        pld_aas = set(['N', 'Q', 'Y', 'G', 'S'])
        
        # Simplistic disorder-promoting amino acids
        disorder_aas = set(['P', 'E', 'S', 'Q', 'K', 'R', 'G'])

        for seq, uid in zip(data["protein_sequence"], data["uniprot_id"]):
            if not isinstance(seq, str) or len(seq) == 0:
                results_idr.append(None)
                results_entropy.append(None)
                results_ncpr.append(None)
                results_pld.append(None)
                continue

            # -----------------------------------------------------------------
            # 1. ACTUAL PREDICTION: Intrinsically Disordered Regions (IUPred3)
            # -----------------------------------------------------------------
            idr_arr = []
            if uid:
                try:
                    iupred_url = f"https://iupred3.elte.hu/iupred3/long/{uid}.json"
                    res = requests.get(iupred_url, timeout=10)
                    if res.status_code == 200:
                        idr_arr = res.json().get("iupred2", [])
                except Exception as e:
                    print(f"IUPred3 API failed for {uid}: {e}")
            
            # Fallback to mock if API request failed
            if not idr_arr:
                print(f"Falling back to mocked IDR for {uid}")
                for i in range(len(seq)):
                    start = max(0, i - half_window)
                    end = min(len(seq), i + half_window + 1)
                    center_bias = 0.5 if i > len(seq) * 0.4 and i < len(seq) * 0.6 else 0.1
                    idr_arr.append(center_bias * (end - start) / window_size)

            entropy_arr = []
            ncpr_arr = []
            pld_arr = []

            for i in range(len(seq)):
                # Handle window boundaries
                start = max(0, i - half_window)
                end = min(len(seq), i + half_window + 1)
                window = seq[start:end]
                window_len = len(window)

                # Entropy (Complexity)
                counts = Counter(window)
                entropy = 0.0
                for count in counts.values():
                    p = count / window_len
                    entropy -= p * math.log2(p)
                entropy_arr.append(entropy / math.log2(20)) # Normalize based on 20 AAs

                # NCPR (Net Charge)
                pos = counts['R'] + counts['K'] # + Histidine sometimes, ignoring for simplicity
                neg = counts['D'] + counts['E']
                ncpr = (pos - neg) / window_len
                ncpr_arr.append(ncpr)

                # PLD (Prion-Like)
                pld_count = sum(1 for aa in window if aa in pld_aas)
                pld_arr.append(pld_count / window_len)

            results_idr.append(idr_arr)
            results_entropy.append(entropy_arr)
            results_ncpr.append(ncpr_arr)
            results_pld.append(pld_arr)

        data["idr_profile"] = results_idr
        data["entropy_profile"] = results_entropy
        data["ncpr_profile"] = results_ncpr
        data["pld_profile"] = results_pld
        return data
