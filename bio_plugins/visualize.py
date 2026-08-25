import re

import pandas as pd
import matplotlib.pyplot as plt
from mloda.provider import FeatureGroup

class InfographicFeatureGroup(FeatureGroup):
    """
    Renders the MolPhase Infographic based on 6 underlying profiles:
    1. IDR (Intrinsically Disordered Regions)
    2. Pi-Pi (Pi interactions)
    3. PLD (Prion-Like Domains)
    4. NCPR (Net Charge Per Residue)
    5. Hydrophobicity
    6. Entropy (LCRs)
    """

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name == "protein_profile_infographic"

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {
            Feature(name="gene_id"),
            Feature(name="idr_profile"),
            Feature(name="pipi_profile"),
            Feature(name="pld_profile"),
            Feature(name="ncpr_profile"),
            Feature(name="hydrophobicity_profile"),
            Feature(name="entropy_profile")
        }

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        results = []

        for index, row in data.iterrows():
            gene_id = row["gene_id"]
            
            idr_arr = row["idr_profile"]
            pipi_arr = row["pipi_profile"]
            pld_arr = row["pld_profile"]
            ncpr_arr = row["ncpr_profile"]
            hydro_arr = row["hydrophobicity_profile"]
            entropy_arr = row["entropy_profile"]

            if idr_arr is None or len(idr_arr) == 0:
                results.append(None)
                continue
                
            length = len(idr_arr)
            x = list(range(1, length + 1))

            fig, axs = plt.subplots(6, 1, figsize=(10, 12), sharex=True)
            fig.suptitle(f"MolPhase Analysis for {gene_id}", fontsize=16)

            # --- 1. IDR ---
            axs[0].plot(x, idr_arr, color='firebrick')
            axs[0].set_ylabel("IDR")
            axs[0].axhline(y=0.5, color='gray', linestyle='--', linewidth=0.5)
            axs[0].set_ylim([-0.1, 1.1])

            # --- 2. Pi-Pi ---
            axs[1].plot(x, pipi_arr, color='cornflowerblue')
            axs[1].set_ylabel("Pi-Pi")

            # --- 3. PLD ---
            axs[2].plot(x, pld_arr, color='red')
            axs[2].set_ylabel("PLD")
            axs[2].axhline(y=0.5, color='gray', linestyle='--', linewidth=0.5)

            # --- 4. NCPR (Bar chart in the paper) ---
            axs[3].bar(x, ncpr_arr, color=['royalblue' if val > 0 else 'indianred' for val in ncpr_arr])
            axs[3].set_ylabel("NCPR")

            # --- 5. Hydrophobicity ---
            axs[4].plot(x, hydro_arr, color='purple')
            axs[4].set_ylabel("Hydrophobicity")

            # --- 6. Entropy ---
            axs[5].plot(x, entropy_arr, color='mediumseagreen')
            axs[5].set_ylabel("Entropy")
            axs[5].set_xlabel("Amino Acid Position")

            # Formatting
            for ax in axs:
                ax.spines['top'].set_visible(False)
                ax.spines['right'].set_visible(False)

            plt.tight_layout()
            
            # gene_id can be user input; keep the filename filesystem-safe.
            safe_id = re.sub(r"[^A-Za-z0-9._-]", "_", str(gene_id))
            output_path = f"{safe_id}_molphase_profile.png"
            plt.savefig(output_path, dpi=300)
            plt.close(fig)
            
            results.append(f"Saved infographic as {output_path}")

        return pd.Series(results, index=data.index)
