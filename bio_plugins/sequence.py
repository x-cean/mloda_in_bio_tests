import requests
from mloda.provider import FeatureGroup
import pandas as pd


class ProteinSequenceFeatureGroup(FeatureGroup):
    """
    Given a Gene Name or UniProt ID, fetches the amino acid sequence from UniProt.
    """

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name == "protein_sequence"

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {Feature(name="gene_id")}

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        print(f"[{cls.__name__}] Recieved data type: {type(data)}")
        sequences = []
        for gene_id in data["gene_id"]:
            # Simple UniProt REST API query
            url = f"https://rest.uniprot.org/uniprotkb/search?query=gene:{gene_id}&format=json&size=1"
            response = requests.get(url)
            
            if response.status_code == 200 and response.json().get("results"):
                # Take the sequence from the first result
                seq = response.json()["results"][0]["sequence"]["value"]
                sequences.append(seq)
            else:
                sequences.append(None)
                print(f"Warning: Could not fetch sequence for {gene_id}")
                
        data["protein_sequence"] = sequences
        return data
