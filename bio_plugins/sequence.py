import requests
from mloda.provider import FeatureGroup
import pandas as pd


class ProteinSequenceFeatureGroup(FeatureGroup):
    """
    Given a Gene Name or UniProt ID, fetches the amino acid sequence from UniProt.
    """

    @classmethod
    def match_feature_group_criteria(cls, feature_name: str, *args, **kwargs) -> bool:
        return feature_name in ["protein_sequence", "uniprot_id"]

    def input_features(self, options, feature_name):
        from mloda.user import Feature
        return {Feature(name="gene_id")}

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        print(f"[{cls.__name__}] Recieved data type: {type(data)}")
        sequences = []
        uniprot_ids = []
        for gene_id in data["gene_id"]:
            # Simple UniProt REST API query
            url = f"https://rest.uniprot.org/uniprotkb/search?query=gene:{gene_id}&format=json&size=1"
            response = requests.get(url)
            
            if response.status_code == 200 and response.json().get("results"):
                # Take the sequence from the first result
                seq = response.json()["results"][0]["sequence"]["value"]
                uid = response.json()["results"][0]["primaryAccession"]
                sequences.append(seq)
                uniprot_ids.append(uid)
                print(f"\n--- Fetched Protein: {gene_id} (UniProt: {uid}) ---")
                print(f"Sequence:\n{seq}\n")
            else:
                sequences.append(None)
                uniprot_ids.append(None)
                print(f"Warning: Could not fetch sequence for {gene_id}")
                
        data["protein_sequence"] = sequences
        data["uniprot_id"] = uniprot_ids
        return data
