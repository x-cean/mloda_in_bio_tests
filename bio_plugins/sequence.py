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
        return getattr(options, "input_features", {Feature(name="gene_id")})

    @classmethod
    def calculate_feature(cls, data: pd.DataFrame, features: list) -> pd.DataFrame:
        print(f"[{cls.__name__}] Recieved data type: {type(data)}")
        sequences = []
        uniprot_ids = []
        
        # Determine if we have uniprot_query passed in directly from the new CLI 
        has_uids = "uniprot_query" in data.columns

        for idx, row in data.iterrows():
            gene_id = row["gene_id"]
            uid_input = row["uniprot_query"] if has_uids else None
            
            if pd.notna(uid_input):
                 # Exact sequence query
                 url = f"https://rest.uniprot.org/uniprotkb/search?query=accession:{uid_input}&format=json&size=1"
            else:
                 # Symbol search query 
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
