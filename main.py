from bio_plugins import *
from mloda.user import mloda, PluginLoader

def test_pipeline():
    # The AI agent asks for the final processed infographic
    features = ["protein_profile_infographic"]
    
    # We supply the "gene_id" base data. HopA1 is a Pseudomonas syringae effector
    # mentioned in the paper, but let's test a couple well known ones too
    api_data = {
        "GeneData": {
            "gene_id": ["TP53", "BRCA1", "FUS"] # FUS is heavily involved in phase separation
        }
    }
    
    # Initialize all MLODA core plugins (including compute frameworks)
    PluginLoader.all()
    
    print("Agent requests: [protein_profile_infographic]")
    print(f"For genes: {api_data['GeneData']['gene_id']}")
    print("Executing MLODA pipeline...\n")
    
    result = mloda.run_all(
        features=features,
        compute_frameworks=["PandasDataFrame"],
        api_data=api_data,
        function_extender=[ComplianceAuditExtender()]
    )
    
    print(result[0])

if __name__ == "__main__":
    test_pipeline()
