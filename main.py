import sys

from bio_plugins import *
from bio_plugins.audit_extender import ComplianceAuditExtender
from mloda.user import mloda, PluginLoader


def run_pipeline(gene_id: str = "MORF8"):
    features = ["protein_profile_infographic"]
    api_data = {
        "GeneData": {
            "gene_id": [gene_id]
        }
    }

    # Initialize all MLODA core plugins (including compute frameworks)
    PluginLoader.all()

    print(f"Requesting: {features} for {gene_id}")
    print("Executing MLODA pipeline...\n")

    result = mloda.run_all(
        features=features,
        compute_frameworks=["PandasDataFrame"],
        api_data=api_data,
        function_extender=[ComplianceAuditExtender()]
    )

    print(result[0])
    return result


if __name__ == "__main__":
    run_pipeline(sys.argv[1] if len(sys.argv) > 1 else "MORF8")
