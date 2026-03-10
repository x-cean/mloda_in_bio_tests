import sys
from bio_plugins import *
from mloda.user import mloda, PluginLoader
from bio_plugins.audit_extender import ComplianceAuditExtender

def print_banner():
    print("="*60)
    print("      Welcome to the MLODA Bio-Pipeline CLI")
    print("="*60)
    print("\nBefore we begin, a quick primer on Identifiers:")
    print(" - Gene Symbol (e.g. TP53): A friendly name given to a gene.")
    print("   (Our tool will try to find the canonical sequence for this).")
    print(" - UniProt ID  (e.g. P04637): A precise accession number for")
    print("   a *specific* protein sequence or isoform.\n")
    print("If you want exact physics profiles for a specific sequence variant,")
    print("we highly recommend using the UniProt ID directly.\n")
    print("-" * 60)

def main():
    print_banner()
    
    # Initialize all MLODA core plugins (including compute frameworks)
    PluginLoader.all()

    print("Select input type:")
    print("1: Gene Symbol (e.g., FUS, TP53)")
    print("2: UniProt Accession ID (e.g., P04637)")
    
    choice = input("\nEnter choice (1 or 2): ").strip()
    
    if choice not in ['1', '2']:
        print("Invalid choice. Exiting.")
        sys.exit(1)
        
    identifier = input("\nEnter the ID: ").strip()
    if not identifier:
        print("ID cannot be empty. Exiting.")
        sys.exit(1)

    # Set up the API payload for mloda based on the underlying graph structure.
    # The sequence plugin expects "gene_id" but we'll also allow "uniprot_id" to skip
    if choice == '1':
        api_data = {
            "GeneData": {
                "gene_id": [identifier]
            }
        }
    else:
        # User is skipping straightforward gene_id and jumping straight to uniprot sequences
        # We will populate uniprot_id, but add a dummy gene_id so the dataframe index works 
        # (since all the other plugins rely on "gene_id" existing to draw the graph titles).
        api_data = {
            "GeneData": {
                "gene_id": [f"Protein_{identifier}"], 
                "uniprot_query": [identifier]
            }
        }

    print("\nExecuting MLODA pipeline...\n")
    result = mloda.run_all(
        features=["protein_profile_infographic"],
        compute_frameworks=["PandasDataFrame"],
        api_data=api_data,
        function_extender=[ComplianceAuditExtender()]
    )
    
    print("\nPipeline Complete!")
    print(result[0])

if __name__ == "__main__":
    main()
