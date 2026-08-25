"""Non-interactive single-protein run. See cli.py for the guided version.

    python main.py --uniprot P35637            # exact, no lookup, recommended
    python main.py FUS --organism 9606         # symbol + NCBI taxon id
    python main.py MORF8                       # symbol alone (must be unambiguous)
"""

import argparse
import sys

from bio_plugins import *
from bio_plugins._cache import set_refresh
from bio_plugins.audit_extender import ComplianceAuditExtender
from bio_plugins.sequence import AmbiguousGeneError, resolve_gene_symbol
from mloda.user import mloda, PluginLoader


def run_pipeline(gene_id=None, uniprot=None, organism_id=None, refresh=False):
    if not gene_id and not uniprot:
        raise ValueError("Pass a gene symbol or --uniprot ACCESSION.")
    if refresh:
        set_refresh(True)

    # Resolve the symbol up front rather than inside the DAG: mloda wraps
    # plugin exceptions in a generic Exception carrying a stringified
    # traceback, so an ambiguity raised in there reaches the user as a wall
    # of text instead of the candidate list.
    if not uniprot:
        candidates = resolve_gene_symbol(gene_id, organism_id)
        if not candidates:
            raise ValueError(
                f"No reviewed UniProt entry matches {gene_id!r}"
                + (f" for organism_id {organism_id}." if organism_id else ".")
            )
        if len(candidates) > 1:
            raise AmbiguousGeneError(gene_id, candidates)
        uniprot = candidates[0]["accession"]
        print(f"Resolved {gene_id} -> {uniprot} "
              f"({candidates[0]['organism']}: {candidates[0]['name']})")

    columns = {
        "gene_id": [gene_id or f"Protein_{uniprot}"],
        "uniprot_query": [uniprot],
    }

    PluginLoader.all()

    target = uniprot or gene_id
    print(f"Requesting protein_profile_infographic for {target}")
    print("Executing MLODA pipeline...\n")

    result = mloda.run_all(
        features=["protein_profile_infographic"],
        compute_frameworks=["PandasDataFrame"],
        api_data={"GeneData": columns},
        function_extender=[ComplianceAuditExtender()],
    )

    print(result[0])
    return result


def main():
    parser = argparse.ArgumentParser(
        description="Generate a phase-separation infographic for one protein."
    )
    parser.add_argument("gene", nargs="?", help="gene symbol, e.g. FUS")
    parser.add_argument("--uniprot", help="UniProt accession, e.g. P35637")
    parser.add_argument("--organism", help="NCBI taxon id, e.g. 9606 for human")
    parser.add_argument("--refresh", action="store_true",
                        help="ignore cached API responses")
    args = parser.parse_args()

    if not args.gene and not args.uniprot:
        parser.error("give a gene symbol or --uniprot ACCESSION")

    try:
        run_pipeline(args.gene, args.uniprot, args.organism, args.refresh)
    except (AmbiguousGeneError, ValueError) as exc:
        # A symbol like FUS matches reviewed entries in many species; make the
        # fix obvious rather than dumping a traceback.
        print(f"\n{exc}\n", file=sys.stderr)
        print("Rerun with --organism <taxid> or --uniprot <accession>.",
              file=sys.stderr)
        sys.exit(2)


if __name__ == "__main__":
    main()
