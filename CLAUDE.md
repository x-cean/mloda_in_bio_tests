# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A demo/prototype that runs a protein phase-separation ("MolPhase"-style) analysis pipeline as a
DAG of [mloda](https://github.com/mloda-ai/mloda) plugins. Input is a gene symbol or UniProt
accession; output is a 6-panel PNG infographic of per-residue profiles.

It is a **prototype**: several profiles are heuristics or hardcoded mocks, not the standard
published methods (see "Scientific validity" below). Treat existing numbers as placeholders,
not as results.

## Environment & commands

mloda is **not** installed in the system Python. It is installed editable from the sibling repo
`../mloda` into the shared venv at `../.venv` (Python 3.12, mloda 0.4.8). Always use that
interpreter:

```bash
../.venv/bin/python main.py    # hardcoded single-gene run (currently "MORF8")
../.venv/bin/python cli.py     # interactive: choose gene symbol vs. UniProt accession
```

Because mloda is editable-installed, changes in `../mloda` take effect immediately — check there
when debugging framework-level errors (that repo has its own CLAUDE.md and test suite).

There is no test suite, linter, or packaging config in this repo. Both entry points hit the
network (UniProt REST, IUPred3) and write into the CWD:
`<gene_id>_molphase_profile.png`, `mloda_audit_trace.log`, `error.log` — all gitignored.

## Architecture

Everything is driven by mloda's dependency resolution — there is no explicit pipeline wiring.
`mloda.run_all(features=["protein_profile_infographic"], ...)` walks backwards through the DAG:
each `FeatureGroup` in `bio_plugins/` declares which feature *names* it provides
(`match_feature_group_criteria`) and which it needs (`input_features`), and mloda schedules them.
Adding a plugin = adding a class to `bio_plugins/` and exporting it in `__init__.py`; nothing else
registers it.

The DAG, from source to sink:

- `api_data={"GeneData": {"gene_id": [...]}}` — root columns injected at `run_all` time.
- `sequence.ProteinSequenceFeatureGroup` → `protein_sequence`, `uniprot_id` (UniProt REST search).
- `molphase_features.MolPhaseFeaturesFeatureGroup` → `idr_profile`, `entropy_profile`,
  `ncpr_profile`, `pld_profile` (IUPred3 HTTP call for IDR; sliding window, size 21, for the rest).
- `interactions.InteractionsFeatureGroup` → `pipi_profile`, `hydrophobicity_profile`;
  `interactions.ChargePatternFeatureGroup` → `kappa_score`, `omega_score`.
- `visualize.InfographicFeatureGroup` → `protein_profile_infographic`, the matplotlib PNG.
- `audit_extender.ComplianceAuditExtender` is an mloda `Extender` on
  `ExtenderHook.FEATURE_GROUP_CALCULATE_FEATURE`, passed via `function_extender=[...]`; it wraps
  *every* node's `calculate_feature` and logs to `mloda_audit_trace.log`.

Conventions the plugins share: `calculate_feature` is a classmethod that receives the whole
pandas DataFrame, computes **all** of the group's features in one pass (they share the residue
loop), assigns them as list-valued columns, and returns the DataFrame. The sink group is the
exception — it returns a `pd.Series`. Per-residue profiles are plain Python lists whose length
must equal the sequence length.

## Known gotchas

- **Feature-name collisions create graph cycles.** `ProteinSequenceFeatureGroup` *provides*
  `uniprot_id`, so an input column named `uniprot_id` makes the group depend on itself. That is why
  `cli.py` passes the user's accession as `uniprot_query` and synthesizes a dummy
  `gene_id = "Protein_<accession>"` (the infographic titles and other groups require `gene_id` to
  exist). Never reuse a produced feature name as an api_data column.
- **Profile length mismatches crash the plot.** `visualize.py` builds the x-axis from
  `len(idr_profile)` and plots the other five arrays against it. When IUPred3 returned an array of
  a different length than the sequence, this raised `x and y must have same first dimension` (see
  `error.log`). Validate that every profile has `len(sequence)` elements before plotting.
- **UniProt lookup takes the first hit blind.** `query=gene:<symbol>&size=1` is unfiltered by
  organism or review status, so a symbol can silently resolve to the wrong species or an unreviewed
  entry. Add `AND reviewed:true AND organism_id:<taxid>` when correctness matters.
- IUPred3 failures fall back to a synthetic "bump in the middle" curve that looks like a real
  prediction — the fallback prints a warning, but nothing downstream marks the result as mocked.

## Scientific validity: what is mocked, and the standard tools to replace it with

Current state of each panel:

| Feature | Current implementation | Status |
| --- | --- | --- |
| `idr_profile` | IUPred3 REST, heuristic fallback | real when the API answers |
| `hydrophobicity_profile` | Kyte-Doolittle, window 21 | standard |
| `entropy_profile` | Shannon entropy over window, normalized by log2(20) | reasonable LCR proxy |
| `ncpr_profile` | (R+K − D+E)/window; His and termini ignored | simplified |
| `pld_profile` | fraction of N/Q/Y/G/S in window | ad-hoc heuristic |
| `pipi_profile` | fraction of Y/F/W/R in window | ad-hoc heuristic |
| `kappa_score`, `omega_score` | **hardcoded 0.35** | pure mock |

Reference tools to use when replacing the mocks or extending the analysis:

- **UniProt** (https://www.uniprot.org/) — sequence, functional annotation, tissue/subcellular
  localization, disease association. Only the sequence is used today.
- **BLAST** (https://blast.ncbi.nlm.nih.gov/Blast.cgi) — homologs and orthologs.
- **ProtParam** (https://web.expasy.org/protparam) — MW, pI, amino-acid composition; applicable
  per-domain. Not implemented.
- **CIDER** (http://pappulab.wustl.edu/CIDER/) — the correct source for kappa/omega and the
  charge/hydropathy classification of disordered sequences (Das & Pappu, 2013); this is what the
  hardcoded 0.35 stands in for. `localCIDER` is the Python package.
- **Disorder meta-predictors** (preferred over single predictors — they screen against known
  folded domains and cut false positives/negatives):
  - **MobiDB** (http://mobidb.bio.unipd.it/about) — folded domains, disorder, secondary structure,
    low-complexity regions.
  - **D2P2** (http://d2p2.pro/) — aggregated disorder and binding-site predictions, Pfam domains, PTMs.
  - **DisMeta** (http://www-nmr.cabm.rutgers.edu/bioinformatics/disorder/).
- **Phase-separation predictors:**
  - **Pi-Pi predictor** (Vernon et al., eLife 31486 supplement) — the real driving-force calculation
    that `pipi_profile` approximates.
  - **PLAAC** (http://plaac.wi.mit.edu/) — prion-like domains; the proper replacement for `pld_profile`.
  - **ZipperDB** (https://services.mbi.ucla.edu/zipperdb/) — fibril-forming segments (liquid-to-solid
    maturation). Not implemented.

When swapping a heuristic for a real method, keep it inside its existing `FeatureGroup` so the DAG
and the audit trace stay unchanged, and make failures explicit rather than falling back to
synthetic data.
