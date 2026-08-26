# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

A single-protein phase-separation viewer that runs as a DAG of
[mloda](https://github.com/mloda-ai/mloda) plugins. Input is a gene symbol or UniProt
accession; output is a PNG infographic: a curated UniProt feature track, six per-residue
rows, and a Das-Pappu diagram of states.

Every panel is now backed by a published method or an exact formula (see "Panel sources"
below). The heuristics and the hardcoded `0.35` are gone, as is the synthetic fallback
curve. Failures are loud: a missing data source is annotated on the figure or raises, and
nothing is ever fabricated to fill a gap.

## Environment & commands

The repo has its own venv at `.venv` (Python 3.12), created from `requirements.txt`.
See `SETUP.md` for the two `sudo apt` prerequisites (`python3.12-venv`, `default-jre`) —
this box has no `ensurepip` and no C compiler, so every dependency must ship a wheel or be
pure Python.

```bash
.venv/bin/python cli.py             # interactive: gene symbol or UniProt accession
.venv/bin/python cli.py --refresh   # ignore cached API responses
.venv/bin/python main.py [GENE]     # non-interactive single run (default MORF8)
.venv/bin/python -m pytest tests/   # 59 tests, ~7s
```

Both entry points write `<gene_id>_molphase_profile.png` and `mloda_audit_trace.log` into
the CWD. `.gitignore` covers `*molphase_profile.png` and `*.log`, but
`BRCA1/FUS/TP53_molphase_profile.png` were committed before that rule and are kept
deliberately as a before/after baseline.

Raw API responses and subprocess results are cached under `.mloda_cache/` (gitignored),
so only the first run per accession touches the network. A cold FUS run is ~13s, of which
~5s is PScore and ~4s is localCIDER; a warm run is under 2s.

## Architecture

Everything is driven by mloda's dependency resolution — there is no explicit pipeline
wiring. `mloda.run_all(features=["protein_profile_infographic"], ...)` walks backwards
through the DAG: each `FeatureGroup` declares which feature *names* it provides
(`match_feature_group_criteria`) and which it needs (`input_features`). Registration is
just subclass import — `from bio_plugins import *` is what makes the groups visible;
adding a plugin = adding a class and exporting it in `__init__.py`.

```
gene_id (+ uniprot_query, organism_id via api_data)
  |
  v
ProteinSequenceFeatureGroup ....... protein_sequence, uniprot_id, protein_name,
  |                                 organism_name, reviewed, uniprot_features
  +--> DomainTrackFeatureGroup .... domain_track                    (track)
  +--> MolPhaseFeaturesFeatureGroup idr_profile, idr_profile_iupred, (rows 1, 4, 6)
  |                                 entropy_profile, ncpr_profile,
  |                                 plddt_folded_regions, seg_regions,
  |                                 phase_separation_curated
  +--> PScoreFeatureGroup ......... pipi_profile, pipi_edge_mask,   (row 2)
  |                                 pscore_whole
  +--> PlaacFeatureGroup .......... pld_profile                      (row 3)
  +--> InteractionsFeatureGroup ... hydrophobicity_profile           (row 5)
  +--> ChargePatternFeatureGroup .. kappa_score, omega_score,        (row 7)
  |                                 phase_plot_region, fraction_pos/neg
  v
InfographicFeatureGroup ........... protein_profile_infographic (PNG)
```

`audit_extender.ComplianceAuditExtender` is an mloda `Extender` on
`ExtenderHook.FEATURE_GROUP_CALCULATE_FEATURE`, passed via `function_extender=[...]`; it
wraps every node's `calculate_feature` and logs group name (`__qualname__`), elapsed time,
and row count to `mloda_audit_trace.log`.

Conventions the plugins share: `calculate_feature` is a classmethod that receives the whole
pandas DataFrame, computes all of the group's features in one pass, assigns them as
list-valued columns, and returns the DataFrame. The sink returns a `pd.Series`. Per-residue
profiles are plain Python lists whose length must equal the sequence length — enforced by
`visualize._validate_profiles`, which raises `ProfileLengthError` naming the offender.

Shared helpers: `_http.get_json` (timeout `(10, 45)`, two retries, loud `FetchError`),
`_cache` (raw responses by source+accession), `_windows.sliding_windows` (the
truncate-at-termini window convention), `_alphabet.nonstandard_residues`,
`_mobidb.fetch_mobidb` (one GET, reused by two groups).

## Panel sources

| # | Panel | Source | Kind of "real" |
|---|---|---|---|
| 0 | Domain / feature track | UniProt curated features; Pfam via MobiDB as a silent cross-check | Fetched from the authority |
| 1 | Disorder overlay | MobiDB-lite consensus + IUPred3-long, divergence shaded | Fetched from the authorities |
| 2 | PLD | **PLAAC** (Lancaster et al. 2014), Java subprocess | Authors' own program, vendored |
| 3 | Pi-Pi | **PScore** (Vernon et al. 2018), per-residue | Authors' own program, vendored |
| 4 | NCPR | `(R+K − D+E)/window`, **window 10** (Das-Pappu convention), His excluded, **diverging bars** | Exact formula |
| 5 | FCR | `(R+K + D+E)/window`, window 10, single-color bars, Das-Pappu isolines at 0.25/0.35 | Exact formula |
| 6 | Hydropathy | Kyte-Doolittle 1982, raw scale, window 21, **diverging bars** | Exact formula |
| 7 | Entropy | Shannon entropy curve + curated SEG regions as reference marks | Exact formula + curated marks |
| — | Header | **localCIDER** kappa / Omega / FCR / phasePlotRegion, whole protein | Authors' own package |

Panel order is deliberate: disorder sets the frame, then the two published
phase-separation predictors (the drivers), then the charge pair NCPR/FCR which are read
against each other and must stay adjacent, then hydropathy, then complexity. Every axes
shares the residue x-axis — there is no whole-protein panel. `visualize.ROW_INDEX` maps a
profile name to its axes index; tests look panels up through it so a reorder cannot
silently point an assertion at the wrong panel.

**NCPR and FCR are the same two counts combined differently:** NCPR = (pos − neg)/w
cancels, FCR = (pos + neg)/w does not. A stretch with NCPR ≈ 0 is uncharged only if FCR
is also low; otherwise it is charge-balanced, which is what kappa measures globally. FCR
is never negative, so it gets one color (purple = NCPR's blue and red combined) rather
than a diverging pair. Hydropathy uses an oil/water palette (`darkgoldenrod`/`darkcyan`)
rather than reusing NCPR's blue/red, so the bar panels are not read as meaning the same
thing.

**The Das-Pappu diagram-of-states scatter was removed** (2026-08-26). Its region
boundaries were FCR isolines, so those thresholds (0.25 / 0.35) are now drawn as
horizontal reference lines on the FCR panel and the region classification is stated in
the header — position-resolved instead of one whole-protein dot. `fraction_positive` /
`fraction_negative` were dropped with it; `fcr_score` (localCIDER `get_FCR`) replaced
them. Restoring the panel means re-adding those two features and a scatter axes.

Header: accession, protein name, organism, review status, length, kappa, omega,
whole-protein PScore, and MobiDB's curated phase-separation flag.

Residual caveats, all labelled on the figure: PScore's per-residue output is the authors'
unvalidated extrapolation (they validated the whole-protein score) and carries constant
filler at both ends (drawn faint); panel 6's curve is Shannon entropy as a proxy with SEG
only as marks; the 21-residue window on panels 4/5/6 is our choice and is stated in the
caption.

Deliberately out of scope: batch/screener mode, metapredict (uninstallable here — no
wheel, needs a compiler and torch; MobiDB supplies the consensus it approximates),
ZipperDB, ProtParam header stats, InterPro (Pfam via MobiDB is already deduplicated),
pLDDT as a third curve on panel 1.

## Known gotchas

- **Feature-name collisions create graph cycles.** `ProteinSequenceFeatureGroup` *provides*
  `uniprot_id`, so an api_data column of that name makes the group depend on itself. That
  is why `cli.py` passes the accession as `uniprot_query` alongside a `gene_id`. Never
  reuse a produced feature name as an api_data column.
- **A group nothing requests never executes.** `ChargePatternFeatureGroup` was dead for
  months and its hardcoded `0.35` was invisible. `tests/test_dag_contract.py` now checks
  both directions; wire new features into `InfographicFeatureGroup.input_features` or the
  group silently does nothing.
- **`sharex` shares the tick formatter.** `set_xticklabels([])` on the feature track blanks
  the residue axis on *every* row below it. Use `tick_params(labelbottom=False)`.
- **PScore numbers from the second residue.** Output position `p` maps to sequence residue
  `p+1`; residues 1, n-1 and n get no score. The wrapper validates the mapping
  letter-by-letter and raises if it ever changes.
- **Both external tools go silent on non-standard residues.** localCIDER raises
  `SequenceException` and PScore emits nothing for `U`/`X`/`B` (real reviewed proteins have
  them: P49908 carries 10 `U`). Every consumer pre-checks the alphabet and skips its panel
  with a stated reason.
- **localCIDER returns `-1` as a sentinel**, not a value, when kappa/omega are undefined.
  It is stored as `None` and rendered "undefined".
- **Window sizes are per-profile and even sizes are not centered.** NCPR uses 10 (the
  Das-Pappu literature convention), hydropathy and entropy use 21. `sliding_windows`
  splits an even window `(size-1)//2` before and `size//2` after, so 10 means 4/5 and
  carries a half-residue phase shift; it previously returned `size+1` residues for even
  sizes. Every window size is printed on the figure (axis labels and caption).
- **UniProt symbol search needs filtering.** `gene:FUS` alone returns entries across many
  species and review states. The query always includes `reviewed:true`; organism is
  optional and ambiguity is resolved interactively in `cli.py`.

## Active design

The approved design doc and its eng review live at:

`~/.gstack/projects/x-cean-mloda_in_bio_tests/dev-main-design-20260820-151533.md`

The plan's 15 tasks are tracked in `tasks-eng-review-20260825-121930.jsonl` in the same
directory. Implemented so far: T1-T3, T5-T13, plus the DAG contract test from T14.
Remaining: the rest of T14 (recorded fixtures, the full R1-R6 sweep as separate files) and
anything the design doc lists under future work.

## Skill routing

When the user's request matches an available skill, invoke it via the Skill tool. When in doubt, invoke the skill.

Key routing rules:
- Product ideas/brainstorming → invoke /office-hours
- Strategy/scope → invoke /plan-ceo-review
- Architecture → invoke /plan-eng-review
- Design system/plan review → invoke /design-consultation or /plan-design-review
- Full review pipeline → invoke /autoplan
- Bugs/errors → invoke /investigate
- QA/testing site behavior → invoke /qa or /qa-only
- Code review/diff check → invoke /review
- Visual polish → invoke /design-review
- Ship/deploy/PR → invoke /ship or /land-and-deploy
- Save progress → invoke /context-save
- Resume context → invoke /context-restore
- Author a backlog-ready spec/issue → invoke /spec
