# Setup

## Quick start on a fresh machine

```bash
sudo apt install python3.12-venv default-jre    # the only steps needing sudo
git clone git@github.com:x-cean/mloda_in_bio_tests.git
cd mloda_in_bio_tests
./setup.sh                                       # venv + deps + PScore data + tests
.venv/bin/python main.py --uniprot P35637        # writes Protein_P35637_molphase_profile.png
```

`setup.sh` is idempotent — re-run it any time.

## What the prerequisites are for

- `python3.12-venv` — this box ships Python 3.12 without `ensurepip`, so `python3 -m venv` fails without it.
- `default-jre` — PLAAC (panel 3, prion-like domains) is a Java program run as a subprocess. OpenJDK 21 verified working.

There is no C compiler here and none is needed: every pinned dependency ships a wheel or is pure Python.

## Manual setup (what setup.sh does)

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt

# PScore's database: 26 MB download, ~135 MB unpacked, deliberately not in git
curl -fL -o /tmp/pscore.tgz \
  https://cdn.elifesciences.org/articles/31486/elife-31486-code2-v2.tgz
tar -xzf /tmp/pscore.tgz -C /tmp
mv /tmp/SourceCodeS2/DBS vendor/pscore/DBS

.venv/bin/python -m pytest tests/     # 63 tests, ~7s
```

## Running

```bash
.venv/bin/python main.py --uniprot P35637     # exact accession, no lookup (recommended)
.venv/bin/python main.py FUS --organism 9606  # gene symbol + NCBI taxon id
.venv/bin/python main.py MORF8                # symbol alone, if unambiguous
.venv/bin/python cli.py                       # interactive, prompts for organism
```

Add `--refresh` to either entry point to ignore cached API responses.

A bare symbol often matches many species — `FUS` alone resolves to reviewed entries
in human, mouse, fly, *E. coli* and more, so the run stops and prints the candidates
rather than guessing. Pass `--organism` or `--uniprot` to disambiguate.

Output: `<gene_id>_molphase_profile.png` and `mloda_audit_trace.log` in the CWD.

## Network, cache, and degradation

The pipeline calls UniProt, MobiDB, and IUPred3, and runs PScore and PLAAC locally.
Raw responses and subprocess results are cached in `.mloda_cache/` (gitignored), so
only the first run per accession touches the network: a cold FUS run is ~13s, a warm
one under 2s.

If a source is unavailable the figure says so on the affected panel and the rest is
still drawn. Two exceptions are deliberate hard failures: both disorder sources down
(nothing left to draw on panel 1), and any residue-alignment mismatch (a silently
dropped panel would hide a broken mapping).

Skipping the PScore download or the JRE therefore costs you panel 2 or panel 3,
annotated on the figure — not the whole run.

## Vendored tools (not on PyPI)

- **PLAAC** — precompiled JAR (MIT) from https://github.com/whitehead/plaac, committed at `vendor/plaac/plaac.jar` with its license. Needs the JRE above.
- **PScore** — the Vernon et al. eLife 31486 supplement program, committed at `vendor/pscore/`; its `DBS` data directory is fetched by `setup.sh` (see above). Runs on Python 3 with numpy only.

See CLAUDE.md for what each tool backs on the figure.
