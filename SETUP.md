# Setup

## System prerequisites (one-time, needs sudo)

```bash
sudo apt install python3.12-venv default-jre
```

- `python3.12-venv` — this box ships Python 3.12 without `ensurepip`, so `python3 -m venv` fails without it.
- `default-jre` — PLAAC (panel 3, prion-like domains) is a Java program run as a subprocess. OpenJDK 21 verified working.

There is no C compiler on this machine and none is needed: every pinned dependency has a wheel or is pure Python.

## Environment

```bash
python3 -m venv .venv
.venv/bin/pip install -r requirements.txt
```

Smoke test:

```bash
.venv/bin/python -c "import mloda, localcider, pandas, matplotlib, numpy; print('ok')"
```

## Running

```bash
.venv/bin/python cli.py     # interactive: gene symbol or UniProt accession
.venv/bin/python main.py    # hardcoded single-protein run
```

Both write `<gene_id>_molphase_profile.png` and `mloda_audit_trace.log` to the CWD.

## Network and cache

The pipeline calls UniProt, MobiDB, and IUPred3 over REST. Raw responses are
cached in `.mloda_cache/` (gitignored), so only the first run for a given
accession touches the network. Pass `--refresh` to `cli.py` to force refetching.

## Vendored tools (not on PyPI)

- **PLAAC** — precompiled JAR from https://github.com/whitehead/plaac, placed under `vendor/plaac/`. Needs the JRE above.
- **PScore** — the Vernon et al. eLife 31486 supplement program, placed under `vendor/pscore/` with its DBS data directory (~135 MB unpacked, gitignored). Runs on Python 3 with numpy only.

See CLAUDE.md for what each tool backs on the figure.
