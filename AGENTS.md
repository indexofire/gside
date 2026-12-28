# AGENTS.md

Agent guidance for this repository. Read this before writing or editing any code.

---

## Project Overview

- **Language**: Python 3.12 (standalone species-identification CLI, no frontend)
- **Package manager**: [pixi](https://pixi.sh) — conda tools (blast/minimap2/skani/mash/sourmash/gseek) + PyPI editable install via `pixi.toml`; `pyproject.toml` keeps `gseek` as a PyPI dependency for pip users while pixi installs the bioconda package
- **Linter + Formatter**: [ruff](https://docs.astral.sh/ruff/) (config in `pyproject.toml`; `pixi run -e dev check`, or the pip-installed dev extras)
- **Testing**: pytest — `tests/unit/` hermetic (no binaries), `tests/integration/` needs real binaries/databases (skipif-guarded)
- **Docs**: MkDocs Material + static-i18n, English default + Chinese secondary (`docs/*.md` + `*.zh.md` pairs)

---

## Environment Setup

```bash
# Install pixi (if not already installed)
curl -fsSL https://pixi.sh/install.sh | bash

# Install conda tools + editable package
pixi install
pip install -e .

# Optional docs extras (dev environment)
pip install -e .[dev]
```

Bioinformatics binaries come from the pixi `default` env; the Python package is
pip-installed (editable). `pip install -e .[dev]` adds pytest/ruff/pyright/mkdocs.

---

## Build / Run Commands

```bash
# Species identification (5 modes, default marker)
pixi run -e dev python -m gside scan contigs.fna --mode marker
pixi run -e dev python -m gside scan contigs.fna --mode all

# Database management
pixi run -e dev python -m gside db list
pixi run -e dev python -m gside db setup -d ani   # ani (default) | marker | mash | sourmash | gtdbtk | all
pixi run -e dev python -m gside db add -t marker -i ./my-marker -n my-marker
pixi run -e dev python -m gside db check ./my-marker

# After pip install -e ., the console script is also available
gside scan contigs.fna --mode ani
gside --version
```

Check `pixi.toml` for the canonical task definitions: `check`, `fix`, `typecheck`
and `cov` gate the code, `docs` / `docs-build` build the site; everything else runs
via `python -m` or the `gside` script. Run the tasks inside the dev environment
(`pixi run -e dev typecheck`); executing `.pixi/envs/dev/bin/pyright` from an
unactivated shell resolves a different interpreter and reports `rich` / `pydantic`
as unresolved.

**Keep `pixi.lock` in sync and on schema v7.** The lock is generated with
pixi >= 0.68 (v7), which no longer records an input hash for the editable
`gside = { path = ".", editable = true }` dependency — that hash used to churn
on every `pyproject.toml` edit. Manifest changes that alter the solve (version,
dependencies, platforms, features) still require `pixi lock --no-install`, and
CI enforces `pixi lock --check`.

---

## Lint / Format Commands

```bash
# Canonical tasks (the tools live in the dev environment)
pixi run -e dev check    # ruff check + ruff format --check
pixi run -e dev fix      # ruff check --fix + ruff format
# Equivalently, with the dev extras installed:
python -m ruff check src/ tests/
python -m ruff format --check src/ tests/
python -m ruff format src/ tests/
```

Config: `pyproject.toml` (`target-version = "py312"`, `line-length = 100`).
**Always run ruff before committing.** Fix all lint errors; do not use `# noqa`
suppression unless unavoidable, and always add a comment explaining why.

---

## Testing Commands

```bash
# Run all tests (dev env now ships pytest + pytest-cov)
pixi run -e dev pytest tests/ -q

# Run with verbose output
pixi run -e dev pytest tests/ -v

# Unit tests only (pure logic, no binaries/databases — always fast)
pixi run -e dev pytest tests/unit -q

# Integration tests (need blastn/skani/mash + databases)
pixi run -e dev pytest tests/integration -q

# With coverage (ratchet: must not drop below the committed floor)
pixi run -e dev pytest tests/ -q --cov=src/gside --cov-report=term-missing
```

Layout: `tests/unit/` = pure, hermetic, milliseconds; `tests/integration/` =
needs real binaries or databases (gated by `skipif`, never mock a binary —
either run it or skip). `TestSpeciesMarker` needs `blastn` resolvable via
`GSIDE_PIXI_BIN` or pixi env (discovery order: `src/gside/config.py`).
CI (`.github/workflows/test.yml`, pip channel): ruff check + format --check,
`pyright src/gside/` (must stay zero), `pytest -q --cov=src/gside`.
Binary-needing tests skip gracefully without conda tools; full runs happen
in the pixi dev env locally.
Baseline (2026-12-24, `GSIDE_DB_DIR` = repo `data/db`; GTDB-Tk absent):
**1062 collected / 1027 passed / 35 skipped**, total coverage **100.00%**.
Local coverage must never drop below its last high-water mark.
Enforced by `[tool.coverage.report] fail_under = 95` in `pyproject.toml` —
the 95 floor exists because CI checkouts lack the gitignored databases and
external tools; raise the floor in pyproject, pixi, CI and this file together
(`test_floors_agree`) when the CI floor climbs.

---

## Test-Driven Development (TDD)

TDD is mandatory for all behavior changes and bug fixes. No exceptions.

### The loop

1. **Red** — write a failing test FIRST that pins the desired behavior
   (unit test if the logic is pure, integration test if it needs a binary/DB).
   Run it, watch it fail for the right reason.
2. **Green** — write the minimal implementation that makes it pass.
3. **Refactor** — clean up with tests green; re-run the full suite + ruff.

### Rules

- **One behavior per test** — a test name states the behavior
  (`test_ani_beats_marker`, not `test_arbitrate2`).
- **New/changed code ships with tests.** A PR without a covering test is
  incomplete: pure helpers → `tests/unit/`; binary/DB paths →
  `tests/integration/` with `skipif` guards, never mocked binaries.
- **Bug fix = regression test first.** Reproduce with a failing test, then fix.
- **Coverage ratchet.** Canonical command is `pixi run -e dev cov` (explicit
  `--cov-fail-under`). The `fail_under` value in `pyproject.toml` IS enforced
  by pytest-cov whenever `--cov` runs without an explicit flag value, so the
  config and the flags must stay equal. CI checkouts lack the gitignored
  databases, so the CI ceiling sits ~1pt below local (CI ~96% vs local 97%)
  — the floor is 95 to hold in BOTH environments; local coverage must still
  never go below its last high-water mark. Raise the floor in `pyproject.toml`,
  the `cov` task, the CI workflow, and this file together — `test_floors_agree`
  fails otherwise. Capture exit codes **without pipes** (`cmd > log; echo $?`),
  pipes mask them.
- **Deterministic tests only.** No network, no wall-clock, no absolute paths
  outside the repo (use `tmp_path` + `monkeypatch`). Real binaries are fine;
  the network is not.
- **Fast unit suite.** `tests/unit` must finish in seconds; anything slower
  belongs in `tests/integration`.

---

## Code Style Guidelines

### Formatting
- Line length: **100 characters** (see `pyproject.toml`; not the ruff default 88)
- Indentation: **4 spaces** (never tabs)
- String quotes: **double quotes** (`"..."`)
- Keep functions small; JSON payloads are built as plain dicts

### Imports
- Use **absolute imports** only (`from gside.config import ...`); no relative imports
- Import order: stdlib → third-party → local (ruff isort-compatible)
- No wildcard imports (`from module import *`)

### Naming Conventions
| Construct | Convention | Example |
|---|---|---|
| Module/file | `snake_case` | `multigene_identifier.py` |
| Function | `snake_case` | `identify_multigene()` |
| Variable | `snake_case` | `db_dir` |
| Class | `PascalCase` | `MultiGeneResult` |
| Constant | `UPPER_SNAKE_CASE` | `_MIN_IDENTITY` |
| Private | leading underscore | `_arbitrate()` |

### Type Annotations
- **Always annotate** function signatures (parameters + return type)
- Use built-in generics (`list[str]`, `dict[str, Any]`) over `typing.List` / `typing.Dict`
- Use `X | Y` union syntax over `Union[X, Y]`

### Error Handling
- `gside scan` **always exits 0** — per-method failures go into
  `methods.<mode>.error`, never raise through the CLI
- `gside db setup` returns 1 only when a result message contains `"ERROR"`
- Never silence exceptions with empty `except` blocks
- Prefer `pathlib.Path` over `os.path` for filesystem operations

### CLI Patterns
- Click group style (mirrors gmlst/gspec family): `HELP_SETTINGS` (`-h`/`--help`), bare invocation prints help and exits 2 (`no_args_is_help`), `-v`/`-q` mutually exclusive (UsageError), thin commands registered via `add_command`
- One command, `scan`; `-m/--mode` picks the method (isolate identification only — metagenomic profiling lives in the gmeta tool). Every option carries a short flag where practical: `-m/--mode -f/--format -D/--db-dir -d/--db -o/--output -j/--jobs -t/--threads -n/--no-header -a/--auto-setup --gtdbtk-ncbi-metadata`; validate `-m/--mode -o/--output-dir`; db `list -f/--format`, `setup -d/--db [LAYER:]default|layer` (`marker:cpin` materializes the bundled marker seed) `-s/--source -F/--index-format zip|rocksdb -f/--format`, `add -t/--type -i/--input -n/--name --force -f/--format`, `check -t/--type -f/--format`, `index -d/--db sourmash -F/--index-format rocksdb --force -f/--format`
- `-d/--db [LAYER:]NAME` (repeatable) selects databases per layer: a name under the layer directory (`D1_marker|D2_ani|D3_mash|D4_sourmash|D5_gtdbtk/<name>/`; the `-d LAYER:` prefix takes the canonical layer name), a directory path, or `default`; resolutions live in `db_registry.py`. Multiple selections run and merge (marker: pooled rules+hits; ani/mash/sourmash: pooled hits re-ranked, taxa first-wins; gtdbtk: highest-confidence call wins); a marker database may also declare `extends: <name>` in metadata.yaml to pool a sibling automatically (bundled `cpin` extends `default`, so `-d cpin` and `-d default -d cpin` are identical); `databases` array appears in the method payload only for multi-runs; `--marker-db` is a `-d marker:PATH` alias. All five layers accept `-d`, including `gtdbtk` (D5 entries are symlinks or `metadata.yaml` pointers to external GTDB-Tk data)
- `-D/--db-dir`, `-f/--format` and `-t/--threads` are built by the shared factories `_db_dir_option` / `_format_option` / `_threads_option` in `cli.py` — add new commands through them so flags never drift
- Agent-friendly outputs: `scan` defaults to JSON on stdout and supports `-f json|tsv|md|csv`; `-o` writes the payload to a file (row formats flushed per row as inputs complete — a mid-batch failure persists the prefix; json single document at the end; stdout stays empty, notice on stderr); `db list` renders the layer→database view (`-d` selections; JSON also carries installable `layers`) and accepts `--format table|tsv|csv|json`; `db setup` accepts `--format text|json` (json routes progress to stderr); `-V -J` prints version as JSON
- Subcommands: `scan` / `db` group (`list|setup|add|check|index`; `add` validates with `db_registry.validate_database` and copies into `D<layer>/<name>`, gtdbtk symlinked) / `mcp` (MCP stdio server) / `--version`; entry `gside.cli:main`
- No legacy CLI aliases: `species`, `db status`, `db setup -t/--tier`, and mode spellings `panel`/`mash_refseq` are rejected; downstream callers (bacmap) use `gside scan`, `gside db list`, `gside db setup -d`, and canonical modes.
- Mode choices: `marker|ani|mash|sourmash|gtdbtk|all` — canonical names mirror the layer directories (D1..D5) and the `db setup` vocabulary. Do not invent modes or aliases. `-m` also accepts `+` combinations (`marker+sourmash`): `_split_modes` dedupes in order, `all` cannot be combined, and `_validate_scan` checks **every** component against the input kind
- Layer vocabulary is fixed: `D1_marker`=marker, `D2_ani`=ani, `D3_mash`=mash, `D4_sourmash`=sourmash, `D5_gtdbtk`=gtdbtk. Every layer can hold `default` plus named databases; `db setup` targets use those five names (plus `all` = ani+mash). No legacy spellings are accepted.
- Input kinds are inferred from the extension (`.fna/.fa/.fasta` vs `.fq/.fastq`, `.gz` stripped) and validated **before** any tool runs: `_MODE_INPUTS` in `cli.py` defines the matrix (marker/mash/sourmash accept both; ani/gtdbtk are FASTA-only — skani and GTDB-Tk need assemblies). `all` expands to the full isolate list and is validated component-by-component, so `all` needs FASTA. Update the matrix and docs together when adding a mode
- `--db-dir` overrides the database root for one invocation
- `validate` is assembly QC (CheckM2 + GTDB-Tk), not a scan mode and **not** marker-based: no `-m`; `-o/--output-dir` is required and takes a **directory** (file is always `validation.json`), unlike `scan -o` (a file); `-t/--threads` feeds both tools. Exit 0 only when both tools ran; `partial`/`error` exit 1. The report carries schema/genome/parameters/software/tools/quality/taxonomy/status/errors/created_at
- `verdict` shape is shared by single-mode and `all`: `species` (canonical), `display_name`, `strain`, `confidence`, `basis` (winner only), `supporting`, `agreement`

### File & Module Organization
```
src/gside/
├── __init__.py
├── cli.py                    # Entry point; all-mode runner + _arbitrate()
├── config.py                 # DATA_DIR / SPECIES_DB_DIR / pixi binary discovery
├── db.py                     # db list/setup/add/check/index + downloaders
├── db_registry.py            # Named per-layer databases: -d resolution/enumeration
├── mcp.py                    # MCP stdio server: JSON-RPC protocol + serve loop (`gside mcp`)
├── mcp_schemas.py            # MCP tools/list declarations (species/db_status/db_list/db_setup)
├── mcp_tools.py              # MCP tool handlers (call cli._identify_one + db callables)
├── engine/                   # gseek-only alignment layer
│   ├── gseek_bridge.py       #   gseek.align / gseek.distance adapters
│   ├── types.py              #   AniHit / KmerDistance result rows
│   ├── hits.py               #   BLAST tabular Hit row
│   └── _env.py               #   require_bin / run_checked / pixi_path (GTDB-Tk)
└── analysis/
    ├── _envelope.py              # Shared {analysis_type,method,database,result}
    ├── _thresholds.py            # Shared ANI_HIGH/ANI_MEDIUM + ani_confidence()
    ├── species_name.py           # Genus_species canonicalizer + current NCBI renames
    ├── taxonomy_names.py         # GTDB→NCBI crosswalk conversion (R226/R232)
    ├── read_screening.py         # FASTQ marker screening via gseek aligners (default minimap2)
    ├── multigene_identifier.py   # L1 marker rules (blastn, live)
    ├── ani_identifier.py         # L2 ani/mash (live)
    ├── sourmash_identifier.py    # L2 sourmash (needs external binary + GTDB db)
    ├── gtdbtk_identifier.py      # L3 GTDB-Tk placement (D5 or GTDBTK_DATA_PATH)
    └── taxonomic_validator.py    # CheckM2 + GTDB-Tk assembly QC (`gside validate`)
tests/
├── unit/                     # Hermetic, no binaries, seconds
│   └── test_cli.py           # Rendering + arbitration only (pure)
└── integration/              # Real binaries/databases, skipif-guarded
    └── test_marker_smoke.py  # Real blastn marker calls
data/
├── db/
│   ├── D1_marker/            # marker layer, one subdirectory per database:
│   │   ├── default/           # bundled DB (rules+fasta+metadata)
│   │   └── cpin/              # bundled CPIN extension (tracked; rpoB/gyrB controls)
│   ├── D2_ani/               # ani layer (default/ holds sketch; genomes/ + manifests/ tracked recipe)
│   ├── D3_mash/              # mash layer (default/mash.msh)
│   ├── D4_sourmash/          # sourmash layer (default/), via db setup (3.9GB; optional 12GB rocksdb)
│   ├── D5_gtdbtk/            # gtdbtk layer: pointers to external GTDB-Tk data
│   # additional named databases sit beside default/ inside each layer dir
│   # (layouts: marker fasta+rules; ani panel.sketch/; mash mash.msh;
│   # sourmash gtdb-reps-k31.zip or gtdb-k31.rocksdb/ + .json sidecar + lineages.csv;
│   # gtdbtk symlink or metadata.yaml)
docs/
├── index.md / index.zh.md    # + architecture|installation|usage|reference/, same pairing
└── (nav in mkdocs.yml; en default, zh secondary; build with --strict)
```

- Keep modules focused and small; no circular imports
- L1 runtime data lives in `data/db/D1_marker/` (tracked); large L2 databases are
  gitignored and provisioned via `gside db setup`

---

## pyproject.toml Conventions

```toml
[tool.ruff]
target-version = "py312"
line-length = 100

[tool.pytest.ini_options]
testpaths = ["tests"]
```

---

## Key Rules for Agents

1. **Run `pixi run -e dev check` after every code change** (ruff check + format check; `fix` to auto-fix)
2. **Never use `# type: ignore` or `# noqa` without an explanatory comment**
3. **Never commit secrets** — tunables go into `marker_rules.yaml` / env vars, not code
4. **Prefer `pathlib.Path` over `os.path`** for all filesystem operations
5. **All functions must have type annotations** — no untyped signatures
6. **One responsibility per module** — don't let files grow into god-modules
7. **Don't add conda deps without updating `pixi.toml`** — use `pixi add <pkg>`; PyPI-only packages belong in `[feature.dev.pypi-dependencies]`, never in `[dependencies]` (conda channels don't carry them, e.g. `mkdocs-static-i18n`)
8. **Do not rename `species_markers_v2`** — it is the JSON output contract name (`database.name`), not a filename
9. **Keep `engine/` gseek-only** — `gseek_bridge`/`types`/`hits` plus `_env` for tools without a gseek adapter. Do not reintroduce subprocess alignment backends, engine switches, or shadow-comparison scaffolding.
10. **Docs come in en/zh pairs** — every `docs/**/*.md` change needs the matching `.zh.md` update, and `mkdocs build --strict` must pass
11. **TDD is non-negotiable** — failing test first, then implementation; every new line covered; coverage never goes down (see TDD section)
12. **Keep `pyright` at zero and CI green** — `pixi run -e dev typecheck` must report 0 errors; `.github/workflows/test.yml` must pass before merge

## Known Gotchas (read before touching these areas)

- **Database root resolution** (`config.py`): `GSIDE_DB_DIR` > `GSIDE_DATA_DIR/db` > `$XDG_DATA_HOME/gside/db` > `~/.local/share/gside/db` (gmlst/gspec datadir convention; no source-checkout special case). The wheel bundles `D1_marker` (`BUNDLED_DB_ROOT`) as a seed materialized into the root on first use (`db.ensure_marker_seed`), and managed `default`/`cpin` files are refreshed when they differ from the bundled seed, so fresh installs work before `db setup` and upgrades pick up rule changes; the MCP `db_status` tool / `format_status` reports `root`/`root_source` (env/xdg/custom), while `db list` keeps the plain database view.
- **Binary discovery**: `GSIDE_PIXI_BIN` env → repo `.pixi/envs/default/bin` → `~/.pixi/envs/default/bin` → `PATH` (`config.py`). There is no machine-specific path in the package; point `GSIDE_PIXI_BIN` at a conda env when the tools live elsewhere.
- **gseek is the only alignment engine**: `gseek_bridge` uses `gseek.align` for marker BLAST + FASTQ screening and `gseek.distance(external_reference=True)` for mash/sourmash/skani. There is no `GSIDE_ENGINE` switch, subprocess fallback, shadow mode, or `engine/backends/` package. gtdbtk and `validate` have no gseek adapter and keep their CLI integration. gseek>=0.10.8 is the runtime dependency floor. See `docs/development/gseek-migration.md`.
- **`gside scan` never fails loud**: check `methods.<mode>.error` in JSON, not the exit code.
- **Marker on FASTQ**: `analysis/read_screening.py` maps reads to the marker FASTA through `gseek.align` (minimap2 `-x sr` short / `-x map-ont` long with `secondary=no` and `cigar=True`; bwa-mem2/bowtie2 use gseek's primary-only SAM path). Per-gene breadth is the union of reference intervals across primary alignments, identity is the alignment-weighted `nmatch/alen`; alignments with MAPQ < `min_mapq` (default 20, from `metadata.yaml`) are dropped before aggregation. Reads mode then applies a depth gate (`min_depth=5x`, `min_relative_depth=10%` of a single-copy control gene, `sample_median` fallback) before the rule engine — assembly mode is unchanged. Measured on a 1.65Mb genome: 10x -> 98-99% breadth, 1x -> 60-79% (still high), 0.3x -> Unknown. No assembly step, no read->FASTA conversion. `GSIDE_READ_ALIGNER` (or `aligner=`) switches between minimap2 (default, declared pixi dependency), bwa-mem2 and bowtie2; all go through gseek.
- **Marker BLAST tuning**: `-word_size 20` is the validated default (764 genomes, zero verdict/gene-set differences vs 11); `_auto_tune_scan` in `cli.py` uses `-t 8` for one input and `-t 2` plus CPU-derived `-j` for multi-file marker/ani/mash batches (cap 8; gseek mash cap 4 until its batch thread scaling is fixed). gtdbtk defaults to `-t 4` and a memory-aware batch cap (~20 GiB per concurrent classify_wf, max 4; Linux `MemAvailable`; explicit -j/-t win).
- **Marker thresholds**: global `_MIN_IDENTITY=85.0` / `_MIN_COVERAGE=60.0` / `_HIGH_CONF=90.0` gate `detected_markers` and `exclude_genes`. Rule matching uses each rule's own `min_identity`/`min_coverage` (defaults 90/60) against every raw hit of the gene, so the two *Campylobacter* rules with `min_coverage: 50` really do accept 50-60% coverage. `priority_over` is used by the Shigella species rules (they suppress the genus/E. coli fallback). The four Shigella species rules use only a minimal ShigaTyper group-level complement gside lacked (`Sf6_wzx`, `Ss_methylase`/`cadA`, `Sb13`/`Sb16_wzx`/`heparinase`, `Sd5`/`Sd7`/`Sd11_wzx`, split `ipah` fragments) with `require: [ipah]` and 80/50 thresholds (sonnei 85/50, min_hits 3), so they no longer exclude `lacy`; the `Shigella` genus fallback requires only `ipah` (uidA not required) and keeps `exclude_genes: [lacy]` for EIEC. Serotype/POAC rules stay in gspec `shi_sero` (don't duplicate the 95-marker panel). `exclude_genes_unless` remains engine-supported for rules needing a positive-marker guard exemption.
- **B. pseudomallei and B. mallei are one genomic species** (ANI ~99.5%; GTDB rs226 labels the clade `s__Burkholderia mallei`). Default marker rule: `glgb-bp` (GlgB, required anchor; 99.6–100% across 100 clinical genomes, B. thailandensis 73.3%) + `bima-bp`/`sctn-bp` virulence reporters. `cpin` adds BimA(Bm) at `min_identity: 98` (3/100 pseudomallei carry a Bm-like allele at 96.2–96.4%) with `priority_over`; dropping below 98 mislabels those pseudomallei as mallei.
- **Panel thresholds**: ANI ≥ 95 + AF ≥ 0.65 → high; 93–95 → medium. Mash identity ≥ 0.97 → high, 0.90–0.97 → medium.
- **Mash/sourmash on reads are species-level, not assembly-grade ANI**: mash sketches reads with `-m 2 -r` (Mash paper: species correct, best strain often wrong; distance inflates with coverage/error; 10x-100x recommended). sourmash `sketch` accepts FASTQ and `gather` is built for unassembled reads, but the result is a containment profile, not an assembly-vs-assembly ANI, and short reads are not individually classified.
- **Arbitration is layer-first**: `(layer, confidence-rank)` tuple — gtdbtk=3 beats any L2 hit, any L2 hit beats any L1 hit, and within a layer `medium` now beats `low` (`cli.py:_arbitrate`). `verdict.basis` stays the single winning method (bacmap maps it to a validated `method`); `verdict.supporting` + `verdict.agreement` expose cross-method corroboration (exact label match; pathotype labels (DEC/EIEC) are no longer emitted — they belong to gspec).
- **Missing-database errors are structured**: alongside `methods.<mode>.error`, the payload carries `suggested_command` / `missing_tier` / `estimated_size` and `help_url` (from `gside.db._TIERS`). `species --auto-setup` installs the layer once (progress on stderr) and retries that method. With an explicit `--db-dir`, auto-setup is skipped (user-managed root). GTDB-Tk's reference data is external (~98GB); `db setup -d gtdbtk` registers it as a D5 symlink (`--source` or `GTDBTK_DATA_PATH`) and never downloads it.
- **`sourmash` needs its GTDB db**: provisioned via pixi (`sourmash>=4.9`) + `gside db setup -d sourmash` (~3.9GB rs226 reps, renamed in place). `scan -m sourmash` auto-prefers `gtdb-k31.rocksdb/` (built explicitly with `gside db index -d sourmash --index-format rocksdb`) over the zip; the build writes a sibling `gtdb-k31.rocksdb.json` size/SHA256 sidecar so gseek skips the 12GB tree hash. `gather` output is read from `-o` file, never `--csv -` (unsupported flag). Confidence comes from the gather containment ANI (`average_containment_ani`, 95/93 bands, shared with ani); the old `f_unique_weighted` 0.90/0.70 bands remain only as a fallback when that column is absent. `possible_mixture` requires >=2 **distinct species** at >=10% with ANI >=93 — multiple strains of one species do not trigger it.
- **DB download verification**: ani pins SHA256, mash MD5 (Zenodo only publishes MD5), sourmash lineages + signature SHA256. The sourmash signature zip has no upstream digest; `SOURMASH_SIG_SHA256` was pinned after a locally verified download (complete size, zip integrity, 143,385 k=31 DNA signatures, CC0) and `GSIDE_SOURMASH_SIG_SHA256` overrides it at setup time. Tar extraction uses `filter="data"`. All pinned artifacts live in the GitHub release tag `db-v0.2` (ani panel) — re-pin `PANEL_SHA256` whenever the release asset is replaced.
- **`engine/` is a thin gseek adapter**: `gseek_bridge.py` owns every `gseek.align`/`gseek.distance` call, `types.py` holds `AniHit`/`KmerDistance`, `hits.py` holds the BLAST `Hit` row, and `_env.py` keeps `require_bin`/`run_checked` for GTDB-Tk. Tests monkeypatch `gseek_bridge` functions or `_require_gseek`; there are no per-tool backends to stub.
- **GTDB-Tk NCBI translation is opt-in for full lineage only**: `scan -m gtdbtk --gtdbtk-ncbi-metadata bac120_metadata.tsv.gz` runs GTDB-Tk's bundled `gtdb_to_ncbi_majority_vote` and adds `ncbi_classification` + canonical `ncbi_species`; the primary `species` is already converted to NCBI naming by default. `ar53_*` is inferred from the filename. Translator failure adds `ncbi_error` and keeps the GTDB call. The GTDB metadata table is not part of the R232 reference directory and must be downloaded separately.
- **GTDB-Tk lineage follows GTDB; reported species is converted to NCBI**: R232 classifies *Clostridium perfringens* as `Sarcina perfringens` (GTDB revision), so `result.classification` preserves the raw GTDB lineage and `species_raw` preserves the GTDB species string, while `result.species` is converted to `Clostridium_perfringens` through the bundled R226/R232 GTDB→NCBI crosswalk. This is nomenclature conversion, not a misidentification. `database.version` reads `metadata.yaml` first, then GTDB-Tk's own `metadata/metadata.txt` (`VERSION_DATA=r232` → `R232`), so a bare D5 symlink still reports its release.
- **NCBI taxon naming is the cross-tier baseline**: `analysis/taxonomy_names.py` holds compact difference maps (`src/gside/data/taxonomy/gtdb_ncbi_r226_species.tsv`, `gtdb_ncbi_r232_species.tsv`) derived from the official GTDB R226/R232 NCBI-majority crosswalks; sourmash and gtdbtk convert GTDB species before `species_name.py` canonicalization, with unmapped taxa falling back to normalized GTDB labels. `species_name.py` strips GTDB suffixes and applies a small current-NCBI rename table (`Mycoplasma_pneumoniae` → `Mycoplasmoides_pneumoniae`, `Haemophilus_parainfluenzae` → `Parahaemophilus_parainfluenzae`, `Borrelia_burgdorferi` → `Borreliella_burgdorferi`). Per-tier labels: marker `default` uses current NCBI taxon names (48 labels audited 2026-12-23); `cpin` keeps its reporting genus/family labels but uses current NCBI species `Borreliella_burgdorferi`; ANI `metadata.tsv` uses current NCBI assembly names (all 78 canonical labels verified); mash is a RefSeq snapshot with current-NCBI aliases applied to legacy IDs (`Haemophilus_parainfluenzae_...` → `Parahaemophilus_parainfluenzae`); sourmash and GTDB-Tk convert GTDB→NCBI by default and keep raw GTDB strings in `species_raw` / `classification`. `verdict.supporting`/`agreement` thus compare unified NCBI labels (e.g. `Clostridium_perfringens`, `Burkholderia_pseudomallei`). GTDB merges Shigella into Escherichia coli (no `s__Shigella` species), so sourmash/gtdbtk report `Escherichia_coli` for Shigella genomes while marker/ANI/mash keep NCBI `Shigella`/`Shigella_*`; `_TAXONOMIC_COMPLEXES` records disagreement across that pair as `scope=complex` / `same_genomic_species_complex`.
- **Species name contract is `Genus_species`**: every layer emits the underscored label via `analysis/species_name.py` (`apply_species_name`) and keeps the tool string in `species_raw`, the strain in `strain`. The normalizer strips GTDB `s__` ranks, a leading `GCF_/GCA_` accession (sourmash names look like `GCF_... Campylobacter jejuni`), and GTDB disambiguation suffixes (`Campylobacter_D jejuni` → `Campylobacter_jejuni`, `Vibrio_A cholerae` → `Vibrio_cholerae`); `sp.`/`sp036004205`/`unidentified`/`Unknown` collapse to `Unknown`. marker labels are already contract form (`Salmonella_enterica`, `Salmonella_bongori`, `Salmonella` genus fallback, `Bacillus_anthracis`, `Bacillus_cereus_group` complex fallback, `Vibrio_parahaemolyticus`, `Escherichia_coli`, `Shigella`, `Shigella_flexneri`) and pass through untouched — never "reduce" them to two tokens. `Shigella` is a deliberate genus-level label (CPIN: every serovar report as `Shigella`; serovar typing belongs to gspec). bacmap's `canonical_from_verdict` only accepts `[A-Za-z]+(?:_[A-Za-z0-9]+)+`, so a spaced or dotted label breaks it.
- **FASTA header contract (gspec-style pipes)**: `>gside|db=<database>|gene=<gene>|acc=<accession>|func=<role>|note=<text>` where func is primary/confirm/typing/virulence/control; the single parser is `marker_db.gene_from_seqid` (legacy `markers~~~<gene>~~~<acc>` headers keep parsing for user DBs). `func=control` entries are single-copy depth controls mapped in `metadata.yaml: control_genes`; they never appear in `detected_markers` and are not rule genes.
