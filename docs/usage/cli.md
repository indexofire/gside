# CLI Reference

## gside scan

Single entry point for both workflows: identify the species in one genome

### Usage

```bash
gside scan <files...> [options]
```

### Mode / input matrix

| Mode | Requires GTDB-Tk | FASTA | FASTQ | Notes |
|---|---|---|---|---|
| `marker` | no | ✅ | ✅ | FASTQ: gseek read screening (minimap2 default, or `bwa-mem2`/`bowtie2` via `GSIDE_READ_ALIGNER`); per-gene breadth is the union of read alignments — ~1x genome coverage suffices |
| `ani` | no | ✅ | ❌ | skani ANI |
| `mash` | no | ✅ | ✅ | reads are sketched with `mash sketch -m 2 -r`; species-level at >=10x, strain calls unreliable |
| `sourmash` | no | ✅ | ✅ | gather on read sketches (~4 min for a 10x 1.6Mb set); containment-ANI based |
| `gtdbtk` | yes | ✅ | ❌ | phylogenetic placement (D5 or `GTDBTK_DATA_PATH`) |
| `all` | no | ✅ | ❌ | every isolate layer + arbitration (ani/gtdbtk are assembly-only) |

`-m` accepts a `+`-joined combination (e.g. `marker+sourmash`); `all`
means every mode for the current context and cannot be combined with others.

The input type is inferred from the extension (`.fna/.fa/.fasta` vs
`.fq/.fastq`, `.gz` allowed) and validated **before** any tool runs: a
mode/input mismatch exits 2. Community profiling moved to the gmeta tool.

Paired-end FASTQ files with mate markers (`_R1`/`_R2`, `_1`/`_2`, `.1`/`.2`,
`-1`/`-2`, optional `_001`, case-insensitive, `.gz` allowed) are grouped:
both mates go to `marker` (one gseek aligner run), `mash` and `sourmash` (one
sketch each), and the payload reports the first mate as `contigs`. Unmatched
files stay separate samples, so
`gside scan A_R1.fq A_R2.fq B_R1.fq B_R2.fq -m marker` is **two** samples.
A single positional file is always one sample; with more files the same mate
grouping applies.

### Reading the verdict

```json
"verdict": {
  "species": "Campylobacter_jejuni",
  "display_name": "Campylobacter jejuni",
  "strain": "subsp. jejuni NCTC 11168",
  "confidence": "high",
  "basis": ["ani"],
  "supporting": ["marker", "sourmash"],
  "agreement": "3/3",
  "scope": "species",
  "alternatives": [],
  "ambiguity_reason": null
}
```

| Field | Meaning |
|---|---|
| `species` | Canonical `Genus_species` (the machine contract) |
| `display_name` / `strain` | Human form and strain detail from the winning method |
| `confidence` | high / medium / low (per-method thresholds) |
| `basis` | The single method that produced the call (winners only) |
| `supporting` | Other successful methods that agree on `species` |
| `agreement` | `agreeing/successful` — `2/3` means one layer disagreed or failed |
| `scope` | Evidence granularity: `species` / `genus` / `complex` / `unknown` |
| `alternatives` | Competing labels when methods disagree in a close-relative group |
| `ambiguity_reason` | Stable machine reason for a complex call; `null` when methods agree |

`methods.<mode>.error` explains a failed method; `species`/`display_name` stay
`Unknown` when nothing was called. `Salmonella` and `Shigella` are deliberate
genus-level calls (typing belongs to gspec); close-relative disagreements keep
the arbitrated winner in `species` and expose the competing labels in
`alternatives`. Field-by-field details:
[JSON Output Contract](../reference/json-contract.md).

### Arguments

| Argument | Type | Default | Description |
|----------|------|---------|-------------|
| `-D`, `--db-dir` | option | auto | Database root (`$GSIDE_DB_DIR`, else `$XDG_DATA_HOME/gside/db`, else `~/.local/share/gside/db`) |
| `-d`, `--db` | option | — | Repeatable `[LAYER:]NAME` database selection: a name under the database root's `D1_marker|D2_ani|D3_mash|D4_sourmash|D5_gtdbtk/`, a directory path, or `default`. Selected databases run and their results are merged; see [Custom databases](custom-databases.md) |
| `--marker-db` | option | — | Custom marker DB directory (`markers.fasta` + `marker_rules.yaml`); alias for `-d marker:PATH`; see [Custom databases](custom-databases.md) |
| `-f`, `--format` | option | `json` | `json` / `tsv` / `md` / `csv` |
| `-o`, `--output PATH` | option | stdout | Write the report to PATH; every format (json/tsv/csv/md) streams as samples complete |
| `-j`, `--jobs N` | option | `1` | Concurrent inputs; multi-file marker/ani/mash auto-tune by CPU (cap 8; gseek mash cap 4); gtdbtk is memory-aware (~20GB/job, cap 4) |
| `-t`, `--threads N` | option | `4` | Threads per tool invocation; marker/ani/mash auto-use 8 single / 2 batch; gtdbtk auto-uses 4 |
| `-n`, `--no-header` | option | off | Suppress the header row (tsv/csv/md) |
| `-a`, `--auto-setup` | option | off | Install a missing database layer, then retry that method once |
| `--gtdbtk-ncbi-metadata PATH` | option | — | GTDB `bac120_metadata.tsv.gz` (or `ar53_*`) for GTDB-Tk's `gtdb_to_ncbi_majority_vote`; adds `ncbi_classification`/`ncbi_species` to the gtdbtk result |

With more than one sample on a TTY, a progress bar is drawn on stderr. Streamed
rows are handed to that bar: it is suspended for each write and redrawn
afterwards, so JSON/TSV/CSV/MD output appears immediately and stays intact
instead of being overwritten by the next refresh. When stdout is piped or
redirected, no bar is shown and stdout contains data only.

### Examples

```bash
# One genome (isolate or MAG)
gside scan contigs.fna                      # marker
gside scan contigs.fna -m ani -f csv
gside scan contigs.fna -m marker+sourmash
gside scan *.fna -m marker -j 8 -o results.tsv

# GTDB-Tk + NCBI translation (needs the GTDB metadata file)
gside scan contigs.fna -m gtdbtk --gtdbtk-ncbi-metadata bac120_metadata.tsv.gz

# Isolate reads: mates are auto-grouped into ONE sample
gside scan sample_R1.fq sample_R2.fq -m marker
gside scan A_R1.fq A_R2.fq B_R1.fq B_R2.fq -m marker     # two samples

# Long-read isolate data (marker treats reads as sequences)
gside scan ont_reads.fastq -m marker
```

## gside db

Database management. Running `gside db` without a subcommand prints this
help (the same as `gside db -h`) and exits 0.

| Subcommand | Purpose |
|---|---|
| `status` | Readiness of every database `-d` can select, per layer |
| `list` | The same layer → database view, plus installable layer metadata in JSON |
| `setup` | Install or update one layer (the default databases) |
| `add` | Validate and import a custom database directory |
| `check` | Check a database layout (marker by default; `-t` selects a layer) |
| `index` | Build an auxiliary index (sourmash rocksdb) |

`status` and `list` accept `-f/--format table|tsv|csv|json` (default `table`);
`setup`/`add` accept `-f/--format text|json` (default `text`); `check` accepts
`-f/--format table|json` (default `table`). Human output uses bordered Rich
tables; use `json`/`tsv`/`csv` for scripts.

### status

```bash
gside db status
# ┌──────────┬──────────┬──────────┬─────────────┬──────────────────────────┐
# │ MODE     │ DATABASE │ READY    │ INPUTS      │ PATH                     │
# ├──────────┼──────────┼──────────┼─────────────┼──────────────────────────┤
# │ marker   │ default  │ ready    │ FASTA/FASTQ │ …/gside/db/D1_marker/default│
# │ gtdbtk   │ default  │ missing  │ FASTA       │ …/gside/db/D5_gtdbtk/default│
# └──────────┴──────────┴──────────┴─────────────┴──────────────────────────┘

gside db status -f json    # {modes: {layer: [{name, default, ready, path}]}, layers: {...}}
gside db status -f csv     # MODE,DATABASE,READY,INPUTS,PATH
```

### list

```bash
gside db list              # bordered layer→database table (the -d view)
gside db list -f tsv       # MODE	DATABASE	READY	INPUTS	PATH
```

### setup

| Option | Default | Description |
|--------|---------|-------------|
| `-t`, `--tier` | `ani` | `marker|ani|mash|sourmash|gtdbtk|all` |
| `-s`, `--source` | — | Copy an existing local database directory (gtdbtk registers a symlink) |
| `-F`, `--index-format` | `zip` | Sourmash storage: `zip` (signature zip) or `rocksdb` (build the fast index) |
| `-f`, `--format` | `text` | `text` / `json` (json routes progress to stderr) |

- `marker` ships with the package and is normally already ready.
- `all` = **ani + mash**; `sourmash` and `gtdbtk` are separate.
- `gtdbtk` registers `D5_gtdbtk/default` as a symlink to external GTDB-Tk
  data (`GTDBTK_DATA_PATH` or `--source`); it never downloads 98GB.
- CheckM2 is **not** a layer; GTDB-Tk is a scan layer (D5) and also used by
  `validate`. See [Databases](../installation/databases.md#genome-quality-databases).

```bash
gside db setup -d ani
gside db setup -d all
gside db setup -d sourmash
gside db setup -d sourmash --index-format rocksdb   # download + build the fast index
gside db setup -d gtdbtk --source /data/gtdbtk/release232
gside db setup -d ani --source /path/to/existing/data/db
```

### add

Import a custom database directory under a named layer slot:

| Option | Default | Description |
|--------|---------|-------------|
| `-t`, `--type` | **required** | `marker|ani|mash|sourmash|gtdbtk` |
| `-i`, `--input` | **required** | Directory containing all files for the layer |
| `-n`, `--name` | **required** | Name used later as `LAYER:NAME` with `-d` |
| `--force` | off | Replace an existing database of that name |
| `-f`, `--format` | `text` | `text` / `json` |

The input is validated with the same rules as `db check`; errors abort without
writing anything. Files are copied to `<root>/D<layer>/<name>/` (gtdbtk is
registered as a symlink).

```bash
gside db add -t marker -i ~/data/my-marker -n new
gside scan sample.fna -m marker -d marker:new
```

### check

| Option | Default | Description |
|--------|---------|-------------|
| `path` | — | Database directory to validate |
| `-t`, `--type` | `marker` | Layer layout: `marker|ani|mash|sourmash|gtdbtk` |
| `-f`, `--format` | `table` | `table` / `json` |

Exit code `0` for a valid database, `1` when validation errors are reported.

```bash
gside db check ~/data/my-marker
gside db check -t mash ~/data/my-mash
```

### index

Build an auxiliary index for an installed database. Currently only the
sourmash GTDB signatures are supported. `db setup -d sourmash
--index-format rocksdb` downloads first and then builds; `db index` builds
from an existing `gtdb-reps-k31.zip` without touching the network.

| Option | Default | Description |
|--------|---------|-------------|
| `-d`, `--db` | `sourmash` | Database to index (only `sourmash` today) |
| `-F`, `--index-format` | `rocksdb` | Index format to build |
| `--force` | off | Rebuild an existing index |
| `-f`, `--format` | `text` | `text` / `json` |

```bash
gside db index -d sourmash --index-format rocksdb
gside db index -d sourmash --index-format rocksdb --force
gside db index -d sourmash -f json
```

`-f/--format` remains the output format; use `-F/--index-format` for storage.
`scan -m sourmash` prefers `gtdb-k31.rocksdb/` when present and falls back to
`gtdb-reps-k31.zip`; it never converts automatically. The rocksdb build writes
a `<db>.json` sidecar with its tree size and SHA256 so a later scan does not
re-hash 12GB. Rebuild the sidecar with `--force` after replacing the index.

## gside validate

Assembly **quality control**: CheckM2 (completeness / contamination) plus
GTDB-Tk classification. It does not run marker rules — use `scan` for
identification.

### Usage

```bash
gside validate <contigs.fasta> -o <output-dir> [options]
```

### Reading the verdict

```json
"verdict": {
  "species": "Campylobacter_jejuni",
  "display_name": "Campylobacter jejuni",
  "strain": "subsp. jejuni NCTC 11168",
  "confidence": "high",
  "basis": ["ani"],
  "supporting": ["marker", "sourmash"],
  "agreement": "3/3"
}
```

| Field | Meaning |
|---|---|
| `species` | Canonical `Genus_species` (the machine contract) |
| `display_name` / `strain` | Human form and strain detail from the winning method |
| `confidence` | high / medium / low (per-method thresholds) |
| `basis` | The single method that produced the call (winners only) |
| `supporting` | Other successful methods that agree on `species` |
| `agreement` | `agreeing/successful` — `2/3` means one layer disagreed or failed |

`methods.<mode>.error` explains a failed method; `species`/`display_name` stay
`Unknown` when nothing was called. Field-by-field details:
[JSON Output Contract](../reference/json-contract.md).

### Arguments

| Argument | Type | Default | Description |
|----------|------|---------|-------------|
| `contigs` | positional | — | Assembled contigs FASTA (must exist) |
| `-o`, `--output-dir` | option | **required** | Directory for `validation.json` (created if missing; a directory, not a file) |
| `-t`, `--threads` | option | `4` | Threads for CheckM2 `--threads` and GTDB-Tk `--cpus` |

Both tools are required for a complete report. Missing databases/binaries are
recorded per tool instead of crashing:

| `status` | Meaning | Exit code |
|----------|---------|-----------|
| `ok` | CheckM2 and GTDB-Tk both ran | 0 |
| `partial` | exactly one tool ran | 1 |
| `error` | neither tool ran | 1 |

A low-quality genome (e.g. `WARNING`) is a **result**, not a command failure:
it still exits 0 when both tools ran. Configure the tools with `CHECKM2DB` and
`GTDBTK_DATA_PATH` (or `GTDBDB`); install commands are in
[Databases](../installation/databases.md#genome-quality-databases).

### `validation.json`

```json
{
  "schema": "gside.validate/1",
  "genome": {"name": "GCF_000006945.2_ASM694v2_genomic", "path": "/abs/contigs.fna"},
  "parameters": {"threads": 4, "checkm2_db": "/db/checkm2", "gtdbtk_db": "/db/gtdb"},
  "software": {"gside": "0.2.6", "checkm2": "1.0.2", "gtdbtk": "2.4.0"},
  "tools": {"checkm2": "ok", "gtdbtk": "ok"},
  "quality": {"completeness": 99.1, "contamination": 0.5, "verdict": "PASS"},
  "taxonomy": {"classification": "d__Bacteria;p__...;s__Salmonella enterica", "note": ""},
  "status": "ok",
  "errors": [],
  "interpretation": "Genome quality: PASS (completeness=99.1%, contamination=0.5%); GTDB-Tk: ...",
  "created_at": "2026-10-21T14:30:00+00:00"
}
```

### Examples

```bash
gside validate contigs.fna -o ./taxonomy
gside validate contigs.fna -o ./taxonomy -t 8
```

## gside mcp

MCP (Model Context Protocol) stdio server: exposes gside as a tool provider
for agents. JSON-RPC 2.0 over stdin/stdout; stdout carries protocol frames
only (progress and notices go to stderr).

```bash
gside mcp        # or the console script: gside-mcp
```

Tools: `species`, `db_status`, `db_list`, `db_setup`. Each mirrors its
CLI twin and returns the same JSON text; failures become `isError` envelopes
instead of crashing the server.

## gside species (compatibility alias)

`gside species` remains as a hidden compatibility alias for `scan`.
New scripts should use `scan`.

## Environment variables

| Variable | Used by | Meaning |
|---|---|---|
| `GSIDE_DATA_DIR` | all | Data dir override; database root becomes `<value>/db` |
| `GSIDE_MARKER_DB` | `scan -m marker` | Marker database directory override (same as `--marker-db`) |
| `XDG_DATA_HOME` | all | XDG base dir; database root becomes `$XDG_DATA_HOME/gside/db` when absolute |
| `GSIDE_DB_DIR` | all | Database root override (default `$XDG_DATA_HOME/gside/db`, else `~/.local/share/gside/db`) |
| `GSIDE_PIXI_BIN` | all | Extra `bin/` for `blastn`/`minimap2`/`skani`/`mash`/… |
| `GSIDE_READ_ALIGNER` | `scan` (reads mode) | Read aligner for marker screening: `minimap2` (default), `bwa-mem2` or `bowtie2`; all run through gseek |
| `GSIDE_SOURMASH_SIG_SHA256` | `db setup` | Override the pinned sourmash signature digest |
| `CHECKM2DB` | `validate` | Path to CheckM2's `uniref100.KO.1.dmnd` |
| `GTDBTK_DATA_PATH` / `GTDBDB` | `validate`, `scan -m gtdbtk` | GTDB-Tk database directory |

## Exit codes

| Command | Code | Meaning |
|---|---|---|
| `scan` | 0 | Always; per-method failures live in `methods.<mode>.error` |
| `scan` | 2 | Usage error (unknown mode, incompatible input, bad flag) |
| `validate` | 0 | Both CheckM2 and GTDB-Tk ran (quality verdict does not matter) |
| `validate` | 1 | `partial` or `error` (a tool/database is missing) |
| `db setup` | 0 / 1 | 1 only when a result message starts with `ERROR` |
| `db add` / `db check` | 0 / 1 | 1 when validation or import fails |
| `db status` / `db list` / `--version` | 0 | Informational |

## Upgrading from 0.1.4

- `gside species` still works as a hidden alias for `scan`.
- Species labels are now canonical `Genus_species` (`verdict.species`,
  `methods.<mode>.species`); the display form moved to
  `verdict.display_name`, strain detail to `verdict.strain`. The verdict also
  gained `supporting` and `agreement`.
- `validate` no longer has `-m/--mode`; `-o/--output-dir` is required and its
  `validation.json` gained schema/genome/parameters/software/tools/status/
  errors/created_at.

## gside --version

There is no separate `gside version` subcommand. Use the root `-V/--version`
flag; `-J` adds a JSON envelope.

```bash
gside -V
# gside, version 0.2.6

gside --version --json     # or -V -J
# {"tool": "gside", "version": "0.2.6"}
```
