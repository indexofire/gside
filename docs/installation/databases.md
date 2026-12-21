# Database Management

gside reference databases are organised as five **layers** (D1–D5). Layer
names, scan mode names, and `db setup` target names are the same vocabulary:
`marker`, `ani`, `mash`, `sourmash`, `gtdbtk`.

Each layer owns one directory under the database root, and each database is a
subdirectory of that layer. A layer always has a `default` database and may
have any number of named databases (for example `cpin`, `food`, `r232`).

## Layers and directories

| Layer | Directory | Contents | Size | Purpose |
|-------|-----------|----------|------|---------|
| **marker** | `D1_marker` | `markers.fasta` + `marker_rules.yaml` | ~1MB | Target-gene identification (L1) |
| **ani** | `D2_ani` | reference panel + skani sketch | ~130MB sketch / ~1GB genomes | Assembly ANI (L2) |
| **mash** | `D3_mash` | RefSeq MinHash sketch | ~179MB | MinHash distance (L2) |
| **sourmash** | `D4_sourmash` | GTDB reps k=31 + lineages; optional rocksdb index | ~3.9GB zip / ~12GB rocksdb | Gather classification (L2) |
| **gtdbtk** | `D5_gtdbtk` | pointers to external GTDB-Tk data | ~98GB external | Phylogenetic placement (L3) |
| **all** | — | convenience group: `ani` + `mash` | ~310MB | Sketch downloads only; excludes `sourmash` and `gtdbtk` |

`all` is not a layer; it is a shortcut accepted by `gside db setup` for the
two sketch downloads.

### Multiple databases per layer

```text
~/.local/share/gside/db/
├── D1_marker/
│   ├── default/             # bundled marker database
│   └── cpin/                # bundled CPIN extension (extends: default)
├── D2_ani/
│   └── default/             # panel.sketch, metadata.tsv
├── D3_mash/
│   └── default/             # mash.msh (or payload.bin)
├── D4_sourmash/
│   └── default/             # gtdb-reps-k31.zip + lineages.csv
│                             # (optional gtdb-k31.rocksdb/ + .json sidecar)
└── D5_gtdbtk/
    └── default -> /data/gtdbtk/release232   # symlink to external data
```

Select a database with `-d [LAYER:]NAME`, repeat the flag to run several
databases in one scan, or pass an existing directory path. See
[Custom databases](../usage/custom-databases.md).

The prebuilt GitHub Release archive still contains the inner
`panel.sketch/` directory unchanged, so download-and-extract works as
before.

## Commands

### Check status

```bash
gside db status
```

```
Database root: ~/.local/share/gside/db (source: xdg)

                gside databases
┌──────────┬──────────┬──────────┬─────────────┬────────────────────────────────┐
│ MODE     │ DATABASE │ READY    │ INPUTS      │ PATH                           │
├──────────┼──────────┼──────────┼─────────────┼────────────────────────────────┤
│ marker   │ default  │ ready    │ FASTA/FASTQ │ …/gside/db/D1_marker/default    │
│ marker   │ cpin     │ ready    │ FASTA/FASTQ │ …/gside/db/D1_marker/cpin       │
│ ani      │ default  │ missing  │ FASTA       │ …/gside/db/D2_ani/default       │
│ mash     │ default  │ missing  │ FASTA/FASTQ │ …/gside/db/D3_mash/default      │
│ sourmash │ default  │ missing  │ FASTA/FASTQ │ …/gside/db/D4_sourmash/default  │
│ gtdbtk   │ default  │ missing  │ FASTA       │ …/gside/db/D5_gtdbtk/default    │
└──────────┴──────────┴──────────┴─────────────┴────────────────────────────────┘
```

`db status` prepends the effective database root and its source
(`env`/`xdg`/`custom`); `gside db list` prints the same table without the
root line. `--format json` adds `root`/`root_source` keys to the payload.

### Install / update

```bash
gside db setup -d ani            # ANI panel (the default target)
gside db setup -d marker         # marker seed (bundled: default + cpin)
gside db setup -d marker:cpin        # same seed, named cpin selection
gside db setup -d mash           # RefSeq MinHash sketch
gside db setup -d sourmash       # GTDB gather database (~3.9GB)
gside db setup -d sourmash --index-format rocksdb  # + fast index (~12GB)
gside db index -d sourmash --index-format rocksdb      # build from existing zip
gside db setup -d gtdbtk         # register D5_gtdbtk/default (external data)
gside db setup -d all            # ani + mash (excludes sourmash and gtdbtk)
```

With no `-d`/`--tier`, setup targets `ani`. ANI tries the prebuilt sketch from the
GitHub release first and falls back to building from the bundled manifest
(downloading genomes from NCBI). Mash is downloaded from Zenodo and
MD5-verified. Setup returns a non-zero exit code if any step reports an
error.

`-d marker` and `-d marker:cpin` both materialize the bundled marker
databases (`default` + `cpin`) into the database root from the wheel or, in a
source checkout, the repo's `data/db`; any missing bundled sibling is copied.
`-d all` installs `ani` + `mash` only. The sourmash GTDB database
(~3.9GB) is never included in `all`; run `gside db setup -d sourmash`
separately to provision it.

`scan -m sourmash` prefers `default/gtdb-k31.rocksdb/` and falls back to
`default/gtdb-reps-k31.zip`; it never converts automatically. A rocksdb index
is an optional derived artifact: the zip and `lineages.csv` remain required,
and the build writes `gtdb-k31.rocksdb.json` (tree size + SHA256) so later
scans skip the 12GB tree hash.

`-t/--tier` is the legacy spelling; `-d/--db [LAYER:]default` is the
preferred form. Both use the same layer vocabulary.

For your own databases (marker FASTA + rules, a panel sketch, mash sketch,
sourmash zip/lineages, or a GTDB-Tk data directory), prepare a directory and
import it under a name with `gside db add -t <layer> -i <dir> -n <name>`; it is
validated before copying and then selectable as `-d <layer>:<name>`. See
[Custom databases](../usage/custom-databases.md#adding-a-custom-database-db-add).

### GTDB-Tk (D5)

GTDB-Tk reference data is ~98GB and is installed with the official GTDB-Tk
tooling, not downloaded by gside. Register it once as the `default` D5
database (a symlink is created, no data is copied):

```bash
# after installing/downloading GTDB-Tk data
export GTDBTK_DATA_PATH=/data/gtdbtk/release232
gside db setup -d gtdbtk
# or register a specific source while ignoring the environment
gside db setup -d gtdbtk --source /data/gtdbtk/release232
```

This creates `D5_gtdbtk/default -> /data/gtdbtk/release232`. Readiness
requires the GTDB-Tk landmarks `taxonomy/` plus `markers/` or `pplacer/`.

Without a D5 entry, scans still fall back to `GTDBTK_DATA_PATH` / `GTDBDB`
for compatibility, but `gside db status` reports D5 as missing.

Named GTDB-Tk databases let several releases coexist:

```bash
ln -s /data/gtdbtk/release232 ~/.local/share/gside/db/D5_gtdbtk/r232
ln -s /data/gtdbtk/release226 ~/.local/share/gside/db/D5_gtdbtk/r226
gside scan contigs.fna -m gtdbtk -d gtdbtk:r232 -d gtdbtk:r226
```

A D5 entry may also be a directory containing `metadata.yaml` with a
`data_path` field (absolute or relative to the entry). Multiple selected
GTDB-Tk databases all run; the highest-confidence call wins and the
`databases` array records every release consulted.

### Integrity checks

`gside db setup` verifies digests for everything it can pin:

| Layer | Digest | Notes |
|---|---|---|
| ani | SHA256 (`PANEL_SHA256`) | GitHub release asset |
| mash | MD5 (`MASH_MD5`) | Zenodo publishes MD5 only |
| sourmash | SHA256 for lineages + signature (`SOURMASH_SIG_SHA256`) | signature pinned from a verified download |

The sourmash signature zip (~3.9GB) has no upstream digest. gside pins one
recorded after a locally verified download (complete size, zip integrity,
143,385 k=31 DNA signatures, CC0):

```
SOURMASH_SIG_SHA256 = 6f3cc74f0bdcf6f84466ba91f87d6f2bf30081d5814bdf006cafd1e9cbbeada9
```

Override it at setup time if you mirror a different build:

```bash
export GSIDE_SOURMASH_SIG_SHA256=<sha256-of-your-zip>
gside db setup -d sourmash
```

### Copy from an existing local database directory

If you already have the databases on disk (for example from another machine
or a previous checkout), skip the download and copy them directly:

```bash
gside db setup -d all --source /path/to/existing/data/db
```

`--source` copies local layer data for `marker`/`ani`/`mash`/`sourmash`.
For `gtdbtk` it registers a symlink instead, because GTDB-Tk data is too
large to copy.

### List databases

```bash
gside db list
```

Metagenomic databases are no longer gside layers — community profiling moved
to the [gmeta](https://github.com/indexofire/gmeta) tool.

## Genome quality databases

`gside validate` uses CheckM2 (completeness/contamination) and GTDB-Tk
(classification). Both are installed externally and are configured with
environment variables:

| Database | Download | On disk | Runtime | Env var |
|---|---|---|---|---|
| CheckM2 (v1.1.0) | ~1.7GB | ~3GB | modest (DIAMOND) | `CHECKM2DB` → `.../uniref100.KO.1.dmnd` |
| GTDB-Tk R232 | ~57GB | ~98GB | ~15GB per `classify_wf` process (observed gplace peak; the 140GB figure is a conservative full-tree recommendation) | `GTDBTK_DATA_PATH` → DB directory |

`gside validate` reads `GTDBTK_DATA_PATH` directly. Registering a D5
database is for `gside scan -m gtdbtk`; it does not change `validate`'s
database selection.

### Binaries: pixi vs existing environments

`gside validate` shells out to `checkm2` and `gtdbtk`; neither is in gside's
default pixi manifest. Two supported setups:

1. Add them to a pixi environment (a separate feature is safer because both
   pull large dependency trees):
   ```bash
   pixi add checkm2
   pixi add gtdbtk
   ```
2. Reuse existing conda/mamba environments through gside's binary discovery:
   ```bash
   export GSIDE_PIXI_BIN=/path/to/gtdbtk/bin:/path/to/checkm2/bin
   export PATH=/path/to/gtdbtk/bin:/path/to/checkm2/bin:$PATH
   ```
   `GSIDE_PIXI_BIN` is a colon-separated prefix list; the `PATH` entry lets
   GTDB-Tk/CheckM2 find their helper binaries (pplacer/gplace, diamond,
   prodigal, …).

`validate` selects databases **only** through `CHECKM2DB` and
`GTDBTK_DATA_PATH`/`GTDBDB`; a D5_gtdbtk registration is for
`scan -m gtdbtk` and is not consulted here.

### CheckM2

```bash
pixi add checkm2          # or: conda install -c bioconda checkm2
checkm2 database --download --path /path/to/D7_checkm2
export CHECKM2DB=$(find /path/to/D7_checkm2 -name uniref100.KO.1.dmnd | head -1)
```

Manual fallback (no CheckM2 binary needed):

```bash
mkdir -p /path/to/D7_checkm2
wget -c https://zenodo.org/records/14897628/files/checkm2_database.tar.gz
md5sum checkm2_database.tar.gz    # 07c10655620843b517d0df0c160d911f
tar xzf checkm2_database.tar.gz -C /path/to/D7_checkm2
export CHECKM2DB=$(find /path/to/D7_checkm2 -name uniref100.KO.1.dmnd | head -1)
```

The database must be compatible with the installed CheckM2 version; prefer
`checkm2 database --download`, which selects the matching release.

### GTDB-Tk

```bash
pixi add gtdbtk
download-db.sh /path/to/D8_gtdbtk    # official script; target dir must be empty
export GTDBTK_DATA_PATH=/path/to/D8_gtdbtk
```

Manual fallback:

```bash
mkdir -p /path/to/D8_gtdbtk
wget -c https://data.gtdb.ecogenomic.org/releases/latest/auxillary_files/gtdbtk_package/full_package/gtdbtk_data.tar.gz
md5sum gtdbtk_data.tar.gz            # R232: 25a59e0352b1fd150c589f56559767d4
tar xvzf gtdbtk_data.tar.gz -C /path/to/D8_gtdbtk --strip 1
export GTDBTK_DATA_PATH=/path/to/D8_gtdbtk
```

| Release | GTDB-Tk version | MD5 |
|---|---|---|
| R232 | ≥ 2.7.0 | `25a59e0352b1fd150c589f56559767d4` |
| R226 | 2.4.1 – 2.6.1 | `24b476ea5a4ef30519d461e56cc4a27f` |

Hardware: ~140GB RAM for bacteria (~100GB archaea) and ~98GB disk for R232.
On smaller machines `validate` records GTDB-Tk as `missing`, writes the
CheckM2 results anyway and reports `status: partial` (exit 1).

### What gside reports

`gside db status` covers the five scan layers, including the D5 GTDB-Tk
pointer. `gside validate` records per-tool status in `validation.json`
(`tools.checkm2`, `tools.gtdbtk`, `errors`). Exit code is 0 only when both
tools ran.

## Database Paths

The database root resolves in this order (first hit wins):

| Priority | Source | Path |
|---|---|---|
| 1 | `GSIDE_DB_DIR` | the value itself |
| 2 | `GSIDE_DATA_DIR` | `$GSIDE_DATA_DIR/db` |
| 3 | XDG data home | `$XDG_DATA_HOME/gside/db`, else `~/.local/share/gside/db` |

This follows the gmlst/gspec datadir convention: every install — source
checkout or installed package — defaults to the shared XDG data home
(`~/.local/share/gside/db`; created automatically by `gside db setup`, mode
0o700), with `$XDG_DATA_HOME/gside/db` taking precedence when it is set to an
absolute path. A relative or empty `$XDG_DATA_HOME` is ignored per the XDG
Base Directory specification. Use `GSIDE_DB_DIR` when you want to point at an
existing in-repo database root.

The wheel bundles the marker layer (`D1_marker/default` + `D1_marker/cpin`)
as a seed: on a fresh install it is copied into the database root on first
use, so `gside scan -m marker` works before any `gside db setup`.

`gside db status` reports the effective root and where it came from
(`env`/`xdg`/`custom`) — JSON as `root`/`root_source`, table as a
`Database root:` line; `gside db list` keeps the plain database view.

| Variable | Default | Description |
|----------|---------|-------------|
| `GSIDE_DB_DIR` | (see order above) | Database root override (wins over everything) |
| `GSIDE_DATA_DIR` | (see order above) | Data dir override; root becomes `<value>/db` |
| `XDG_DATA_HOME` | `~/.local/share` | XDG base dir for installed-package databases |
| `GSIDE_PIXI_BIN` | Auto-detected | Bioinformatics binary directory |

## Custom Marker Rules

Edit the runtime copy at `~/.local/share/gside/db/D1_marker/default/marker_rules.yaml`
(in a repository checkout the tracked source is `data/db/D1_marker/default/marker_rules.yaml`):

```yaml
- species: Mycobacterium_tuberculosis
  genes:
  - mpb64
  - is6110
  min_hits: 2
  min_identity: 90
  exclude_genes: [some_cross_reactive_gene]
```

No index rebuild is required: gseek fingerprints `markers.fasta` and refreshes
its cached BLAST index automatically. No code changes required — rules are
data.
