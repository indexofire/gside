# Custom databases

**English** | [简体中文](https://indexofire.github.io/gside/zh/usage/custom-databases/)

`gside` layers draw on databases. Besides the bundled/setup layers
(`D1_marker`, `D2_ani`, `D3_mash`, `D4_sourmash`, `D5_gtdbtk`), every layer
— `marker`, `ani`, `mash`, `sourmash`, `gtdbtk` — accepts additional
named databases, and one identification run can select several of them.

## Selecting databases

`scan` takes repeatable `-d/--db [LAYER:]NAME` values. A value resolves as:

1. an existing directory path → used directly;
2. a name under `<database-root>/D<layer>/<name>/` (see below);
3. the reserved name `default` → the layer's default database.

```bash
# one named marker database (single layer: the LAYER: prefix is optional)
gside scan sample.fna -m marker -d food

# two marker databases in one run: rules and hits are pooled and arbitrated
gside scan sample.fna -m marker -d food -d lab2026

# combined layers need qualified names
gside scan sample.fna -m marker+ani -d marker:food -d ani:lab2026

# a directory path also works (validated per layer layout)
gside scan sample.fna -m ani -d /opt/dbs/my-panel

# GTDB-Tk releases live in D5 and are selected the same way
gside scan sample.fna -m gtdbtk -d gtdbtk:r232
```

`--marker-db PATH` remains as a compatibility alias for `-d marker:PATH`.

### Layer directories

Named databases live under the layer directory inside the database root
(default `~/.local/share/gside/db/`, or `$XDG_DATA_HOME/gside/db`; override
with `GSIDE_DB_DIR` or `--db-dir`):

```text
<database-root>/
├── D1_marker/               # marker layer: one subdirectory per database
│   ├── default/             # bundled default (markers.fasta + rules)
│   └── cpin/                # bundled CPIN extension (ships with gside)
├── D2_ani/                  # ANI layer (default/ holds panel.sketch; genomes/ is build input)
│   └── <name>/              # your named ANI databases
├── D3_mash/                 # mash layer (default/mash.msh; <name>/ for more)
├── D4_sourmash/             # sourmash layer (default/; <name>/ for more)
│                             # zip + lineages.csv, optional rocksdb index
└── D5_gtdbtk/               # GTDB-Tk layer (default -> external data; <name>/ for more)
```

Every layer owns exactly one directory, and databases live inside it —
one subdirectory per database, `default` plus any named ones. The
`(layer, name)` pair is unique because names cannot repeat inside a single
directory. The `-d LAYER:` prefix takes the canonical layer name (`ani:lab`);
legacy `panel:`/`mash_refseq:` spellings still normalize to `ani:`/`mash:`.

### Adding a custom database (`db add`)

Prepare a directory with the layer's files, then import it under a name:

```bash
gside db add -t marker -i ~/data/my-marker -n new
gside scan sample.fna -m marker -d marker:new
```

`-i/--input` is a directory, `-n/--name` becomes the `LAYER:NAME` selector,
and `-t/--type` is one of the five layers. Expected input contents:

- `marker`: `markers.fasta` + `marker_rules.yaml` (+ optional `metadata.yaml`)
- `ani`: `panel.sketch/` (with `sketches.db`) or `panel.sketch`
- `mash`: `mash.msh` (or `payload.bin`)
- `sourmash`: `gtdb-reps-k31.zip` or `gtdb-k31.rocksdb/`, plus `lineages.csv`
- `gtdbtk`: a GTDB-Tk data directory (`taxonomy/` plus `markers/` or
  `pplacer/`) or a `metadata.yaml` pointer; registered as a symlink, not copied

The input is validated with the same checks as `db check` before anything is
written; malformed files or missing files fail with the full error list and
nothing is installed. Data is copied to `<root>/D<layer>/<name>/` (gtdbtk is a
symlink). `--force` replaces an existing database of the same name, and
`-f json` prints `{layer, name, path, status}`.

**Multiple bundled databases per layer** ship exactly like user databases,
as sibling subdirectories of `default/` — `D1_marker/cpin` is the shipped
example (git-tracked, validated by the same layout rules). Add yours next to
it (`D1_marker/my-panel/`) or point `-d` at any directory path.

**Database composition via `extends`**: a marker database can declare
`extends: <name>` in its `metadata.yaml` to pool a sibling database in
automatically at runtime. The bundled `cpin` extends `default`, so these two
invocations are identical:

```bash
gside scan -m marker -d cpin sample.fna              # auto: cpin + default
gside scan -m marker -d default -d cpin sample.fna   # explicit merge
```

Without `extends`, an explicit `-d` selection replaces the default database —
`-d cpin` alone would run ONLY the cpin rules (34 rules), so default species
such as Shigella, Citrobacter, M. tuberculosis and C. pneumoniae would slip
through. `extends` makes the extension
database safe by construction: default updates propagate automatically (no
copy to keep in sync), the `databases` array reports every database that
ran, and cycle/missing targets degrade with a note. To test an extension in
strict isolation, point `--marker-db` at a copy without the `extends` key.

`gside db list` / `gside db status` enumerate them: every database `-d`
can select appears as a `MODE / DATABASE` row (JSON: `modes`, plus
installable layer metadata). All five layers support `-d`, including
`gtdbtk` (D5 entries are symlinks or `metadata.yaml` pointers to external
GTDB-Tk data).

### Merge semantics

Selecting several databases of one layer runs **all** of them and merges:

- `marker`: rules from every database compete over pooled hits — equivalent
  to one merged database. Control genes and reads defaults merge first-wins
  (selection order).
- `ani` / `mash` / `sourmash`: each database is searched; hits are
  pooled and re-ranked, and the verdict is derived once from the global best
  hit. Taxa maps merge first-wins.
- `gtdbtk`: each GTDB-Tk release is run; the highest-confidence call wins
  (first wins ties) and every consulted release is listed in `databases`.

The method's `database` field reports the joined provenance
(`{"name": "food+lab2026", ...}`) and a `databases` array lists each
contributing database (name, version, path). A single selection keeps the
exact single-database output shape.

## Marker database layout

```text
my-markers/
├── markers.fasta          # required
├── marker_rules.yaml      # required
└── metadata.yaml          # optional
```

### `markers.fasta`

Headers follow the gspec-style pipe contract:

```text
>gside|db=<database>|gene=<gene>|acc=<accession>|func=<role>|note=<text>
```

Example:

```text
>gside|db=my_vibrio_panel|gene=tlh|acc=MY001|func=primary|note=thermolabile hemolysin
ATGCGT...
>gside|db=my_vibrio_panel|gene=tdh|acc=MY002|func=primary|note=thermostable direct hemolysin
ATGCGT...
```

Requirements:

- IDs are unique.
- The gene token is non-empty and is matched case-insensitively against rules.
- `db check` rejects malformed headers and rules referencing unknown genes.
- Legacy `markers~~~<gene>~~~<accession>` headers are still accepted for older
  user databases, but new databases should use the pipe contract above.

### `marker_rules.yaml`

Same schema as the bundled database:

```yaml
rules:
  - species: Vibrio_parahaemolyticus
    genes: [tlh, tdh]
    min_hits: 2
    min_identity: 90
    min_coverage: 60
    exclude_genes: [some_confounder]
    note: custom scheme note
```

Rules with more matched genes win; `priority_over` can make a species dominate
non-priority candidates. See [Marker rules](https://github.com/indexofire/gside/blob/main/docs/reference/marker-rules.md)
for the full semantics.

### `metadata.yaml` (optional)

```yaml
schema: gside.marker-db/1
name: my_vibrio_panel
description: In-house Vibrio marker panel
version: 2026.1
```

Without `metadata.yaml`, the database name is the directory name and the
version is the first 8 hex characters of a SHA-256 over FASTA + rules.

## Validation

```bash
gside db check my-markers                 # marker layout (default)
gside db check my-markers -f json
gside db check -t mash ~/.local/share/gside/db/D3_mash/refs
```

`db check` uses the same validation as `db add`: marker checks required files,
FASTA header shape and duplicate IDs, YAML syntax, `rules` shape, unknown gene
references, and empty FASTA/rules. With `-t/--type` the other layer layouts
(`ani`/`mash`/`sourmash`/`gtdbtk`) report their missing required files or
invalid pointers. Exit code is `0` for a valid DB and `1` when errors are
reported.

## Marker FASTA

The marker path aligns reads or contigs directly against `markers.fasta`; no
pre-built BLAST index is required. `metadata.yaml` may continue to declare a
`blast_db` value for older databases, but the gseek adapter ignores it.

## CLI usage

```bash
# explicit path
gside scan sample.fna -m marker --marker-db ./my-markers

# environment variable
GSIDE_MARKER_DB=./my-markers gside scan sample.fna -m marker

# a database root containing D1_marker
gside scan sample.fna -m marker --db-dir ./my-db-root

# named / multi-database selection (see "Selecting databases" above)
gside scan sample.fna -m marker -d food -d lab2026
```

`--marker-db` affects only the marker method when used with a combined mode
such as `-m marker+sourmash`; the other methods keep using their layers. The
same holds for `--db marker:food`.

`--auto-setup` never installs custom databases. Import them with `db add`
(validated by `db check`); the custom database stays user-managed.

## Python usage

```python
from gside.api import identify_multigene
from gside.marker_db import MarkerDatabase

db = MarkerDatabase.from_path("my-markers")
errors = db.validate()
if errors:
    raise SystemExit("\n".join(errors))

result = identify_multigene("sample.fna", marker_db=db)
print(result.database_name, result.database_version)
print(result.to_dict())
```

You can also pass a path directly, or a list to run and merge several
databases:

```python
result = identify_multigene("sample.fna", marker_db="my-markers")
merged = identify_multigene("sample.fna", marker_db=["my-markers", "other"])
```

The result's `database` object reports the custom `name` and `version` (joined
with `+` when several databases ran), so downstream JSON remains traceable.

## Limits

- Named databases are supported for all five layers: `marker`, `ani`,
  `mash`, `sourmash`, and `gtdbtk` (D5 entries point at external GTDB-Tk
  data).
- `db setup -d marker|ani|mash|sourmash|gtdbtk` installs a layer's default
  database; `-t/--tier` remains as the legacy spelling.
- `db setup` installs official layer defaults and the bundled marker seed;
  custom databases are imported with `db add` (or copied manually). `db list`
  / `db status` enumerate named databases, and `db check -t <layer>` validates
  every layer's layout (marker by default).
- Custom databases are aligned from their `markers.fasta` directly.
- Sourmash databases accept `gtdb-reps-k31.zip` or `gtdb-k31.rocksdb/` (plus
  `lineages.csv`); `scan` prefers rocksdb and never converts automatically.
- Marker rules cannot create new algorithm behavior; they only select species
  from gene hits.
