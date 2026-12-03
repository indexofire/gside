# Python API

`gside.api` is the supported library entry point. It exposes the individual
identification engines without the CLI's database provisioning or layered
arbitration.

```python
from gside.api import identify_multigene
```

The API is pre-1.0: new optional arguments may be added, but existing
positional arguments and result shapes are kept stable.

## Requirements

Each function needs the same external tools and reference data as its CLI mode:

| Function | External tools | Data |
| --- | --- | --- |
| `identify_multigene` | `blastn`, `makeblastdb` | bundled `D1_marker` |
| `identify_by_ani(mode="ani")` | `skani` | ani layer |
| `identify_by_ani(mode="mash")` | `mash` | mash layer |
| `identify_by_sourmash` | `sourmash` | sourmash layer |
| `identify_by_gtdbtk` | `gtdbtk` | `GTDBTK_DATA_PATH` |
| `screen_reads` | `minimap2` | marker FASTA |
| `validate_genome` | `checkm2`, `gtdbtk` | external databases |

Set `GSIDE_DB_DIR` or pass `db_dir=` to use a non-default database root. Tools
are resolved from `PATH` and `GSIDE_PIXI_BIN`; see
[Configuration](https://github.com/indexofire/gside).

## Marker genes

```python
from gside.api import identify_multigene

result = identify_multigene("contigs.fna", threads=4)
# custom marker DB:
# result = identify_multigene("contigs.fna", marker_db="my-markers")

print(result.species)
print(result.confidence)          # high / medium / low
print(result.detected_markers)    # list[dict]
print(result.to_dict())           # JSON-ready
```

`identify_multigene` accepts one path or a list of contig files and applies the
bundled marker-combination rules. It returns a `MultiGeneResult`.

## ANI: ani panel and RefSeq mash

```python
from gside.api import identify_by_ani

ani = identify_by_ani("contigs.fna", mode="ani", threads=8)
mash = identify_by_ani("contigs.fna", mode="mash", threads=8)

print(ani.to_dict()["result"]["species"])
print(ani.to_dict()["result"]["top_hits"][:3])
```

`mode` must be `"ani"` or `"mash"` (legacy `"panel"` / `"mash_refseq"`
spellings still normalize). The return value is an
`AniIdResult`; its `result` contains `species`, `confidence`, and `top_hits`
with ANI/identity and aligned fraction.

## Sourmash and GTDB-Tk

```python
from gside.api import identify_by_gtdbtk, identify_by_sourmash

sourmash = identify_by_sourmash("contigs.fna").to_dict()
gtdbtk = identify_by_gtdbtk("contigs.fna", threads=8).to_dict()
```

`identify_by_sourmash` performs a GTDB gather and returns `SourmashIdResult`.
`identify_by_gtdbtk` returns `GtdbkResult` and requires a GTDB-Tk database
configured through `GTDBTK_DATA_PATH`.

## Reads

### Marker screening

```python
from pathlib import Path

from gside.api import screen_reads
from gside.config import SPECIES_DB_DIR

markers = SPECIES_DB_DIR / "D1_marker" / "markers.fasta"
rows = screen_reads(("sample_R1.fq", "sample_R2.fq"), markers, threads=8)
```

Paired mates are mapped in one invocation. The result is a list of aggregated
per-gene rows, not a `MethodEnvelope`. Metagenomic profiling of reads lives
in the [gmeta](https://github.com/indexofire/gmeta) tool.

## Assembly validation

```python
from gside.api import validate_genome

result = validate_genome("contigs.fna", "qc/", threads=8)
print(result.status)       # ok / warning / fail (tool-dependent)
print(result.to_dict())
```

`validate_genome` runs CheckM2 and GTDB-Tk, writes `qc/validation.json`, and
returns `ValidateResult`.

## Result shapes

Most engines return a `MethodEnvelope` subclass:

```python
{
    "analysis_type": "species_identification",
    "method": "ani",
    "database": {"name": "default", "version": "..."},
    "result": {...},
}
```

- `identify_multigene` returns `MultiGeneResult`; use `.to_dict()`.
- `screen_reads` returns `list[dict]`.
- `validate_genome` returns `ValidateResult`; use `.to_dict()`.

See [JSON output contract](../reference/json-contract.md) for CLI-level fields
and error semantics.

## Errors and exit behavior

Library functions raise Python exceptions (`ValueError` for invalid arguments,
`RuntimeError` for missing/invalid tools or databases). The CLI converts these
to structured JSON errors and exit codes; it does not hide per-method failures.

## Concurrency

Each function processes one sample. Parallelize at the sample level in your
application (threads/processes) and set `threads=` to the per-tool thread count.
Do not share mutable result objects between workers.

## Engine selection

Set `GSIDE_ENGINE` to select the internal implementation for migrated paths:

```bash
GSIDE_ENGINE=gseek    # default: use gseek where implemented
GSIDE_ENGINE=legacy   # debug: old subprocess implementation
GSIDE_ENGINE=shadow   # debug: run both, compare, return legacy
```

Scope and validation details are in [gseek migration](../development/gseek-migration.md).

## Read aligner

Reads mode (`identify_multigene` on FASTQ) screens reads against the marker
FASTA with one aligner:

```bash
GSIDE_READ_ALIGNER=minimap2   # default: -x sr / -x map-ont, legacy recipe + gseek
GSIDE_READ_ALIGNER=bwa-mem2   # short-read aligner, gseek backend only
GSIDE_READ_ALIGNER=bowtie2    # short-read aligner, gseek backend only
```

`identify_multigene(..., aligner="bwa-mem2")` overrides the variable per call.
`bwa-mem2` and `bowtie2` exist only as gseek backends: gseek builds the marker
index once and reuses it from its content-addressed cache (`GSEEK_CACHE_DIR`),
and they refuse to run under `GSIDE_ENGINE=legacy`. Every aligner feeds the
same per-gene aggregates (breadth, identity, depth, read count) to the rule
engine, so thresholds mean the same thing whichever one you pick.
