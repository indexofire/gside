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
| `identify_multigene` | `blastn`, `makeblastdb` | bundled `D1_marker` / custom marker DB |
| `identify_by_ani(mode="ani")` | `skani` | ani layer (`D2_ani/default` or `db_dir=`) |
| `identify_by_ani(mode="mash")` | `mash` | mash layer (`D3_mash/default`) |
| `identify_by_sourmash` | `sourmash` | sourmash layer (`D4_sourmash/default`) |
| `identify_by_gtdbtk` | `gtdbtk` | `D5_gtdbtk/default` or `GTDBTK_DATA_PATH` |
| `screen_reads` | `minimap2` (default), `bwa-mem2`, `bowtie2` | marker FASTA |
| `validate_genome` | `checkm2`, `gtdbtk` | `CHECKM2DB` + `GTDBTK_DATA_PATH` |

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

`mode` must be `"ani"` or `"mash"`. The return value is an
`AniIdResult`; its `result` contains `species`, `confidence`, and `top_hits`
with ANI/identity and aligned fraction.

## Sourmash and GTDB-Tk

```python
from gside.api import identify_by_gtdbtk, identify_by_sourmash

sourmash = identify_by_sourmash("contigs.fna").to_dict()
gtdbtk = identify_by_gtdbtk("contigs.fna", threads=8).to_dict()

# Optional NCBI majority-vote translation:
ncbi = identify_by_gtdbtk(
    "contigs.fna",
    ncbi_metadata="bac120_metadata.tsv.gz",
).to_dict()
```

`identify_by_sourmash` performs a GTDB gather and returns `SourmashIdResult`;
GTDB species labels are converted to the NCBI taxon naming baseline (raw GTDB
provenance remains in `species_raw`). `identify_by_gtdbtk` returns
`GtdbkResult` and uses `D5_gtdbtk/default` when registered, else
`GTDBTK_DATA_PATH`; its species result is likewise converted to NCBI naming,
while `classification` keeps the raw GTDB lineage. See
[modes](modes.md#name-normalization-and-ncbi-basis) for the conversion rules.
Passing `ncbi_metadata=` runs GTDB-Tk's bundled `gtdb_to_ncbi_majority_vote`
and adds the full `ncbi_classification` / `ncbi_species` fields.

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

## Alignment engine

All alignment and distance calls go through [gseek](../development/gseek-migration.md);
there is no engine selector or subprocess fallback.

## Read aligner

Reads mode (`identify_multigene` on FASTQ) screens reads against the marker
FASTA with one aligner:

```bash
GSIDE_READ_ALIGNER=minimap2   # default: -x sr / -x map-ont
GSIDE_READ_ALIGNER=bwa-mem2   # short-read aligner
GSIDE_READ_ALIGNER=bowtie2    # short-read aligner
```

`identify_multigene(..., aligner="bwa-mem2")` overrides the variable per call.
gseek builds the marker index once and reuses it from its content-addressed
cache (`GSEEK_CACHE_DIR`). Every aligner feeds the same per-gene aggregates
(breadth, identity, depth, read count) to the rule engine, so thresholds mean
the same thing whichever one you pick.
