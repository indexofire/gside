# gseek alignment

`gside` performs all alignment and distance work through
[`gseek`](https://github.com/indexofire/gseek). gseek resolves and invokes the
underlying tools (`blastn`, `minimap2`, `bwa-mem2`, `bowtie2`, `mash`,
`sourmash`, `skani`) and returns typed records that gside turns into its own
result contracts.

There is no `GSIDE_ENGINE` switch, no shadow mode, and no subprocess fallback.
The former `BlastBackend` / `SkaniBackend` / `MashBackend` / `SourmashBackend`
implementations were removed. Tools without a gseek adapter (`GTDB-Tk`,
CheckM2) keep their existing CLI integration.

## Requirements

- `gseek >= 0.10.8` (PyPI dependency for pip installs; pixi uses the bioconda package);
- the external tools for the modes you run;
- databases (`gside db setup`) and, for reads, `minimap2`/`bwa-mem2`/`bowtie2`.

For gseek development you can point Python at a sibling checkout:

```bash
PYTHONPATH=../gseek/src pixi run -e dev pytest tests/integration/test_gseek_runtime.py -q
```

## Paths

| Path | gseek call | Notes |
| --- | --- | --- |
| Marker BLAST | `gseek.align(backend="blast", target=markers.fasta)` | `task="blastn"`, `word_size=20`, dust on; gseek builds/reuses the index |
| FASTQ marker screening | `gseek.align(backend="minimap2"|"bwa-mem2"|"bowtie2")` | one invocation per sample (both mates together), then per-gene aggregation |
| mash (assembly/reads) | `gseek.distance(backend="mash", external_reference=True)` | external `mash.msh`; reads use gside's `-m 2 -r` sketch flags |
| sourmash gather | `gseek.distance(backend="sourmash", external_reference=True)` | one run per query file; `threshold_bp=50000`; auto-prefers a rocksdb index, then the signature zip |
| ani (skani) | `gseek.distance(backend="skani", external_reference=True)` | external pre-built sketch DB directory |

gside preserves its historical result semantics:

- coverage is `aligned_length / length`, not gseek's span coverage;
- screening identity is `nmatch / alen` via `record.matches` (SAM backends use
  gseek's NM-derived identity with primary records only);
- marker BLAST uses the validated `task="blastn"` / `word_size=20` combination
  (764 genomes, zero verdict or gene-set differences versus `word_size=11`);
- skani reports the query-side aligned fraction from gseek's `query_fraction`
  tag and the reference basename;
- tool discovery uses the same `GSIDE_PIXI_BIN` / pixi / `PATH` order via a
  shared, cached `gseek.execution.ToolResolver`.

The bridge lives in `src/gside/engine/gseek_bridge.py`; the small shared result
types are in `src/gside/engine/types.py`.

Sourmash zip databases are scanned with a per-query prefetch over all 143k
signatures (~210s in the reference GTDB rs226 build). A rocksdb index is
detected as `gtdb-k31.rocksdb/` next to the zip; gside passes its precomputed
`gtdb-k31.rocksdb.json` size/SHA256 to gseek so a fresh CLI process skips the
12GB tree hash. Build the index explicitly with
`gside db index -d sourmash --index-format rocksdb`; `scan` never converts a
zip automatically.

## Custom marker databases

The marker path aligns directly against the database's `markers.fasta`. A
pre-built `markers_blastdb` is no longer required, and `metadata.yaml: blast_db`
is ignored by the adapter.

## Not routed through gseek

`gtdbtk` and the `validate` command (CheckM2 + GTDB-Tk) have no gseek adapter
and keep their CLI integration. They are not species-identification alignment
modes.

## Verification

- `tests/unit/test_gseek_bridge_units.py` — record mapping, aggregation,
  parameter wiring, resolver caching, and error wrapping against fake gseek.
- `tests/integration/test_gseek_runtime.py` — real marker/panel/mash databases
  and binaries; skipped when a database or tool is absent.
- `tests/integration/test_screen_aligners.py` — minimap2 vs bwa-mem2/bowtie2
  concordance on exact reads.

The normal gates are `pixi run -e dev check`, `pixi run -e dev typecheck`,
`pixi run -e dev cov`, and `mkdocs build --strict`.

## Historical benchmark (legacy removed)

Before the legacy removal, the full dataset (42 labels, 4,178 genomes) was run
through both implementations with 8 worker processes. Every marker, ANI, mash,
and sourmash result was identical:

| Mode | Runs | Exact same | Errors | Legacy median | gseek median | Median ratio |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| marker | 4,178 | 4,178 | 0 | 0.4381s | 0.4480s | 0.978x |
| ani | 4,178 | 4,178 | 0 | 0.0660s | 0.0748s | 0.882x |
| mash | 4,178 | 4,178 | 0 | 0.5183s | 0.7013s | 0.739x |
| sourmash | 4,178 | 4,178 | 0 | 1.6415s | 1.6452s | 0.998x |

The batch-throughput follow-up on 50 genomes (10 species x 5) measured
genomes/s at `-j 8 -t 2`: marker gseek 7.02 vs legacy 7.14, ani 83.7 vs 100,
mash 4.02 vs 11.95. Marker and ANI are close; mash remains slower because gseek
serializes part of its batch path. gside caps auto-tuned mash batching at 4 jobs
until that scaling is fixed.
