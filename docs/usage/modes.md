# Identification Modes

## Layered Architecture

gside's identification is layered by evidence strength — higher layers
override lower ones:

```
L3  gtdbtk (GTDB-Tk phylogenetic placement)                        [authority=3]
L2  ani (skani) / mash (MinHash) / sourmash (GTDB gather)         [authority=2]
L1  marker target gene combination rules                          [authority=1]
```

## Combining modes


```bash
gside scan contigs.fna -m marker+sourmash     # just those two, arbitrated
gside scan contigs.fna -m all                 # every isolate layer
```

| Mode | FASTA | FASTQ | Database |
|---|---|---|---|
| `marker` | ✅ | ✅ | marker (D1, bundled) |
| `ani` | ✅ | ❌ | ani (D2, ~130MB sketch) |
| `mash` | ✅ | ✅ | mash (D3, ~179MB) |
| `sourmash` | ✅ | ✅ | sourmash (D4, ~3.9GB) |
| `gtdbtk` | ✅ | ❌ | gtdbtk (D5, external GTDB-Tk DB) |
| `all` (isolate) | ✅ | ❌ | every isolate layer |

`all` includes `ani`/`gtdbtk` (assembly-only), so a read set needs an
explicit combination (for example `-m marker+mash`).

## L1: marker (Target Gene Combination)

### Principle

The marker BLAST uses `-word_size 20` (validated on 764 genomes with no verdict/gene-set differences) and auto-tunes to `-t 8` for one input or `-t 2` with `-j` jobs for multi-file batches. **FASTA**: one BLAST scan of the contigs against the markers database
(199 sequences). **FASTQ**: gseek read screening maps reads with minimap2 by
default (`-x sr` for short reads, `-x map-ont` for long; `GSIDE_READ_ALIGNER`
can select `bwa-mem2` or `bowtie2` instead), and each gene's breadth is the
union of the reference intervals covered by its primary alignments, divided by
gene length (the same aggregate-breadth recipe as gspec's reads mode). Detected
genes are then matched against the 48 combination rules
(data-driven, `marker_rules.yaml`).

Paired-end mates are detected from the file names (`_R1`/`_R2`, `_1`/`_2`,
`.1`/`.2`) and mapped in one aligner invocation, so per-gene breadth is the
union of both mates; they count as **one** sample.

Reads only need ~1x genome coverage: 150 bp reads at 1x already reach
60-80% breadth for 400-1000 bp marker genes (10x reaches ~99%). Marker
genes are not assembled first, so a read set is never turned into contigs.

### Thresholds

| Gate | Value | Description |
|------|-------|-------------|
| Global minimum identity | 85% | Hits below this are discarded outright |
| Global minimum coverage | 60% | Per-gene breadth (union of aligned intervals, reads or contigs) |
| Rule minimum identity | 90% default | Per-rule override via `min_identity` |
| High confidence | average identity ≥ 90% | `confidence=high`, otherwise `medium` |

### Rule Mechanism

```yaml
- species: Campylobacter_jejuni
  genes: [mapa, hipo, cadf]     # candidate markers
  min_hits: 2                     # at least 2 must hit
  min_identity: 90                # each gene ≥90% identity
  exclude_genes: [ceue]           # exclusion guard: ceuE present → prefer C_coli
```

### Cross-Reaction Guards

- **exclude_genes**: exclusion rules prevent near-relative misidentification
  (e.g., C.jejuni vs C.coli); `exclude_genes_unless` lists positive markers
  that waive the guard (e.g., *S. boydii* 9/15 are naturally lacY-positive, so
  `sb9_wzx`/`sb15_wzx` exempt the lacY guard for that serotype pair only)
- **tlh near-relative guard**: single-gene <90% hit → suppressed to Unknown
  (V.alginolyticus case study)
- **coverage gate**: global ≥60% (prevents short-HSP high-identity false fires)
- **cross-species co-detection**: when markers from several species fire, the
  engine resolves them in order — hit gates → `min_hits`/`require` →
  `exclude_genes` → `priority_over` → matched-gene score — while
  `detected_markers` keeps every significant gene visible. See
  [Marker Rules: Cross-species co-detection](../reference/marker-rules.md#cross-species-arbitration)
  for worked examples (Bacillus, Shigella, Burkholderia).

### Use Cases

- Rapid initial screening (minutes)
- No large database needed (marker layer bundled)
- Species-rich genera (Salmonella/E.coli/Campylobacter) should confirm with L2
  (marker already resolves *Salmonella* to the species level:
  `Salmonella_enterica` vs `Salmonella_bongori`)

## L2: ani (ANI Curated Panel)

### Principle

skani performs whole-genome ANI comparison of contigs against a curated
reference panel (292 genomes, 30 enabled pathogen species).

### Thresholds

| ANI | Aligned fraction | Call |
|-----|------------------|------|
| ≥95% | ≥0.65 | species=matched reference, confidence=high |
| 93-95% | ≥0.65 | confidence=medium (review recommended) |
| <93% | — | Unknown |

### Use Cases

- Precise species confirmation (subspecies resolution)
- Near-relative discrimination (when marker layer cannot distinguish)
- Requires ani layer database (~130MB)

## L2: mash (MinHash Distance)

### Inputs: reads or assemblies

Assemblies are compared directly. For FASTQ, gside runs
`mash sketch -m 2 -r` first (both mates of a pair in one sketch) (drop single-copy k-mers, estimate genome size
from k-mer content) and compares that read sketch to the reference sketch.
The Mash paper reports correct **species** calls from unassembled reads
(including noisy Nanopore), but the best-hit **strain** was often wrong;
mash's own docs recommend 10x-100x coverage, and the distance inflates with
coverage/error rate (D ≈ 1 - ANI is calibrated on assemblies). Treat
`mash` on reads as a species-level screen, not an assembly-grade ANI.
Containment screening of reads is `mash screen`, a different tool.

### Principle

mash computes MinHash distance between the query (assembly, or a read sketch
for FASTQ) and the entire RefSeq sketch (~179MB).

### Thresholds

| Mash identity | Call |
|---------------|------|
| ≥0.97 | confidence=high |
| 0.90-0.97 | confidence=medium |
| <0.90 | Unknown |

### Use Cases

- Broad-spectrum screening (covers all RefSeq prokaryotes)
- Fast (seconds)
- Lower precision than ani ANI (MinHash is an estimate)

## L2: sourmash (GTDB gather)

### Inputs: reads or assemblies

`sourmash sketch` accepts FASTQ, and `gather` is explicitly designed for
metagenomes — "assembled and unassembled" reads both work (sourmash docs;
Irber et al. 2022). On reads this is a **containment profile**: the fraction
of read k-mers in the best reference, not an assembly-vs-assembly ANI.
Coverage gaps and sequencing errors lower sensitivity, and short reads are
not individually classified (gather + read mapping is the recommended
follow-up). Measured: a 10x 150bp read set for a 1.65Mb genome takes
~4 minutes (vs ~40s for the assembly) and returns the same call/ANI as the
assembly (98.2% containment ANI).

### Principle

sourmash gather builds a minimum set cover (containment) over the GTDB
taxonomic framework.

### Thresholds

Confidence comes from the gather containment ANI (`average_containment_ani`),
using the same 95/93 bands as the ani layer:

| Containment ANI | Call |
|-----------------|------|
| ≥95 | confidence=high (unless a mixture is flagged) |
| 93-95 | confidence=medium |
| <93 | Mixed/Unknown |

If the gather CSV has no ANI column (old exports), the fallback bands are
`f_unique_weighted` ≥0.90 → high, ≥0.70 → medium.

When two or more **distinct species** each reach `f_unique_weighted` ≥ 0.10
with ANI ≥ 93, the result carries a `possible_mixture` flag and the
high-confidence branch is withheld. Multiple strains of one species do not
trigger it.

The result also exposes `ani` and a per-match `gather_partition`
(`species`, `f_unique_weighted`, `ani`).

### Batch performance

The signature zip costs a full prefetch scan per query. Build the optional
rocksdb index once (`gside db index -d sourmash --index-format rocksdb`); scan
auto-detects `gtdb-k31.rocksdb/` and skips the 12GB tree hash via its JSON
sidecar. The zip is not modified or replaced.

### Use Cases

- Alignment with GTDB taxonomy
- Mixed samples (gather decomposes the query and can flag `possible_mixture`)
- Requires the sourmash GTDB database

## L3: gtdbtk (GTDB-Tk Phylogenetic Placement)

### Principle

The GTDB-Tk binary and reference release must match: R226 works with GTDB-Tk 2.4.1–2.6.1; 2.7+ requires R232. GTDB-Tk `classify_wf` places the assembly into the GTDB reference tree
(`classify_wf --genome_dir ... --out_dir ...` with `GTDBTK_DATA_PATH` set to the selected D5 data directory).
The classification string is parsed from `gtdbtk.bac120.summary.tsv`
(fallback: `gtdbtk.ar122.summary.tsv`); the species is the last `s__` rank.

### Thresholds

| Classification | Call |
|----------------|------|
| contains an `s__` rank | species extracted, confidence=high (authoritative) |
| no `s__` rank | Unknown, confidence=low |

GTDB-Tk reports **GTDB labels**, which can differ from NCBI names. gside
uses NCBI taxon naming as its canonical baseline and converts the GTDB species
call before returning it. For example, GTDB R232 classifies *Clostridium
perfringens* as `Sarcina perfringens`; the bundled R226/R232 crosswalk maps
that to `Clostridium_perfringens` while `species_raw` preserves the original
GTDB species string (`Sarcina perfringens`) and `result.classification`
preserves the full GTDB lineage. This is nomenclature conversion, not a
different organism. `database.version` is read from the D5 `metadata.yaml`,
falling back to the reference data's `metadata/metadata.txt` (`VERSION_DATA=r232`
→ `R232`).

GTDB-Tk is treated as the most authoritative layer: a `gtdbtk` call beats any
L2 ANI/MinHash call regardless of the lower layer's confidence.

### NCBI lineage translation

GTDB-Tk ships `gtdb_to_ncbi_majority_vote`, a separate utility (not part of
`classify_wf`) that translates GTDB calls to a full NCBI lineage by majority
vote. Species-name conversion to NCBI is already built into gside; this
optional utility adds the full NCBI lineage. It needs the GTDB metadata table
(download `bac120_metadata.tsv.gz` from
<https://data.ace.uq.edu.au/public/gtdb/data/releases/latest/>):

```bash
gside scan contigs.fna -m gtdbtk \
  --gtdbtk-ncbi-metadata bac120_metadata.tsv.gz
```

The result keeps `classification` as the raw GTDB lineage and adds
`ncbi_classification` (full NCBI lineage) and `ncbi_species` (canonical
`Genus_species`, consistent with the already-converted `species`). Use
`ar53_metadata.tsv.gz` for archaea; the flag is inferred from the filename.
Translation failures add `ncbi_error` and do not discard the GTDB call.

### Name normalization and NCBI basis

Every layer passes its species string through `analysis/species_name.py`.
Parsing takes the last `s__` rank from lineages, strips rank prefixes,
accessions (`GCF_...`) and GTDB disambiguation suffixes (`Campylobacter_D
jejuni` → `Campylobacter_jejuni`), maps `sp.`/`spp.`/placeholders to
`Unknown`, emits `Genus_species`, and keeps trailing strain/subspecies detail
in `strain` (`species_raw` preserves the original tool string).

gside uses **NCBI taxon naming as the common basis across every tier**:

- marker: species keys in `marker_rules.yaml`; the bundled `default` database
  uses current NCBI taxon names (including deliberate genus labels such as
  `Shigella` and `Salmonella` and the NCBI species group
  `Bacillus_cereus_group`). The bundled `cpin` extension keeps its
  CPIN identification-network/reporting labels as NCBI taxa where applicable
  (for example the current NCBI species `Borreliella_burgdorferi` instead of
  the older `Borrelia_burgdorferi`, while genera/families and `Aeromonas_*`
  target labels remain);
- ani: `<db>/metadata.tsv` (or `taxa_map.tsv`) reference→species column
  (the bundled panel uses NCBI assembly organism names; all 78 canonical
  labels match current NCBI scientific names as of 2026-12-23);
- mash: the reference ID in the RefSeq sketch (`Genus_species_GCF_...`,
  NCBI/RefSeq-derived snapshot), or `metadata.tsv`/`taxa_map.tsv` when
  supplied. Current NCBI renames are applied to legacy sketch IDs (for example
  `Haemophilus_parainfluenzae_...` → `Parahaemophilus_parainfluenzae`);
- sourmash: the last `;`-delimited rank in `<db>/lineages.csv` (GTDB rs226);
  GTDB→NCBI species differences are converted using the bundled R226
  crosswalk before canonicalization; `gather_partition[].species` and
  `species` are NCBI labels, and `species_raw` preserves the raw GTDB label;
- gtdbtk: the last `s__` rank of the GTDB lineage; GTDB→NCBI differences are
  converted using the bundled R232 crosswalk (release chosen from
  `database.version`); `species` is the NCBI label, `species_raw` preserves
  the raw GTDB species string, and `classification` keeps the full raw GTDB
  lineage.

The bundled conversion tables are compact difference maps derived from the
official GTDB R226/R232 `gtdb_to_ncbi`/`gtdb_vs_ncbi` NCBI majorities, plus
current NCBI renames (`Mycoplasmoides_pneumoniae`, `Parahaemophilus
parainfluenzae`, `Borreliella_burgdorferi`). Thus sourmash and GTDB-Tk no
longer disagree with marker/ANI on NCBI/GTDB synonyms such as GTDB
`Sarcina perfringens` / NCBI `Clostridium perfringens`:
GTDB `Sarcina perfringens` becomes `Clostridium_perfringens` and GTDB
`Burkholderia mallei` becomes `Burkholderia_pseudomallei`, so
`verdict.supporting` and `verdict.agreement` compare like with like. Taxa with
no NCBI-majority equivalent fall back to the ordinary normalized GTDB label
(placeholders still become `Unknown`).

One biological exception cannot be solved by name conversion: GTDB merges
*Shigella* into *Escherichia coli* (its R226/R232 species trees have no
`Shigella` species), so a Shigella genome classified by sourmash or GTDB-Tk
reports `Escherichia_coli`. Marker rules and the RefSeq ANI/mash references
retain NCBI `Shigella`/`Shigella_*` labels. gside does not rewrite a GTDB
call from marker evidence alone; when methods disagree across that pair,
arbitration records scope `complex` with
`ambiguity_reason: same_genomic_species_complex` while raw GTDB provenance
stays in `species_raw`/`classification`.

### Performance defaults

`gside` auto-uses `-t 4` for gtdbtk when threads are omitted. Batch jobs are
memory-aware: it reads Linux `MemAvailable` and budgets ~20 GiB per concurrent
`classify_wf`, capped at 4 jobs. Explicit `-j`/`-t` always win. On a 64 GiB
machine this normally selects `-j 2`; use `-j 1` if other heavy jobs share the
host.

### Requirements

- External GTDB-Tk install: the `gtdbtk` binary on PATH plus reference data.
  Register one or more releases under `D5_gtdbtk` (`gside db setup -d
  gtdbtk --source <data-dir>`); without a D5 entry, `GTDBTK_DATA_PATH` (or
  `GTDBDB`) is used directly — see https://ecogenomics.github.io/GTDBTk/
- Slow: minutes per genome (MAFFT + pplacer); pass `-t/--threads` through

### Use Cases

- Authoritative species calls aligned to the GTDB tree
- Resolving disagreements between L1/L2 methods
- Publication-grade taxonomic assignment

## all Mode (Multi-Method Arbitration)

Runs all available methods and arbitrates. A single-method failure does not
abort the run: the error goes into that method's JSON entry and arbitration
uses the methods that succeeded. Missing-database errors carry structured
fields (`missing_tier`, `suggested_command`, `estimated_size`); with
`--auto-setup` gside installs the layer itself and retries that method once.

```
Layer 3 (gtdbtk) beats layer 2 (ani/mash/sourmash) beats layer 1 (marker);
within the same layer, high > medium > low confidence.
```

`gtdbtk` is included in `all` but is slow (minutes per genome) — use an
explicit `-m` to skip it when speed matters.

```bash
gside scan contigs.fna -m all
```

Output includes all method results plus final verdict:

```json
{
  "verdict": {
    "species": "Campylobacter_jejuni",
    "display_name": "Campylobacter jejuni",
    "strain": "subsp. jejuni NCTC 11168",
    "confidence": "high",
    "basis": ["ani"],
    "supporting": ["marker"],
    "agreement": "2/3"
  },
  "methods": {
    "marker": { "species": "Campylobacter_jejuni", "..." : "..." },
    "ani": { "result": { "species": "Campylobacter_jejuni", "species_raw":
      "Campylobacter jejuni subsp. jejuni NCTC 11168", "ani": 100.0, "..." : "..." } },
    "mash": { "result": { "species": "...", "..." : "..." } },
    "sourmash": { "result": { "species": "...", "..." : "..." } },
    "gtdbtk": { "result": { "species": "...", "classification": "...", "..." : "..." } }
  }
}
```

`verdict.species` is always the canonical `Genus_species` label
(`verdict.display_name` carries the spaced form, `verdict.strain` the strain).
`supporting` lists other methods that agree, `agreement` summarises
`agreeing/successful`; `basis` stays the single winning method.

## Method Selection Guide

| Scenario | Recommended mode | Rationale |
|----------|-----------------|-----------|
| Rapid screening | `marker` | Seconds, zero external dependencies |
| Precise identification | `ani` | ANI gold standard |
| Broad-spectrum scan | `mash` | Covers all RefSeq |
| GTDB-aligned call | `sourmash` | gather/containment under GTDB |
| Authoritative placement | `gtdbtk` | Phylogenetic placement in the GTDB tree (slow) |
| Comprehensive | `all` | Multi-method complementary + arbitration |
| Near-relative discrimination | `ani` or `all` | marker may cross-react |

