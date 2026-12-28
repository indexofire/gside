# Changelog

本项目所有显著变更记录于此。
格式基于 [Keep a Changelog](https://keepachangelog.com/zh-CN/1.1.0/)，
版本遵循 [Semantic Versioning](https://semver.org/lang/zh-CN/)。

## [Unreleased]

### Added

- *Shigella* marker rules add only the minimal ShigaTyper group-level
  complement gside lacked — `Sf6_wzx`, `Ss_methylase`/`cadA`,
  `Sb13`/`Sb16_wzx`/`heparinase`, `Sd5`/`Sd7`/`Sd11_wzx`, and the two split
  `ipaH` fragments (11 markers; 199 total) — instead of duplicating gspec's
  95-marker panel/63 serotype rules. The four species rules require `ipaH`
  and use 80/50 thresholds (sonnei 85/50, 3-marker quorum); serotype/POAC
  resolution stays in gspec `shi_sero`. On the 478-genome local benchmark,
  group agreement on gspec's 312 four-group positives improved from
  276/312 (88.5%) to 312/312 (100%).

### Fixed

- *Shigella* genus fallback now requires only the `ipaH` anchor (80/50,
  `exclude_genes: [lacy]`); `uidA` is no longer required, matching gspec's
  `ipaH_c` control gate so ipaH+/lacY− genomes without an O-antigen group
  marker report `Shigella` instead of `Unknown`.

- *Shigella boydii* serotypes 9/15 are naturally lacY-positive and were
  misreported as `Escherichia_coli` by the marker layer (e.g. GCA_002950135).
  Added rule-level `exclude_genes_unless`: `Sb9_wzx`/`Sb15_wzx` waive the lacY
  EIEC guard for the boydii rule (ShigaTyper checkpoint 3 exemption), while
  the other Shigella species keep the lacY-negative EIEC guard.
- Bundled marker seed refresh: `ensure_marker_seed` now updates managed
  `D1_marker/default` and `cpin` files in the database root when they differ
  from the wheel/repo seed instead of leaving a stale materialized copy after
  an upgrade.
- `marker_rules.yaml` validation now checks `exclude_genes_unless` references
  rule genes.

### Changed

- Documented `exclude_genes_unless` and the *S. boydii* 9/15 lacY exemption in
  the marker rules / database docs (en + zh).

## [0.2.7] - 2026-12-28

### Added

- `gside db add -t <layer> -i <dir> -n <name> [--force] [-f json]`: validate
  a custom database directory with the shared layer validator and install it
  under `<database-root>/D<layer>/<name>/` (gtdbtk is symlinked).
- `gside db check -t <layer>` validates all five layer layouts; the default
  remains `marker`. `db setup -d marker:cpin` materializes the bundled marker
  siblings (default + cpin).

### Changed

- `pixi.toml` now installs `gseek` from bioconda (same `>=0.10.8`
  floor); `pyproject.toml` keeps the PyPI dependency so `pip install gside`
  still works outside pixi.
- Default database root follows gmlst/gspec XDG resolution:
  `GSIDE_DB_DIR` > `GSIDE_DATA_DIR/db` > `$XDG_DATA_HOME/gside/db` >
  `~/.local/share/gside/db`; source checkouts no longer shadow it. Marker
  seeding falls back to the repo `data/db` seed when package data is absent.
- Renamed `gside db validate` to `gside db check`.
- Error hints and docs prefer `db setup -d <layer>` over the removed legacy
  `-t/--tier` spelling. Removed the obsolete `mini` setup alias.
- Documented species-name normalization and per-tier provenance (expanded
  below with the built-in GTDB→NCBI crosswalk; GTDB-Tk majority-vote full
  lineage translation remains optional).
- Marker `default` species labels now use current NCBI taxon names:
  `Mycoplasma_pneumoniae` → `Mycoplasmoides_pneumoniae` (taxid 2104) and
  `Haemophilus_parainfluenzae` → `Parahaemophilus_parainfluenzae` (taxid 729).
  All 48 default rule labels were audited against NCBI Datasets taxonomy on
  2026-12-23; `cpin` intentionally keeps its identification-network/reporting
  labels (`Brucella`, `Rickettsiaceae`, `Aeromonas_*`, fungi, etc.).
- Confirmed source-naming provenance of the other layers: the bundled ANI
  panel's 78 canonical labels all match current NCBI scientific names; the
  RefSeq mash sketch is an NCBI/RefSeq snapshot (may retain historical IDs
  such as `Haemophilus_parainfluenzae_...`); sourmash and GTDB-Tk source data
  use GTDB species names (`species_raw`/`classification` retain the raw GTDB
  provenance).
- Unified all tiers on NCBI taxon naming: added
  `analysis/taxonomy_names.py` with bundled compact R226/R232 GTDB→NCBI
  species difference maps (official GTDB crosswalks) and current NCBI rename
  aliases. sourmash and gtdbtk now convert GTDB species to NCBI labels by
  default (`species_raw`/`classification` preserve raw GTDB provenance);
  mash legacy names are normalized; cpin `Borrelia_burgdorferi` updated to
  current NCBI `Borreliella_burgdorferi`.

### Removed

- Removed legacy CLI commands and aliases: hidden `gside species` (use
  `gside scan`), hidden `gside db status` (use `gside db list`), and `gside db
  setup -t/--tier` (use `-d/--db`).
- Removed legacy mode names and DB prefixes `panel` (use `ani`) and
  `mash_refseq` (use `mash`) from the CLI, Python ANI API, database setup, and
  layer resolution. Bacmap callers now use `gside scan`, `db setup -d`, and the
  canonical modes.

## [0.2.6] - 2026-12-06

### Removed

- **Legacy subprocess alignment backends and the `GSIDE_ENGINE` switch.** Marker BLAST, FASTQ screening, mash, sourmash, and skani now run exclusively through gseek (`engine/gseek_bridge.py`). `legacy`/`shadow` modes, `BlastBackend`/`SkaniBackend`/`MashBackend`/`SourmashBackend`, PAF/CSV parsing, the `markers_blastdb` build path, the bundled `markers_blastdb.*` artifacts, and the unused `MarkerDatabase.blast_db` field were deleted. `gtdbtk` and `validate` keep their CLI integration because gseek has no adapter for them.

### Fixed

- `gside validate` now works with CheckM2 1.1: it passes `--output-directory` (not the removed `--output` flag) and reads `quality_report.tsv`, and it writes the GTDB-Tk query as `query.fna` so GTDB-Tk 2.9's default extension finds it. A real CheckM2 1.1 + GTDB-Tk 2.9/R232 run now reports `status: ok` (99.99% completeness, 0.76% contamination, GTDB classification).
- GTDB-Tk `database.version` now falls back to the reference data's own `metadata/metadata.txt` (`VERSION_DATA=r232` → `R232`) when a D5 entry is a bare symlink without `metadata.yaml`; previously it reported `unknown`.
- GTDB-Tk `classify_wf` now selects the reference package through the `GTDBTK_DATA_PATH` environment variable instead of passing the unsupported `--database` flag; this fixes `scan -m gtdbtk` on GTDB-Tk 2.4–2.6.

### Changed

- **Marker BLAST and batch tuning.** Marker BLAST now uses `-word_size 20` (validated on 764 genomes with zero verdict/gene-set differences versus 11) and batch inputs auto-tune concurrency: 8 threads for one input, 2 threads plus CPU-derived jobs for multi-file marker/ani/mash runs (cap 8; gseek mash capped at 4 until its batch scaling is fixed). Explicit `-j`/`-t` values are honoured.

- **ANI panel rebuilt with skani 0.4.** `skani` is pinned to `0.4.*`, the
  pre-built panel is published as release `db-v0.2` (SHA256
  `fa6091bc…`, 292 genomes, `index.db2`/`sketches.db2` layout) and
  `db setup --tier ani` downloads it; the readiness probe accepts both the
  0.4 and the older sketch layouts. A local `db setup` build now runs
  `skani sketch` inside `genomes/` with bare filenames, so reference names
  in reports stay path-free and match the released asset. Results are
  unchanged: a 0.3.2 and a 0.4.0 build of the same genomes give identical
  hit sets and ANI/aligned-fraction values (checked on three queries, both
  engines). skani 0.3 cannot read a 0.4 database, so the pin moves with the
  asset.
### Added

- GTDB-Tk NCBI translation: `scan -m gtdbtk --gtdbtk-ncbi-metadata bac120_metadata.tsv.gz` runs the bundled `gtdb_to_ncbi_majority_vote` utility and adds `ncbi_classification` + canonical `ncbi_species` while keeping the GTDB `species`/`classification`. `ar53_*` is inferred from the filename; translation errors add `ncbi_error` without dropping the GTDB result. The Python API accepts `ncbi_metadata=`.
- GTDB-Tk batch defaults: `-t 4` is selected when threads are omitted, and multi-file jobs are memory-aware (Linux `MemAvailable`, ~20 GiB per concurrent `classify_wf`, max 4). Explicit `-j`/`-t` still win; a 64 GiB host normally selects `-j 2`.
- **Sourmash rocksdb indexes.** `db setup -d sourmash --index-format rocksdb` downloads the signature zip and builds a rocksdb index; `db index -d sourmash --index-format rocksdb [--force]` builds it from an existing zip. `scan -m sourmash` auto-prefers `gtdb-k31.rocksdb/` over `gtdb-reps-k31.zip` and never converts automatically. The build writes a `gtdb-k31.rocksdb.json` size/SHA256 sidecar so gseek skips the 12GB tree hash on every new CLI process.
- 读段模式可选比对器：`GSIDE_READ_ALIGNER=minimap2`（默认）| `bwa-mem2` | `bowtie2`，或按次传 `identify_multigene(..., aligner=...)`。`bwa-mem2`/`bowtie2` 是 gseek（≥0.10.6）的短读段后端：标记基因索引由 gseek 构建一次并从内容寻址缓存复用，仅统计 primary 比对；三个比对器都通过 gseek 运行，不再有 legacy 配方或引擎开关。三个比对器输出同一套逐基因聚合（广度、identity、深度、读段数），规则引擎与阈值不变。
- `gseek_bridge.aggregate_screen` 新增 `nm_identity` / `primary_only`（仅 SAM 后端启用）：SAM 记录没有 PAF 的 `nmatch`，改用 NM 推导的 identity（`(alen-NM)/alen`，与 `nmatch/alen` 同义）；SAM 的 QNAME 不带 `/1` `/2`，配对读段按 primary 记录数计 reads。minimap2 路径行为不变。
- 集成测试 `tests/integration/test_screen_aligners.py`：真实 bwa-mem2 / bowtie2 与 minimap2 在精确读段（单端、双端）上逐字段一致；缺工具或 gseek 时自动跳过。

### Changed

- gseek 下限提升到 `>=0.10.8`（原为 0.10.6；bwa-mem2 / bowtie2 后端仍由 gseek 提供）。

### Changed

- **Unified database vocabulary.** Every scan layer now uses the same name as
  its tier directory and its `db setup` target: `marker` (D1_marker), `ani`
  (D2_ani), `mash` (D3_mash), `sourmash` (D4_sourmash), `gtdbtk` (D5_gtdbtk).
  The old `mini` / `panel` / `mash_refseq` setup spellings remain accepted as
  compatibility inputs but are no longer advertised or accepted as CLI tier
  choices. `all` is documented as a convenience group (`ani` + `mash`), not a
  layer.
- **`db setup` result keys and `db status` rows use layer names** (`marker`,
  `ani`, `mash`, `sourmash`, `gtdbtk`) instead of component names such as
  `D2_ani`. Directory layout is unchanged.
- **ANI/mash/sourmash result provenance uses the database directory name**
  (`default` or the selected named database) instead of the tier name
  (`D2_ani` / `D3_mash`).
- CLI row output columns renamed from `panel_*` / `mash_refseq_*` to
  `ani_*` / `mash_*`.

### Added

- **D5_gtdbtk layer with named databases.** `gside db setup --tier gtdbtk`
  registers external GTDB-Tk data as `D5_gtdbtk/default` (a symlink; optional
  `--source`, otherwise `GTDBTK_DATA_PATH`). Named releases can coexist
  (`D5_gtdbtk/r232`, `D5_gtdbtk/r226`) and are selectable with
  `-d gtdbtk:NAME`. Multiple selected GTDB-Tk releases all run; the
  highest-confidence call wins and `databases` records every release.
- `gtdbtk_data_dir()` validates a D5 entry that is a symlink to GTDB-Tk data or
  a `metadata.yaml` pointer with `data_path`.

### Fixed

- `db setup marker` now seeds `D1_marker` into a fresh root even when the wheel
  bundle makes the layer look ready.

## [0.2.5] - 2026-11-26

### Added

- **Species-level *Aeromonas* panel (cpin)**: `gyrB`/`rpoB` barcodes for *A. hydrophila*, *A. caviae*, *A. veronii*, *A. dhakensis*, *A. jandaei*, *A. schubertii* and *A. salmonicida*, validated on 16–100 random genomes per species with no cross-species calls. The old `aera` marker was misassigned to *A. veronii* and `ahh1` is shared with *A. dhakensis*; *A. hydrophila* now requires its `gyrB` anchor.
- **Pathogenic *Leptospira* group**: `lipl32` now reports `Leptospira` (not `Leptospira_interrogans`), covering *L. interrogans* 100/100, *L. borgpetersenii* 41/41, *L. kirschneri* 37/37 and *L. noguchii* 32/32; saprophytic *L. biflexa* is negative. Species-level typing needs `secY`/`rpoB` MLST.
- **Genus/family barcodes**: 16S rRNA markers for Rickettsiaceae and Anaplasmataceae; benA/TEF1/mtLSU second markers for *Aspergillus*/*Fusarium*/*Pneumocystis*; *Citrobacter* `gyrB+leuS+cdsA` (100/100); MTBC `IS6110+IS1081` (99/100).
- **`default`/`cpin` split**: default carries common enteric/respiratory and natural-focus pathogens; cpin is the uncommon extension and extends default. *Citrobacter*, *M. tuberculosis* and *C. pneumoniae* moved to default; all *Aeromonas* moved to cpin.

### Changed

- `default` is now **48 rules / 188 markers**; `cpin` is **34 rules / 62 markers** (21 bacterial + 13 fungal) and still pools default automatically.
- Marker database docs regenerated (gene inventory, species coverage, control genes); en/zh coverage notes added for Cronobacter, Campylobacter, Aeromonas and Leptospira.

### Fixed

- Replaced corrupted marker sets (B. anthracis, Y. enterocolitica, S. pneumoniae, C. botulinum, B. pseudomallei) and added chromosomal species anchors so virulence/toxin genes only report pathogenicity.
- *B. pseudomallei* 100/100 with `glgb-bp`, `bima-bp`, `sctn-bp`; cpin BimA(Bm) threshold raised to 98% to stop 3/100 pseudomallei mislabels.
- *Nocardia* hsp65/gyrB threshold 91%, *Bartonella* 85%, *Rickettsiaceae*/*Anaplasmataceae* 16S rules; *Rhodococcus* documented as a negative control.

## [0.2.4] - 2026-11-10

### Added

- **CPIN marker database (`-d cpin`)** covering the `data/CPIN.txt` species list: 17 bacterial targets extracted from verified RefSeq reference genomes by locus_tag plus 13 fungal ITS barcodes (30 rules, 55 sequences). Every rule is validated end-to-end against its reference genome plus adversarial near-neighbours; 12 rpoB/gyrB depth controls gate FASTQ screening (rule 4: no control-less false positives).
- **`db setup -d [MODE:]default`** — install a mode's default database by mode vocabulary (`-t/--tier` remains the legacy spelling).

### Changed

- **Mode names mirror the tier directories**: `marker|ani|mash|sourmash|gtdbtk|all`; legacy `panel`/`mash_refseq` spellings normalize to `ani`/`mash` everywhere (`-m`, `-d`, JSON `methods.*` keys, `verdict.basis`).
- **Database directory layout**: one subdirectory per database inside each tier (`D1_marker/default`, `D1_marker/cpin`, …); `(mode, name)` uniqueness is structural.
- **Marker FASTA headers use the gspec-style pipe contract**: `>gside|db=<database>|gene=<gene>|acc=<accession>|func=<role>|note=<text>`; `marker_db.gene_from_seqid` is the single parser and legacy `~~~` headers keep working for user databases.
- **Salmonella reports at genus level** in every tier (CPIN): typhoidal and non-typhoidal Salmonella, including every serovar, report as `Salmonella`; subspecific detail lands in `strain`; serovar typing belongs to gspec.
- `db list`/`db status` render the mode→database view `-d` selects (`status` is now a hidden alias of `list`); JSON additionally carries installable `tiers`.
- CPIN build content: cpin database ships with rpoB/gyrB controls; metadata `control_genes` covers all 17 bacterial species.

### Fixed

- `gside db setup --tier panel` (prebuilt sketch) publishes the taxa map into `default/` — panel hits no longer resolve to `Unknown` after a fresh install (follow-up to 0.2.3's fix, adapted to the new layout).
- FASTQ marker screening runs minimap2 with `-c` (PAF columns 10/11 are approximate without base-level alignment).

## [0.2.3] - 2026-11-09

### Added

- **一个模式可对应多个数据库，鉴定时可自行选择**（`-d/--db [MODE:]NAME`，可重复）。

  - `marker` / `panel` / `mash_refseq` / `sourmash` 支持命名数据库，放在
    `data/db/<family>/<name>/`；取值可为家族命名库、已存在目录路径或保留名
    `default`；`--marker-db` 保留为 `-d marker:PATH` 兼容别名。
  - 多选语义：全部运行并合并仲裁 —— marker 为"规则并集 + 命中汇池"的合并库
    视图；panel/mash/sourmash 逐库检索后命中合并重排，判定由全局最优一次
    导出；taxa/对照基因按选择顺序 first-wins。
  - 溯源：`database` 报告合并名（如 `food+lab2026`），多库运行时方法载荷
    额外携带 `databases` 数组（name/version/path）；单选输出与单库形态完全
    一致。
  - `gside db list` 新增 named databases 小节（json 为 `custom_databases` 键）；
    `gtdbtk` 拒绝 `-d`。

### Removed

- **宏基因组（群落）分析整体迁移至 [gmeta](https://github.com/indexofire/gmeta)**。gside 回归单菌物种鉴定的定位。

  - 移除 `gside scan --meta`（kraken2/bracken 与 sylph 群落谱分析）、`--samples` 批量清单、`gside meta` 别名与 MCP `meta` 工具。
  - 移除 `analysis/kraken2_identifier.py`、`analysis/sylph_identifier.py` 及 `gside.api` 中的 `identify_by_kraken2` / `identify_by_sylph`。
  - 移除数据库层 `meta`（D5_kraken2，Kraken2 Standard-8）与 `meta_sylph`（D6_sylph）及其自动下载器；gseek 桥接的 sylph 后端一并移除。
  - pixi 依赖移除 kraken2/bracken/sylph。

  迁移对照：`gside scan --meta …` → `gmeta run -m kraken2|sylph …`（含 `--samples` 批量与 `-J/--jobs` 并行，均已在 gmeta 实现并扩展至 centrifuge/kaiju/metaphlan/kmcp）；`kreport`/bracken/sylph 结果导入 → `gmeta report` / `gmeta net build`（国家致病菌识别网上报格式）。

### Changed

- 覆盖率基线刷新：775 tests / 99.8%（配置 D2_ani+D3_mash 后），除 ani 97%
  外全部模块 100%。
