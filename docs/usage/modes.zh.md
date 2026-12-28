# 物种鉴定模式

## 分层架构

gside 的鉴定按证据强度分层，高层优先于低层（记录不致命）：

```
L3  gtdbtk（GTDB-Tk 系统发育 placement）      [layer=3]
L2  ani skani / mash / sourmash        [layer=2]
L1  marker 靶基因组合规则                    [layer=1]
```

## 模式组合

展开为全部单菌模式。宏基因组群落分析已移至 gmeta。

```bash
gside scan contigs.fna -m marker+sourmash     # 仅这两法并仲裁
gside scan contigs.fna -m all                 # 全部基因组层
```

| 模式 | FASTA | FASTQ | 数据库 |
|---|---|---|---|
| `marker` | ✅ | ✅ | marker（D1，随包） |
| `ani` | ✅ | ❌ | ani（D2，约 130MB sketch） |
| `mash` | ✅ | ✅ | mash（D3，约 179MB） |
| `sourmash` | ✅ | ✅ | sourmash（D4，约 3.9GB） |
| `gtdbtk` | ✅ | ❌ | gtdbtk（D5，外部 GTDB-Tk 库） |
| `all`（单菌株） | ✅ | ❌ | 全部单菌株层 |

`all` 含 `ani`/`gtdbtk`（仅组装），读段请显式组合（如

## L1: marker（靶基因组合）

### 原理

marker BLAST 使用 `-word_size 20`（已在 764 株基因组上验证，verdict/gene-set 无差异）；单样本自动 `-t 8`，多文件批量自动 `-t 2` 并启用 `-j` 并发。**FASTA**：对 contigs 执行一次 BLAST（vs markers 库，199 条序列）。
**FASTQ**：用 minimap2 比对读段（短读 `-x sr`，长读 `-x map-ont`），每个基因的
breadth = 所有 primary 比对的参考区间并集 / 基因长度（与 gspec reads 模式相同的
聚合算法）。随后把检出基因与 48 条组合规则匹配（数据驱动，`marker_rules.yaml`）。

双端 mate 会从文件名识别（`_R1`/`_R2`、`_1`/`_2`、`.1`/`.2`）并在
一次 minimap2 中一起比对，因此每基因 breadth 是两条 mate 的并集；它们算
**一个**样本。

读段只需约 1× 基因组覆盖：150bp 读段在 1× 时对 400–1000bp 标记基因即可达到
60–80% breadth（10× 约 99%）。不会先把读段组装成 contigs。

### 判定阈值

| 门槛 | 值 | 说明 |
|---|---|---|
| 全局最低一致性 | 85% | 低于此值的命中不计入 |
| 全局最低覆盖率 | 60% | 每基因 breadth（比对区间并集，读段/contigs 通用） |
| 高置信分界 | 平均一致性 90% | 命中基因平均一致性 ≥90% 时 confidence=high，低于则为 medium |

### 规则机制

```yaml
- species: Campylobacter_jejuni
  genes: [mapa, hipo, cadf]     # 候选标记
  min_hits: 2                     # 至少命中 2 个
  min_identity: 90                # 每个基因 ≥90% 一致性
  exclude_genes: [ceue]           # 排除守卫：ceuE 存在 → 倾向 C_coli
```

### 交叉反应防护

- **exclude_genes**：排除规则防止近缘种误判（如 C.jejuni vs C.coli）；
  `exclude_genes_unless` 列出可解除守卫的阳性标记（如鲍氏志贺菌 9/15 型天然
  lacY 阳性，仅 `sb9_wzx`/`sb15_wzx` 豁免该规则）
- **tlh 近缘守卫**：单基因 <90% 命中 → 判定抑制为 Unknown（V.alginolyticus 案例）
- **coverage 门槛**：全局 ≥60%（防短 HSP 高一致性误报）
- **跨物种共检出**：多个物种的标记同时命中时，引擎按顺序仲裁——
  命中门槛 → `min_hits`/`require` → `exclude_genes` → `priority_over` →
  命中基因数得分——`detected_markers` 始终保留所有显著基因。示例
  （芽孢杆菌、志贺菌、伯克霍尔德菌）见
  [标记规则：跨物种共检出与仲裁](../reference/marker-rules.zh.md#cross-species-arbitration)。

### 适用场景

- 快速初筛（分钟级）
- 无需大数据库（marker 层内置）
- 近缘种丰富的属（沙门菌/大肠/弯曲菌等）需配合 L2 确认（marker 已将沙门菌
  判到种级：`Salmonella_enterica` 与 `Salmonella_bongori`）

## L2: ani（ANI 精选面板）

### 原理

skani 对 contigs 与精选参考面板（292 基因组，30 启用物种）做全基因组 ANI 比对。

### 判定阈值

| ANI | aligned_fraction | 判定 |
|---|---|---|
| ≥95% | ≥0.65 | species=命中参考基因组的物种，confidence=high |
| 93~95% | ≥0.65 | confidence=medium（建议复核） |
| <93% | 无 | Unknown |

### 适用场景

- 精确物种确认（亚种级分辨率）
- 近缘种区分（marker 层无法判别时）
- 需 ani 层数据库（~130MB）

## L2: mash（MinHash 距离）

### 输入：读段或组装

组装直接比较。FASTQ 会先执行 `mash sketch -m 2 -r`（同一对的两条 mate 一起 sketch）（过滤单拷贝 k-mer，按 k-mer
含量估计基因组大小），再把读段 sketch 与参考 sketch 比较。Mash 论文报告：对
未组装读段（含高错误率 Nanopore）可正确判定**种**，但最佳**菌株**常出错；
官方文档建议 10×–100× 覆盖，且距离会随覆盖度/错误率升高（D ≈ 1 - ANI 是在
组装上标定的）。因此 reads 上的 `mash` 应视为种级筛查，而非组装级 ANI。
读段的 containment 筛查是另一个工具 `mash screen`。

### 原理

mash 对 contigs 与 RefSeq 全库 sketch（mash.msh，~179MB）做 MinHash 距离估算。

### 判定阈值

| mash 相似度（1 - 距离） | 判定 |
|---|---|
| ≥0.97 | 物种判定，confidence=high |
| 0.90~0.97 | confidence=medium（建议复核） |
| <0.90 | Unknown |

### 适用场景

- 广谱筛查（覆盖 RefSeq 全部原核生物）
- 快速（秒级）
- 精度低于 ani ANI（MinHash 是估算）

## L2: sourmash（GTDB gather）

### 输入：读段或组装

`sourmash sketch` 接受 FASTQ，`gather` 本身就是为宏基因组设计的——"组装与
未组装"读段都可用（sourmash 文档；Irber et al. 2022）。在读段上它是
**containment 谱**：最佳参考覆盖了多大比例的读段 k-mer，而不是组装对组装的
ANI。覆盖空缺与测序错误会降低灵敏度，短读段不会被逐条分类（推荐 gather 后
再回贴读段）。实测：1.65Mb 基因组的 10× 150bp 读段约需 **4 分钟**（组装约
40 秒），但给出的判定与 ANI 与组装一致（containment ANI 98.2%）。

### 原理

sourmash gather 对查询做最小集合覆盖（containment），基于 GTDB 分类框架。

### 判定阈值

置信度取自 gather 的 containment ANI（`average_containment_ani`），与 ani
层共用 95/93 分界：

| Containment ANI | 判定 |
|---|---|
| ≥95 | confidence=high（除非标记为混合） |
| 93~95 | confidence=medium |
| <93 | Unknown |

若 gather CSV 没有 ANI 列（旧版导出），回退到 `f_unique_weighted`：
≥0.90 → high，≥0.70 → medium。

当两个及以上**不同物种**各自 `f_unique_weighted` ≥ 0.10 且 ANI ≥ 93 时，
结果携带 `possible_mixture` 标记并降为 medium；同一物种的多个菌株不会触发。

结果同时给出 `ani` 以及逐匹配的 `gather_partition`
（`species`、`f_unique_weighted`、`ani`）。

### 批量性能

签名 zip 对每个 query 都要做一次全库 prefetch。建议一次性构建可选的
rocksdb 索引（`gside db index -d sourmash --index-format rocksdb`）；scan 会
自动识别 `gtdb-k31.rocksdb/`，并通过其 JSON sidecar 跳过 12GB tree hash。
zip 不会被修改或替换。

### 适用场景

- 需要与 GTDB 分类体系对齐时
- 混合样本（gather 可分解）
- 需下载 sourmash GTDB 库

## L3: gtdbtk（GTDB-Tk 系统发育 placement）

### 原理

GTDB-Tk 二进制与参考数据版本必须匹配：R226 对应 GTDB-Tk 2.4.1–2.6.1，2.7+ 需要 R232。GTDB-Tk `classify_wf` 将组装放入 GTDB 参考树
（`classify_wf --genome_dir ... --out_dir ...`，并将 `GTDBTK_DATA_PATH` 指向所选 D5 数据目录）。
分类串从 `gtdbtk.bac120.summary.tsv` 解析（回退 `gtdbtk.ar122.summary.tsv`），
物种名取最后一个 `s__` 位阶。

### 判定阈值

| 分类串 | 判定 |
|---|---|
| 含 `s__` 位阶 | 提取物种名，confidence=high（权威） |
| 无 `s__` 位阶 | Unknown，confidence=low |

GTDB-Tk 输出的是 **GTDB 标签**，可能和 NCBI 名称不同。gside 以 NCBI 分类
命名为统一基准，在返回结论前把 GTDB 物种名转换为 NCBI 名称。例如 GTDB R232
把 *Clostridium perfringens* 归为 `Sarcina perfringens`，内置 R226/R232
交叉表会转换为 `Clostridium_perfringens`，同时 `species_raw` 保留原始 GTDB
物种串（`Sarcina perfringens`），`result.classification` 保留完整 GTDB 谱系。
这是命名转换，不是鉴定成了另一种菌。`database.version` 优先读 D5 的
`metadata.yaml`，缺失时回退到参考数据自带的 `metadata/metadata.txt`
（`VERSION_DATA=r232` → `R232`）。

GTDB-Tk 视为最高权威层：`gtdbtk` 的判定优先于任何 L2 ANI/MinHash 判定，
与低层置信度无关。

### NCBI 谱系翻译

GTDB-Tk 自带独立工具 `gtdb_to_ncbi_majority_vote`（不在 `classify_wf` 默认流程中），
通过多数投票把 GTDB 分类翻译为完整 NCBI 谱系。物种名转换为 NCBI 命名已是
gside 默认行为；该可选工具用于补充完整 NCBI 谱系。它需要 GTDB metadata 表
（从 <https://data.ace.uq.edu.au/public/gtdb/data/releases/latest/> 下载
`bac120_metadata.tsv.gz`）：

```bash
gside scan contigs.fna -m gtdbtk \
  --gtdbtk-ncbi-metadata bac120_metadata.tsv.gz
```

结果中 `classification` 保留原始 GTDB 谱系，额外增加
`ncbi_classification`（完整 NCBI 谱系）和 `ncbi_species`（规范 `Genus_species`，
与已转换的 `species` 一致）。古菌使用 `ar53_metadata.tsv.gz`；程序按文件名自动
选择参数。翻译失败会增加 `ncbi_error`，但不会丢弃 GTDB 结果。

### 名称规范化与 NCBI 基准 {: #name-normalization-and-ncbi-basis }

所有层都通过 `analysis/species_name.py` 规范化物种字符串：从谱系中取最后一个
`s__` 位阶，去掉位阶前缀、登录号（`GCF_...`）和 GTDB 消歧后缀
（`Campylobacter_D jejuni` → `Campylobacter_jejuni`），把 `sp.`/`spp.`/占位符
转为 `Unknown`，输出 `Genus_species`，并把末尾的菌株/亚种信息保留在 `strain`
（`species_raw` 保留工具原始字符串）。

gside 以 **NCBI 分类命名作为所有层的统一基准**：

- marker：`marker_rules.yaml` 中的 species 键；随包 `default` 数据库采用当前
  NCBI 分类名（包括有意保留的 `Shigella`、`Salmonella` 属级标签和 NCBI 的
  种组 `Bacillus_cereus_group`）。随包 `cpin` 扩展保留 CPIN 识别网/上报标签，
  其中物种名采用当前 NCBI 名（例如用 `Borreliella_burgdorferi` 取代旧的
  `Borrelia_burgdorferi`；属、科与 `Aeromonas_*` 目标标签保留）；
- ani：`<db>/metadata.tsv`（或 `taxa_map.tsv`）的 reference→species 列
  （随包面板使用 NCBI 组装记录的 organism 名称；截至 2026-12-23，全部 78 个
  规范标签均与当前 NCBI 科学名一致）；
- mash：RefSeq sketch 的参考 ID（`Genus_species_GCF_...`，源自 NCBI/RefSeq 的
  快照），若提供 `metadata.tsv`/`taxa_map.tsv` 则优先查表。旧的 sketch ID 会
  应用当前 NCBI 重命名（例如 `Haemophilus_parainfluenzae_...` →
  `Parahaemophilus_parainfluenzae`）；
- sourmash：`<db>/lineages.csv` 中按 `;` 分隔的最后一段（GTDB rs226）；在规范
  化前使用内置 R226 交叉表把 GTDB 物种差异转换为 NCBI 名称；
  `gather_partition[].species` 与 `species` 均为 NCBI 标签，`species_raw`
  保留原始 GTDB 串；
- gtdbtk：GTDB 谱系的最后一个 `s__` 位阶；使用内置 R232 交叉表转换为 NCBI
  名称（按 `database.version` 选择发布版本）；`species` 为 NCBI 名，
  `species_raw` 保留原始 GTDB 物种串，`classification` 保留完整原始 GTDB
  谱系。

内置转换表是基于官方 GTDB R226/R232 `gtdb_to_ncbi`/`gtdb_vs_ncbi` NCBI 多数
结果生成的紧凑差异表，并叠加当前 NCBI 重命名（`Mycoplasmoides_pneumoniae`、
`Parahaemophilus_parainfluenzae`、`Borreliella_burgdorferi`）。因此 sourmash
与 GTDB-Tk 不会再和 marker/ANI 在 GTDB/NCBI 同物异名上打架：
GTDB `Sarcina perfringens` → `Clostridium_perfringens`、GTDB
`Burkholderia mallei` → `Burkholderia_pseudomallei`，
`verdict.supporting`/`verdict.agreement` 在统一 NCBI 标签上比较。没有 NCBI
多数对应的类群回退到普通规范化 GTDB 标签（占位符仍为 `Unknown`）。

有一类生物学差异无法仅靠名称转换消除：GTDB 将志贺菌（*Shigella*）并入大肠
埃希菌（*Escherichia coli*；R226/R232 物种树中没有 `Shigella` 物种），因此
sourmash 或 GTDB-Tk 鉴定志贺菌基因组时会报告 `Escherichia_coli`；marker 规则
与 RefSeq ANI/mash 参考仍保留 NCBI 的 `Shigella`/`Shigella_*` 标签。gside
不会仅凭 marker 证据改写 GTDB 判定；各方法在该类群间不一致时，仲裁将 `scope`
记为 `complex`、`ambiguity_reason` 为 `same_genomic_species_complex`，原始
GTDB 溯源仍保留在 `species_raw`/`classification`。

### 性能默认值

未显式指定线程时，gside 对 gtdbtk 自动使用 `-t 4`。批量任务按内存自适应：
读取 Linux `MemAvailable`，每个并发 `classify_wf` 预留约 20 GiB，最多 4 个
任务。显式 `-j`/`-t` 永远优先。64 GiB 机器通常选择 `-j 2`；如果还有其他
重负载任务，建议 `-j 1`。

### 依赖

- 外部安装的 GTDB-Tk：PATH 中的 `gtdbtk` 二进制 + 参考数据。可把一个或多个
  版本注册到 `D5_gtdbtk`（`gside db setup -d gtdbtk --source <data-dir>`）；
  没有 D5 条目时直接使用 `GTDBTK_DATA_PATH`（或 `GTDBDB`）——见
  https://ecogenomics.github.io/GTDBTk/
- 较慢：每基因组分钟级（MAFFT + pplacer）；可用 `-t/--threads` 提线程

### 适用场景

- 需要 GTDB 树上的权威物种判定
- 裁决 L1/L2 方法之间的分歧
- 论文级分类学指定

## all 模式（多法仲裁）

运行全部 5 种方法（marker + ani + mash + sourmash + gtdbtk），
按层级仲裁取最优：

```
L3（gtdbtk）优先于 L2（ani/mash/sourmash）优先于 L1（marker）：
先比较层级，再比较置信度。
```

单个方法失败不会终止整体流程，错误信息写入该方法结果
（`methods.<mode>.error`）。缺库错误额外携带结构化字段
（`missing_tier`、`suggested_command`、`estimated_size`）；加上
`--auto-setup` 后 gside 会自行安装该层并对该方法重试一次。

`gtdbtk` 包含在 `all` 内但较慢（每基因组分钟级）——追求速度时请显式
指定 `-m` 跳过。

```bash
gside scan contigs.fna -m all
```

输出包含所有方法结果 + 最终 verdict：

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
    "marker": { "species": "Campylobacter_jejuni", ... },
    "ani": { "result": { "species": "Campylobacter_jejuni", "species_raw":
      "Campylobacter jejuni subsp. jejuni NCTC 11168", "ani": 100.0, ... } },
    "mash": { "result": { "species": "...", ... } },
    "sourmash": { "result": { "species": "...", ... } },
    "gtdbtk": { "result": { "species": "...", "classification": "...", ... } }
  }
}
```

`verdict.species` 一律为规范 `Genus_species` 标签（`verdict.display_name`
为空格可读形式，`verdict.strain` 为菌株）；`supporting` 列出其他一致的方法，
`agreement` 为 `一致数/成功数`，`basis` 仍是单个胜出方法。

## 方法选择建议

| 场景 | 推荐 mode | 理由 |
|---|---|---|
| 快速初筛 | `marker` | 最快，零外部依赖 |
| 精确鉴定 | `ani` | ANI 金标准 |
| 广谱筛查 | `mash` | 覆盖全 RefSeq |
| GTDB 体系对齐 | `sourmash` | gather/containment，可提示混合样本 |
| 权威 placement | `gtdbtk` | GTDB 树系统发育 placement（慢） |
| 综合判定 | `all` | 多法互补 + 仲裁 |
| 近缘种区分 | `ani` 或 `all` | marker 可能交叉反应 |

