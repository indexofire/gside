# CLI 参考

## gside scan


### 用法

```bash
gside scan <files...> [选项]
```

### 模式与输入矩阵

| 模式 | 需要 GTDB-Tk | FASTA | FASTQ | 说明 |
|---|---|---|---|---|
| `marker` | 否 | ✅ | ✅ | FASTQ：gseek 读段筛查（默认 minimap2，也可用 `GSIDE_READ_ALIGNER` 选 `bwa-mem2`/`bowtie2`），基因 breadth 取所有读段比对区间的并集——约 1× 基因组覆盖即可 |
| `ani` | 否 | ✅ | ❌ | skani ANI |
| `mash` | 否 | ✅ | ✅ | 读段先 `mash sketch -m 2 -r`；≥10× 可做种级判定，菌株级不可靠 |
| `sourmash` | 否 | ✅ | ✅ | 对读段签名做 gather（1.6Mb 的 10× 数据约 4 分钟）；基于 containment ANI |
| `gtdbtk` | 是 | ✅ | ❌ | 系统发育 placement（D5 或 `GTDBTK_DATA_PATH`） |
| `all` | 否 | ✅ | ❌ | 全部单菌层 + 仲裁（ani/gtdbtk 仅接受组装） |

顺序保留。`all` 表示当前上下文的全部模式，不能与其他模式组合。

输入类型由扩展名推断（`.fna/.fa/.fasta` 与 `.fq/.fastq`，支持 `.gz`），并在
任何工具启动前校验；模式与输入不匹配时退出 2。宏基因组（群落）分析已移至
gmeta 工具（`gmeta run` / `gmeta net build`）。

**双端 FASTQ 算一个样本。** 位置参数中带配对标记的文件（`_R1`/`_R2`、
`_1`/`_2`、`.1`/`.2`、`-1`/`-2`，可带 `_001`，大小写不敏感，支持 `.gz`）会
自动合并：两条 mate 一起送入 `marker`（一次 gseek 比对）、`mash` 与
`sourmash`（各一次 sketch），输出中的 `contigs` 取第一条 mate。未配对的文件
各自成样本，因此 `gside scan A_R1.fq A_R2.fq B_R1.fq B_R2.fq -m marker`
视为一个样本；文件更多时同样按 mate 名分组。

### 解读 verdict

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

| 字段 | 含义 |
|---|---|
| `species` | 规范 `Genus_species`（机器契约） |
| `display_name` / `strain` | 可读名与胜出方法给出的菌株信息 |
| `confidence` | high / medium / low（按方法阈值） |
| `basis` | 产生判定的单个方法（仅胜出者） |
| `supporting` | 其他成功且与 `species` 一致的方法 |
| `agreement` | `一致数/成功数`——`2/3` 表示有一层不一致或失败 |
| `scope` | 证据粒度：`species` / `genus` / `complex` / `unknown` |
| `alternatives` | 近缘群内方法不一致时的竞争标签 |
| `ambiguity_reason` | complex 判定的稳定机器原因；方法一致时为 `null` |

`methods.<mode>.error` 说明失败的方法；没有任何判定时 `species` 为
`Unknown`。`Salmonella` 与 `Shigella` 是有意的属级判定（分型交给 gspec）；
近缘方法不一致时，仲裁胜者仍保留在 `species`，竞争标签写入
`alternatives`。逐字段说明见 [JSON 输出契约](../reference/json-contract.md)。

### 参数

| 参数 | 类型 | 默认 | 说明 |
|---|---|---|---|
| `-D`，`--db-dir` | 选项 | 自动 | 数据库根目录 |
| `-d`，`--db` | 选项 | — | 可重复的 `[LAYER:]NAME` 数据库选择：数据库根目录下 `D1_marker|D2_ani|D3_mash|D4_sourmash|D5_gtdbtk/` 中的命名库、目录路径或 `default`。选中的库全部运行并合并结果；见[自定义数据库](custom-databases.md) |
| `--marker-db` | 选项 | — | 自定义 marker 库目录（`markers.fasta` + `marker_rules.yaml`），即 `-d marker:PATH` 别名；见[自定义数据库](custom-databases.md) |
| `-f`，`--format` | 选项 | `json` | `json` / `tsv` / `md` / `csv` |
| `-o`，`--output PATH` | 选项 | stdout | 报告写入 PATH；所有格式（json/tsv/csv/md）均随样本完成流式写入 |
| `-j`，`--jobs N` | 选项 | `1` | 并发输入数；多文件 marker/ani/mash 按 CPU 自动设置（上限 8；gseek mash 上限 4）；gtdbtk 按内存自动限制（约 20GB/任务，上限 4） |
| `-t`，`--threads N` | 选项 | `4` | 每次工具调用的线程数；marker/ani/mash 单样本自动 8、批量自动 2；gtdbtk 自动 4 |
| `-n`，`--no-header` | 选项 | 关 | 隐藏表头行（tsv/csv/md） |
| `-a`，`--auto-setup` | 选项 | 关 | 自动安装缺失层并重试该方法一次 |
| `--gtdbtk-ncbi-metadata PATH` | 选项 | — | GTDB `bac120_metadata.tsv.gz`（或 `ar53_*`），供 GTDB-Tk 的 `gtdb_to_ncbi_majority_vote` 使用；在 gtdbtk 结果中增加 `ncbi_classification`/`ncbi_species` |

多样本且 stderr 为 TTY 时会显示进度条。流式输出行会交给进度条协调：每次写入前
暂停进度条、写完再恢复，因此 JSON/TSV/CSV/MD 结果会实时出现且不会被下一次刷新
覆盖。stdout 被管道或重定向时不显示进度条，stdout 只有数据。

### 示例

```bash
# 单基因组（isolate 或 MAG）
gside scan contigs.fna                      # marker
gside scan contigs.fna -m ani -f csv
gside scan contigs.fna -m marker+sourmash
gside scan *.fna -m marker -j 8 -o results.tsv

# GTDB-Tk + NCBI 翻译（需要 GTDB metadata 文件）
gside scan contigs.fna -m gtdbtk --gtdbtk-ncbi-metadata bac120_metadata.tsv.gz

# 长读长单菌株（marker 把读段当序列比对）
gside scan ont_reads.fastq -m marker
```

## gside db

数据库管理。`gside db` 不带子命令时显示本帮助（等价于 `gside db -h`）并以 0 退出。

| 子命令 | 用途 |
|---|---|
| `status` | `-d` 可选的每个数据库的就绪状态（按层） |
| `list` | 同一"层→数据库"视图；JSON 附可安装层元数据 |
| `setup` | 安装/更新单个层（默认数据库） |
| `add` | 校验并导入自定义数据库目录 |
| `check` | 检查数据库布局（默认 marker，`-t` 指定层） |
| `index` | 构建辅助索引（sourmash rocksdb） |

`status` 与 `list` 接受 `-f/--format table|tsv|csv|json`（默认 `table`）；
`setup`/`add` 接受 `-f/--format text|json`（默认 `text`）；`check` 接受
`-f/--format table|json`（默认 `table`）。人类可读输出使用带边框的
Rich 表格；脚本使用 `json`/`tsv`/`csv`。

### status

```bash
gside db status
# ┌──────────┬──────────┬──────────┬─────────────┬──────────────────────────┐
# │ MODE     │ DATABASE │ READY    │ INPUTS      │ PATH                     │
# ├──────────┼──────────┼──────────┼─────────────┼──────────────────────────┤
# │ marker   │ default  │ ready    │ FASTA/FASTQ │ …/gside/db/D1_marker/default│
# │ gtdbtk   │ default  │ missing  │ FASTA       │ …/gside/db/D5_gtdbtk/default│
# └──────────┴──────────┴──────────┴─────────────┴──────────────────────────┘

gside db status -f json    # {modes: {层: [{name, default, ready, path}]}}, layers: {...}
gside db status -f csv     # MODE,DATABASE,READY,INPUTS,PATH
```

### list

```bash
gside db list              # 带边框的“层→数据库”表（-d 视角）
gside db list -f tsv       # MODE	DATABASE	READY	INPUTS	PATH
```

### setup

| 选项 | 默认 | 说明 |
|---|---|---|
| `-t`，`--tier` | `ani` | `marker|ani|mash|sourmash|gtdbtk|all` |
| `-s`，`--source` | — | 从本地已有数据库目录复制（gtdbtk 注册软链接） |
| `-F`，`--index-format` | `zip` | sourmash 存储：`zip`（签名 zip）或 `rocksdb`（构建快速索引） |
| `-f`，`--format` | `text` | `text` / `json`（json 把进度写到 stderr） |

- `marker` 随包分发（通常已就绪）
- `all` = **ani + mash**；`sourmash` 与 `gtdbtk` 需单独安装
- `gtdbtk` 把 `D5_gtdbtk/default` 注册为外部 GTDB-Tk 数据的软链接
  （`GTDBTK_DATA_PATH` 或 `--source`），不会下载 98GB
- CheckM2 **不是**层；GTDB-Tk 既是扫描层（D5），也供 `validate` 使用。见
  [数据库](../installation/databases.md)

```bash
gside db setup -d ani
gside db setup -d all
gside db setup -d sourmash
gside db setup -d sourmash --index-format rocksdb   # 下载后构建快速索引
gside db setup -d gtdbtk --source /data/gtdbtk/release232
gside db setup -d ani --source /path/to/existing/data/db
```

### add

把自定义数据库目录导入到命名层槽位：

| 选项 | 默认 | 说明 |
|---|---|---|
| `-t`，`--type` | **必填** | `marker|ani|mash|sourmash|gtdbtk` |
| `-i`，`--input` | **必填** | 包含该层全部数据文件的目录 |
| `-n`，`--name` | **必填** | 之后用 `-d LAYER:NAME` 选择的名字 |
| `--force` | 关 | 覆盖同名已有数据库 |
| `-f`，`--format` | `text` | `text` / `json` |

输入使用与 `db check` 相同的规则校验；有错误会中止且不写入任何文件。
数据复制到 `<root>/D<layer>/<name>/`（gtdbtk 注册为软链接）。

```bash
gside db add -t marker -i ~/data/my-marker -n new
gside scan sample.fna -m marker -d marker:new
```

### check

| 选项 | 默认 | 说明 |
|---|---|---|
| `path` | — | 要校验的数据库目录 |
| `-t`，`--type` | `marker` | 层布局：`marker|ani|mash|sourmash|gtdbtk` |
| `-f`，`--format` | `table` | `table` / `json` |

数据库有效退出码 `0`，有校验错误退出 `1`。

```bash
gside db check ~/data/my-marker
gside db check -t mash ~/data/my-mash
```

### index

为已安装的数据库构建辅助索引。目前只支持 sourmash GTDB 签名。
`db setup -d sourmash --index-format rocksdb` 会先下载再构建；`db index`
直接使用已有的 `gtdb-reps-k31.zip`，不访问网络。

| 选项 | 默认 | 说明 |
|---|---|---|
| `-d`，`--db` | `sourmash` | 要建索引的库（目前仅 `sourmash`） |
| `-F`，`--index-format` | `rocksdb` | 要构建的索引格式 |
| `--force` | 关 | 重建已有索引 |
| `-f`，`--format` | `text` | `text` / `json` |

```bash
gside db index -d sourmash --index-format rocksdb
gside db index -d sourmash --index-format rocksdb --force
gside db index -d sourmash -f json
```

`-f/--format` 仍是输出格式；存储格式请用 `-F/--index-format`。
`scan -m sourmash` 会优先使用 `gtdb-k31.rocksdb/`，不存在时回退到
`gtdb-reps-k31.zip`；不会自动转换。rocksdb 构建同时写入 `<db>.json` sidecar
（目录大小 + SHA256），后续 scan 不再重新哈希 12GB。替换索引后请用
`--force` 重建 sidecar。

## gside validate

组装**质量评估**：CheckM2（完整度/污染度）+ GTDB-Tk 分类。不再运行 marker
规则——物种鉴定请用 `scan`。

### 用法

```bash
gside validate <contigs.fasta> -o <输出目录> [选项]
```

### 解读 verdict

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

| 字段 | 含义 |
|---|---|
| `species` | 规范 `Genus_species`（机器契约） |
| `display_name` / `strain` | 可读名与胜出方法给出的菌株信息 |
| `confidence` | high / medium / low（按方法阈值） |
| `basis` | 产生判定的单个方法（仅胜出者） |
| `supporting` | 其他成功且与 `species` 一致的方法 |
| `agreement` | `一致数/成功数`——`2/3` 表示有一层不一致或失败 |

`methods.<mode>.error` 说明失败的方法；没有任何判定时 `species` 为
`Unknown`。逐字段说明见 [JSON 输出契约](../reference/json-contract.md)。

### 参数

| 参数 | 类型 | 默认 | 说明 |
|---|---|---|---|
| `contigs` | 位置参数 | — | 组装 contigs FASTA（必须存在） |
| `-o`，`--output-dir` | 选项 | **必填** | `validation.json` 的输出目录（不存在会自动创建；是目录，不是文件） |
| `-t`，`--threads` | 选项 | `4` | 传给 CheckM2 `--threads` 与 GTDB-Tk `--cpus` 的线程数 |

两项工具都成功才算完整报告；缺失数据库/二进制会按工具记录，不会崩溃：

| `status` | 含义 | 退出码 |
|---|---|---|
| `ok` | CheckM2 与 GTDB-Tk 都成功 | 0 |
| `partial` | 只有一个成功 | 1 |
| `error` | 两个都未成功 | 1 |

低质量（如 `WARNING`）是**结果**而非命令失败：只要两工具跑通仍退出 0。
通过 `CHECKM2DB` 与 `GTDBTK_DATA_PATH`（或 `GTDBDB`）配置；安装命令见
[数据库](../installation/databases.md)。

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

### 示例

```bash
gside validate contigs.fna -o ./taxonomy
gside validate contigs.fna -o ./taxonomy -t 8
```

## gside mcp

MCP（Model Context Protocol）stdio 服务器：把 gside 作为工具提供给 agent。
stdin/stdout 上走 JSON-RPC 2.0；stdout 只输出协议帧（进度与提示走 stderr）。

```bash
gside mcp        # 或控制台脚本：gside-mcp
```

工具：`species`、`db_status`、`db_list`、`db_setup`。每个都镜像对应
CLI 命令并返回同样的 JSON 文本；失败返回 `isError` 包络，不会让服务器崩溃。

## gside species（兼容别名）

`gside species` 仍作为 `scan` 的隐藏兼容别名。新脚本请使用 `scan`。

## 环境变量

| 变量 | 使用者 | 含义 |
|---|---|---|
| `GSIDE_DATA_DIR` | 全部 | 数据目录覆盖；数据库根目录为 `<value>/db` |
| `GSIDE_MARKER_DB` | `scan -m marker` | 自定义 marker 数据库目录（同 `--marker-db`） |
| `XDG_DATA_HOME` | 全部 | XDG 基目录；为绝对路径时数据库根目录为 `$XDG_DATA_HOME/gside/db` |
| `GSIDE_DB_DIR` | 全部 | 数据库根目录覆盖（默认 `$XDG_DATA_HOME/gside/db`，否则 `~/.local/share/gside/db`） |
| `GSIDE_PIXI_BIN` | 全部 | 额外 `bin/`（`blastn`/`minimap2`/`skani`/`mash`…） |
| `GSIDE_READ_ALIGNER` | `scan`（reads 模式） | 标记基因筛选的读段比对器：`minimap2`（默认）、`bwa-mem2` 或 `bowtie2`；均通过 gseek 运行 |
| `GSIDE_SOURMASH_SIG_SHA256` | `db setup` | 覆盖 sourmash 签名摘要 |
| `CHECKM2DB` | `validate` | CheckM2 的 `uniref100.KO.1.dmnd` 路径 |
| `GTDBTK_DATA_PATH` / `GTDBDB` | `validate`、`scan -m gtdbtk` | GTDB-Tk 数据库目录 |

## 退出码

| 命令 | 退出码 | 含义 |
|---|---|---|
| `scan` | 0 | 始终为 0；单方法失败写入 `methods.<mode>.error` |
| `scan` | 2 | 用法错误（未知模式、输入不匹配、参数错误） |
| `validate` | 0 | CheckM2 与 GTDB-Tk 都运行（质量结论不影响退出码） |
| `validate` | 1 | `partial` 或 `error`（工具/数据库缺失） |
| `db setup` | 0 / 1 | 仅当结果消息以 `ERROR` 开头时为 1 |
| `db add` / `db check` | 0 / 1 | 校验或导入失败时为 1 |
| `db status` / `db list` / `--version` | 0 | 信息性输出 |

## 从 0.1.4 升级

- `gside species` 仍作为 `scan` 的隐藏别名可用。
- 物种标签改为规范 `Genus_species`（`verdict.species`、
  `methods.<mode>.species`）；展示名移到 `verdict.display_name`，菌株移到
  `verdict.strain`。verdict 新增 `supporting` 与 `agreement`。
- `validate` 不再有 `-m/--mode`；`-o/--output-dir` 为必填，`validation.json`
  新增 schema/genome/parameters/software/tools/status/errors/created_at。

## gside --version

没有单独的 `gside version` 子命令。使用根命令的 `-V/--version`；`-J` 输出
JSON。

```bash
gside -V
# gside, version 0.2.6

gside --version --json     # 或 -V -J
# {"tool": "gside", "version": "0.2.6"}
```
