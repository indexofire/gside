# 数据库管理

gside 的参考数据库按五个**层**（D1–D5）组织。层名、扫描模式名和
`db setup` 目标名使用同一套词汇：`marker`、`ani`、`mash`、`sourmash`、
`gtdbtk`。

每个层在数据库根目录下占一个目录，数据库则是该层目录的子目录。每个层都有
`default` 数据库，也可以有任意多个命名数据库（例如 `cpin`、`food`、`r232`）。

## 层与目录

| 层 | 目录 | 内容 | 大小 | 用途 |
|----|------|------|------|------|
| **marker** | `D1_marker` | `markers.fasta` + `marker_rules.yaml` | ~1MB | 靶基因鉴定（L1） |
| **ani** | `D2_ani` | 参考面板 + skani sketch | ~130MB sketch / ~1GB 基因组 | 组装 ANI（L2） |
| **mash** | `D3_mash` | RefSeq MinHash sketch | ~179MB | MinHash 距离（L2） |
| **sourmash** | `D4_sourmash` | GTDB reps k=31 + lineages；可选 rocksdb 索引 | ~3.9GB zip / ~12GB rocksdb | gather 分类（L2） |
| **gtdbtk** | `D5_gtdbtk` | 指向外部 GTDB-Tk 数据的指针 | ~98GB（外部） | 系统发育 placement（L3） |
| **all** | — | 便捷组：`ani` + `mash` | ~310MB | 仅 sketch 下载；不含 `sourmash` 和 `gtdbtk` |

`all` 不是层，只是 `gside db setup` 接受的两个 sketch 下载快捷方式。

### 每层多个数据库

```text
~/.local/share/gside/db/
├── D1_marker/
│   ├── default/             # 随包 marker 数据库
│   └── cpin/                # 随包 CPIN 扩展（extends: default）
├── D2_ani/
│   └── default/             # panel.sketch、metadata.tsv
├── D3_mash/
│   └── default/             # mash.msh（或 payload.bin）
├── D4_sourmash/
│   └── default/             # gtdb-reps-k31.zip + lineages.csv
│                             # （可选 gtdb-k31.rocksdb/ + .json sidecar）
└── D5_gtdbtk/
    └── default -> /data/gtdbtk/release232   # 指向外部数据的软链接
```

用 `-d [LAYER:]NAME` 选择数据库；重复该参数可在一次扫描中运行多个数据库，
也可以直接传已有目录路径。详见[自定义数据库](../usage/custom-databases.md)。

预构建的 GitHub Release 压缩包内仍保留 `panel.sketch/` 目录，下载解压流程
不变。

## 命令

### 查看状态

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

`db status` 会先输出实际数据库根目录及其来源（`env`/`xdg`/`custom`）；
`gside db list` 输出同样的表但不带根目录行。`--format json` 在载荷中增加
`root`/`root_source` 键。

### 安装 / 更新

```bash
gside db setup -d ani            # ANI 面板（默认目标）
gside db setup -d marker         # marker 种子（随包：default + cpin）
gside db setup -d marker:cpin        # 同上，按名称选择 cpin
gside db setup -d mash           # RefSeq MinHash sketch
gside db setup -d sourmash       # GTDB gather 数据库（约 3.9GB）
gside db setup -d sourmash --index-format rocksdb  # 额外构建快速索引（约 12GB）
gside db index -d sourmash --index-format rocksdb      # 从已有 zip 构建
gside db setup -d gtdbtk         # 注册 D5_gtdbtk/default（外部数据）
gside db setup -d all            # ani + mash（不含 sourmash / gtdbtk）
```

不带 `-d`/`--tier` 时默认安装 `ani`。ANI 会先尝试从 GitHub Release 下载预构建
sketch，失败后按随包 manifest 从 NCBI 下载基因组并构建。Mash sketch 从
Zenodo 下载并校验 MD5。任一步骤报错时 setup 返回非零退出码。

`-d marker` 与 `-d marker:cpin` 都会把随包的 marker 数据库（`default` +
`cpin`）从 wheel 或源码仓库的 `data/db` 物化到数据库根目录；缺少任一 bundled
成员时会补齐。`-d all` 只安装 `ani` + `mash`。sourmash GTDB 库（约 3.9GB）从不包含在
`all` 中，需要单独执行 `gside db setup -d sourmash`。

`scan -m sourmash` 优先使用 `default/gtdb-k31.rocksdb/`，不存在时回退到
`default/gtdb-reps-k31.zip`；不会自动转换。rocksdb 是可选派生索引：zip 与
`lineages.csv` 仍是必需项；构建会写入 `gtdb-k31.rocksdb.json`
（目录大小 + SHA256），后续 scan 不再重新哈希 12GB。

`-t/--tier` 是旧写法；推荐使用 `-d/--db [LAYER:]default`。两者使用同一套层
词汇。

自定义数据库（marker FASTA + 规则、panel sketch、mash sketch、sourmash
zip/lineages 或 GTDB-Tk 数据目录）可先准备目录，再用
`gside db add -t <层> -i <目录> -n <名字>` 导入；导入前校验，成功后可用
`-d <层>:<名字>` 选择。见[自定义数据库](../usage/custom-databases.zh.md)。

### GTDB-Tk（D5）

GTDB-Tk 参考数据约 98GB，由官方 GTDB-Tk 工具安装，gside 不负责下载。
安装好后注册为 D5 的 `default` 数据库（只创建软链接，不复制数据）：

```bash
# 安装/下载 GTDB-Tk 数据后
export GTDBTK_DATA_PATH=/data/gtdbtk/release232
gside db setup -d gtdbtk
# 或忽略环境变量，注册指定目录
gside db setup -d gtdbtk --source /data/gtdbtk/release232
```

这会创建 `D5_gtdbtk/default -> /data/gtdbtk/release232`。就绪判定要求存在
GTDB-Tk 标志目录：`taxonomy/`，以及 `markers/` 或 `pplacer/`。

没有 D5 条目时，扫描仍会回退到 `GTDBTK_DATA_PATH` / `GTDBDB` 以兼容旧用法，
但 `gside db status` 会把 D5 显示为 missing。

命名 GTDB-Tk 数据库可让多个版本共存：

```bash
ln -s /data/gtdbtk/release232 ~/.local/share/gside/db/D5_gtdbtk/r232
ln -s /data/gtdbtk/release226 ~/.local/share/gside/db/D5_gtdbtk/r226
gside scan contigs.fna -m gtdbtk -d gtdbtk:r232 -d gtdbtk:r226
```

D5 条目也可以是包含 `metadata.yaml` 的目录，并在其中用 `data_path` 指向实际
数据（绝对路径或相对条目的路径）。多个 GTDB-Tk 数据库会全部运行，置信度最高
的判定胜出，`databases` 数组记录每个参与的版本。

### 完整性校验

`gside db setup` 会校验所有可固定的摘要：

| 层 | 摘要 | 说明 |
|---|---|---|
| ani | SHA256（`PANEL_SHA256`） | GitHub release 资产 |
| mash | MD5（`MASH_MD5`） | Zenodo 仅发布 MD5 |
| sourmash | lineages + signature 的 SHA256（`SOURMASH_SIG_SHA256`） | signature 摘要来自本地验证过的下载 |

sourmash signature zip（约 3.9GB）上游没有摘要。gside 固定了一个在本地验证
下载后记录的摘要（完整大小、zip 完整、143,385 个 k=31 DNA 签名、CC0）：

```
SOURMASH_SIG_SHA256 = 6f3cc74f0bdcf6f84466ba91f87d6f2bf30081d5814bdf006cafd1e9cbbeada9
```

如果镜像了不同构建，可在安装时覆盖：

```bash
export GSIDE_SOURMASH_SIG_SHA256=<sha256-of-your-zip>
gside db setup -d sourmash
```

### 从本地数据库目录复制

如果已有数据库（例如来自另一台机器或旧 checkout），可跳过下载直接复制：

```bash
gside db setup -d all --source /path/to/existing/data/db
```

`--source` 对 `marker`/`ani`/`mash`/`sourmash` 复制本地层数据；对 `gtdbtk`
则注册软链接，因为 GTDB-Tk 数据太大，不适合复制。

### 列出数据库

```bash
gside db list
```

宏基因组数据库不再是 gside 的层——群落谱分析已移至
[gmeta](https://github.com/indexofire/gmeta)。

## 基因组质量数据库

`gside validate` 使用 CheckM2（完整度/污染度）和 GTDB-Tk（分类）。两者都需
外部安装，并通过环境变量配置：

| 数据库 | 下载 | 磁盘 | 运行内存 | 环境变量 |
|---|---|---|---|---|
| CheckM2（v1.1.0） | ~1.7GB | ~3GB | 中等（DIAMOND） | `CHECKM2DB` → `.../uniref100.KO.1.dmnd` |
| GTDB-Tk R232 | ~57GB | ~98GB | 每个 `classify_wf` 进程约 15GB（实测 gplace 峰值；140GB 是保守的全树建议值） | `GTDBTK_DATA_PATH` → 数据库目录 |

`gside validate` 直接读取 `GTDBTK_DATA_PATH`。注册 D5 数据库是给
`gside scan -m gtdbtk` 用的，不会改变 `validate` 的数据库选择。

### 程序：pixi 环境或已有 conda 环境

`gside validate` 通过子进程调用 `checkm2` 和 `gtdbtk`，两者都不在 gside
默认 pixi manifest 中。两种可用方式：

1. 加进 pixi 环境（建议独立 feature，因为两者依赖树都很大）：
   ```bash
   pixi add checkm2
   pixi add gtdbtk
   ```
2. 复用已有的 conda/mamba 环境，通过 gside 的二进制发现路径：
   ```bash
   export GSIDE_PIXI_BIN=/path/to/gtdbtk/bin:/path/to/checkm2/bin
   export PATH=/path/to/gtdbtk/bin:/path/to/checkm2/bin:$PATH
   ```
   `GSIDE_PIXI_BIN` 是冒号分隔的前缀列表；`PATH` 让 GTDB-Tk/CheckM2 找到
   自己的辅助程序（pplacer/gplace、diamond、prodigal 等）。

`validate` 只通过 `CHECKM2DB` 和 `GTDBTK_DATA_PATH`/`GTDBDB` 选择数据库；
D5_gtdbtk 注册只用于 `scan -m gtdbtk`，这里不会读取。

### CheckM2

```bash
pixi add checkm2          # 或：conda install -c bioconda checkm2
checkm2 database --download --path /path/to/D7_checkm2
export CHECKM2DB=$(find /path/to/D7_checkm2 -name uniref100.KO.1.dmnd | head -1)
```

手动方式（无需 CheckM2 二进制）：

```bash
mkdir -p /path/to/D7_checkm2
wget -c https://zenodo.org/records/14897628/files/checkm2_database.tar.gz
md5sum checkm2_database.tar.gz    # 07c10655620843b517d0df0c160d911f
tar xzf checkm2_database.tar.gz -C /path/to/D7_checkm2
export CHECKM2DB=$(find /path/to/D7_checkm2 -name uniref100.KO.1.dmnd | head -1)
```

数据库必须与已安装的 CheckM2 版本兼容；优先使用
`checkm2 database --download`，它会选择匹配的版本。

### GTDB-Tk

```bash
pixi add gtdbtk
download-db.sh /path/to/D8_gtdbtk    # 官方脚本；目标目录必须为空
export GTDBTK_DATA_PATH=/path/to/D8_gtdbtk
```

手动方式：

```bash
mkdir -p /path/to/D8_gtdbtk
wget -c https://data.gtdb.ecogenomic.org/releases/latest/auxillary_files/gtdbtk_package/full_package/gtdbtk_data.tar.gz
md5sum gtdbtk_data.tar.gz            # R232: 25a59e0352b1fd150c589f56559767d4
tar xvzf gtdbtk_data.tar.gz -C /path/to/D8_gtdbtk --strip 1
export GTDBTK_DATA_PATH=/path/to/D8_gtdbtk
```

| 版本 | GTDB-Tk 版本 | MD5 |
|---|---|---|
| R232 | ≥ 2.7.0 | `25a59e0352b1fd150c589f56559767d4` |
| R226 | 2.4.1 – 2.6.1 | `24b476ea5a4ef30519d461e56cc4a27f` |

硬件：细菌约需 140GB RAM（古菌约 100GB），R232 磁盘约 98GB。内存不足时
`validate` 会把 GTDB-Tk 记为 `missing`，仍写出 CheckM2 结果并报告
`status: partial`（退出码 1）。

### gside 报告什么

`gside db status` 覆盖五个扫描层，包括 D5 GTDB-Tk 指针。`gside validate`
在 `validation.json` 中记录每个工具的状态（`tools.checkm2`、
`tools.gtdbtk`、`errors`）。只有两个工具都运行成功时退出码才为 0。

## 数据库路径

数据库根目录按以下顺序解析（先命中者优先）：

| 优先级 | 来源 | 路径 |
|---|---|---|
| 1 | `GSIDE_DB_DIR` | 变量值本身 |
| 2 | `GSIDE_DATA_DIR` | `$GSIDE_DATA_DIR/db` |
| 3 | XDG 数据目录 | `$XDG_DATA_HOME/gside/db`，否则 `~/.local/share/gside/db` |

这遵循 gmlst/gspec 的 datadir 约定：无论源码 checkout 还是安装包，默认都使用
共享的 XDG 数据目录（`~/.local/share/gside/db`，由 `gside db setup` 自动创建，
权限 0o700）；设置了绝对路径的 `$XDG_DATA_HOME` 时优先使用
`$XDG_DATA_HOME/gside/db`。相对路径或空的 `$XDG_DATA_HOME` 按 XDG Base
Directory 规范忽略。需要复用仓库内已有数据库根目录时，设置 `GSIDE_DB_DIR`。

wheel 内置 marker 层（`D1_marker/default` + `D1_marker/cpin`）作为种子：首次
使用时复制到数据库根目录，因此任何 `gside db setup` 之前
`gside scan -m marker` 就能工作。

`gside db status` 报告实际根目录及其来源（`env`/`xdg`/`custom`）——
JSON 为 `root`/`root_source`，表格为 `Database root:` 行；`gside db list`
保持纯数据库视图。

| 变量 | 默认 | 说明 |
|------|------|------|
| `GSIDE_DB_DIR` | （见上） | 数据库根目录覆盖（优先级最高） |
| `GSIDE_DATA_DIR` | （见上） | 数据目录覆盖；根目录为 `<value>/db` |
| `XDG_DATA_HOME` | `~/.local/share` | 安装包数据库的 XDG 根目录 |
| `GSIDE_PIXI_BIN` | 自动检测 | 生物信息工具目录 |

## 自定义 marker 规则

编辑运行时副本 `~/.local/share/gside/db/D1_marker/default/marker_rules.yaml`
（源码仓库中跟踪的源文件是 `data/db/D1_marker/default/marker_rules.yaml`）：

```yaml
- species: Mycobacterium_tuberculosis
  genes:
  - mpb64
  - is6110
  min_hits: 2
  min_identity: 90
  exclude_genes: [some_cross_reactive_gene]
```

无需手动重建索引：gseek 会对 `markers.fasta` 做指纹，并自动刷新缓存的
BLAST 索引。无需改代码——规则就是数据。
