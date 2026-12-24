# Python API

`gside.api` 是受支持的库入口。它按引擎提供独立鉴定函数，不包含 CLI 的数据库安装与分层仲裁。

```python
from gside.api import identify_multigene
```

API 处于 1.0 之前：可能新增可选参数，但现有位置参数与结果形状保持稳定。

## 依赖

每个函数需要与对应 CLI 模式相同的外部工具和参考数据：

| 函数 | 外部工具 | 数据 |
| --- | --- | --- |
| `identify_multigene` | `blastn`, `makeblastdb` | 随包 `D1_marker` / 自定义 marker DB |
| `identify_by_ani(mode="ani")` | `skani` | ani 层（`D2_ani/default` 或 `db_dir=`） |
| `identify_by_ani(mode="mash")` | `mash` | mash 层（`D3_mash/default`） |
| `identify_by_sourmash` | `sourmash` | sourmash 层（`D4_sourmash/default`） |
| `identify_by_gtdbtk` | `gtdbtk` | `D5_gtdbtk/default` 或 `GTDBTK_DATA_PATH` |
| `screen_reads` | `minimap2`（默认）、`bwa-mem2`、`bowtie2` | marker FASTA |
| `validate_genome` | `checkm2`, `gtdbtk` | `CHECKM2DB` + `GTDBTK_DATA_PATH` |

用 `GSIDE_DB_DIR` 或 `db_dir=` 指定非默认数据库根目录。工具从 `PATH` 和
`GSIDE_PIXI_BIN` 解析。

## Marker 基因

```python
from gside.api import identify_multigene

result = identify_multigene("contigs.fna", threads=4)
# 自定义 marker DB：
# result = identify_multigene("contigs.fna", marker_db="my-markers")

print(result.species)
print(result.confidence)          # high / medium / low
print(result.detected_markers)    # list[dict]
print(result.to_dict())           # 可直接 JSON 序列化
```

`identify_multigene` 接受单个路径或 contig 文件列表，应用随包 marker 组合规则，返回 `MultiGeneResult`。

## ANI：ani 面板与 RefSeq mash

```python
from gside.api import identify_by_ani

ani = identify_by_ani("contigs.fna", mode="ani", threads=8)
mash = identify_by_ani("contigs.fna", mode="mash", threads=8)

print(ani.to_dict()["result"]["species"])
print(ani.to_dict()["result"]["top_hits"][:3])
```

`mode` 必须是 `"ani"` 或 `"mash"`。返回 `AniIdResult`；`result` 含
`species`、`confidence` 与 `top_hits`（ANI/identity、aligned fraction）。

## Sourmash 与 GTDB-Tk

```python
from gside.api import identify_by_gtdbtk, identify_by_sourmash

sourmash = identify_by_sourmash("contigs.fna").to_dict()
gtdbtk = identify_by_gtdbtk("contigs.fna", threads=8).to_dict()

# 可选：NCBI 多数投票翻译
ncbi = identify_by_gtdbtk(
    "contigs.fna",
    ncbi_metadata="bac120_metadata.tsv.gz",
).to_dict()
```

`identify_by_sourmash` 执行 GTDB gather，返回 `SourmashIdResult`；GTDB 物种名
会转换为 NCBI 分类命名基准（原始 GTDB 记录保留在 `species_raw`）。
`identify_by_gtdbtk` 返回 `GtdbkResult`，优先使用已注册的 `D5_gtdbtk/default`，
否则回退 `GTDBTK_DATA_PATH`；物种结果同样转换为 NCBI 命名，`classification`
保留原始 GTDB 谱系。转换规则见[鉴定模式](modes.zh.md#name-normalization-and-ncbi-basis)。
传入 `ncbi_metadata=` 会调用随 GTDB-Tk 安装的 `gtdb_to_ncbi_majority_vote`，
增加完整 NCBI 谱系字段 `ncbi_classification` / `ncbi_species`。

## Reads（读段筛选）

### Marker screening

```python
from pathlib import Path

from gside.api import screen_reads
from gside.config import SPECIES_DB_DIR

markers = SPECIES_DB_DIR / "D1_marker" / "markers.fasta"
rows = screen_reads(("sample_R1.fq", "sample_R2.fq"), markers, threads=8)
```

Paired mates 在一次调用中映射。结果是按基因聚合的行列表，不是 `MethodEnvelope`。
读段的宏基因组谱分析在 [gmeta](https://github.com/indexofire/gmeta) 工具中。

## 组装质量

```python
from gside.api import validate_genome

result = validate_genome("contigs.fna", "qc/", threads=8)
print(result.status)
print(result.to_dict())
```

`validate_genome` 运行 CheckM2 与 GTDB-Tk，写 `qc/validation.json`，返回 `ValidateResult`。

## 结果形状

大多数引擎返回 `MethodEnvelope` 子类：

```python
{
    "analysis_type": "species_identification",
    "method": "ani",
    "database": {"name": "default", "version": "..."},
    "result": {...},
}
```

- `identify_multigene` 返回 `MultiGeneResult`，用 `.to_dict()`。
- `screen_reads` 返回 `list[dict]`。
- `validate_genome` 返回 `ValidateResult`，用 `.to_dict()`。

CLI 层字段与错误语义见 [JSON 输出契约](../reference/json-contract.zh.md)。

## 错误与退出行为

库函数抛出 Python 异常（参数错误为 `ValueError`，工具/数据库缺失为 `RuntimeError`）。CLI 会转成结构化 JSON 错误和退出码，不隐藏逐方法失败。

## 并发

每个函数处理一个样本。请在应用层按样本并行，并用 `threads=` 控制单工具线程数。不要在工作线程间共享可变结果对象。

## 比对引擎

所有比对与距离计算均通过 [gseek](../development/gseek-migration.zh.md) 执行；
没有引擎切换开关或子进程回退。

## 读段比对器

reads 模式（对 FASTQ 调用 `identify_multigene`）用一个比对器把读段比对到标记基因 FASTA：

```bash
GSIDE_READ_ALIGNER=minimap2   # 默认：-x sr / -x map-ont
GSIDE_READ_ALIGNER=bwa-mem2   # 短读段比对器
GSIDE_READ_ALIGNER=bowtie2    # 短读段比对器
```

`identify_multigene(..., aligner="bwa-mem2")` 可按次覆盖该变量。gseek 只构建一次
标记基因索引，并从内容寻址缓存（`GSEEK_CACHE_DIR`）复用。任何比对器都向规则引擎输出
同一套逐基因聚合（广度、identity、深度、读段数），因此无论选哪个，阈值的含义都相同。
