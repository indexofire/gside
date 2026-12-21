# gseek 比对

`gside` 的所有比对与距离计算都通过
[`gseek`](https://github.com/indexofire/gseek) 完成。gseek 负责解析并调用底层工具
（`blastn`、`minimap2`、`bwa-mem2`、`bowtie2`、`mash`、`sourmash`、`skani`），
gside 再把返回的 typed records 转换成自己的结果契约。

不再提供 `GSIDE_ENGINE` 开关、shadow 模式或子进程回退。旧的 `BlastBackend` /
`SkaniBackend` / `MashBackend` / `SourmashBackend` 已删除。没有 gseek 适配器的工具
（`GTDB-Tk`、CheckM2）保留原有的 CLI 集成。

## 依赖

- `gseek >= 0.10.8`（pip 安装从 PyPI 获取；pixi 环境使用 bioconda 包）；
- 所需模式对应的外部工具；
- 数据库（`gside db setup`）；reads 模式还需要 `minimap2`/`bwa-mem2`/`bowtie2`。

开发 gseek 本身时，可把 Python 指向 sibling checkout：

```bash
PYTHONPATH=../gseek/src pixi run -e dev pytest tests/integration/test_gseek_runtime.py -q
```

## 路径

| 路径 | gseek 调用 | 说明 |
| --- | --- | --- |
| Marker BLAST | `gseek.align(backend="blast", target=markers.fasta)` | `task="blastn"`、`word_size=20`、启用 dust；索引由 gseek 构建/复用 |
| FASTQ marker screening | `gseek.align(backend="minimap2"|"bwa-mem2"|"bowtie2")` | 每个样本一次调用（双端一起），再做逐基因聚合 |
| mash（组装/reads） | `gseek.distance(backend="mash", external_reference=True)` | 外部 `mash.msh`；reads 使用 gside 的 `-m 2 -r` sketch 参数 |
| sourmash gather | `gseek.distance(backend="sourmash", external_reference=True)` | 每个 query 文件一次；`threshold_bp=50000`；优先 rocksdb 索引，其次签名 zip |
| ani（skani） | `gseek.distance(backend="skani", external_reference=True)` | 外部预构建 sketch DB 目录 |

gside 保留原有的结果语义：

- coverage 仍为 `aligned_length / length`，不是 gseek 的 span coverage；
- screening identity 仍为 `nmatch / alen`（取 `record.matches`；SAM 后端使用
  gseek 的 NM 推导 identity，并且只统计 primary 记录）；
- marker BLAST 使用验证过的 `task="blastn"` / `word_size=20`（764 株基因组，
  与 `word_size=11` 相比 verdict 和 gene-set 均无差异）；
- skani 使用 gseek `query_fraction` 标签中的 query 侧 aligned fraction 和参考
  文件名；
- 工具发现顺序仍为 `GSIDE_PIXI_BIN` / pixi / `PATH`，通过共享且带缓存的
  `gseek.execution.ToolResolver` 完成。

桥接层位于 `src/gside/engine/gseek_bridge.py`；共享结果类型位于
`src/gside/engine/types.py`。

sourmash zip 每次 query 都要对 143k 个签名做 prefetch（参考 GTDB rs226 约
210s）。若 zip 旁存在 `gtdb-k31.rocksdb/`，gside 会自动优先使用，并把预计算的
`gtdb-k31.rocksdb.json`（目录大小 + SHA256）传给 gseek，使新的 CLI 进程跳过
12GB tree hash。索引必须显式构建：
`gside db index -d sourmash --index-format rocksdb`；`scan` 不会自动转换 zip。

## 自定义 marker 数据库

marker 路径直接对数据库的 `markers.fasta` 做比对，不再需要预构建的
`markers_blastdb`；适配器会忽略 `metadata.yaml: blast_db`。

## 不走 gseek 的部分

`gtdbtk` 与 `validate`（CheckM2 + GTDB-Tk）没有 gseek 适配器，保留原有 CLI 集成。
它们不是物种鉴定的比对模式。

## 验证

- `tests/unit/test_gseek_bridge_units.py`：用 fake gseek 验证 record 映射、聚合、
  参数接线、resolver 缓存与错误包装。
- `tests/integration/test_gseek_runtime.py`：真实 marker/panel/mash 数据库与
  二进制；缺库或缺工具时 skip。
- `tests/integration/test_screen_aligners.py`：在精确 reads 上对比 minimap2 与
  bwa-mem2/bowtie2。

常规门禁：`pixi run -e dev check`、`pixi run -e dev typecheck`、
`pixi run -e dev cov`、`mkdocs build --strict`。

## 历史基准（legacy 已移除）

移除 legacy 之前，全量数据（42 个 label、4,178 个基因组）用 8 个 worker 同时跑过
两套实现，marker、ANI、mash、sourmash 结果全部一致：

| 模式 | 运行数 | 完全一致 | 错误 | legacy 中位数 | gseek 中位数 | 中位数比值 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| marker | 4,178 | 4,178 | 0 | 0.4381s | 0.4480s | 0.978x |
| ani | 4,178 | 4,178 | 0 | 0.0660s | 0.0748s | 0.882x |
| mash | 4,178 | 4,178 | 0 | 0.5183s | 0.7013s | 0.739x |
| sourmash | 4,178 | 4,178 | 0 | 1.6415s | 1.6452s | 0.998x |

后续 50 个基因组（10 物种 ×5）的批量吞吐测试（`-j 8 -t 2`，genomes/s）：
marker gseek 7.02 vs legacy 7.14，ani 83.7 vs 100，mash 4.02 vs 11.95。marker 与
ANI 已接近；mash 仍较慢，因为 gseek 的批量路径存在串行化。gside 暂时把 mash 的
自动批量上限限制为 4 jobs，直到该扩展性问题修复。
