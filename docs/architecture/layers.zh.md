# 分层设计

## 架构定位

gside 是独立的物种鉴定引擎，直接调用底层生信工具：

```
底层生信工具   blastn · skani · mash · sourmash
                   ↑
gside            物种鉴定引擎：marker 组合规则 + ANI 多后端 + 层级仲裁
```

## 内部结构

```
gside/
├── src/gside/
│   ├── cli.py              命令行入口（scan / db / validate / mcp）
│   ├── config.py           运行时配置（数据目录/二进制发现）
│   ├── db.py               数据库管理（status/setup/list）
│   ├── db_registry.py      按层解析命名数据库（-d）
│   ├── engine/             分析层实际调用的比对后端
│   │   ├── _env.py         二进制发现 + 受检子进程执行
│   │   ├── hits.py         统一 Hit 数据类（BLAST tabular）
│   │   └── backends/
│   │       ├── blast.py    blastn（marker 层）
│   │       ├── skani.py    ANI 搜索（ani 层）
│   │       └── kmer.py     mash + sourmash 后端
│   └── analysis/
│       ├── multigene_identifier.py   L1 靶基因组合
│       ├── ani_identifier.py         L2 ANI（ani/mash）
│       ├── sourmash_identifier.py    L2 sourmash gather
│       ├── gtdbtk_identifier.py      L3 GTDB-Tk 定位
│       ├── taxonomic_validator.py    CheckM2 + GTDB-Tk 质控（`gside validate`）
│       ├── _envelope.py              共享结果字典外壳
│       └── _thresholds.py            共享 ANI 置信度阈值
├── data/
│   └── db/                 按层分目录（D1..D5）
│       ├── D1_marker/      标记规则 + fasta + BLAST 库（git 跟踪）
│       ├── D2_ani/         skani sketch + 基因组（gitignored）+ manifests/（跟踪的配方）
│       ├── D3_mash/        mash sketch（gitignored）
│       ├── D4_sourmash/    GTDB reps k=31 + lineages（db setup 安装）
│       └── D5_gtdbtk/      指向外部 GTDB-Tk 参考数据的指针
└── tests/
```

注：`taxonomic_validator.py` 由 `gside validate` 驱动，做 CheckM2 + GTDB-Tk
组装质控（需 `CHECKM2DB` 与 `GTDBTK_DATA_PATH` 环境）。`gside scan` 提供
marker / ani / mash / sourmash / gtdbtk / all 六种单菌株模式（宏基因组
群落分析已移至 gmeta 工具）。

## 请求流程

`gside scan files...`

1. 解析 `-m`（单模式、`a+b`、`all`），按扩展名推断每个输入的 FASTA/FASTQ
2. 校验模式/上下文/输入——不匹配时在**任何工具启动前**以退出码 2 结束
3. 分发：marker → blastn（FASTA）或 minimap2 读段筛查（FASTQ）；ani →
   skani；mash → mash；sourmash → gather；gtdbtk → GTDB-Tk classify_wf
   （使用 D5 数据库）
4. 汇总各方法结果；失败写入 `methods.<mode>.error`（含结构化缺库字段），
   不阻断其他方法
5. 按层仲裁（L3 > L2 > L1，再按 high > medium > low）
6. 渲染 JSON / TSV / CSV / MD 到 stdout 或 `-o`

`gside validate contigs.fna -o dir`

1. 解析 CheckM2（`CHECKM2DB`）与 GTDB-Tk（`GTDBTK_DATA_PATH`）数据库
2. 运行 CheckM2（完整度/污染度）与 GTDB-Tk（分类），逐工具记录状态而不崩溃
3. 写入 `dir/validation.json`（基因组、参数、软件版本、质量结论、分类、
   错误、UTC 时间戳）；仅当两工具都运行才退出 0

## 设计原则

| 原则 | 实现 |
|---|---|
| **规则即数据** | 48 条物种规则存 YAML，新增物种不改代码 |
| **后端按方法注入** | 分析层直接选用 blastn / skani / mash / sourmash |
| **JSON 契约** | 所有输出统一 JSON 格式，下游零解析成本 |
| **优雅降级** | 缺数据库/二进制时返回明确错误，不崩溃 |
| **独立运行** | 无平台依赖，可独立安装使用 |
