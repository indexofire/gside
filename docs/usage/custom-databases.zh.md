# 自定义数据库

[English](https://indexofire.github.io/gside/usage/custom-databases/) | **简体中文**

`gside` 的各层依赖数据库。除内置/安装的层（`D1_marker`、`D2_ani`、
`D3_mash`、`D4_sourmash`、`D5_gtdbtk`）外，所有层 —— `marker`、
`ani`、`mash`、`sourmash`、`gtdbtk` —— 都可以添加命名数据库，并且一次鉴定
可以选择其中的多个。

## 选择数据库

`scan` 接受可重复的 `-d/--db [LAYER:]NAME` 参数，取值按以下顺序解析：

1. 已存在的目录路径 → 直接使用；
2. `<数据库根目录>/D<layer>/<name>/` 下的命名库（见下）；
3. 保留名 `default` → 该层的默认数据库。

```bash
# 单层时 LAYER: 前缀可省略
gside scan sample.fna -m marker -d food

# 一次跑两个 marker 库：规则与命中合并后统一仲裁
gside scan sample.fna -m marker -d food -d lab2026

# 组合层必须带前缀
gside scan sample.fna -m marker+ani -d marker:food -d ani:lab2026

# 目录路径也可以（按层布局校验）
gside scan sample.fna -m ani -d /opt/dbs/my-panel

# GTDB-Tk 版本同样从 D5 选择
gside scan sample.fna -m gtdbtk -d gtdbtk:r232
```

`--marker-db PATH` 保留为 `-d marker:PATH` 的兼容别名。

### 层目录

命名数据库放在数据库根目录（默认 `~/.local/share/gside/db/`，或
`$XDG_DATA_HOME/gside/db`；可用 `GSIDE_DB_DIR` 或 `--db-dir` 覆盖）下各层的
目录中：

```text
<数据库根目录>/
├── D1_marker/               # marker 层：一个子目录一个数据库
│   ├── default/             # 随包默认库（markers.fasta + 规则）
│   └── cpin/                # 随包发行的 CPIN 扩展库
├── D2_ani/                  # ANI 层（default/ 存 sketch；genomes/ 为构建输入）
│   └── <name>/              # 你的命名 ANI 库
├── D3_mash/                 # mash 层（default/mash.msh；<name>/ 放更多）
├── D4_sourmash/             # sourmash 层（default/；<name>/ 放更多）
│                             # zip + lineages.csv，可选 rocksdb 索引
└── D5_gtdbtk/               # GTDB-Tk 层（default -> 外部数据；<name>/ 放更多）
```

每个层独占一个目录，数据库放在其**内部**——一个子目录一个库，
`default` 加任意命名库。目录内名字唯一，因此（层，库名）天然不重复。
`-d LAYER:` 前缀接受规范层名（`ani:lab`）；旧的 `panel:`/`mash_refseq:`
写法仍会归一化为 `ani:`/`mash:`。

### 添加自定义数据库（`db add`）

先准备包含该层文件的目录，再用名字导入：

```bash
gside db add -t marker -i ~/data/my-marker -n new
gside scan sample.fna -m marker -d marker:new
```

`-i/--input` 指向目录，`-n/--name` 成为 `LAYER:NAME` 选择名，`-t/--type`
是五个层之一。输入目录应包含：

- `marker`：`markers.fasta` + `marker_rules.yaml`（可选 `metadata.yaml`）
- `ani`：`panel.sketch/`（含 `sketches.db`）或 `panel.sketch`
- `mash`：`mash.msh`（或 `payload.bin`）
- `sourmash`：`gtdb-reps-k31.zip` 或 `gtdb-k31.rocksdb/`，另需 `lineages.csv`
- `gtdbtk`：GTDB-Tk 数据目录（`taxonomy/` 加 `markers/` 或 `pplacer/`）或
  `metadata.yaml` 指针；注册为软链接，不复制外部数据

导入前会用与 `db check` 相同的校验检查输入；格式错误或缺少文件时会列出
全部错误且不写入任何内容。数据复制到 `<root>/D<layer>/<name>/`（gtdbtk 为
软链接）。`--force` 覆盖同名已有库，`-f json` 输出
`{layer, name, path, status}`。

**一个层多个 bundled 数据库的存放约定。** 其余 bundled 库与用户库
同格式，作为 `default/` 的兄弟子目录发行——`D1_marker/cpin` 即随包示例
（git 跟踪，同一套布局校验）。你的库放在旁边（`D1_marker/my-panel/`），
或 `-d` 直接指向任意目录路径。

**用 `extends` 组合数据库**:marker 数据库可在 `metadata.yaml` 里声明
`extends: <名字>`,运行时自动把同层目录下的兄弟库池化进来。随包的
`cpin` 声明了 `extends: default`,因此下面两种调用**完全等价**:

```bash
gside scan -m marker -d cpin sample.fna              # 自动: cpin + default
gside scan -m marker -d default -d cpin sample.fna   # 显式合并
```

没有 `extends` 时,显式 `-d` 选择会替换默认库——单独 `-d cpin` 只跑 cpin
的 34 条规则,志贺菌、Citrobacter、结核分枝杆菌、肺炎衣原体等 default
物种会漏掉。`extends` 让扩展库天然
安全:default 更新自动传播(无需同步拷贝),`databases` 数组如实报告参与
运行的每个库,循环/缺失目标以 note 方式降级。要严格隔离测试某个扩展库,
用 `--marker-db` 指向一份去掉 `extends` 键的拷贝。

`gside db list` / `gside db status` 会枚举它们:`-d` 可选的每个数据库都
以 `MODE / DATABASE` 行出现(JSON 为 `modes`,另附可安装的层元数据)。
五个层都支持 `-d`,包括 `gtdbtk`(D5 条目是指向外部 GTDB-Tk 数据的
软链接或 `metadata.yaml` 指针)。

### 合并语义

同一层选中多个数据库时会**全部运行**并合并:

- `marker`:各库规则在合并后的命中上共同竞争 —— 等价于一个合并数据库。
  对照基因与 reads 默认值按选择顺序 first-wins 合并。
- `ani` / `mash` / `sourmash`:逐库检索,命中合并重排,判定由
  全局最优命中一次导出。taxa 映射 first-wins 合并。
- `gtdbtk`:每个 GTDB-Tk 版本都运行;置信度最高的判定胜出(并列时取
  第一个),`databases` 列出每个参与的版本。

方法的 `database` 字段报告合并后的溯源(`{"name": "food+lab2026", ...}`),
`databases` 数组列出每个参与的库(name/version/path)。单选时输出与单库
形态完全一致。

## marker 数据库目录结构

```text
my-markers/
├── markers.fasta          # 必需
├── marker_rules.yaml      # 必需
└── metadata.yaml          # 可选
```

### `markers.fasta`

FASTA header 采用 gspec 风格的竖线契约：

```text
>gside|db=<database>|gene=<gene>|acc=<accession>|func=<role>|note=<text>
```

示例：

```text
>gside|db=my_vibrio_panel|gene=tlh|acc=MY001|func=primary|note=thermolabile hemolysin
ATGCGT...
>gside|db=my_vibrio_panel|gene=tdh|acc=MY002|func=primary|note=thermostable direct hemolysin
ATGCGT...
```

要求：

- ID 唯一；
- gene token 非空，匹配规则时大小写不敏感；
- `db check` 会拒绝 malformed header 和引用未知 gene 的规则；
- 旧式 `markers~~~<gene>~~~<accession>` header 仍兼容已有用户库，但新库应使用上面的
  pipe header 契约。

### `marker_rules.yaml`

与内置库 schema 相同：

```yaml
rules:
  - species: Vibrio_parahaemolyticus
    genes: [tlh, tdh]
    min_hits: 2
    min_identity: 90
    min_coverage: 60
    exclude_genes: [some_confounder]
    note: custom scheme note
```

命中 gene 更多的规则优先；`priority_over` 可让某物种压制非 priority 候选。
完整语义见 [Marker 规则](https://github.com/indexofire/gside/blob/main/docs/reference/marker-rules.zh.md)。

### `metadata.yaml`（可选）

```yaml
schema: gside.marker-db/1
name: my_vibrio_panel
description: In-house Vibrio marker panel
version: 2026.1
```

没有 `metadata.yaml` 时，数据库名取目录名，版本取 FASTA + rules 的 SHA-256 前
8 位十六进制。

## 校验

```bash
gside db check my-markers                 # 默认校验 marker 布局
gside db check my-markers -f json
gside db check -t mash ~/.local/share/gside/db/D3_mash/refs
```

`db check` 与 `db add` 使用同一套校验：marker 检查必需文件、FASTA header
形状与重复 ID、YAML 语法、`rules` 结构、未知 gene 引用、FASTA/rules 为空；
带 `-t/--type` 时检查其他层的布局（`ani`/`mash`/`sourmash`/`gtdbtk`），并报告
缺失文件或无效指针。有效库退出码 `0`，有错误退出 `1`。

## Marker FASTA

marker 路径直接对 `markers.fasta` 做比对，不再需要预构建 BLAST 索引。旧数据库的
`metadata.yaml` 可以继续声明 `blast_db`，但 gseek 适配器不会使用它。

## CLI 用法

```bash
# 显式路径
gside scan sample.fna -m marker --marker-db ./my-markers

# 环境变量
GSIDE_MARKER_DB=./my-markers gside scan sample.fna -m marker

# 数据库根目录，其中包含 D1_marker
gside scan sample.fna -m marker --db-dir ./my-db-root

# 命名/多库选择（见上文「选择数据库」）
gside scan sample.fna -m marker -d food -d lab2026
```

在 `-m marker+sourmash` 这类组合模式中，`--marker-db` 只影响 marker 方法，其他
方法仍使用各自层。`--db marker:food` 同理。

`--auto-setup` 不会安装自定义数据库；用 `db add` 导入（与 `db check` 使用同一
校验），自定义库由用户管理。

## Python 用法

```python
from gside.api import identify_multigene
from gside.marker_db import MarkerDatabase

db = MarkerDatabase.from_path("my-markers")
errors = db.validate()
if errors:
    raise SystemExit("\n".join(errors))

result = identify_multigene("sample.fna", marker_db=db)
print(result.database_name, result.database_version)
print(result.to_dict())
```

也可以直接传路径，或传列表一次运行并合并多个库：

```python
result = identify_multigene("sample.fna", marker_db="my-markers")
merged = identify_multigene("sample.fna", marker_db=["my-markers", "other"])
```

结果的 `database` 对象会报告自定义 `name` 与 `version`（多库时以 `+` 连接），
下游 JSON 仍可追溯。

## 限制

- 五个层都支持命名数据库：`marker`、`ani`、`mash`、`sourmash`、
  `gtdbtk`（D5 条目指向外部 GTDB-Tk 数据）。
- `db setup` 只安装官方默认库和随包 marker 种子；自定义库用 `db add` 导入
  （或手动复制）。`db list` / `db status` 枚举命名库，`db check -t <层>` 校验
  各层布局（默认 marker）。
- 自定义库直接使用其 `markers.fasta` 进行比对。
- sourmash 库接受 `gtdb-reps-k31.zip` 或 `gtdb-k31.rocksdb/`（另需
  `lineages.csv`）；`scan` 优先 rocksdb，且不会自动转换。
- marker rules 不能改变算法行为，只负责从 gene 命中里选择物种。
