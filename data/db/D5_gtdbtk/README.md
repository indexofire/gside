# D5_gtdbtk

External GTDB-Tk reference data for `gside scan -m gtdbtk`.

Each subdirectory is one database. `default` is used when no `-d` selection is
given; named entries such as `r232` or `r226` are selectable with
`-d gtdbtk:r232`.

A database entry is either:

- a symlink to a GTDB-Tk data directory (the recommended layout), or
- a directory with `metadata.yaml` containing a `data_path` field.

GTDB-Tk data is ~98GB and is **not** downloaded by gside. Register it with:

```bash
export GTDBTK_DATA_PATH=/data/gtdbtk/release232
gside db setup --tier gtdbtk

# or, for a named release
ln -s /data/gtdbtk/release226 D5_gtdbtk/r226
```

A valid GTDB-Tk data directory contains `taxonomy/` plus `markers/` or
`pplacer/`.
