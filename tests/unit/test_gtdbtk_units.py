"""Pure unit tests for gtdbtk_identifier (subprocess stubbed, no binaries)."""

from __future__ import annotations

import types
from pathlib import Path

import pytest

import gside.analysis.gtdbtk_identifier as gt
from gside.analysis.gtdbtk_identifier import (
    _species_from_classification,
    identify_by_gtdbtk,
)

_BAC120_LINE = (
    "d__Bacteria;p__Firmicutes;c__Clostridia;o__Eubacteriales;f__Clostridiaceae;"
    "g__Clostridium;s__Clostridium perfringens"
)


def _fake_run_checked(
    summary: str = "gtdbtk.bac120.summary.tsv",
    classification: str = _BAC120_LINE,
    cmds: list | None = None,
    genomes: dict[str, str] | None = None,
):
    """Fake run_checked mimicking gtdbtk: writes the summary under --out_dir."""

    def run_checked(cmd: list[str], *, timeout: int, name: str, **kwargs: object):
        if cmds is not None:
            cmds.append((list(cmd), timeout, name, kwargs))
        genome_dir = Path(cmd[cmd.index("--genome_dir") + 1])
        if genomes is not None:
            genomes.update({p.name: p.read_text() for p in genome_dir.iterdir()})
        out_dir = Path(cmd[cmd.index("--out_dir") + 1])
        out_dir.mkdir(parents=True, exist_ok=True)
        (out_dir / summary).write_text(f"user_genome\tclassification\nquery\t{classification}\n")
        return types.SimpleNamespace(returncode=0, stdout="", stderr="")

    return run_checked


def _ready(monkeypatch, tmp_path: Path) -> None:
    monkeypatch.setattr(gt, "GTDB_DB", tmp_path / "gtdb")
    monkeypatch.setattr(gt, "default_db_dir", lambda mode, root=None: tmp_path / "missing-d5")
    monkeypatch.setattr(gt, "which", lambda name: "/bin/gtdbtk")


def _contigs(tmp_path: Path) -> Path:
    q = tmp_path / "q.fna"
    q.write_text(">q\nACGTACGT\n")
    return q


class TestToDict:
    def test_shape(self):
        d = gt.GtdbkResult(database={"name": "GTDB-Tk"}, result={"species": "X"}).to_dict()
        assert d["analysis_type"] == "species_identification"
        assert d["method"] == "gtdbtk"
        assert d["database"] == {"name": "GTDB-Tk"}
        assert d["result"] == {"species": "X"}


class TestSpeciesParsing:
    def test_extracts_last_s_rank(self):
        line = "d__Bacteria;p__Firmicutes;s__Clostridium perfringens"
        assert _species_from_classification(line) == "Clostridium perfringens"

    def test_no_s_rank_is_unknown(self):
        assert _species_from_classification("d__Bacteria;p__Firmicutes;g__Clostridium") == "Unknown"

    def test_empty_s_rank_is_unknown(self):
        assert _species_from_classification("d__Bacteria;s__") == "Unknown"

    def test_empty_string_is_unknown(self):
        assert _species_from_classification("") == "Unknown"

    def test_tolerates_rank_whitespace(self):
        assert _species_from_classification("d__Bacteria; s__Vibrio parahaemolyticus") == (
            "Vibrio parahaemolyticus"
        )


class TestUnavailable:
    def test_missing_db_raises_actionable(self, monkeypatch, tmp_path):
        monkeypatch.setattr(gt, "GTDB_DB", None)
        monkeypatch.setattr(gt, "default_db_dir", lambda mode, root=None: tmp_path / "missing-d5")
        monkeypatch.setattr(gt, "which", lambda name: "/bin/gtdbtk")
        with pytest.raises(RuntimeError, match="GTDB-Tk not available") as exc:
            identify_by_gtdbtk("q.fna")
        assert "GTDBTK_DATA_PATH" in str(exc.value)
        assert "https://ecogenomics.github.io/GTDBTk/" in str(exc.value)

    def test_missing_binary_raises_actionable(self, monkeypatch, tmp_path):
        monkeypatch.setattr(gt, "GTDB_DB", tmp_path)
        monkeypatch.setattr(gt, "which", lambda name: None)
        with pytest.raises(RuntimeError, match="GTDB-Tk not available") as exc:
            identify_by_gtdbtk("q.fna")
        assert "GTDBTK_DATA_PATH" in str(exc.value)


class TestClassifyWf:
    def test_bac120_happy_path(self, monkeypatch, tmp_path):
        _ready(monkeypatch, tmp_path)
        monkeypatch.setattr(gt, "run_checked", _fake_run_checked())
        r = identify_by_gtdbtk(_contigs(tmp_path))
        assert r.method == "gtdbtk"
        assert r.result["species"] == "Clostridium_perfringens"
        assert r.result["species_raw"] == "Clostridium perfringens"
        assert r.result["confidence"] == "high"
        assert r.result["classification"] == _BAC120_LINE

    def test_ar122_fallback(self, monkeypatch, tmp_path):
        _ready(monkeypatch, tmp_path)
        monkeypatch.setattr(
            gt,
            "run_checked",
            _fake_run_checked(summary="gtdbtk.ar122.summary.tsv", classification="d__Archaea;s__X"),
        )
        r = identify_by_gtdbtk(_contigs(tmp_path))
        assert r.result["species"] == "X"
        assert r.result["classification"] == "d__Archaea;s__X"

    def test_command_shape_genome_copy_and_db(self, monkeypatch, tmp_path):
        _ready(monkeypatch, tmp_path)
        cmds: list = []
        genomes: dict[str, str] = {}
        monkeypatch.setattr(gt, "run_checked", _fake_run_checked(cmds=cmds, genomes=genomes))
        identify_by_gtdbtk(_contigs(tmp_path), threads=9)
        cmd, timeout, name, _kwargs = cmds[0]
        assert cmd[0] == "/bin/gtdbtk" and cmd[1] == "classify_wf"
        assert "--database" not in cmd
        assert _kwargs["env"]["GTDBTK_DATA_PATH"] == str(tmp_path / "gtdb")
        assert cmd[cmd.index("--cpus") + 1] == "9"
        assert timeout == 3600
        assert name == "gtdbtk"
        assert genomes == {"query.fna": ">q\nACGTACGT\n"}

    def test_genome_dir_is_separate_from_out_dir(self, monkeypatch, tmp_path):
        _ready(monkeypatch, tmp_path)
        seen: list[tuple[Path, Path]] = []

        def run_checked(cmd: list[str], *, timeout: int, name: str, **kwargs: object):
            genome_dir = Path(cmd[cmd.index("--genome_dir") + 1])
            out_dir = Path(cmd[cmd.index("--out_dir") + 1])
            seen.append((genome_dir, out_dir))
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "gtdbtk.bac120.summary.tsv").write_text(
                f"user_genome\tclassification\nq\t{_BAC120_LINE}\n"
            )
            return types.SimpleNamespace(returncode=0, stdout="", stderr="")

        monkeypatch.setattr(gt, "run_checked", run_checked)
        identify_by_gtdbtk(_contigs(tmp_path))
        genome_dir, out_dir = seen[0]
        assert genome_dir != out_dir and out_dir.name == "output"

    def test_failure_propagates(self, monkeypatch, tmp_path):
        _ready(monkeypatch, tmp_path)

        def boom(cmd: list[str], *, timeout: int, name: str, **kwargs: object):
            raise RuntimeError("gtdbtk (exit 1): crashed")

        monkeypatch.setattr(gt, "run_checked", boom)
        with pytest.raises(RuntimeError, match="gtdbtk"):
            identify_by_gtdbtk(_contigs(tmp_path))

    def test_no_summary_is_unknown(self, monkeypatch, tmp_path):
        _ready(monkeypatch, tmp_path)

        def run_checked(cmd: list[str], *, timeout: int, name: str, **kwargs: object):
            return types.SimpleNamespace(returncode=0, stdout="", stderr="")

        monkeypatch.setattr(gt, "run_checked", run_checked)
        r = identify_by_gtdbtk(_contigs(tmp_path))
        assert r.result["species"] == "Unknown"
        assert r.result["confidence"] == "low"
        assert r.result["classification"] == ""

    def test_header_only_summary_is_unknown(self, monkeypatch, tmp_path):
        _ready(monkeypatch, tmp_path)

        def run_checked(cmd: list[str], *, timeout: int, name: str, **kwargs: object):
            out_dir = Path(cmd[cmd.index("--out_dir") + 1])
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "gtdbtk.bac120.summary.tsv").write_text("user_genome\tclassification\n")
            return types.SimpleNamespace(returncode=0, stdout="", stderr="")

        monkeypatch.setattr(gt, "run_checked", run_checked)
        r = identify_by_gtdbtk(_contigs(tmp_path))
        assert r.result["species"] == "Unknown"
        assert r.result["classification"] == ""

    def test_classification_without_species_rank(self, monkeypatch, tmp_path):
        _ready(monkeypatch, tmp_path)
        monkeypatch.setattr(
            gt,
            "run_checked",
            _fake_run_checked(classification="d__Bacteria;p__Firmicutes;g__Clostridium"),
        )
        r = identify_by_gtdbtk(_contigs(tmp_path))
        assert r.result["species"] == "Unknown"
        assert r.result["confidence"] == "low"
        assert r.result["classification"] == "d__Bacteria;p__Firmicutes;g__Clostridium"


class TestTempDirIntermediates:
    def test_genome_copied_not_moved(self, monkeypatch, tmp_path):
        _ready(monkeypatch, tmp_path)
        q = _contigs(tmp_path)
        monkeypatch.setattr(gt, "run_checked", _fake_run_checked())
        identify_by_gtdbtk(q)
        assert q.read_text() == ">q\nACGTACGT\n"


class TestD5Databases:
    def _entry(self, root: Path, name: str, classification: str) -> tuple[Path, Path]:
        data = root / f"{name}-data"
        (data / "taxonomy").mkdir(parents=True)
        (data / "markers").mkdir()
        entry = root / "D5_gtdbtk" / name
        entry.mkdir(parents=True)
        (entry / "metadata.yaml").write_text(
            f"schema: gside.gtdbtk-db/1\nname: {name}\nversion: {name.upper()}\ndata_path: {data}\n"
        )
        return entry, data

    def test_default_d5_entry_beats_env(self, monkeypatch, tmp_path):
        entry, data = self._entry(tmp_path, "r232", _BAC120_LINE)
        monkeypatch.setattr(gt, "GTDB_DB", tmp_path / "old-env")
        monkeypatch.setattr(gt, "default_db_dir", lambda mode, root=None: entry)
        monkeypatch.setattr(gt, "which", lambda name: "/bin/gtdbtk")
        cmds: list = []
        monkeypatch.setattr(gt, "run_checked", _fake_run_checked(cmds=cmds))
        result = identify_by_gtdbtk(_contigs(tmp_path))
        assert result.database == {"name": "r232", "version": "R232", "data_path": str(data)}
        assert "--database" not in cmds[0][0]
        assert cmds[0][3]["env"]["GTDBTK_DATA_PATH"] == str(data)

    def test_multiple_databases_report_provenance_and_best_call(self, monkeypatch, tmp_path):
        first, first_data = self._entry(tmp_path, "r232", _BAC120_LINE)
        second, second_data = self._entry(tmp_path, "r226", "d__Bacteria;s__Vibrio cholerae")
        monkeypatch.setattr(gt, "which", lambda name: "/bin/gtdbtk")

        def run_checked(cmd: list[str], *, timeout: int, name: str, **kwargs: object):
            database = Path(kwargs["env"]["GTDBTK_DATA_PATH"])
            classification = _BAC120_LINE if database == first_data else "d__Bacteria"
            out_dir = Path(cmd[cmd.index("--out_dir") + 1])
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "gtdbtk.bac120.summary.tsv").write_text(
                f"user_genome\tclassification\nquery\t{classification}\n"
            )
            return types.SimpleNamespace(returncode=0, stdout="", stderr="")

        monkeypatch.setattr(gt, "run_checked", run_checked)
        result = identify_by_gtdbtk(_contigs(tmp_path), dbs=[first, second])
        assert result.result["species"] == "Clostridium_perfringens"
        assert result.database["name"] == "r232+r226"
        assert [d["name"] for d in result.databases] == ["r232", "r226"]
        assert result.databases[1]["data_path"] == str(second_data)

    def test_invalid_selected_entry_is_actionable(self, tmp_path):
        bad = tmp_path / "D5_gtdbtk" / "bad"
        bad.mkdir(parents=True)
        with pytest.raises(RuntimeError, match="db setup -d gtdbtk"):
            identify_by_gtdbtk(_contigs(tmp_path), dbs=[bad])


class TestNcbiTranslation:
    def _metadata(self, tmp_path: Path) -> Path:
        metadata = tmp_path / "bac120_metadata.tsv.gz"
        metadata.write_bytes(b"x")
        return metadata

    def test_ncbi_translation_adds_fields(self, tmp_path, monkeypatch):
        metadata = self._metadata(tmp_path)
        monkeypatch.setattr(gt, "GTDB_DB", None)
        monkeypatch.setattr(gt, "default_db_dir", lambda mode, root=None: tmp_path / "missing")
        monkeypatch.setattr(gt, "which", lambda name: f"/bin/{name}")

        def run_checked(cmd, *, timeout, name, **kwargs):
            if Path(cmd[0]).name == "gtdb_to_ncbi_majority_vote":
                output = Path(cmd[cmd.index("--output_file") + 1])
                output.parent.mkdir(parents=True, exist_ok=True)
                output.write_text(
                    "Genome ID\tGTDB classification\tMajority vote NCBI classification\n"
                    "query\td__Bacteria;s__Sarcina perfringens\t"
                    "d__Bacteria;p__Firmicutes;c__Clostridia;s__Clostridium perfringens\n"
                )
                return types.SimpleNamespace(returncode=0, stdout="", stderr="")
            out_dir = Path(cmd[cmd.index("--out_dir") + 1])
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "gtdbtk.bac120.summary.tsv").write_text(
                "user_genome\tclassification\nquery\td__Bacteria;s__Sarcina perfringens\n"
            )
            return types.SimpleNamespace(returncode=0, stdout="", stderr="")

        monkeypatch.setattr(gt, "run_checked", run_checked)
        data = tmp_path / "gtdb"
        (data / "taxonomy").mkdir(parents=True)
        (data / "markers").mkdir()
        result = identify_by_gtdbtk(_contigs(tmp_path), db_dir=data, ncbi_metadata=metadata)
        assert result.result["species"] == "Clostridium_perfringens"
        assert result.result["species_raw"] == "Sarcina perfringens"
        assert result.result["ncbi_species"] == "Clostridium_perfringens"
        assert result.result["ncbi_classification"].endswith("s__Clostridium perfringens")

    def test_ncbi_translation_failure_keeps_gtdb_result(self, tmp_path, monkeypatch):
        metadata = self._metadata(tmp_path)
        monkeypatch.setattr(gt, "GTDB_DB", None)
        monkeypatch.setattr(gt, "default_db_dir", lambda mode, root=None: tmp_path / "missing")
        monkeypatch.setattr(gt, "which", lambda name: f"/bin/{name}")

        def run_checked(cmd, *, timeout, name, **kwargs):
            if Path(cmd[0]).name == "gtdb_to_ncbi_majority_vote":
                raise RuntimeError("translator failed")
            out_dir = Path(cmd[cmd.index("--out_dir") + 1])
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / "gtdbtk.bac120.summary.tsv").write_text(
                "user_genome\tclassification\nquery\td__Bacteria;s__Sarcina perfringens\n"
            )
            return types.SimpleNamespace(returncode=0, stdout="", stderr="")

        monkeypatch.setattr(gt, "run_checked", run_checked)
        data = tmp_path / "gtdb"
        (data / "taxonomy").mkdir(parents=True)
        (data / "markers").mkdir()
        result = identify_by_gtdbtk(_contigs(tmp_path), db_dir=data, ncbi_metadata=metadata)
        assert result.result["species"] == "Clostridium_perfringens"
        assert "translator failed" in result.result["ncbi_error"]
        assert "ncbi_species" not in result.result


class TestVersionAndDirectDir:
    def test_version_from_gtdbtk_metadata_txt(self, tmp_path):
        data = tmp_path / "release232"
        (data / "taxonomy").mkdir(parents=True)
        (data / "markers").mkdir()
        (data / "metadata").mkdir()
        (data / "metadata" / "metadata.txt").write_text("VERSION_DATA=r232\n")
        entry = tmp_path / "D5_gtdbtk" / "default"
        entry.parent.mkdir()
        entry.symlink_to(data, target_is_directory=True)
        assert gt._db_version(entry) == "R232"

    def test_data_metadata_without_version_is_unknown(self, tmp_path):
        data = tmp_path / "release"
        (data / "taxonomy").mkdir(parents=True)
        (data / "markers").mkdir()
        (data / "metadata").mkdir()
        (data / "metadata" / "metadata.txt").write_text("OTHER=value\n")
        entry = tmp_path / "D5_gtdbtk" / "default"
        entry.parent.mkdir()
        entry.symlink_to(data, target_is_directory=True)
        assert gt._db_version(entry) == "unknown"

    def test_unreadable_data_metadata_is_unknown(self, tmp_path, monkeypatch):
        data = tmp_path / "release"
        (data / "taxonomy").mkdir(parents=True)
        (data / "markers").mkdir()
        (data / "metadata").mkdir()
        metadata = data / "metadata" / "metadata.txt"
        metadata.write_text("VERSION_DATA=r232\n")
        original = Path.read_text

        def read_text(path, *args, **kwargs):
            if path == metadata:
                raise OSError("permission denied")
            return original(path, *args, **kwargs)

        monkeypatch.setattr(Path, "read_text", read_text)
        assert gt._data_version(data) is None

    def test_env_fallback_uses_data_version(self, tmp_path):
        data = tmp_path / "release232"
        (data / "taxonomy").mkdir(parents=True)
        (data / "markers").mkdir()
        (data / "metadata").mkdir()
        (data / "metadata" / "metadata.txt").write_text("VERSION_DATA=r232\n")
        assert gt._db_version(None, data) == "R232"

    def test_missing_metadata_version_is_unknown(self, tmp_path):
        entry = tmp_path / "D5_gtdbtk" / "default"
        entry.mkdir(parents=True)
        assert gt._db_version(entry) == "unknown"

    def test_bad_yaml_version_is_unknown(self, tmp_path):
        entry = tmp_path / "D5_gtdbtk" / "default"
        entry.mkdir(parents=True)
        (entry / "metadata.yaml").write_text("{not yaml")
        assert gt._db_version(entry) == "unknown"

    def test_non_mapping_metadata_is_unknown(self, tmp_path):
        entry = tmp_path / "D5_gtdbtk" / "default"
        entry.mkdir(parents=True)
        (entry / "metadata.yaml").write_text("- a list\n")
        assert gt._db_version(entry) == "unknown"

    def test_direct_gtdb_dir_argument_is_used(self, monkeypatch, tmp_path):
        data = tmp_path / "gtdb"
        (data / "taxonomy").mkdir(parents=True)
        (data / "markers").mkdir()
        monkeypatch.setattr(gt, "GTDB_DB", None)
        monkeypatch.setattr(gt, "which", lambda name: "/bin/gtdbtk")
        monkeypatch.setattr(gt, "run_checked", _fake_run_checked())
        result = identify_by_gtdbtk(_contigs(tmp_path), db_dir=data)
        assert result.database["data_path"] == str(data.resolve())


def test_empty_ncbi_translation_output_is_empty(tmp_path):
    path = tmp_path / "ncbi.tsv"
    path.write_text("Genome ID\tGTDB classification\tMajority vote NCBI classification\n")
    assert gt._read_ncbi_classification(path) == ""
