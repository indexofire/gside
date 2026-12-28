"""Custom marker database discovery/validation (no external tools)."""

from __future__ import annotations

from pathlib import Path

import pytest
import yaml

from gside import marker_db
from gside.marker_db import MarkerDatabase


def _db(
    root: Path,
    *,
    fasta: str | None = None,
    rules: list[dict] | None = None,
    metadata: dict | None = None,
    with_rules: bool = True,
) -> Path:
    root.mkdir(parents=True, exist_ok=True)
    (root / "markers.fasta").write_text(
        fasta
        or (
            ">gside|db=test|gene=geneA|acc=t|func=primary\nACGT\n"
            ">gside|db=test|gene=geneB|acc=t|func=primary"
        )
    )
    if with_rules:
        (root / "marker_rules.yaml").write_text(
            yaml.safe_dump(
                {
                    "rules": rules
                    if rules is not None
                    else [{"species": "Test_species", "genes": ["geneA"], "min_hits": 1}]
                }
            )
        )
    if metadata is not None:
        (root / "metadata.yaml").write_text(yaml.safe_dump(metadata))
    return root


def test_load_custom_database_metadata(tmp_path: Path) -> None:
    root = _db(
        tmp_path / "my_markers",
        metadata={"name": "my_markers", "description": "test DB", "version": "7"},
    )
    db = MarkerDatabase.from_path(root)
    assert db.custom is True
    assert db.name == "my_markers"
    assert db.description == "test DB"
    assert db.version == "7"
    assert db.to_dict()["schema"] == marker_db.MARKER_DB_SCHEMA


def test_load_parent_db_dir(tmp_path: Path) -> None:
    root = _db(tmp_path / "custom-root" / "D1_marker")
    db = MarkerDatabase.from_path(root.parent)
    assert db.root == root


def test_content_version_without_metadata(tmp_path: Path) -> None:
    db = MarkerDatabase.from_path(_db(tmp_path / "db"))
    assert len(db.version) == 8
    assert db.version != "unknown"


def test_validate_ok(tmp_path: Path) -> None:
    assert MarkerDatabase.from_path(_db(tmp_path / "db")).validate() == []


def test_validate_missing_files(tmp_path: Path) -> None:
    root = tmp_path / "db"
    root.mkdir()
    with pytest.raises(ValueError, match="markers.fasta"):
        MarkerDatabase.from_path(root)


def test_validate_bad_fasta_header_and_unknown_rule_gene(tmp_path: Path) -> None:
    root = _db(
        tmp_path / "db",
        fasta=">bad_header\nACGT\n>markers~~~geneA~~~refA\nACGT\n",
        rules=[{"species": "X", "genes": ["missing"], "min_hits": 1}],
    )
    errors = MarkerDatabase.from_path(root).validate()
    assert any("gside|db=..|gene=" in err for err in errors)
    assert any("unknown gene" in err for err in errors)


def test_validate_require_must_reference_rule_genes(tmp_path: Path) -> None:
    root = _db(
        tmp_path / "db",
        fasta=">markers~~~geneA~~~refA\nACGT\n",
        rules=[{"species": "X", "genes": ["genea"], "require": ["genea"], "min_hits": 1}],
    )
    assert MarkerDatabase.from_path(root).validate() == []

    bad = _db(
        tmp_path / "db2",
        fasta=">markers~~~geneA~~~refA\nACGT\n",
        rules=[{"species": "X", "genes": ["genea"], "require": ["genez"], "min_hits": 1}],
    )
    errors = MarkerDatabase.from_path(bad).validate()
    assert any("require references gene not in genes: genez" in err for err in errors)

    not_list = _db(
        tmp_path / "db3",
        fasta=">markers~~~geneA~~~refA\nACGT\n",
        rules=[{"species": "X", "genes": ["genea"], "require": "genea", "min_hits": 1}],
    )
    errors = MarkerDatabase.from_path(not_list).validate()
    assert any("require must be a list" in err for err in errors)

    invalid_entry = _db(
        tmp_path / "db4",
        fasta=">markers~~~geneA~~~refA\nACGT\n",
        rules=[{"species": "X", "genes": ["genea"], "require": [""], "min_hits": 1}],
    )
    errors = MarkerDatabase.from_path(invalid_entry).validate()
    assert any("require contains an invalid name" in err for err in errors)


def test_validate_exclude_genes_unless_must_reference_rule_genes(tmp_path: Path) -> None:
    ok = _db(
        tmp_path / "db",
        fasta=">markers~~~geneA~~~refA\nACGT\n>markers~~~geneB~~~refB\nACGT\n",
        rules=[
            {
                "species": "X",
                "genes": ["genea", "geneb"],
                "exclude_genes": ["genea"],
                "exclude_genes_unless": ["geneb"],
                "min_hits": 1,
            }
        ],
    )
    assert MarkerDatabase.from_path(ok).validate() == []

    not_list = _db(
        tmp_path / "db2",
        fasta=">markers~~~geneA~~~refA\nACGT\n",
        rules=[
            {
                "species": "X",
                "genes": ["genea"],
                "exclude_genes_unless": "genea",
                "min_hits": 1,
            }
        ],
    )
    errors = MarkerDatabase.from_path(not_list).validate()
    assert any("exclude_genes_unless must be a list" in err for err in errors)

    invalid_entry = _db(
        tmp_path / "db3",
        fasta=">markers~~~geneA~~~refA\nACGT\n",
        rules=[
            {
                "species": "X",
                "genes": ["genea"],
                "exclude_genes_unless": [""],
                "min_hits": 1,
            }
        ],
    )
    errors = MarkerDatabase.from_path(invalid_entry).validate()
    assert any("exclude_genes_unless contains an invalid name" in err for err in errors)

    unknown = _db(
        tmp_path / "db4",
        fasta=">markers~~~geneA~~~refA\nACGT\n",
        rules=[
            {
                "species": "X",
                "genes": ["genea"],
                "exclude_genes_unless": ["genez"],
                "min_hits": 1,
            }
        ],
    )
    errors = MarkerDatabase.from_path(unknown).validate()
    assert any("exclude_genes_unless references gene not in genes: genez" in err for err in errors)


def test_validate_duplicate_fasta_id(tmp_path: Path) -> None:
    root = _db(
        tmp_path / "db",
        fasta=(
            ">gside|db=test|gene=geneA|acc=t|func=primary\nACGT\n"
            ">gside|db=test|gene=geneA|acc=t|func=primary\nTTTT\n"
        ),
    )
    assert any("duplicate" in err for err in MarkerDatabase.from_path(root).validate())


def test_resolve_env_override(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    root = _db(tmp_path / "envdb", metadata={"name": "envdb"})
    monkeypatch.setenv("GSIDE_MARKER_DB", str(root))
    db = marker_db.resolve_marker_db()
    assert db is not None and db.name == "envdb"


def test_default_marker_db_is_bundled(monkeypatch: pytest.MonkeyPatch) -> None:
    from gside import config

    monkeypatch.setattr(
        config, "SPECIES_DB_DIR", Path(__file__).resolve().parents[2] / "data" / "db"
    )
    db = marker_db.default_marker_db()
    assert db.custom is False
    assert db.name == marker_db.DEFAULT_MARKER_NAME
    assert db.fasta.is_file()


def test_identify_multigene_uses_custom_db(monkeypatch, tmp_path: Path) -> None:
    from gside.analysis import multigene_identifier as mg

    db = MarkerDatabase.from_path(
        _db(
            tmp_path / "db",
            metadata={"name": "custom_markers", "version": "9"},
            rules=[{"species": "Test_species", "genes": ["geneA"], "min_hits": 1}],
        )
    )
    seen = {}

    def fake_blast(contigs, threads=4, marker_db=None):
        seen["db"] = marker_db
        return [{"gene": "genea", "identity": 99.0, "coverage": 100.0}]

    monkeypatch.setattr(mg, "_blast_contigs", fake_blast)
    result = mg.identify_multigene("sample.fna", marker_db=db)
    assert seen["db"] is db
    assert result.species == "Test_species"
    assert result.database_name == "custom_markers"
    assert result.to_dict()["database"] == {"name": "custom_markers", "version": "9"}


def test_from_path_rejects_missing_directory(tmp_path: Path) -> None:
    with pytest.raises(ValueError, match="not a directory"):
        MarkerDatabase.from_path(tmp_path / "nope")


def test_from_path_rejects_invalid_metadata_yaml(tmp_path: Path) -> None:
    root = _db(tmp_path / "db")
    (root / "metadata.yaml").write_text("name: [unclosed")
    with pytest.raises(ValueError, match="invalid metadata.yaml"):
        MarkerDatabase.from_path(root)


def test_from_path_rejects_non_mapping_metadata(tmp_path: Path) -> None:
    root = _db(tmp_path / "db")
    (root / "metadata.yaml").write_text("- a\n- b\n")
    with pytest.raises(ValueError, match="mapping"):
        MarkerDatabase.from_path(root)


def test_from_path_rejects_unknown_schema(tmp_path: Path) -> None:
    root = _db(tmp_path / "db", metadata={"schema": "gside.marker-db/2"})
    with pytest.raises(ValueError, match="unsupported marker database schema"):
        MarkerDatabase.from_path(root)


def test_validate_flags_files_removed_after_load(tmp_path: Path) -> None:
    db = MarkerDatabase(
        root=tmp_path, fasta=tmp_path / "markers.fasta", rules=tmp_path / "marker_rules.yaml"
    )
    errors = db.validate()
    assert any("missing markers.fasta" in err for err in errors)
    assert any("missing marker_rules.yaml" in err for err in errors)


def test_validate_rejects_empty_fasta_header(tmp_path: Path) -> None:
    root = _db(tmp_path / "db", fasta=">\nACGT\n>markers~~~geneA~~~refA\nACGT\n")
    errors = MarkerDatabase.from_path(root).validate()
    assert any("empty FASTA header" in err for err in errors)


@pytest.mark.parametrize(
    ("rules_text", "expected"),
    [
        ("rules: [unclosed", "invalid marker_rules.yaml"),
        ("- a\n- b\n", "must contain a mapping"),
        ("rules: {a: 1}\n", "'rules' must be a list"),
    ],
)
def test_validate_rejects_malformed_rules_yaml(
    tmp_path: Path, rules_text: str, expected: str
) -> None:
    root = _db(tmp_path / "db")
    (root / "marker_rules.yaml").write_text(rules_text)
    errors = MarkerDatabase.from_path(root).validate()
    assert any(expected in err for err in errors)


def test_validate_rejects_malformed_rule_entries(tmp_path: Path) -> None:
    root = _db(
        tmp_path / "db",
        rules=[
            ["not", "a", "mapping"],
            {"genes": ["geneA"]},
            {"species": "X"},
            {"species": "Y", "genes": [""]},
        ],
    )
    errors = MarkerDatabase.from_path(root).validate()
    assert any("must be a mapping" in err for err in errors)
    assert any("species must be a non-empty string" in err for err in errors)
    assert any("genes must be a non-empty list" in err for err in errors)
    assert any("invalid name" in err for err in errors)


def test_validate_rejects_db_without_sequences_or_rules(tmp_path: Path) -> None:
    no_seqs = _db(tmp_path / "a", fasta="\n", rules=[])
    assert any("no marker sequences" in err for err in MarkerDatabase.from_path(no_seqs).validate())
    no_rules = _db(tmp_path / "b", rules=[])
    assert any("contains no rules" in err for err in MarkerDatabase.from_path(no_rules).validate())


def test_content_version_unreadable_files_is_unknown(tmp_path: Path) -> None:
    assert marker_db._content_version(tmp_path / "x", tmp_path / "y") == "unknown"


def test_default_marker_db_prefers_explicit_path(tmp_path: Path) -> None:
    root = _db(tmp_path / "db", metadata={"name": "explicit_db"})
    db = marker_db.default_marker_db(root)
    assert db.custom is True
    assert db.name == "explicit_db"


def test_gene_from_seqid_pipe_header_without_gene_returns_first_token():
    assert marker_db.gene_from_seqid("gside|db=x|acc=y note") == "gside|db=x|acc=y"
