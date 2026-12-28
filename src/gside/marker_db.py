"""Marker database discovery, validation, and FASTA header contracts.

A marker database is a directory with:

``markers.fasta``
    Marker sequences. Headers use ``gside|db=..|gene=..|acc=..|func=..``;
    legacy ``markers~~~<gene>~~~<accession>`` headers are still accepted.
``marker_rules.yaml``
    Rules with the same schema as the bundled database.
``metadata.yaml`` (optional)
    ``name``, ``description``, and ``version`` for result provenance.

The bundled database source tree lives at ``data/db/D1_marker`` and is
materialized under the runtime database root (default
``~/.local/share/gside/db/D1_marker``). Custom databases can be any directory
passed with ``--marker-db``, ``$GSIDE_MARKER_DB``, or imported with ``db add``.
"""

from __future__ import annotations

import hashlib
import os
from collections.abc import Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

MARKER_DB_SCHEMA = "gside.marker-db/1"

# Header contract (gspec-style pipe format):
#   >gside|db=<database>|gene=<gene>|acc=<accession>|func=<role>|note=<text>
# ``gene_from_seqid`` is the single parser; legacy ``markers~~~gene~~~acc``
# headers keep working for user databases built against older gside.
_HEADER_GENE_RE = None  # compiled lazily below (keep import-time light)
DEFAULT_MARKER_NAME = "species_markers_v2"
_REQUIRED_HEADER_PARTS = 3


@dataclass(frozen=True)
class MarkerDatabase:
    """A validated marker database on disk."""

    root: Path
    fasta: Path
    rules: Path
    name: str = DEFAULT_MARKER_NAME
    description: str = ""
    version: str = "unknown"
    metadata: Mapping[str, Any] = field(default_factory=dict)
    custom: bool = False

    @property
    def extends(self) -> str:
        """Sibling database name this one pools in at runtime (``metadata.yaml``)."""
        return str(self.metadata.get("extends", "")).strip()

    @classmethod
    def from_path(cls, path: str | Path) -> MarkerDatabase:
        """Load a marker DB from *path*.

        A parent directory containing exactly one ``D1_marker`` child is also
        accepted, so ``--db-dir`` roots work without an extra flag.
        """
        root = Path(path).expanduser().resolve()
        if not root.is_dir():
            raise ValueError(f"marker database path is not a directory: {root}")
        if not (root / "markers.fasta").is_file() and (root / "D1_marker").is_dir():
            root = root / "D1_marker"

        fasta = root / "markers.fasta"
        rules = root / "marker_rules.yaml"
        if not fasta.is_file() or not rules.is_file():
            raise ValueError(
                f"marker database {root} must contain markers.fasta and marker_rules.yaml"
            )

        metadata_path = root / "metadata.yaml"
        metadata: dict[str, Any] = {}
        if metadata_path.is_file():
            try:
                loaded = yaml.safe_load(metadata_path.read_text(encoding="utf-8")) or {}
            except yaml.YAMLError as exc:
                raise ValueError(f"invalid metadata.yaml: {exc}") from exc
            if not isinstance(loaded, dict):
                raise ValueError("metadata.yaml must contain a mapping")
            metadata = loaded

        schema = metadata.get("schema")
        if schema is not None and str(schema) != MARKER_DB_SCHEMA:
            raise ValueError(
                f"unsupported marker database schema {schema!r}; expected {MARKER_DB_SCHEMA}"
            )
        name = str(metadata.get("name") or root.name or DEFAULT_MARKER_NAME)
        description = str(metadata.get("description") or "")
        version = str(metadata.get("version") or _content_version(fasta, rules))
        return cls(
            root=root,
            fasta=fasta,
            rules=rules,
            name=name,
            description=description,
            version=version,
            metadata=metadata,
            custom=True,
        )

    def validate(self) -> list[str]:
        """Return human-readable validation errors; empty means valid."""
        errors: list[str] = []
        for label, path in (("markers.fasta", self.fasta), ("marker_rules.yaml", self.rules)):
            if not path.is_file():
                errors.append(f"missing {label}: {path}")

        genes: set[str] = set()
        if self.fasta.is_file():
            seen: set[str] = set()
            for line in self.fasta.read_text(encoding="utf-8", errors="replace").splitlines():
                if not line.startswith(">"):
                    continue
                seq_id = line[1:].split()[0] if line[1:].split() else ""
                if not seq_id:
                    errors.append("empty FASTA header")
                    continue
                if seq_id in seen:
                    errors.append(f"duplicate FASTA id: {seq_id}")
                seen.add(seq_id)
                gene = gene_from_seqid(seq_id)
                pipe_ok = seq_id.startswith("gside|") and "|gene=" in seq_id
                legacy_ok = len(seq_id.split("~~~")) >= _REQUIRED_HEADER_PARTS
                if not gene or not (pipe_ok or legacy_ok):
                    errors.append(
                        f"FASTA id {seq_id!r} must be"
                        " gside|db=..|gene=..|acc=..|func=.. (or legacy"
                        " markers~~~<gene>~~~<accession>)"
                    )
                else:
                    genes.add(gene.lower())

        rules: list[Any] = []
        if self.rules.is_file():
            try:
                data = yaml.safe_load(self.rules.read_text(encoding="utf-8")) or {}
            except yaml.YAMLError as exc:
                errors.append(f"invalid marker_rules.yaml: {exc}")
                data = {}
            if not isinstance(data, dict):
                errors.append("marker_rules.yaml must contain a mapping with a 'rules' list")
            else:
                rules = data.get("rules", [])
                if not isinstance(rules, list):
                    errors.append("marker_rules.yaml 'rules' must be a list")
                    rules = []
                for index, rule in enumerate(rules):
                    prefix = f"rules[{index}]"
                    if not isinstance(rule, dict):
                        errors.append(f"{prefix} must be a mapping")
                        continue
                    species = rule.get("species")
                    rule_genes = rule.get("genes")
                    if not isinstance(species, str) or not species:
                        errors.append(f"{prefix}.species must be a non-empty string")
                    if not isinstance(rule_genes, list) or not rule_genes:
                        errors.append(f"{prefix}.genes must be a non-empty list")
                        continue
                    for gene in rule_genes:
                        if not isinstance(gene, str) or not gene:
                            errors.append(f"{prefix}.genes contains an invalid name")
                        elif gene.lower() not in genes:
                            errors.append(f"{prefix} references unknown gene: {gene}")
                    require = rule.get("require", [])
                    if not isinstance(require, list):
                        errors.append(f"{prefix}.require must be a list")
                    else:
                        for gene in require:
                            if not isinstance(gene, str) or not gene:
                                errors.append(f"{prefix}.require contains an invalid name")
                            elif gene.lower() not in {str(g).lower() for g in rule_genes}:
                                errors.append(
                                    f"{prefix}.require references gene not in genes: {gene}"
                                )
                    exclude_unless = rule.get("exclude_genes_unless", [])
                    if not isinstance(exclude_unless, list):
                        errors.append(f"{prefix}.exclude_genes_unless must be a list")
                    else:
                        for gene in exclude_unless:
                            if not isinstance(gene, str) or not gene:
                                errors.append(
                                    f"{prefix}.exclude_genes_unless contains an invalid name"
                                )
                            elif gene.lower() not in {str(g).lower() for g in rule_genes}:
                                errors.append(
                                    f"{prefix}.exclude_genes_unless references gene not in"
                                    f" genes: {gene}"
                                )

        if not errors and not genes:
            errors.append("markers.fasta contains no marker sequences")
        if not errors and not rules:
            errors.append("marker_rules.yaml contains no rules")
        return errors

    def to_dict(self) -> dict[str, Any]:
        return {
            "schema": MARKER_DB_SCHEMA,
            "name": self.name,
            "description": self.description,
            "version": self.version,
            "path": str(self.root),
            "fasta": str(self.fasta),
            "rules": str(self.rules),
            "custom": self.custom,
        }


def gene_from_seqid(seqid: str) -> str:
    """Gene token from a marker FASTA header.

    Supports the gspec-style pipe format (``gside|db=..|gene=..``) and the
    legacy ``markers~~~<gene>~~~<acc>`` triple-tilde format.
    """
    if seqid.startswith("gside|") or "|" in seqid.split()[0]:
        for field in seqid.split("|"):
            if field.startswith("gene="):
                return field[len("gene=") :]
        parts = seqid.split(None, 1)
        return parts[0] if parts else seqid
    parts = seqid.split("~~~")
    if len(parts) >= 2:
        return parts[1]
    first = seqid.split(None, 1)
    return first[0] if first else seqid


def _content_version(fasta: Path, rules: Path) -> str:
    digest = hashlib.sha256()
    for path in (fasta, rules):
        try:
            digest.update(path.read_bytes())
        except OSError:
            return "unknown"
    return digest.hexdigest()[:8]


def resolve_marker_db(path: str | Path | None = None) -> MarkerDatabase | None:
    """Resolve an explicit path or ``$GSIDE_MARKER_DB``; None means bundled."""
    value = path or os.environ.get("GSIDE_MARKER_DB", "").strip() or None
    if value is None:
        return None
    return MarkerDatabase.from_path(value)


def default_marker_db(path: str | Path | None = None) -> MarkerDatabase:
    """Return an explicit/custom DB or the bundled ``D1_marker``."""
    resolved = resolve_marker_db(path)
    if resolved is not None:
        return resolved
    from gside.config import SPECIES_DB_DIR

    d1_default = SPECIES_DB_DIR / "D1_marker" / "default"
    # Fresh installs have an empty root and upgrades may leave an older
    # materialized seed; materialize/refresh the bundled D1_marker copy before
    # reading it so marker mode works before any `gside db setup`.
    from gside.db import ensure_marker_seed

    ensure_marker_seed(SPECIES_DB_DIR)
    db = MarkerDatabase.from_path(d1_default)
    return MarkerDatabase(
        root=db.root,
        fasta=db.fasta,
        rules=db.rules,
        name=DEFAULT_MARKER_NAME,
        description="Bundled gside marker database",
        version=db.version,
        metadata=db.metadata,
        custom=False,
    )


__all__ = [
    "MARKER_DB_SCHEMA",
    "MarkerDatabase",
    "default_marker_db",
    "resolve_marker_db",
]
