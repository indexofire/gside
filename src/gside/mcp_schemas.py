"""MCP tools/list declarations: names, descriptions, inputSchemas (protocol: gside.mcp).

Pure data — the roster mirrors the handler map in :mod:`gside.mcp_tools`.
Descriptions are wire-visible wording; treat any edit like a schema change.
MODES/TIERS come from :mod:`gside.cli` so the wire enums can never drift from
the CLI surface.
"""

from __future__ import annotations

from gside.cli import MODES, TIERS

_FILES: dict[str, object] = {"type": "array", "items": {"type": "string"}}
_STR: dict[str, object] = {"type": "string"}
_FORMAT: dict[str, object] = {
    "type": "string",
    "enum": ["table", "tsv", "csv", "json"],
    "default": "json",
}


def _tool_entry(
    name: str,
    description: str,
    properties: dict[str, object] | None = None,
    required: list[str] | None = None,
) -> dict[str, object]:
    schema = {"type": "object", "properties": properties or {}, "required": required or []}
    return {"name": name, "description": description, "inputSchema": schema}


TOOLS: list[dict[str, object]] = [
    _tool_entry(
        "species",
        "Identify species from FASTA assemblies or FASTQ reads (paired R1/R2"
        " mates auto-group into one sample) with multi-layer methods"
        " (marker/ani/mash/sourmash/gtdbtk), arbitration, and confidence.",
        dict(
            contigs=_FILES,
            mode={"type": "string", "enum": list(MODES), "default": "marker"},
            db_dir=_STR,
            threads={"type": "integer", "minimum": 1, "default": 4},
        ),
        ["contigs"],
    ),
    _tool_entry(
        "db_status",
        "Check database readiness status. Returns JSON with per-layer ready/path info"
        " plus the effective database root and its source (env/xdg/custom).",
        dict(format=_FORMAT),
    ),
    _tool_entry(
        "db_list",
        "List databases per identification layer (the -d [LAYER:]NAME view),"
        " plus installable layer metadata. Returns JSON.",
        dict(format=_FORMAT),
    ),
    _tool_entry(
        "db_setup",
        "Install or update a database layer. Progress on stderr; result JSON on return.",
        dict(tier={"type": "string", "enum": list(TIERS)}, source=_STR),
        ["tier"],
    ),
]
