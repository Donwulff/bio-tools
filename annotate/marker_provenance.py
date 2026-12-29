"""Versioned marker-definition hashes and status-table provenance, not authentication."""
from __future__ import annotations

import hashlib
import json
import os
from pathlib import Path
import re
import tempfile

from marker_schema import OUTPUT_COLUMNS, V1_COLUMNS
from allele_depth import AD_POLICY


V1_RESOLVER_SCHEMA = "bio-tools.marker-resolution/v1"
RESOLVER_SCHEMA = "bio-tools.marker-resolution/v2"
RESOLVER_COLUMNS = {V1_RESOLVER_SCHEMA: V1_COLUMNS, RESOLVER_SCHEMA: OUTPUT_COLUMNS}
COMPARISON_SCHEMA = "bio-tools.marker-comparison/v2"
DEFINITION_SCHEMA = "bio-tools.marker-definitions/v1"
DEFINITION_COLUMNS = OUTPUT_COLUMNS[:8]


def json_line(value):
    return (json.dumps(value, ensure_ascii=True, separators=(",", ":")) + "\n").encode("ascii")


class PanelHash:
    """Streaming, order-sensitive hash of the first eight status columns; duplicates count."""
    def __init__(self):
        self.digest = hashlib.sha256(json_line([DEFINITION_SCHEMA, list(DEFINITION_COLUMNS)]))
        self.rows = 0

    def add(self, row):
        if len(row) < len(DEFINITION_COLUMNS) or any(not isinstance(v, str) for v in row[:8]):
            raise ValueError("marker definitions require eight string columns")
        self.digest.update(json_line(list(row[:8])))
        self.rows += 1

    def description(self):
        return {"schema": DEFINITION_SCHEMA, "columns": list(DEFINITION_COLUMNS),
                "rows": self.rows, "ordered_sha256": self.digest.hexdigest()}


def selected_panel(rows):
    """Hash definitions in comparison-key order, reusing the caller's validated keys."""
    panel = PanelHash()
    for key in sorted(rows):
        panel.add(rows[key])
    return {**panel.description(), "order": "lexicographic_comparison_key"}


def expected_panel(expected):
    digest = hashlib.sha256(json_line(["bio-tools.expected-states/v1", ["id", "status"]]))
    for marker, status in sorted(expected.items()):
        digest.update(json_line([marker, status]))
    return {"schema": "bio-tools.expected-states/v1", "rows": len(expected),
            "sorted_sha256": digest.hexdigest()}


def snapshot(path):
    st = Path(path).stat()
    return (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns, st.st_ctime_ns)


def assert_unchanged(path, identity):
    if snapshot(path) != identity:
        raise ValueError(f"file changed during provenance capture: {path}")


def fingerprint(path):
    """Hash raw bytes, including compressed representation, with common-mutation checks."""
    path = Path(path)
    identity = snapshot(path)
    digest = hashlib.sha256()
    size = 0
    with path.open("rb") as handle:
        while chunk := handle.read(1024 * 1024):
            digest.update(chunk)
            size += len(chunk)
    assert_unchanged(path, identity)
    if size != identity[2]:
        raise ValueError(f"file size changed while hashing: {path}")
    return {"path": str(path), "size_bytes": size, "sha256": digest.hexdigest()}


class DigestWriter:
    """Text writer hashing the exact UTF-8 bytes as they are emitted, without rereading."""
    def __init__(self, path):
        self.path = Path(path)
        self.digest = hashlib.sha256()
        self.size = 0

    def __enter__(self):
        self.handle = self.path.open("w", encoding="utf-8", newline="")
        return self

    def write(self, text):
        written = self.handle.write(text)
        data = text.encode("utf-8")
        self.digest.update(data)
        self.size += len(data)
        return written

    def __exit__(self, *exception):
        self.handle.close()

    def description(self):
        if not self.handle.closed:
            raise ValueError("close the output before recording its fingerprint")
        if self.path.stat().st_size != self.size:
            raise ValueError(f"output size changed during writing: {self.path}")
        return {"path": str(self.path), "size_bytes": self.size, "sha256": self.digest.hexdigest()}


def protect_outputs(outputs, inputs):
    """Never overwrite input files/companions, including aliases and existing hardlinks."""
    outputs, inputs = list(map(Path, outputs)), list(map(Path, inputs))
    for index, output in enumerate(outputs):
        if output.exists() and not output.is_file():
            raise ValueError(f"output path is not a file: {output}")
        for other in inputs + outputs[:index]:
            if output.resolve() == other.resolve() or (
                    output.exists() and other.exists() and output.samefile(other)):
                raise ValueError(f"output would overwrite an input or another output: {output}")


def write_json(path, data):
    """Publish one complete JSON file last; this is not multi-file atomic publication."""
    path = Path(path)
    temporary = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=path.parent,
                                         prefix=f".{path.name}.", suffix=".tmp", delete=False) as out:
            temporary = Path(out.name)
            json.dump(data, out, ensure_ascii=True, indent=2)
            out.write("\n")
        os.replace(temporary, path)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def companion_path(table):
    table = Path(table)
    suffix = ".marker_status.tsv"
    if table.name.endswith(suffix):
        return table.with_name(table.name[:-len(suffix)] + ".provenance.json")
    return None


def unique_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ValueError(f"duplicate provenance JSON key: {key}")
        result[key] = value
    return result


def valid_fingerprint(record):
    return (isinstance(record, dict) and isinstance(record.get("path"), str)
            and type(record.get("size_bytes")) is int and record["size_bytes"] >= 0
            and isinstance(record.get("sha256"), str)
            and re.fullmatch(r"[0-9a-f]{64}", record["sha256"]) is not None)


def same_bytes(record, actual):
    return valid_fingerprint(record) and all(record[k] == actual[k] for k in ("size_bytes", "sha256"))


def verify_companion(table, table_record, panel, column_counts, *, required=False):
    path = companion_path(table)
    if path is None or not (path.exists() or path.is_symlink()):
        if required:
            raise ValueError(f"resolver provenance required for {table}; preserve the .marker_status.tsv/.provenance.json pair")
        return {"state": "missing_legacy", "path": str(path) if path else None}
    if not path.is_file():
        raise ValueError(f"invalid resolver provenance path: {path}")
    before = snapshot(path)
    manifest_record = fingerprint(path)
    with path.open(encoding="utf-8") as handle:
        data = json.load(handle, object_pairs_hook=unique_object)
    assert_unchanged(path, before)
    if not isinstance(data, dict) or not isinstance(data.get("schema"), str) or data["schema"] not in RESOLVER_COLUMNS:
        raise ValueError(f"unsupported resolver provenance schema: {path}")
    columns = RESOLVER_COLUMNS[data["schema"]]
    if data["schema"] == RESOLVER_SCHEMA and data.get("allele_depth_policy") != AD_POLICY:
        raise ValueError(f"unsupported allele-depth provenance policy: {path}")
    binding = data.get("status_table")
    if not same_bytes(binding, table_record):
        raise ValueError(f"status table does not match resolver provenance: {table}")
    observed = data.get("panel")
    if (not isinstance(observed, dict) or type(observed.get("rows")) is not int
            or observed != panel or data.get("status_columns") != list(columns)
            or not column_counts.issubset({len(columns)})):
        raise ValueError(f"marker definitions/schema do not match resolver provenance: {table}")
    sources = data.get("marker_sources")
    if not isinstance(sources, list) or not sources or not all(valid_fingerprint(r) for r in sources):
        raise ValueError(f"invalid marker-source provenance: {path}")
    return {"state": "verified_table_binding", "manifest": manifest_record, "resolver": data}
