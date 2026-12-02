"""Canonical serialisation helpers.

Principle §1.4: the same input must regenerate a byte-identical artefact. That is a
property of *how we write files*, not just of what we compute, so every artefact in the
pipeline goes through this module.

Rules enforced here:
  * LF newlines on every platform (Windows default would be CRLF).
  * UTF-8, no BOM.
  * Sorted JSON keys, fixed indent.
  * One float format everywhere (``repr`` of a float differs across platforms/versions
    in the last digit; a fixed format does not).
  * Explicit column order for tables; never the dict/DataFrame insertion order.
"""

from __future__ import annotations

import hashlib
import json
import os
import tempfile
from collections.abc import Iterable, Sequence
from pathlib import Path
from typing import Any

NEWLINE = "\n"
ENCODING = "utf-8"
DEFAULT_FLOAT_FORMAT = "%.6g"


def format_value(value: Any, float_format: str = DEFAULT_FLOAT_FORMAT) -> str:
    """Render a scalar for a text artefact, deterministically."""
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if isinstance(value, float):
        if value != value:  # NaN
            return "NA"
        return float_format % value
    return str(value)


def canonical_json(obj: Any) -> str:
    """JSON with sorted keys and a trailing newline. Stable across runs and platforms."""
    return json.dumps(obj, sort_keys=True, indent=2, ensure_ascii=False) + NEWLINE


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def sha256_text(text: str) -> str:
    return sha256_bytes(text.encode(ENCODING))


def sha256_file(path: Path, chunk_size: int = 1 << 20) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        while chunk := handle.read(chunk_size):
            digest.update(chunk)
    return digest.hexdigest()


def write_text_atomic(path: Path, text: str) -> str:
    """Write text with LF endings via a temp file + atomic replace.

    Atomicity matters because a half-written cache file that *looks* present is worse
    than one that is absent. Returns the SHA256 of the bytes written.
    """
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    data = text.encode(ENCODING)
    fd, tmp_name = tempfile.mkstemp(dir=str(path.parent), suffix=".tmp")
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(data)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp_name, path)
    except BaseException:
        Path(tmp_name).unlink(missing_ok=True)
        raise
    return sha256_bytes(data)


def render_tsv(
    rows: Iterable[Sequence[Any]],
    columns: Sequence[str],
    float_format: str = DEFAULT_FLOAT_FORMAT,
) -> str:
    """Render rows as TSV with an explicit, fixed column order.

    Rows must already be sorted by the caller: sorting is a domain decision (which key
    order is meaningful?) and is not guessed here.
    """
    out = [NEWLINE.join(["\t".join(columns)])]
    body = []
    for row in rows:
        if len(row) != len(columns):
            raise ValueError(
                f"row has {len(row)} fields but {len(columns)} columns were declared"
            )
        body.append("\t".join(format_value(v, float_format) for v in row))
    if body:
        out.extend(body)
    return NEWLINE.join(out) + NEWLINE


def write_tsv_atomic(
    path: Path,
    rows: Iterable[Sequence[Any]],
    columns: Sequence[str],
    float_format: str = DEFAULT_FLOAT_FORMAT,
) -> str:
    return write_text_atomic(path, render_tsv(rows, columns, float_format))
