"""Content identities for safe quantification reuse, independent of file paths."""

from __future__ import annotations

import hashlib
import json
import os
import re
import stat
from collections.abc import MutableMapping, Sequence
from pathlib import Path, PurePosixPath
from typing import Any

from amalgkit.runtime_utils import validate_run_id

PROVENANCE_KEY = "amalgkit_quant_inputs"
VerifiedFastqs = dict[str, tuple[tuple[int, ...], dict[str, Any]]]


def load_verified_fastq_proof(path: str, getfastq_dir: str) -> VerifiedFastqs:
    """Read a private, invocation-local receipt from a trusted workflow producer."""
    with os.fdopen(os.open(path, os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK), encoding="utf-8") as handle:
        info = os.fstat(handle.fileno())
        if not stat.S_ISREG(info.st_mode) or info.st_uid != os.getuid() or info.st_mode & 0o077:
            raise ValueError("Verified FASTQ proof must be a private regular file owned by the current user.")
        payload = json.load(handle)
    if (
        not isinstance(payload, dict)
        or payload.get("schema_version") != 1
        or not isinstance(payload.get("files"), list)
    ):
        raise ValueError("Invalid verified FASTQ proof.")
    root = Path(getfastq_dir).resolve(strict=True)
    result: VerifiedFastqs = {}
    for entry in payload["files"]:
        if (
            not isinstance(entry, dict)
            or set(entry) != {"path", "sha256", "stat"}
            or not isinstance(entry["path"], str)
        ):
            raise ValueError("Invalid verified FASTQ proof entry.")
        relative = PurePosixPath(entry["path"])
        if (
            relative.is_absolute()
            or len(relative.parts) != 2
            or ".." in relative.parts
            or not relative.name.endswith(".amalgkit.fastq.gz")
        ):
            raise ValueError(f"Unsafe FASTQ proof path: {relative}")
        filename = str(root / relative)
        signature = entry["stat"]
        digest = entry["sha256"]
        if (
            filename in result
            or not isinstance(signature, list)
            or len(signature) != 5
            or any(type(value) is not int for value in signature)
            or signature[2] <= 0
            or not isinstance(digest, str)
            or re.fullmatch(r"[a-f0-9]{64}", digest) is None
        ):
            raise ValueError(f"Invalid FASTQ proof identity: {relative}")
        result[filename] = tuple(signature), {"size": signature[2], "sha256": digest}
    return result


def file_identity(
    path: str,
    cache: MutableMapping[Any, Any],
    verified_fastqs: VerifiedFastqs | None = None,
) -> dict[str, Any]:
    """Hash each unchanged file once per invocation; detect concurrent writes."""

    def signature() -> tuple[int, ...]:
        stat = os.stat(path)
        return (stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns)

    before = signature()
    canonical_path = os.path.realpath(path)
    if verified_fastqs is not None:
        proved = verified_fastqs.get(canonical_path)
        if proved is None or proved[0] != before:
            raise ValueError(f"FASTQ differs from the verified proof: {path}")
        return dict(proved[1])
    key = (canonical_path, before)
    if key not in cache:
        with open(path, "rb") as handle:
            digest = hashlib.file_digest(handle, "sha256")
        if signature() != before:
            raise ValueError(f"Quant input changed while fingerprinting: {path}")
        cache[key] = {"size": before[2], "sha256": digest.hexdigest()}
    return dict(cache[key])


def build_quant_provenance(
    run_id: str,
    index: str,
    inputs: Sequence[str],
    cache: MutableMapping[Any, Any],
    verified_fastqs: VerifiedFastqs | None = None,
) -> dict[str, Any]:
    return {
        "schema_version": 1,
        "run": run_id,
        "index": file_identity(index, cache),
        "inputs": [{"name": os.path.basename(path), **file_identity(path, cache, verified_fastqs)} for path in inputs],
    }


def validate_quant_provenance(value: Any) -> str:
    if not isinstance(value, dict) or value.get("schema_version") != 1 or not isinstance(value.get("run"), str):
        return "Invalid quant input provenance."
    try:
        if validate_run_id(value["run"]) != value["run"]:
            return "Invalid quant run identity."
    except ValueError:
        return "Invalid quant run identity."
    inputs = value.get("inputs")
    if not isinstance(inputs, list) or len(inputs) not in {1, 2}:
        return "Invalid quant FASTQ provenance."
    names = []
    for entry in inputs:
        if not isinstance(entry, dict):
            return "Invalid quant FASTQ provenance."
        name = entry.get("name")
        if not isinstance(name, str) or os.path.basename(name) != name or "/" in name or "\\" in name:
            return "Invalid quant FASTQ name provenance."
        suffix = name.removeprefix(value["run"])
        if suffix == name or not suffix.startswith((".", "_1.", "_2.")) or not name.endswith((".fastq", ".fastq.gz")):
            return "Invalid quant FASTQ name provenance."
        names.append(name)
    if len(set(names)) != len(names):
        return "Duplicate quant FASTQ name provenance."
    for identity in [value.get("index"), *inputs]:
        if not isinstance(identity, dict):
            return "Invalid quant file identity."
        digest = identity.get("sha256")
        size = identity.get("size")
        if not isinstance(size, int) or isinstance(size, bool) or size < 0:
            return "Invalid quant file size provenance."
        if not isinstance(digest, str) or len(digest) != 64 or any(c not in "0123456789abcdef" for c in digest):
            return "Invalid quant content digest provenance."
    return ""
