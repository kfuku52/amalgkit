"""Shared, streaming validation for files exchanged between workflows."""

from __future__ import annotations

import json
import math
import os
from collections.abc import Generator, Iterable, Sequence
from contextlib import closing
from io import StringIO
from typing import Any

import numpy
import pandas
from amalgkit.fragment_length import PROVENANCE_KEY, validate_fragment_provenance
from amalgkit.quant_provenance import PROVENANCE_KEY as INPUT_PROVENANCE_KEY, validate_quant_provenance

from amalgkit.identifier_validation import TargetIdTracker
from amalgkit.table_io import read_identifier_tsv as read_identifier_tsv

QUANT_ABUNDANCE_REQUIRED_COLUMNS = (
    "target_id",
    "length",
    "eff_length",
    "est_counts",
    "tpm",
)
QUANT_ABUNDANCE_NUMERIC_COLUMNS = ("length", "eff_length", "est_counts", "tpm")
BUSCO_REQUIRED_COLUMNS = (
    "busco_id",
    "status",
    "sequence",
    "score",
    "length",
    "orthodb_url",
    "description",
)


def validate_table_frame(
    frame: pandas.DataFrame,
    required_columns: Sequence[str],
    context: str,
    *,
    require_data_rows: bool = True,
    numeric_nonnegative_columns: Iterable[str] = (),
) -> str:
    """Validate already-loaded rows without reading a file a second time."""
    missing = [column for column in required_columns if column not in frame.columns]
    if missing:
        return f"Missing required column(s) in {context}: {', '.join(missing)}"
    if require_data_rows and frame.empty:
        return f"{context} did not contain any data rows."
    if "target_id" in frame.columns:
        ids = frame["target_id"].fillna("").astype(str).str.strip()
        error = _validate_normalized_target_ids(ids, context)
        if error:
            return error
    return _validate_nonnegative_columns(frame, numeric_nonnegative_columns, context)


def _validate_normalized_target_ids(ids: pandas.Series, context: str) -> str:
    if ids.eq("").any():
        return f"{context} contains missing target_id values."
    duplicates = ids.loc[ids.duplicated()]
    if not duplicates.empty:
        return f"{context} contains duplicate target_id values: {', '.join(sorted(set(duplicates))[:5])}."
    return ""


def _validate_nonnegative_columns(frame: pandas.DataFrame, columns: Iterable[str], context: str) -> str:
    for column in columns:
        values = pandas.to_numeric(frame[column], errors="coerce").to_numpy(dtype=float)
        if not numpy.isfinite(values).all():
            return f'{context} contains non-finite values in "{column}".'
        if (values < 0).any():
            return f'{context} contains negative values in "{column}".'
    return ""


def _check_quant_columns(header: Sequence[str], columns: Sequence[str]) -> None:
    # pandas renames duplicate headers before usecols selects the first match.
    duplicates = [column for column in columns if header.count(column) > 1]
    if duplicates:
        raise ValueError(f"duplicate column names: {', '.join(duplicates)}.")


def _selects_full_header(header: Sequence[str], columns: Sequence[str]) -> bool:
    # Even an all-column usecols list can make pandas silently drop surplus fields.
    return len(header) == len(columns) and set(header) == set(columns)


def _target_table_converters(first_column: str) -> dict[int | str, type[str] | None]:
    # Named converters take precedence over positions. Keep normal inference for
    # the first declared column unless it is target_id. An implicit index then
    # stays lexical even when consecutive integers would form a RangeIndex.
    return {0: str, first_column: None, "target_id": str}


def _reject_implicit_index(frame: pandas.DataFrame, context: str) -> None:
    if not isinstance(frame.index, pandas.RangeIndex):
        raise ValueError(f"{context} contains more fields than its header.")


def read_quant_abundance(
    path: str,
    value_columns: Sequence[str],
    context: str,
    *,
    expected_target_ids: numpy.ndarray | None = None,
    target_id_mismatch: str | None = None,
) -> pandas.DataFrame:
    """Read quant columns and check IDs against a validated first table if supplied."""
    columns = ["target_id", *value_columns]
    try:
        header = _read_table_header(path).iloc[0].tolist()
        _check_quant_columns(header, columns)
        full_header = _selects_full_header(header, columns)
        # The C parser can also truncate the first row of each internal batch.
        frame = pandas.read_csv(
            path,
            sep="\t",
            converters=_target_table_converters(header[0]),
            usecols=None if full_header else columns,
            low_memory=not full_header,
        )
    except Exception as exc:
        raise ValueError(f"Failed to read {context}: {exc}") from exc
    _reject_implicit_index(frame, context)
    if frame.empty:
        raise ValueError(f"{context} did not contain any data rows.")
    ids = frame["target_id"].str.strip()
    # Equal ordered IDs inherit the first table's nonempty and unique checks.
    matches = (
        expected_target_ids is not None
        and not ids.hasnans
        and numpy.array_equal(
            ids.to_numpy(copy=False),
            expected_target_ids,
        )
    )
    error = "" if matches else _validate_normalized_target_ids(ids.fillna(""), context)
    if not error:
        error = _validate_nonnegative_columns(frame, value_columns, context)
    if error:
        raise ValueError(error)
    if expected_target_ids is not None and not matches:
        raise ValueError(target_id_mismatch or f"Mismatched target_id rows in {context}.")
    frame["target_id"] = ids
    return frame


def _read_table_header(path: str, *, comment: str | None = None, check_data_row: bool = False) -> pandas.DataFrame:
    # Reading the header as data preserves duplicate and blank column names.
    return pandas.read_csv(
        path, sep="\t", header=None, dtype=str, keep_default_na=False, comment=comment, nrows=2 if check_data_row else 1
    )


def _check_matrix_columns(columns: list[str], context: str) -> None:
    if any(not column.strip() for column in columns):
        raise ValueError(f"{context} contains an empty column name.")
    if len(columns) != len(set(columns)):
        raise ValueError(f"{context} contains duplicate column names.")


def read_count_matrix(path: str, *, allow_positional_id: bool = False) -> pandas.DataFrame:
    """Validate raw/CSTMM counts before any selection or transformation."""
    context = f"Count matrix {path}"
    header = _read_table_header(path).iloc[0].tolist()
    if allow_positional_id and "target_id" not in header:
        header[0] = "target_id"
    _check_matrix_columns(header, context)
    frame = pandas.read_csv(
        path, sep="\t", converters=_target_table_converters(header[0]), names=header, header=0, low_memory=False
    )
    _reject_implicit_index(frame, context)
    columns = [column for column in header if column != "target_id"]
    error = validate_table_frame(frame, ["target_id"], context, numeric_nonnegative_columns=columns)
    if error:
        raise ValueError(error)
    if not columns:
        raise ValueError(f"{context} did not contain any sample columns.")
    frame["target_id"] = frame["target_id"].str.strip()
    for column in columns:
        # The parser already loaded most sample columns as numbers. Avoid
        # replacing those columns or copying the matrix while setting its index.
        if not pandas.api.types.is_numeric_dtype(frame[column].dtype):
            frame[column] = pandas.to_numeric(frame[column], errors="raise")
    frame.index = pandas.Index(frame.pop("target_id"), name="target_id")
    return frame


def _full_table_chunks(
    path: str, context: str, chunk_size: int, first_column: str
) -> Generator[pandas.DataFrame, None, None]:
    # The C parser can drop surplus fields at the start of a new chunk.
    # Parse each bounded batch independently so an implicit index is visible.
    converters = _target_table_converters(first_column)

    def parse(lines: list[str]) -> pandas.DataFrame:
        frame = pandas.read_csv(StringIO("".join(lines)), sep="\t", converters=converters, low_memory=False)
        _reject_implicit_index(frame, context)
        return frame

    with open(path, encoding="utf-8-sig", newline="") as source:
        header = ""
        lines: list[str] = []
        quoted = False
        for line in source:
            if not lines and not line.strip():
                continue
            lines.append(line)
            # A quoted field may include newlines. Escaped quotes occur in pairs.
            if '"' in line:
                for field in line.split("\t"):
                    if (quoted or field.startswith('"')) and field.count('"') % 2:
                        quoted = not quoted
            if quoted:
                continue
            if not header:
                # A quoted sample name can span multiple physical lines too.
                header = "".join(lines)
                lines = [header]
            elif len(lines) > chunk_size:
                yield parse(lines)
                lines = [header]
        if len(lines) > 1:
            yield parse(lines)


class _TableValidationError(Exception):
    """Carry a validation message through cleanup so it can receive exception notes."""


def validate_nonempty_table(
    path: str,
    required_columns: Sequence[str],
    context: str,
    comment: str | None = None,
    require_data_rows: bool = True,
    require_non_target_columns: bool = False,
    numeric_nonnegative_columns: Iterable[str] | None = (),
    chunk_size: int = 10_000,
) -> str:
    """Return an error string for an invalid TSV, or an empty string if valid.

    Only the header and an optional first data row are loaded initially. Columns requiring
    row-level checks are then streamed in bounded chunks, so validation memory
    usage does not grow with an abundance matrix's row count.
    """
    try:
        preview = _read_table_header(path, comment=comment, check_data_row=require_data_rows)
        header = preview.iloc[0].tolist()
        is_quant = set(QUANT_ABUNDANCE_REQUIRED_COLUMNS).issubset(required_columns)
        if numeric_nonnegative_columns is None:
            _check_matrix_columns(header, context)
        elif is_quant:
            _check_quant_columns(header, QUANT_ABUNDANCE_REQUIRED_COLUMNS)
    except Exception as exc:
        return f"Failed to read {context}: {exc}"

    missing_columns = [column for column in required_columns if column not in header]
    if missing_columns:
        return "Missing required column(s) in {}: {}".format(context, ", ".join(missing_columns))
    if require_non_target_columns and len(header) <= len(required_columns):
        return "{} did not include any data columns beyond {}.".format(
            context,
            ", ".join(required_columns),
        )
    if require_data_rows and len(preview) < 2:
        return f"{context} did not contain any data rows."

    if numeric_nonnegative_columns is None:
        numeric_columns = [column for column in header if column != "target_id"]
    else:
        numeric_columns = [column for column in numeric_nonnegative_columns if column in header]
    scan_columns = list(numeric_columns)
    if "target_id" in header:
        scan_columns.append("target_id")
    if not scan_columns:
        return ""

    full_header = numeric_nonnegative_columns is None or (is_quant and _selects_full_header(header, scan_columns))
    saw_data_row = False
    try:
        if full_header and comment is None and os.fspath(path).endswith(".tsv") and chunk_size > 0:
            chunks = _full_table_chunks(path, context, chunk_size, header[0])
        else:
            chunks = pandas.read_csv(
                path,
                sep="\t",
                header=0,
                comment=comment,
                usecols=None if full_header else scan_columns,
                chunksize=chunk_size,
                low_memory=False,
                converters={"target_id": str},
            )
        with closing(chunks), TargetIdTracker() as seen_target_ids:
            for chunk in chunks:
                saw_data_row = saw_data_row or chunk.shape[0] > 0
                error = validate_table_frame(
                    chunk, (), context, require_data_rows=False, numeric_nonnegative_columns=numeric_columns
                )
                if error:
                    raise _TableValidationError(error)
                if "target_id" in chunk.columns:
                    target_ids = chunk["target_id"].fillna("").astype(str).str.strip()
                    duplicate_target_ids = seen_target_ids.add(target_ids.tolist())
                    if duplicate_target_ids:
                        duplicates = ", ".join(sorted(duplicate_target_ids)[:5])
                        raise _TableValidationError(f"{context} contains duplicate target_id values: {duplicates}.")
    except Exception as exc:
        message = str(exc) if isinstance(exc, _TableValidationError) else f"Failed to scan {context}: {exc}"
        return "\n".join([message, *getattr(exc, "__notes__", ())])

    if require_data_rows and not saw_data_row:
        return f"{context} did not contain any data rows."
    return ""


def validate_quant_run_info_json(path: str, *, expected_run: str | None = None) -> str:
    """Return an error string unless a quant run-info JSON is well formed."""
    _, error = read_quant_run_info_json(path, expected_run=expected_run)
    return error


def read_quant_run_info_json(path: str, *, expected_run: str | None = None) -> tuple[dict[str, Any] | None, str]:
    """Retain valid ownership evidence even if other fields fail validation."""
    try:
        with open(path, encoding="utf-8") as handle:
            payload = json.load(handle)
    except Exception as exc:
        return None, f"Failed to read quant run info JSON: {exc}"
    return _check_quant_run_info(payload, expected_run)


def validate_quant_run_info(payload: object, *, expected_run: str | None = None) -> str:
    _, error = _check_quant_run_info(payload, expected_run)
    return error


def _check_quant_run_info(payload: object, expected_run: str | None) -> tuple[dict[str, Any] | None, str]:
    if not isinstance(payload, dict):
        return None, "quant run info JSON must contain an object."
    if INPUT_PROVENANCE_KEY in payload:
        provenance = payload[INPUT_PROVENANCE_KEY]
        error = validate_quant_provenance(provenance)
        if error:
            return None, error
        run = provenance["run"]
        if expected_run is not None and run != expected_run:
            return payload, f"Quant provenance records run {run!r}, expected {expected_run!r}."
    return payload, _validate_quant_run_info_fields(payload)


def _validate_quant_run_info_fields(payload: dict[str, Any]) -> str:
    if "p_pseudoaligned" not in payload:
        return 'quant run info JSON is missing "p_pseudoaligned".'
    try:
        if isinstance(payload["p_pseudoaligned"], bool):
            raise ValueError
        value = float(payload["p_pseudoaligned"])
    except (TypeError, ValueError, OverflowError):
        return 'quant run info JSON has an invalid "p_pseudoaligned" value.'
    if not math.isfinite(value) or value < 0.0 or value > 100.0:
        return f'quant run info JSON has out-of-range "p_pseudoaligned": {value}'
    if PROVENANCE_KEY in payload:
        return validate_fragment_provenance(payload[PROVENANCE_KEY])
    return ""


def validate_quant_output_files(sra_id: str, output_dir: str) -> tuple[bool, str]:
    """Validate the abundance TSV and run-info JSON produced for one run."""
    _, error = inspect_quant_output_files(sra_id, output_dir)
    return not error, error


def inspect_quant_output_files(sra_id: str, output_dir: str) -> tuple[dict[str, Any] | None, str]:
    """Keep the recorded identity available to the producer even if the table is damaged."""
    abundance_path = os.path.join(output_dir, sra_id + "_abundance.tsv")
    run_info_path = os.path.join(output_dir, sra_id + "_run_info.json")
    if not os.path.isfile(run_info_path) or os.path.getsize(run_info_path) <= 0:
        return None, f"Missing or empty quant run-info JSON: {run_info_path}"
    info, error = read_quant_run_info_json(run_info_path, expected_run=sra_id)
    if error:
        return info, error
    if not os.path.isfile(abundance_path) or os.path.getsize(abundance_path) <= 0:
        return info, f"Missing or empty quant abundance table: {abundance_path}"

    error = validate_nonempty_table(
        abundance_path,
        required_columns=QUANT_ABUNDANCE_REQUIRED_COLUMNS,
        context=f"quant abundance table {abundance_path}",
        numeric_nonnegative_columns=QUANT_ABUNDANCE_NUMERIC_COLUMNS,
    )
    return info, error
