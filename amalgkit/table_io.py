"""TSV readers that keep identifiers lexical and measurements numeric."""

from __future__ import annotations

import os
from collections.abc import Iterator, Sequence
from typing import Any

import pandas


def _read_tsv(path: str | os.PathLike[str], **kwargs: Any) -> pandas.DataFrame:
    # Leave explicit indexes, partial reads and other parser modes to pandas.
    if (
        kwargs.get("header", "infer") not in ("infer", 0)
        or any(kwargs.get(key) is not None for key in ("names", "index_col", "usecols", "nrows", "chunksize"))
        or kwargs.get("iterator")
        or kwargs.get("skipfooter")
        or kwargs.get("engine") == "pyarrow"
    ):
        return pandas.read_csv(path, sep="\t", **kwargs)

    def read_checked(source: Any = path, **overrides: Any) -> pandas.DataFrame:
        frame = pandas.read_csv(source, sep="\t", **(kwargs | overrides))
        if not frame.empty and not isinstance(frame.index, pandas.RangeIndex):
            raise ValueError(f"TSV file {path} contains more fields than its header.")
        return frame

    # Only the standard identifier reader supplies named converters in this
    # mode. Custom parser options retain their original probe below.
    named = [key for key in (kwargs.get("converters") or {}) if isinstance(key, str)]
    if (
        named
        and isinstance(path, (str, os.PathLike))
        and "://" not in os.fspath(path)
        and kwargs.keys() <= {"converters", "header", "low_memory", "compression", "encoding"}
    ):
        # Infer compression from the path, then parse the same file we checked
        # even if the path is replaced between reads.
        filename = os.path.expanduser(os.fspath(path))
        if kwargs.get("compression", "infer") == "infer":
            kwargs["compression"] = pandas.io.common.infer_compression(filename, "infer")
        with open(filename, "rb") as source:
            # Read the header as data before pandas renames duplicates. Include
            # the first data row so surplus integers cannot hide in a RangeIndex.
            try:
                probe = read_checked(source, header=None, nrows=2, dtype=str, converters=None, na_filter=False)
            except pandas.errors.ParserError as exc:
                raise pandas.errors.ParserError(
                    f"TSV file {path} has malformed quoting or more fields than its header. {exc}"
                ) from exc
            header = probe.iloc[0].tolist()
            duplicates = [name for name in named if header.count(name) > 1]
            if duplicates:
                raise ValueError(f"TSV file {path} contains duplicate identifier columns: {', '.join(duplicates)}.")
            source.seek(0)
            return read_checked(source)

    # Consecutive surplus integers can form a RangeIndex. The C parser keeps
    # them lexical with dtype=str or a converter at position zero. Otherwise
    # probe just the first record, without replaying callbacks or iterators.
    lexical_first = kwargs.get("dtype") is str or 0 in kwargs.get("converters", {})
    skiprows = kwargs.get("skiprows")
    if (
        (not lexical_first or kwargs.get("engine") == "python")
        and isinstance(path, (str, os.PathLike))
        and not callable(skiprows)
        and not isinstance(skiprows, Iterator)
    ):
        read_checked(nrows=1, dtype=str, converters=None, parse_dates=False, na_values=None)
    return read_checked()


def read_identifier_tsv(
    path: str | os.PathLike[str],
    *,
    identifier_columns: Sequence[str | int] = (0,),
    index_col: str | int | None = None,
    **kwargs: Any,
) -> pandas.DataFrame:
    """Preserve leading zeroes and literal NA tokens only in identifier columns.

    Set the index *after* parsing: pandas otherwise applies its missing-value
    inference to index columns even when a converter was supplied. Numeric
    columns retain the usual numeric/NA parsing policy. Standard full reads
    of local tables reject duplicate headers for requested identifier names.
    """
    frame = _read_tsv(path, converters=dict.fromkeys(identifier_columns, str), **kwargs)
    if index_col is not None:
        label = frame.columns[index_col] if isinstance(index_col, int) else index_col
        frame = frame.set_index(label)
    return frame


def read_annotation_tsv(path: str | os.PathLike[str], **kwargs: Any) -> pandas.DataFrame:
    """Read lexical annotations; only empty cells, not literal NA IDs, are missing."""
    return _read_tsv(path, dtype=str, keep_default_na=False, na_values=[""], **kwargs)
