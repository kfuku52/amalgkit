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

    def read_checked(**overrides: Any) -> pandas.DataFrame:
        frame = pandas.read_csv(path, sep="\t", **(kwargs | overrides))
        if not frame.empty and not isinstance(frame.index, pandas.RangeIndex):
            raise ValueError(f"TSV file {path} contains more fields than its header.")
        return frame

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
    columns retain the usual numeric/NA parsing policy.
    """
    frame = _read_tsv(path, converters=dict.fromkeys(identifier_columns, str), **kwargs)
    if index_col is not None:
        label = frame.columns[index_col] if isinstance(index_col, int) else index_col
        frame = frame.set_index(label)
    return frame


def read_annotation_tsv(path: str | os.PathLike[str], **kwargs: Any) -> pandas.DataFrame:
    """Read lexical annotations; only empty cells, not literal NA IDs, are missing."""
    return _read_tsv(path, dtype=str, keep_default_na=False, na_values=[""], **kwargs)
