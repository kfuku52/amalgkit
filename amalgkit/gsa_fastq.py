"""Validated, reusable public GSA FASTQ inputs and paired spot-range extraction."""

import bz2
from contextlib import ExitStack, closing, contextmanager, nullcontext
import gzip
import hashlib
import io
import itertools
import json
import os
import re
import stat
import time
import urllib.parse
import zlib

import pandas

from amalgkit.fastq_utils import is_private_file_value, paired_fastq_header_status
from amalgkit.download_utils import (
    acquire_exclusive_lock,
    calculate_file_md5,
    resolve_download_dir,
    resolve_optional_download_concurrency_limit,
)
from amalgkit.fastq_download_integrity import validate_integrity_metadata
from amalgkit.output_utils import atomic_output_path
from amalgkit.parallel_utils import raise_task_failures, run_tasks_with_optional_threads
from amalgkit.runtime_utils import safe_join_component, validate_safe_path_component

CACHE_SCHEMA = 1


class GsaCorruptInputError(ValueError):
    def __init__(self, path, reason):
        self.path = path
        super().__init__("{}: {}".format(reason, path))


def is_gsa_row(row):
    return str(row.get("data_source", "")).strip().lower() == "gsa"


def _gsa_mask(frame):
    if "data_source" not in frame:
        return pandas.Series(False, index=frame.index)
    return frame["data_source"].fillna("").astype(str).str.strip().str.lower().eq("gsa")


def has_gsa_rows(frame):
    return bool(_gsa_mask(frame).any())


def all_gsa_rows(frame):
    return bool(_gsa_mask(frame).all())


def read_manifest(row):
    run = str(row["run"])
    if not re.fullmatch(r"CRR\d+", run):
        raise ValueError("GSA metadata requires a CRR Run accession: {}".format(run))
    if is_private_file_value(row.get("private_file", "")):
        raise ValueError("GSA public metadata cannot be marked private: {}".format(run))
    if str(row.get("lib_layout", "")).lower() not in {"single", "paired"}:
        raise ValueError("Unsupported GSA library layout for {}".format(run))
    instrument = str(row.get("instrument", "")) + " " + str(row.get("platform", ""))
    if re.search(r"pacbio|pacific biosciences|nanopore|\bONT\b", instrument, re.I):
        raise ValueError("GSA native FASTQ currently supports short-read data only: {}".format(run))
    try:
        files = json.loads(row["gsa_fastq_files"])
    except (KeyError, ValueError, TypeError) as exc:
        raise ValueError("Missing or invalid GSA FASTQ manifest for {}".format(run)) from exc
    if not isinstance(files, list) or not files:
        raise ValueError("Empty GSA FASTQ manifest for {}".format(run))
    groups: dict[int, set[int]] = {}
    filenames = set()
    for entry in files:
        if not isinstance(entry, dict):
            raise ValueError("Invalid GSA FASTQ file entry")
        validate_integrity_metadata(entry)
        name = entry.get("filename")
        if not isinstance(name, str):
            raise ValueError("GSA FASTQ filename must be a string")
        validate_safe_path_component(name, label="GSA FASTQ filename")
        if name in filenames or not re.search(r"\.(fastq|fq)(\.(gz|bz2))?$", name, re.I):
            raise ValueError("Duplicate or unsupported GSA FASTQ filename: {}".format(name))
        filenames.add(name)
        group, mate = entry.get("group"), entry.get("mate")
        if type(group) is not int or group < 0 or type(mate) is not int or mate not in {0, 1, 2}:
            raise ValueError("Invalid GSA file group/mate")
        if mate in groups.setdefault(group, set()):
            raise ValueError("Duplicate GSA file group/mate")
        groups[group].add(mate)
        sources = entry.get("sources")
        if not isinstance(sources, list) or not sources:
            raise ValueError("Missing GSA download source")
        for source in sources:
            url = urllib.parse.urlparse(source.get("url", ""))
            if (
                source.get("source_name") != "GSA"
                or url.scheme != "https"
                or url.hostname not in {"download.cncb.ac.cn", "download.big.ac.cn"}
                or url.username
                or url.password
                or url.port not in {None, 443}
                or run not in url.path.split("/")
                or urllib.parse.unquote(url.path.rsplit("/", 1)[-1]) != name
            ):
                raise ValueError("Invalid GSA FASTQ source for {}".format(run))
    expected = {1, 2} if str(row["lib_layout"]).lower() == "paired" else {0}
    if set(groups) != set(range(len(groups))) or any(mates != expected for mates in groups.values()):
        raise ValueError("Incomplete GSA FASTQ file groups for {}".format(run))
    return sorted(files, key=lambda entry: (entry["group"], entry["mate"]))


def manifest_fingerprint(row):
    manifest = {"schema": CACHE_SCHEMA, "layout": str(row["lib_layout"]).lower(), "files": read_manifest(row)}
    return hashlib.sha256(json.dumps(manifest, sort_keys=True, separators=(",", ":")).encode()).hexdigest()


def cache_directory(args, row):
    root = getattr(args, "prefetch_dir", None) or resolve_download_dir(args)
    for name in ("gsa", str(row["run"]), manifest_fingerprint(row)):
        root = safe_join_component(root, name, label="GSA cache component")
        if os.path.islink(root):
            raise ValueError("GSA cache directory must not be a symbolic link: {}".format(root))
        os.makedirs(root, exist_ok=True)
    return root


def _file_identity(path):
    item = os.stat(path, follow_symlinks=False)
    if not stat.S_ISREG(item.st_mode):
        raise ValueError("GSA cache payload must be a regular file: {}".format(path))
    return {"size": item.st_size, "mtime_ns": item.st_mtime_ns, "ctime_ns": item.st_ctime_ns}


def _open_fastq(path):
    if path.lower().endswith(".gz"):
        return gzip.open(path, "rb")
    if path.lower().endswith(".bz2"):
        return bz2.open(path, "rb")
    return open(path, "rb")


def _records(handle, label):
    try:
        while header := handle.readline():
            sequence, plus, quality = handle.readline(), handle.readline(), handle.readline()
            seq, qual = sequence.rstrip(b"\r\n"), quality.rstrip(b"\r\n")
            if (
                not header.startswith(b"@")
                or len(header.split(None, 1)[0]) <= 1
                or not plus.startswith(b"+")
                or not seq
                or len(seq) != len(qual)
                or not quality
            ):
                raise GsaCorruptInputError(label, "Malformed or truncated GSA FASTQ")
            # A missing final newline is harmless within one source file, but
            # would join its quality to the next group's header on extraction.
            yield (header, sequence, plus, quality if quality.endswith(b"\n") else quality + b"\n")
    except (OSError, EOFError, zlib.error) as exc:
        raise GsaCorruptInputError(label, "Invalid GSA FASTQ compression stream") from exc


def iter_spots(cache_dir, files, *, open_fastq=None):
    open_fastq = _open_fastq if open_fastq is None else open_fastq
    for _, entry_group in itertools.groupby(files, key=lambda entry: entry["group"]):
        entries = list(entry_group)
        with ExitStack() as stack:
            paths = [os.path.join(cache_dir, entry["filename"]) for entry in entries]
            streams = [_records(stack.enter_context(open_fastq(path)), path) for path in paths]
            for spot in itertools.zip_longest(*streams):
                if any(record is None for record in spot):
                    raise ValueError("GSA paired FASTQ record counts differ: {}".format(paths))
                if len(spot) == 2:
                    same_key, mates_consistent = paired_fastq_header_status(spot[0][0], spot[1][0])
                    if not same_key:
                        raise ValueError("GSA paired FASTQ read IDs/order differ: {}".format(paths))
                    if not mates_consistent:
                        raise ValueError("GSA FASTQ header contradicts its mate assignment: {}".format(paths))
                yield spot


def _validate_file_size(path, entry):
    identity = _file_identity(path)
    if identity["size"] <= 0:
        raise GsaCorruptInputError(path, "Empty GSA FASTQ file")
    if entry.get("expected_bytes") is not None and identity["size"] != entry["expected_bytes"]:
        raise GsaCorruptInputError(path, "GSA FASTQ byte count mismatch")


class _HashedInput(io.RawIOBase):
    def __init__(self, source, with_md5):
        self.source = source
        self.sha256 = hashlib.sha256()
        self.md5 = hashlib.md5(usedforsecurity=False) if with_md5 else None

    def readable(self):
        return True

    def readinto(self, buffer):
        size = self.source.readinto(buffer)
        if size:
            chunk = memoryview(buffer)[:size]
            self.sha256.update(chunk)
            if self.md5 is not None:
                self.md5.update(chunk)
        return size


def _open_fastq_stream(raw, path):
    if path.lower().endswith(".gz"):
        return gzip.GzipFile(fileobj=raw, mode="rb")
    if path.lower().endswith(".bz2"):
        return bz2.BZ2File(raw, mode="rb")
    return nullcontext(raw)


def _scan_inputs(directory, files):
    entries = {os.path.join(directory, item["filename"]): item for item in files}
    digests = {}
    identities = {}

    @contextmanager
    def open_verified_fastq(path):
        entry = entries[path]
        flags = os.O_RDONLY | os.O_NOFOLLOW | os.O_NONBLOCK
        with os.fdopen(os.open(path, flags), "rb") as handle:
            before = os.fstat(handle.fileno())
            if not stat.S_ISREG(before.st_mode):
                raise ValueError("GSA cache payload must be a regular file: {}".format(path))
            expected_size = entry.get("expected_bytes")
            if before.st_size <= 0 or (expected_size is not None and before.st_size != expected_size):
                raise GsaCorruptInputError(path, "GSA FASTQ byte count mismatch")
            expected_md5 = entry.get("expected_md5")
            hashed = _HashedInput(handle, expected_md5 is not None)
            with io.BufferedReader(hashed, buffer_size=1024**2) as stream:
                with _open_fastq_stream(stream, path) as reads:
                    yield reads
                # Some decoders stop at the last compressed member. The proof
                # covers the complete downloaded object, including any tail.
                while stream.read(1024**2):
                    pass
            after = os.stat(path, follow_symlinks=False)
            fields = ("st_dev", "st_ino", "st_size", "st_mtime_ns", "st_ctime_ns")
            if any(getattr(before, field) != getattr(after, field) for field in fields):
                raise OSError("GSA FASTQ changed during verification: {}".format(path))
            if hashed.md5 is not None and hashed.md5.hexdigest() != expected_md5:
                raise GsaCorruptInputError(path, "GSA FASTQ checksum mismatch")
            name = entry["filename"]
            digests[name] = hashed.sha256.hexdigest()
            identities[name] = {"size": before.st_size, "mtime_ns": before.st_mtime_ns, "ctime_ns": before.st_ctime_ns}

    spots, bases = 0, 0
    try:
        for spot in iter_spots(directory, files, open_fastq=open_verified_fastq):
            spots += 1
            bases += sum(len(record[1].rstrip(b"\r\n")) for record in spot)
    except GsaCorruptInputError:
        raise
    except ValueError:
        # A mate-pair error may be the first symptom of a corrupted upload.
        # Check the provider's MD5 so recovery still targets the affected file.
        for path, entry in entries.items():
            expected_md5 = entry.get("expected_md5")
            if expected_md5 is not None and calculate_file_md5(path) != expected_md5:
                raise GsaCorruptInputError(path, "GSA FASTQ checksum mismatch") from None
        raise
    if not spots or not bases:
        raise ValueError("GSA Run contains no FASTQ records")
    fingerprint = hashlib.sha256(json.dumps(digests, sort_keys=True).encode()).hexdigest()
    stats = {
        "total_spots": spots,
        "total_bases": bases,
        "spot_length": bases / spots,
        "read_count_status": "measured",
        "gsa_input_fingerprint": fingerprint,
    }
    return stats, identities


def _read_cached_stats(directory, files):
    path = os.path.join(directory, "validated.json")
    if not os.path.exists(path):
        return None
    _file_identity(path)
    try:
        with open(path) as handle:
            result = json.load(handle)
        identities = {entry["filename"]: _file_identity(os.path.join(directory, entry["filename"])) for entry in files}
        if result["schema"] != CACHE_SCHEMA or result["files"] != identities:
            return None
        stats = result["stats"]
        if not re.fullmatch(r"[0-9a-f]{64}", str(stats.get("gsa_input_fingerprint", ""))):
            return None
        for key in ("total_spots", "total_bases", "spot_length"):
            if not isinstance(stats[key], (int, float)) or not 0 < stats[key] < float("inf"):
                return None
        return stats
    except (OSError, KeyError, TypeError, ValueError):
        return None


def prepare_run(args, row, download, *, cache_only=False, max_file_workers=1):
    """Download and validate once under a cache lock; retain originals for round 2."""
    files = read_manifest(row)
    directory = cache_directory(args, row)
    with acquire_exclusive_lock(os.path.join(directory, "input.lock"), lock_label="GSA original FASTQ"):
        cached = _read_cached_stats(directory, files)
        if cached is not None:
            print("Validated GSA input cache: {}".format(row["run"]), flush=True)
            return cached
        if cache_only:
            raise ValueError("GSA input must be prefetched again: {}".format(row["run"]))
        entries = {os.path.join(directory, entry["filename"]): entry for entry in files}
        retried_files = set()

        def discard_corrupt(error):
            filename = error.path.removesuffix(".part")
            if filename not in entries:
                raise error
            _file_identity(error.path)
            os.remove(error.path)
            if filename in retried_files:
                raise error
            retried_files.add(filename)
            print("Corrupt GSA FASTQ; retrying the affected file once: {}".format(error.path), flush=True)

        def fetch(path):
            entry = entries[path]
            partial = path + ".part"
            for candidate in (path, partial):
                if os.path.lexists(candidate):
                    _file_identity(candidate)
            if os.path.exists(path):
                return
            while True:
                if not download(
                    sra_id=row["run"],
                    source_candidates=entry["sources"],
                    output_path=partial,
                    args=args,
                    artifact_label="GSA original FASTQ",
                    resume_existing=True,
                ):
                    raise OSError("GSA FASTQ download failed: {}".format(row["run"]))
                try:
                    _validate_file_size(partial, entry)
                except GsaCorruptInputError as exc:
                    discard_corrupt(exc)
                    continue
                os.replace(partial, path)
                return

        if max_file_workers > 1 and len(entries) > 1:
            _, failures = run_tasks_with_optional_threads(entries, fetch, max_workers=max_file_workers)
            if len(failures) == 1:
                raise failures[0][1]
            if failures:
                names = ", ".join(os.path.basename(path) for path, _ in failures)
                raise_task_failures(
                    failures, f"GSA FASTQ download failed for {row['run']}: {names}", error_type=OSError
                )
        else:
            for path in entries:
                fetch(path)

        while True:
            try:
                stats, identities = _scan_inputs(directory, files)
                break
            except GsaCorruptInputError as exc:
                discard_corrupt(exc)
                fetch(exc.path.removesuffix(".part"))
        result = {"schema": CACHE_SCHEMA, "stats": stats, "files": identities}
        with atomic_output_path(os.path.join(directory, "validated.json")) as temporary:
            with open(temporary, "w") as handle:
                json.dump(result, handle, sort_keys=True)
        return stats


def prepare_gsa_metadata(args, metadata, download, *, max_workers=1, cache_only=False):
    """Resolve true input sizes before getfastq allocates its base budget."""
    if "data_source" not in metadata.df.columns:
        return metadata
    for key in ("total_spots", "total_bases", "spot_length"):
        # Provider metadata leaves counts blank. Coerce before assigning numbers
        # to avoid object/string dtype differences across supported pandas.
        metadata.df[key] = pandas.to_numeric(metadata.df[key], errors="coerce")
    metadata.df["gsa_input_seconds"] = pandas.to_numeric(
        metadata.df.get("gsa_input_seconds", pandas.Series(index=metadata.df.index, dtype=float)), errors="coerce"
    ).astype(float)
    rows = dict(metadata.df.loc[_gsa_mask(metadata.df)].iterrows())
    download_limit = resolve_optional_download_concurrency_limit(args, "gsa_download_max_concurrency")
    workers = min(max_workers, download_limit) if download_limit else max_workers
    parallel_runs = workers > 1 and len(rows) > 1
    file_workers = 1
    if not parallel_runs and not cache_only:
        worker_budget = getattr(args, "threads", 1)
        file_workers = min(worker_budget, download_limit) if download_limit else worker_budget

    def prepare(index):
        started = time.perf_counter()
        stats = prepare_run(args, rows[index], download, cache_only=cache_only, max_file_workers=file_workers)
        seconds = time.perf_counter() - started
        print(
            "Prepared GSA input {}: {:,} spots, {:,} bp; {:.1f} sec (download/cache and validation).".format(
                rows[index]["run"], stats["total_spots"], stats["total_bases"], seconds
            ),
            flush=True,
        )
        return stats, seconds

    if parallel_runs:
        results, failures = run_tasks_with_optional_threads(rows, prepare, max_workers=workers)
        failed_runs = ", ".join(str(rows[index]["run"]) for index, _ in failures)
        raise_task_failures(failures, f"GSA input preparation failed for: {failed_runs}", error_type=OSError)
    else:
        results = {index: prepare(index) for index in rows}
    for index in rows:
        stats, seconds = results[index]
        for key, value in stats.items():
            if key not in metadata.df:
                metadata.df[key] = ""
            metadata.df.at[index, key] = value
        metadata.df.at[index, "gsa_input_seconds"] = seconds
    return metadata


def _require_validated_cache(row, directory, files):
    cached = _read_cached_stats(directory, files)
    if cached is None:
        raise ValueError("GSA input cache changed or has not been validated: {}".format(row["run"]))
    if row.get("gsa_input_fingerprint") != cached["gsa_input_fingerprint"]:
        raise ValueError("GSA input cache does not match the measured input fingerprint: {}".format(row["run"]))


@contextmanager
def open_validated_spots(args, row):
    """Hold the input lock while streaming every group from the measured cache."""
    directory = cache_directory(args, row)
    with acquire_exclusive_lock(os.path.join(directory, "input.lock"), lock_label="GSA original FASTQ"):
        files = read_manifest(row)
        _require_validated_cache(row, directory, files)
        with closing(iter_spots(directory, files)) as spots:
            yield spots


def extract_run(args, row, work_dir, start, end, return_stats=False):
    directory = cache_directory(args, row)
    with acquire_exclusive_lock(os.path.join(directory, "input.lock"), lock_label="GSA original FASTQ"):
        return _extract_run_locked(args, row, work_dir, start, end, return_stats=return_stats)


def _extract_run_locked(args, row, work_dir, start, end, return_stats=False):
    files = read_manifest(row)
    directory = cache_directory(args, row)
    _require_validated_cache(row, directory, files)
    start, end = int(start), int(end)
    if start < 1 or end < start:
        raise ValueError("Invalid GSA spot range")
    paired = str(row["lib_layout"]).lower() == "paired"
    paths = [
        os.path.join(work_dir, str(row["run"]) + suffix + ".fastq.gz") for suffix in (["_1", "_2"] if paired else [""])
    ]
    spots, bases, dumped_spots, dumped_bases = 0, 0, 0, 0
    min_length = int(getattr(args, "min_read_length", 0))
    if min_length < 0:
        raise ValueError("--min_read_length must be >= 0.")
    with ExitStack() as stack:
        outputs = [
            stack.enter_context(gzip.open(stack.enter_context(atomic_output_path(path)), "wb", compresslevel=1))
            for path in paths
        ]
        for number, spot in enumerate(iter_spots(directory, files), 1):
            if number < start:
                continue
            if number > end:
                break
            lengths = [len(record[1].rstrip(b"\r\n")) for record in spot]
            dumped_spots += 1
            dumped_bases += sum(lengths)
            if any(length < min_length for length in lengths):
                continue
            for output, record in zip(outputs, spot, strict=True):
                output.writelines(record)
                bases += len(record[1].rstrip(b"\r\n"))
            spots += 1
        if dumped_spots != end - start + 1:
            raise ValueError("Requested GSA spot range exceeds validated input")
    if return_stats:
        return {
            "num_dumped": dumped_spots,
            "num_written": spots,
            "num_rejected": dumped_spots - spots,
            "bp_dumped": dumped_bases,
            "bp_written": bases,
            "bp_rejected": dumped_bases - bases,
        }
    return spots, bases
