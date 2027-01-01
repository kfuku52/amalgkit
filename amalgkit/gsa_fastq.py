"""Validated, reusable public GSA FASTQ inputs and paired spot-range extraction."""

import bz2
from contextlib import ExitStack, closing, contextmanager, nullcontext
from dataclasses import dataclass, field
import gzip
import hashlib
import io
import itertools
import json
import os
import re
import stat
import sys
import time
import urllib.parse
import zlib

import pandas

from amalgkit.fastq_utils import is_private_file_value, paired_fastq_header_status
from amalgkit.download_utils import (
    HashingInput,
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
# Independent of the manifest schema, which determines the cache directory.
PAIRED_HEADER_VERSION = 2


class GsaCorruptInputError(ValueError):
    def __init__(self, path, reason, *, recoverable=True):
        self.path = path
        self.reason = reason
        self.recoverable = recoverable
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


def _records(handle, label, *, paired=False):
    try:
        while header := handle.readline():
            sequence, plus, quality = handle.readline(), handle.readline(), handle.readline()
            seq, qual = sequence.rstrip(b"\r\n"), quality.rstrip(b"\r\n")
            if (
                not header.startswith(b"@")
                or len(header) <= 1
                or header[1:2].isspace()
                or not plus.startswith(b"+")
                or not seq
                or len(seq) != len(qual)
                or not quality
            ):
                raise GsaCorruptInputError(label, "Malformed or truncated GSA FASTQ")
            # Complete a final LF or CRLF before checking for embedded CRs.
            # Otherwise the next group's header would join this quality line.
            if not quality.endswith(b"\n"):
                quality += b"\n"
            # A structurally complete record may still hide fields across CRs
            # or contain a shifted header/separator. These stricter checks alone
            # do not prove that the download was damaged.
            if paired:
                if any(b"\r" in line.removesuffix(b"\r\n") for line in (header, sequence, plus, quality)):
                    raise GsaCorruptInputError(
                        label, "Malformed or truncated GSA FASTQ (unexpected carriage return)", recoverable=False
                    )
                if sequence.startswith((b"+", b"@")):
                    raise GsaCorruptInputError(
                        label, "Malformed or truncated GSA FASTQ (marker in sequence position)", recoverable=False
                    )
            yield header, sequence, plus, quality
    except (OSError, EOFError, zlib.error) as exc:
        # Gzip and bzip2 signal bad data with errno-less OSErrors. A failed
        # filesystem read is not evidence that the cached bytes are corrupt.
        if paired and isinstance(exc, OSError) and not isinstance(exc, gzip.BadGzipFile):
            if exc.errno is not None or not isinstance(handle, bz2.BZ2File):
                raise
        error = GsaCorruptInputError(label, "Invalid GSA FASTQ compression stream")
        if not paired:
            raise error from exc
    else:
        return
    # A decoder may quote input bytes. Raising inside the handler would
    # retain them in __context__ even with an explicit "from None".
    raise error


def _mate_preview(record):
    if record is None:
        return "<missing>"
    if isinstance(record, GsaCorruptInputError):
        return "<invalid>"
    # Even a complete-looking record can start with shifted quality bytes
    # or a sequence joined to the ID. Never render input text, on either side.
    fields = record[0].split(None, 2)
    name = fields[0][1:]
    markers: list[str] = []
    for _ in range(2):
        if not name.endswith((b"/1", b"/2")):
            break
        markers.insert(0, "1" if name.endswith(b"/1") else "2")
        name = name[:-2]
    if name.endswith((b"/1", b"/2")):
        markers.insert(0, "extra")
    digest = hashlib.sha256(name).hexdigest()[:12]
    preview = f"id#{digest} slash={'+'.join(markers) or 'none'}"
    if len(fields) > 1 and fields[1].startswith((b"1:", b"2:")):
        preview += " CASAVA=1" if fields[1].startswith(b"1:") else " CASAVA=2"
    return preview


def _remove_repeated_suffix(record, name):
    header, sequence, plus, quality = record
    header = name[:-2] + header[len(name) :]
    # A separator may echo the ID with or without its leading @. Keep
    # independent comments, descriptions, whitespace and line endings intact.
    if plus not in (b"+\n", b"+\r\n"):
        token = plus.split(None, 1)[0]
        if token[1:] in (name[1:], name):
            plus = token[:-2] + plus[len(token) :]
    return header, sequence, plus, quality


def _header_problem(spot):
    same_key, mates_consistent = paired_fastq_header_status(spot[0][0], spot[1][0])
    if not same_key:
        return "GSA paired FASTQ read IDs/order differ"
    if not mates_consistent:
        return "GSA FASTQ header contradicts its mate assignment"
    return None


def _add_pair_note(error, diagnostic):
    if diagnostic and diagnostic not in str(error) and diagnostic not in getattr(error, "__notes__", ()):
        error.add_note(diagnostic)


@dataclass
class _PairValidation:
    """Track a GSA run across file groups, including cleanup under its input lock."""

    run: str
    position: int = 0
    corrected_pairs: int = 0
    diagnostic: str | None = None
    failure: BaseException | None = None
    retried_files: dict[str, str | None] = field(default_factory=dict)

    def start_pass(self):
        # Recovery and streaming after a proof refresh both start at spot one.
        self.position = self.corrected_pairs = 0
        self.diagnostic = None
        self.failure = None

    def describe(self, reason, position, left="<invalid>", right="<invalid>"):
        return f"{reason} for {self.run} at spot {position}: R1={left}, R2={right}"

    def mate_records(self, handle, path):
        try:
            with self.verifying_file(path):
                yield from _records(handle, path, paired=True)
        except GsaCorruptInputError as error:
            # zip_longest may still encounter an I/O failure fetching R2.
            # Keep the framing reason until validate can summarize both mates.
            self.diagnostic = self.describe(error.reason, self.position + 1)
            yield error

    @contextmanager
    def verifying_file(self, path):
        # Only attribute I/O performed on this file. An open peer's context
        # manager also receives the failing stream's exception on unwind.
        try:
            yield
        except OSError:
            self.diagnostic = self.diagnostic or self.retried_files.get(path)
            raise

    @contextmanager
    def preserve_diagnostic(self):
        # Stream cleanup or provider verification can replace the original
        # exception. Only carry the safe summary built by the pair validator.
        try:
            yield
        except (Exception, KeyboardInterrupt) as error:
            if self.diagnostic:
                self.failure = error
                _add_pair_note(error, self.diagnostic)
            raise

    def error(self, reason, spot, *, corrupt=None):
        # Retain the original validator's diagnostic when a more specific
        # marker error explains why the unmodified pair failed.
        if corrupt is None and None not in spot:
            original = _header_problem(spot)
            if original and original != reason:
                reason = f"{reason} ({original})"
        self.diagnostic = self.describe(reason, self.position, _mate_preview(spot[0]), _mate_preview(spot[1]))
        if corrupt is not None:
            return GsaCorruptInputError(corrupt.path, self.diagnostic, recoverable=corrupt.recoverable)
        return ValueError(self.diagnostic)

    def validate(self, spot):
        self.position += 1
        for record in spot:
            if isinstance(record, GsaCorruptInputError):
                raise self.error(record.reason, spot, corrupt=record)
        if None in spot:
            raise self.error("GSA paired FASTQ record counts differ", spot)

        pair = spot
        left = spot[0][0].split(None, 1)[0]
        right = spot[1][0].split(None, 1)[0]
        # Check both markers before the usual comparison strips one. Otherwise
        # even conflicting names like x/1/1 and x/1/2 can appear to agree.
        repeated = (b"/1/1", b"/1/2", b"/2/1", b"/2/2")
        corrected = left.endswith(repeated) or right.endswith(repeated)
        if corrected:
            left_base, right_base = left[1:-4], right[1:-4]
            if (
                not left.endswith(b"/1/1")
                or not right.endswith(b"/2/2")
                or left_base.endswith((b"/1", b"/2"))
                or right_base.endswith((b"/1", b"/2"))
            ):
                raise self.error("GSA paired FASTQ has inconsistent duplicated mate markers", spot)
            if not left_base or not right_base:
                raise self.error("GSA paired FASTQ has duplicated mate markers on an empty read ID", spot)
            if left_base != right_base:
                raise self.error("GSA paired FASTQ read IDs/order differ", spot)
            pair = _remove_repeated_suffix(spot[0], left), _remove_repeated_suffix(spot[1], right)
        elif left in (b"@/1", b"@/2") or right in (b"@/1", b"@/2"):
            raise self.error("GSA paired FASTQ has an empty read ID", spot)

        # Validate the corrected pair, but summarize the original markers.
        if problem := _header_problem(pair):
            raise self.error(problem, spot)
        if corrected:
            self.corrected_pairs += 1
        return pair


def iter_spots(cache_dir, files, *, open_fastq=None, pairs=None):
    open_fastq = _open_fastq if open_fastq is None else open_fastq
    if pairs is None:
        pairs = _PairValidation(os.path.basename(os.path.dirname(cache_dir)))
    pairs.start_pass()
    for _, entry_group in itertools.groupby(files, key=lambda entry: entry["group"]):
        entries = list(entry_group)
        with pairs.preserve_diagnostic(), ExitStack() as stack:
            paths = [os.path.join(cache_dir, entry["filename"]) for entry in entries]
            records = pairs.mate_records if len(paths) == 2 else _records
            streams = []
            for path in paths:
                with pairs.verifying_file(path):
                    streams.append(records(stack.enter_context(open_fastq(path)), path))
            for spot in itertools.zip_longest(*streams):
                yield pairs.validate(spot) if len(spot) == 2 else spot


def _validate_file_size(path, entry):
    identity = _file_identity(path)
    if identity["size"] <= 0:
        raise GsaCorruptInputError(path, "Empty GSA FASTQ file")
    if entry.get("expected_bytes") is not None and identity["size"] != entry["expected_bytes"]:
        raise GsaCorruptInputError(path, "GSA FASTQ byte count mismatch")


def _open_fastq_stream(raw, path):
    if path.lower().endswith(".gz"):
        return gzip.GzipFile(fileobj=raw, mode="rb")
    if path.lower().endswith(".bz2"):
        return bz2.BZ2File(raw, mode="rb")
    return nullcontext(raw)


def _scan_inputs(directory, files, *, pairs=None):
    if pairs is None:
        pairs = _PairValidation(os.path.basename(os.path.dirname(directory)))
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
            sha256 = hashlib.sha256()
            md5 = hashlib.md5(usedforsecurity=False) if expected_md5 is not None else None
            checksums = (sha256, md5) if md5 is not None else (sha256,)
            hashed = HashingInput(handle, *checksums)
            with io.BufferedReader(hashed, buffer_size=1024**2) as stream:
                with _open_fastq_stream(stream, path) as reads:
                    yield reads
                # Some decoders stop at the last compressed member. The proof
                # covers the complete downloaded object, including any tail.
                with pairs.verifying_file(path):
                    while stream.read(1024**2):
                        pass
            with pairs.verifying_file(path):
                after = os.stat(path, follow_symlinks=False)
                fields = ("st_dev", "st_ino", "st_size", "st_mtime_ns", "st_ctime_ns")
                if any(getattr(before, field) != getattr(after, field) for field in fields):
                    raise OSError("GSA FASTQ changed during verification: {}".format(path))
            if md5 is not None and md5.hexdigest() != expected_md5:
                raise GsaCorruptInputError(path, "GSA FASTQ checksum mismatch")
            name = entry["filename"]
            digests[name] = sha256.hexdigest()
            identities[name] = {"size": before.st_size, "mtime_ns": before.st_mtime_ns, "ctime_ns": before.st_ctime_ns}
        if path in pairs.retried_files:
            # Retain the one-retry limit, but forget the resolved diagnosis.
            pairs.retried_files[path] = None

    spots, bases = 0, 0
    try:
        for spot in iter_spots(directory, files, open_fastq=open_verified_fastq, pairs=pairs):
            spots += 1
            bases += sum(len(record[1].rstrip(b"\r\n")) for record in spot)
    except ValueError as exc:
        if isinstance(exc, GsaCorruptInputError) and exc.recoverable:
            raise
        # A mate-pair error may be the first symptom of a corrupted upload.
        # Check the provider's MD5 so recovery still targets the affected file.
        with pairs.preserve_diagnostic():
            for path, entry in entries.items():
                expected_md5 = entry.get("expected_md5")
                if expected_md5 is not None and calculate_file_md5(path) != expected_md5:
                    if isinstance(exc, GsaCorruptInputError) and exc.path == path:
                        exc.recoverable = True
                        raise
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


def _validate_and_publish(directory, files, pairs):
    stats, identities = _scan_inputs(directory, files, pairs=pairs)
    result = {"schema": CACHE_SCHEMA, "stats": stats, "files": identities}
    if files[0]["mate"]:
        result["paired_header_version"] = PAIRED_HEADER_VERSION
    with atomic_output_path(os.path.join(directory, "validated.json")) as temporary:
        with open(temporary, "w") as handle:
            json.dump(result, handle, sort_keys=True)
    if pairs.corrected_pairs:
        unit = "pair" if pairs.corrected_pairs == 1 else "pairs"
        print(
            f"GSA {pairs.run}: corrected duplicated mate suffixes in {pairs.corrected_pairs:,} {unit}.",
            file=sys.stderr,
            flush=True,
        )
    return stats


def _cache_file_present(path):
    # Only an absent file permits a download. A failed lookup must never
    # authorize replacing an existing payload or its validation proof.
    try:
        _file_identity(path)
    except FileNotFoundError:
        return False
    return True


def _read_cached_stats(directory, files, pairs):
    path = os.path.join(directory, "validated.json")
    if not _cache_file_present(path):
        return None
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
    except (FileNotFoundError, KeyError, TypeError, ValueError):
        return None
    # Older proofs could accept x/1/1 with x/1/2. Check every spot under the
    # input lock before even a short extraction or a resumed run can use one.
    if files[0]["mate"] and result.get("paired_header_version") != PAIRED_HEADER_VERSION:
        return _validate_and_publish(directory, files, pairs)
    return stats


@contextmanager
def _locked_input(directory, run):
    pairs = _PairValidation(run)
    try:
        with acquire_exclusive_lock(os.path.join(directory, "input.lock"), lock_label="GSA original FASTQ"):
            yield pairs
    except OSError as error:
        # Writer cleanup and lock release can each replace the active error.
        # Check identity only: a reader may already have handled the failure.
        prior = error.__context__
        seen = set()
        while pairs.failure is not None and prior is not None and id(prior) not in seen:
            if prior is pairs.failure:
                _add_pair_note(error, pairs.diagnostic)
                break
            seen.add(id(prior))
            prior = prior.__context__
        raise
    finally:
        pairs.failure = None


def prepare_run(args, row, download, *, cache_only=False, max_file_workers=1):
    """Download and validate once under a cache lock; retain originals for round 2."""
    files = read_manifest(row)
    directory = cache_directory(args, row)
    with _locked_input(directory, row["run"]) as pairs:
        # Rechecking a verified legacy pair is read-only except for a successful
        # proof refresh. A stricter parser must never send it through recovery.
        cached = _read_cached_stats(directory, files, pairs)
        if cached is not None:
            print("Validated GSA input cache: {}".format(row["run"]), flush=True)
            return cached
        if cache_only:
            raise ValueError("GSA input must be prefetched again: {}".format(row["run"]))
        entries = {os.path.join(directory, entry["filename"]): entry for entry in files}

        def discard_corrupt(error):
            filename = error.path.removesuffix(".part")
            if filename not in entries or not error.recoverable:
                raise error
            _file_identity(error.path)
            os.remove(error.path)
            if filename in pairs.retried_files:
                raise error
            pairs.retried_files[filename] = pairs.diagnostic
            print("Corrupt GSA FASTQ; retrying the affected file once: {}".format(error.path), flush=True)

        def fetch(path):
            entry = entries[path]
            partial = path + ".part"
            present = _cache_file_present(path)
            _cache_file_present(partial)
            if present:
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
                return _validate_and_publish(directory, files, pairs)
            except GsaCorruptInputError as exc:
                # A failed replacement can have a different symptom. Keep the
                # original pair error for that file, never one from a peer.
                pairs.diagnostic = pairs.retried_files.get(exc.path) or pairs.diagnostic
                with pairs.preserve_diagnostic():
                    discard_corrupt(exc)
                    fetch(exc.path)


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
        # The CLI prints the group summary and notes, not individual task errors.
        for _, error in failures:
            if isinstance(error, ValueError):
                error.add_note(str(error))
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


def _require_validated_cache(row, directory, files, pairs):
    cached = _read_cached_stats(directory, files, pairs)
    if cached is None:
        raise ValueError("GSA input cache changed or has not been validated: {}".format(row["run"]))
    if row.get("gsa_input_fingerprint") != cached["gsa_input_fingerprint"]:
        raise ValueError("GSA input cache does not match the measured input fingerprint: {}".format(row["run"]))


@contextmanager
def open_validated_spots(args, row):
    """Hold the input lock while streaming every group from the measured cache."""
    directory = cache_directory(args, row)
    with _locked_input(directory, row["run"]) as pairs:
        files = read_manifest(row)
        _require_validated_cache(row, directory, files, pairs)
        with closing(iter_spots(directory, files, pairs=pairs)) as spots:
            yield spots


def _write_selected_spots(source, paths, min_length, start, end):
    if min_length < 0:
        raise ValueError("--min_read_length must be >= 0.")
    with ExitStack() as stack:
        # Finish both gzip streams before atomic_output_path publishes either mate.
        temporary = [stack.enter_context(atomic_output_path(path)) for path in paths]
        outputs = [stack.enter_context(gzip.open(path, "wb", compresslevel=1)) for path in temporary]
        spots, bases, dumped_spots, dumped_bases = 0, 0, 0, 0
        # Pull one spot past the range before publication. At EOF this also
        # verifies the compressed trailers and detects an unmatched last mate.
        for position, spot in enumerate(source, 1):
            if position > end:
                break
            if position < start:
                continue
            lengths = [len(record[1].rstrip(b"\r\n")) for record in spot]
            spot_bases = sum(lengths)
            dumped_spots += 1
            dumped_bases += spot_bases
            if any(length < min_length for length in lengths):
                continue
            for output, record in zip(outputs, spot, strict=True):
                output.writelines(record)
            bases += spot_bases
            spots += 1
        if dumped_spots != end - start + 1:
            raise ValueError("Requested GSA spot range exceeds validated input")
    return {
        "num_dumped": dumped_spots,
        "num_written": spots,
        "num_rejected": dumped_spots - spots,
        "bp_dumped": dumped_bases,
        "bp_written": bases,
        "bp_rejected": dumped_bases - bases,
    }


def extract_run(args, row, work_dir, start, end, return_stats=False):
    """Write a one-based inclusive range from the same validated stream used for sampling."""
    with open_validated_spots(args, row) as source:
        start, end = int(start), int(end)
        if start < 1 or end < start:
            raise ValueError("Invalid GSA spot range")
        min_length = int(getattr(args, "min_read_length", 0))
        suffixes = ("_1", "_2") if str(row["lib_layout"]).lower() == "paired" else ("",)
        paths = [os.path.join(work_dir, str(row["run"]) + suffix + ".fastq.gz") for suffix in suffixes]
        counts = _write_selected_spots(source, paths, min_length, start, end)
    if return_stats:
        return counts
    return counts["num_written"], counts["bp_written"]
