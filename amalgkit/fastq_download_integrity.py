"""Validate downloaded public FASTQ bytes before atomic publication."""

import gzip
import hashlib
import io
import os
import re
import zlib

from amalgkit.download_utils import HashingInput


class FastqDownloadIntegrityError(ValueError):
    """Downloaded bytes do not match the provider or complete gzip stream."""


def validate_integrity_metadata(entry):
    md5 = entry.get('expected_md5')
    size = entry.get('expected_bytes')
    if md5 is not None and (not isinstance(md5, str) or re.fullmatch(r'[0-9a-f]{32}', md5) is None):
        raise ValueError('Original FASTQ expected MD5 is invalid.')
    if size is not None and (isinstance(size, bool) or not isinstance(size, int) or size <= 0):
        raise ValueError('Original FASTQ expected byte count is invalid.')


def validate_download(path, entry):
    """Verify stored bytes and all gzip member trailers in one file pass."""
    validate_integrity_metadata(entry)
    expected_size = entry.get('expected_bytes')
    expected_md5 = entry.get('expected_md5')
    md5 = hashlib.md5(usedforsecurity=False) if expected_md5 is not None else None
    try:
        uncompressed_bytes = 0
        with open(path, 'rb', buffering=0) as handle:
            if expected_size is not None and os.fstat(handle.fileno()).st_size != expected_size:
                raise FastqDownloadIntegrityError('Original FASTQ byte count differs from ENA metadata.')
            input_stream = HashingInput(handle, md5) if md5 is not None else handle
            with io.BufferedReader(input_stream, buffer_size=1024**2) as raw:
                with gzip.GzipFile(fileobj=raw, mode='rb') as stream:
                    while block := stream.read(1024**2):
                        uncompressed_bytes += len(block)
                # Cover the whole stored object, including any trailing padding.
                if md5 is not None:
                    while raw.read(1024**2):
                        pass
        if not uncompressed_bytes:
            raise FastqDownloadIntegrityError('Original FASTQ gzip stream is empty.')
    except (OSError, EOFError, zlib.error) as exc:
        raise FastqDownloadIntegrityError('Original FASTQ gzip integrity validation failed.') from exc
    if md5 is not None and md5.hexdigest() != expected_md5:
        raise FastqDownloadIntegrityError('Original FASTQ MD5 differs from ENA metadata.')
