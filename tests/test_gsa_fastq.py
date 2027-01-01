import bz2
import errno
import gzip
import hashlib
import io
import json
import os
import threading
import traceback
from pathlib import Path
from types import SimpleNamespace

import pandas
import pytest

from amalgkit import getfastq_sampling, gsa_fastq
from amalgkit.fastq_utils import paired_fastq_header_status
from amalgkit.metadata_utils import Metadata
from tests.support.gsa import manifest_row, payloads_for_row, fastq_bytes


def downloader(payloads, calls):
    def download(**kwargs):
        name = kwargs['source_candidates'][0]['url'].rsplit('/', 1)[-1]
        calls.append(name)
        Path(kwargs['output_path']).write_bytes(payloads[name])
        return True
    return download


@pytest.mark.parametrize('paired', [True, False])
@pytest.mark.parametrize('groups', [1, 2])
def test_full_counts_and_nonoverlapping_ranges_reuse_native_cache(tmp_path, paired, groups):
    row = manifest_row(paired, groups)
    payloads = payloads_for_row(row)
    calls = []
    args = SimpleNamespace(out_dir=str(tmp_path))
    stats = gsa_fastq.prepare_run(args, row, downloader(payloads, calls))
    assert stats['total_spots'] == 4 * groups
    assert stats['total_bases'] == 4 * groups * (20 if paired else 10)
    assert stats['read_count_status'] == 'measured'
    assert gsa_fastq.prepare_run(args, row, downloader(payloads, calls)) == stats
    assert len(calls) == groups * (2 if paired else 1)
    row.update(stats)
    output = tmp_path / 'output'
    output.mkdir()
    assert gsa_fastq.extract_run(args, row, str(output), 2, 3) == (2, 40 if paired else 20)
    first = gzip.decompress(next(output.glob('*1.fastq.gz' if paired else '*.fastq.gz')).read_bytes())
    assert b'@read1' in first and b'@read2' in first and b'@read0' not in first
    assert gsa_fastq.extract_run(args, row, str(output), 4, 4) == (1, 20 if paired else 10)
    second = gzip.decompress(next(output.glob('*1.fastq.gz' if paired else '*.fastq.gz')).read_bytes())
    assert b'@read3' in second and b'@read2' not in second
    assert len(calls) == groups * (2 if paired else 1)


def test_range_crossing_lane_boundary_keeps_pair_order(tmp_path):
    row = manifest_row(groups=2)
    args = SimpleNamespace(out_dir=str(tmp_path))
    row.update(gsa_fastq.prepare_run(args, row, downloader(payloads_for_row(row), [])))
    output = tmp_path / 'output'
    output.mkdir()
    assert gsa_fastq.extract_run(args, row, str(output), 4, 5) == (2, 40)
    for mate in (1, 2):
        data = gzip.decompress((output / f'CRR0001_{mate}.fastq.gz').read_bytes())
        assert [line for line in data.splitlines() if line.startswith(b'@')] == [f'@read3/{mate}'.encode(), f'@read4/{mate}'.encode()]


def with_provider_md5(row, good):
    """Give the recovery tests independent evidence of a damaged transfer."""
    files = json.loads(row['gsa_fastq_files'])
    for entry in files:
        if entry['filename'] in good:
            entry['expected_md5'] = hashlib.md5(good[entry['filename']], usedforsecurity=False).hexdigest()
    row['gsa_fastq_files'] = json.dumps(files)


def write_legacy_proof(args, row, payloads, spots, bases):
    """Build the original schema-1 proof independently of today's validator."""
    cache = Path(gsa_fastq.cache_directory(args, row))
    identities, digests = {}, {}
    for name, payload in payloads.items():
        path = cache / name
        path.write_bytes(payload)
        info = path.stat()
        identities[name] = dict(size=info.st_size, mtime_ns=info.st_mtime_ns, ctime_ns=info.st_ctime_ns)
        digests[name] = hashlib.sha256(payload).hexdigest()
    stats = dict(total_spots=spots, total_bases=bases, spot_length=bases / spots, read_count_status='measured',
                 gsa_input_fingerprint=hashlib.sha256(json.dumps(digests, sort_keys=True).encode()).hexdigest())
    proof = cache / 'validated.json'
    proof.write_text(json.dumps(dict(schema=1, files=identities, stats=stats)))
    return proof, payloads, stats


def legacy_paired_cache(args, row, *, conflicting):
    payloads = payloads_for_row(row, count=10002)
    if conflicting:
        # Both legacy keys were @read10000/1 after stripping the final mate.
        for name, payload in payloads.items():
            raw = gzip.decompress(payload).replace(b'@read10000/', b'@read10000/1/')
            payloads[name] = gzip.compress(raw, mtime=0)
    return write_legacy_proof(args, row, payloads, 10002, 200040)


@pytest.mark.parametrize('mate', [1, 2])
@pytest.mark.parametrize('extension,encode', [('.gz', gzip.compress), ('.bz2', bz2.compress), ('', bytes)])
def test_legacy_read_error_preserves_verified_pair_and_retries(tmp_path, monkeypatch, mate, extension, encode):
    args = SimpleNamespace(out_dir=str(tmp_path))
    row = manifest_row()
    files = json.loads(row['gsa_fastq_files'])
    payloads = {}
    for entry in files:
        name = entry['filename'].removesuffix('.gz') + extension
        entry['sources'][0]['url'] = entry['sources'][0]['url'].replace(entry['filename'], name)
        data = payloads[name] = encode(fastq_bytes(2, entry['mate']))
        entry.update(filename=name, expected_md5=hashlib.md5(data, usedforsecurity=False).hexdigest())
    row['gsa_fastq_files'] = json.dumps(files)
    proof, _, stats = write_legacy_proof(args, row, payloads, 2, 40)
    original = proof.read_bytes()
    target = (proof.parent / files[mate - 1]['filename']).stat()
    readinto = gsa_fastq.HashingInput.readinto
    failed = False
    calls = []

    def fail_once(stream, buffer):
        nonlocal failed
        if not failed and os.path.samestat(os.fstat(stream.source.fileno()), target):
            failed = True
            raise OSError(errno.EIO, 'input/output error')
        return readinto(stream, buffer)

    def unavailable(**kwargs):
        calls.append(kwargs['output_path'])
        return False

    monkeypatch.setattr(gsa_fastq.HashingInput, 'readinto', fail_once)
    with pytest.raises(OSError) as error:
        gsa_fastq.prepare_run(args, row, unavailable)
    assert failed and error.value.errno == errno.EIO
    assert not calls and proof.read_bytes() == original
    assert {name: (proof.parent / name).read_bytes() for name in payloads} == payloads
    assert gsa_fastq.prepare_run(args, row, unavailable) == stats
    assert gsa_fastq.prepare_run(args, row, unavailable, cache_only=True) == stats
    assert not calls
    assert gsa_fastq.extract_run(args, {**row, **stats}, tmp_path, 1, 2) == (2, 40)
    for i in (1, 2):
        assert gzip.decompress((tmp_path / f'CRR0001_{i}.fastq.gz').read_bytes()) == fastq_bytes(2, i)


@pytest.mark.parametrize('mate', [1, 2])
@pytest.mark.parametrize('field', [b'@AAAAAAAAA', b'+AAAAAAAAA', b'AA\rAAAAAAA'])
def test_new_structural_rejection_does_not_discard_provider_bytes(tmp_path, mate, field):
    args = SimpleNamespace(out_dir=str(tmp_path))
    row = manifest_row()
    files = json.loads(row['gsa_fastq_files'])
    payloads = payloads_for_row(row, count=2)
    bad = files[mate - 1]['filename']
    payloads[bad] = gzip.compress(fastq_bytes(1, mate) + fastq_bytes(1, mate, 1).replace(b'A' * 10, field))
    for entry in files:
        entry['expected_md5'] = hashlib.md5(payloads[entry['filename']], usedforsecurity=False).hexdigest()
    row['gsa_fastq_files'] = json.dumps(files)
    proof, _, stats = write_legacy_proof(args, row, payloads, 2, 40)
    original = proof.read_bytes()
    calls = []
    for cache_only in (True, False, False):
        with pytest.raises(gsa_fastq.GsaCorruptInputError, match=f'spot 2.*R{mate}=<invalid>'):
            gsa_fastq.prepare_run(args, row, downloader({}, calls), cache_only=cache_only)
        assert not calls and proof.read_bytes() == original
        assert {name: (proof.parent / name).read_bytes() for name in payloads} == payloads
    with pytest.raises(gsa_fastq.GsaCorruptInputError, match='spot 2'):
        gsa_fastq.extract_run(args, {**row, **stats}, tmp_path / 'out', 1, 1)
    assert not (tmp_path / 'out').exists()


@pytest.mark.parametrize('field', [b'@AAAAAAAAA', b'+AAAAAAAAA', b'AA\rAAAAAAA'])
@pytest.mark.parametrize('provider', ['unknown', 'matching', 'different'])
def test_stricter_paired_record_checks_do_not_imply_download_corruption(tmp_path, field, provider):
    row = manifest_row()
    files = json.loads(row['gsa_fastq_files'])
    args = SimpleNamespace(out_dir=str(tmp_path))
    good = payloads_for_row(row)
    first, second = good
    data = gzip.compress(fastq_bytes(4, 2).replace(b'AAAAAAAAAA', field, 1))
    if provider != 'unknown':
        expected = good[second] if provider == 'different' else data
        files[1]['expected_md5'] = hashlib.md5(expected, usedforsecurity=False).hexdigest()
        row['gsa_fastq_files'] = json.dumps(files)
    cache = Path(gsa_fastq.cache_directory(args, row))
    (cache / first).write_bytes(good[first])
    (cache / second).write_bytes(data)
    partial = cache / (second + '.part')
    partial.write_bytes(b'prior transfer')
    calls = []
    if provider != 'different':
        for _ in range(2):
            with pytest.raises(gsa_fastq.GsaCorruptInputError, match='spot 1.*R2=<invalid>'):
                gsa_fastq.prepare_run(args, row, downloader(good, calls))
            assert calls == [] and (cache / second).read_bytes() == data
            assert not (cache / 'validated.json').exists() and partial.read_bytes() == b'prior transfer'
        if provider == 'matching':
            assert (cache / first).read_bytes() == good[first]
            return
        (cache / second).write_bytes(good[second])
    assert gsa_fastq.prepare_run(args, row, downloader(good, calls))['total_spots'] == 4
    assert calls == ([second] if provider == 'different' else [])
    assert {name: (cache / name).read_bytes() for name in good} == good


@pytest.mark.parametrize('first_use', ['prepare', 'process', 'extract', 'stream'])
@pytest.mark.parametrize('conflicting', [True, False])
def test_legacy_paired_cache_checks_markers_beyond_requested_range(tmp_path, monkeypatch, first_use, conflicting):
    args = SimpleNamespace(out_dir=str(tmp_path))
    row = manifest_row()
    proof, payloads, stats = legacy_paired_cache(args, row, conflicting=conflicting)
    row.update(stats)
    original = proof.read_bytes()
    output = tmp_path / 'processed'
    calls = []
    download = downloader({}, calls)

    def use_cache():
        if first_use == 'extract':
            assert gsa_fastq.extract_run(args, row, output, 10000, 10000) == (1, 20)
        elif first_use == 'stream':
            with gsa_fastq.open_validated_spots(args, row) as spots:
                assert next(spots)[0][0] == b'@read0/1\n'
        else:
            assert gsa_fastq.prepare_run(args, row, download, cache_only=first_use == 'process') == stats

    if conflicting:
        for _ in range(2):
            with pytest.raises(ValueError, match='duplicated.*CRR0001.*spot 10001'):
                use_cache()
        assert proof.read_bytes() == original
        assert not output.exists()
    else:
        use_cache()
        assert proof.read_bytes() != original
        assert json.loads(proof.read_bytes())['files'] == json.loads(original)['files']
        monkeypatch.setattr(gsa_fastq, '_scan_inputs', lambda *a, **kw: pytest.fail('rescanned verified cache'))
        assert gsa_fastq.prepare_run(args, row, download, cache_only=True) == stats
        assert gsa_fastq.extract_run(args, row, output, 10000, 10000) == (1, 20)
        for mate in (1, 2):
            path = output / f'CRR0001_{mate}.fastq.gz'
            assert gzip.decompress(path.read_bytes()) == fastq_bytes(1, mate, offset=9999)
    assert calls == []
    assert {name: (proof.parent / name).read_bytes() for name in payloads} == payloads


def test_legacy_upgrade_failure_preserves_proof_and_can_retry(tmp_path, monkeypatch):
    args = SimpleNamespace(out_dir=str(tmp_path))
    row = manifest_row()
    proof, payloads, stats = legacy_paired_cache(args, row, conflicting=False)
    before = proof.read_bytes()
    calls = []
    download = downloader({}, calls)

    def fail_write(*args, **kwargs):
        raise OSError('cannot save proof')

    with monkeypatch.context() as patch:
        patch.setattr(json, 'dump', fail_write)
        with pytest.raises(OSError, match='cannot save proof'):
            gsa_fastq.prepare_run(args, row, download, cache_only=True)
    assert proof.read_bytes() == before
    assert {p.name for p in proof.parent.iterdir()} == set(payloads) | {proof.name}
    assert gsa_fastq.prepare_run(args, row, download, cache_only=True) == stats
    assert calls == []


def test_previous_marker_proof_cannot_hide_shifted_records_outside_requested_range(tmp_path):
    row = manifest_row()
    args = SimpleNamespace(out_dir=str(tmp_path))
    good = payloads_for_row(row, count=2)
    bad = next(iter(good))
    raw = fastq_bytes(1, 1) + b'@read1/1\rAC\r+\rII\r@y/1\nTT\n+\n##\n'
    cache = Path(gsa_fastq.cache_directory(args, row))
    previous = {**good, bad: gzip.compress(raw)}
    for name, data in previous.items():
        (cache / name).write_bytes(data)
    digests = {name: hashlib.sha256(data).hexdigest() for name, data in previous.items()}
    stats = dict(total_spots=2, total_bases=32, spot_length=16, read_count_status='measured',
                 gsa_input_fingerprint=hashlib.sha256(json.dumps(digests, sort_keys=True).encode()).hexdigest())
    proof = cache / 'validated.json'
    proof.write_text(json.dumps(dict(schema=1, paired_header_version=1, stats=stats,
                                     files={name: gsa_fastq._file_identity(cache / name) for name in previous})))
    original = proof.read_bytes()
    calls = []
    download = downloader(good, calls)
    with pytest.raises(gsa_fastq.GsaCorruptInputError, match='spot 2'):
        gsa_fastq.prepare_run(args, row, download, cache_only=True)
    with pytest.raises(gsa_fastq.GsaCorruptInputError, match='spot 2'):
        gsa_fastq.extract_run(args, {**row, **stats}, tmp_path / 'out', 1, 1)
    assert not calls and not (tmp_path / 'out').exists() and proof.read_bytes() == original
    assert {name: (cache / name).read_bytes() for name in previous} == previous
    with pytest.raises(gsa_fastq.GsaCorruptInputError, match='spot 2'):
        gsa_fastq.prepare_run(args, row, download)
    assert not calls and proof.read_bytes() == original
    # Once the input is corrected independently the stale proof is replaced.
    (cache / bad).write_bytes(good[bad])
    row.update(gsa_fastq.prepare_run(args, row, download))
    assert not calls and row['total_bases'] == 40
    assert gsa_fastq.extract_run(args, row, tmp_path, 1, 2) == (2, 40)
    assert gzip.decompress((tmp_path / 'CRR0001_1.fastq.gz').read_bytes()) == fastq_bytes(2, 1)


@pytest.mark.parametrize('mate', [1, 2])
@pytest.mark.parametrize('verified', [False, True])
def test_paired_lookup_error_never_triggers_download(tmp_path, monkeypatch, mate, verified):
    args = SimpleNamespace(out_dir=str(tmp_path))
    row = manifest_row()
    payloads = payloads_for_row(row)
    first, second = payloads
    if verified:
        payloads[second] = gzip.compress(fastq_bytes(4, 2).replace(b'AAAAAAAAAA', b'@AAAAAAAAA', 1))
    proof, _, _ = write_legacy_proof(args, row, payloads, 4, 80)
    if not verified:
        proof.unlink()
    cache = proof.parent
    before = {p: p.read_bytes() for p in cache.iterdir()}
    calls = []
    target = str(cache / (first if mate == 1 else second))
    stat = os.stat
    failed = False

    def fail_lookup(path, *args, **kwargs):
        nonlocal failed
        if not failed and path == target:
            failed = True
            raise OSError(errno.EIO, 'lookup failed')
        return stat(path, *args, **kwargs)

    def unavailable(**kwargs):
        calls.append(kwargs['output_path'])
        return False

    with monkeypatch.context() as patch:
        patch.setattr(os, 'stat', fail_lookup)
        with pytest.raises(OSError) as error:
            gsa_fastq.prepare_run(args, row, unavailable)
    assert failed and error.value.errno == errno.EIO
    assert not calls and {p: p.read_bytes() for p in cache.iterdir()} == before
    if verified:
        with pytest.raises(gsa_fastq.GsaCorruptInputError, match='spot 1'):
            gsa_fastq.prepare_run(args, row, unavailable)
        assert {p: p.read_bytes() for p in cache.iterdir()} == before
    else:
        assert gsa_fastq.prepare_run(args, row, unavailable)['total_spots'] == 4
    assert not calls


@pytest.mark.parametrize('corruption', ['markers', 'both_sequences'])
def test_legacy_recheck_never_installs_replacements(tmp_path, monkeypatch, corruption):
    args = SimpleNamespace(out_dir=str(tmp_path))
    row = manifest_row()
    files = json.loads(row['gsa_fastq_files'])
    good, previous = {}, {}
    for entry in files:
        name, mate = entry['filename'], entry['mate']
        suffix = f'/{mate}'.encode()
        good[name] = gzip.compress(fastq_bytes(2, mate).replace(suffix, suffix * 2))
        if corruption == 'markers':
            previous[name] = gzip.compress(fastq_bytes(2, mate).replace(suffix, b'/1' + suffix))
        else:
            previous[name] = gzip.compress(fastq_bytes(2, mate).replace(b'AAAAAAAAAA', b'@AAAAAAAAA'))
        entry['expected_md5'] = hashlib.md5(good[name], usedforsecurity=False).hexdigest()
    row['gsa_fastq_files'] = json.dumps(files)
    proof, _, _ = write_legacy_proof(args, row, previous, 2, 40)
    for name in previous:
        (proof.parent / (name + '.part')).write_bytes(b'original incomplete download')
    before = {p: (p.read_bytes(), p.stat().st_ctime_ns) for p in proof.parent.iterdir()}
    replace = os.replace
    installed = []

    def change_after_install(src, dst):
        replace(src, dst)
        if Path(dst).name in good:
            installed.append(dst)
            Path(dst).write_bytes(gzip.compress(fastq_bytes(2, 2).replace(b'A', b'C')))

    calls = []
    with monkeypatch.context() as patch:
        patch.setattr(os, 'replace', change_after_install)
        for cache_only in (True, False, False):
            with pytest.raises(gsa_fastq.GsaCorruptInputError) as caught:
                gsa_fastq.prepare_run(args, row, downloader(good, calls), cache_only=cache_only)
            if corruption == 'markers':
                assert 'checksum mismatch' in str(caught.value)
                assert Path(caught.value.path) == proof.parent / files[1]['filename']
                assert any('spot 1' in note and 'duplicated' in note for note in caught.value.__notes__)
            assert not calls and not installed
            assert {p: (p.read_bytes(), p.stat().st_ctime_ns) for p in proof.parent.iterdir()} == before
    for name, data in good.items():
        (proof.parent / name).write_bytes(data)
    row.update(gsa_fastq.prepare_run(args, row, downloader({}, calls)))
    assert not calls and gsa_fastq.extract_run(args, row, tmp_path, 1, 2) == (2, 40)
    for mate in (1, 2):
        assert gzip.decompress((tmp_path / f'CRR0001_{mate}.fastq.gz').read_bytes()) == fastq_bytes(2, mate)


@pytest.mark.parametrize('substitute', [False, True])
def test_provider_retry_verifies_installed_bytes_before_cache_publication(tmp_path, monkeypatch, substitute):
    args = SimpleNamespace(out_dir=str(tmp_path))
    row = manifest_row()
    good = payloads_for_row(row)
    first, second = good
    with_provider_md5(row, good)
    cache = Path(gsa_fastq.cache_directory(args, row))
    (cache / first).write_bytes(good[first])
    (cache / second).write_bytes(b'broken gzip')
    replace = os.replace
    calls = []

    def change_installed(src, dst):
        replace(src, dst)
        if Path(dst) == cache / second:
            changed = gzip.compress(fastq_bytes(4, 2).replace(b'A', b'C'))
            if substitute:
                other = tmp_path / 'other'
                other.write_bytes(changed)
                replace(other, dst)
            else:
                Path(dst).write_bytes(changed)

    with monkeypatch.context() as patch:
        patch.setattr(os, 'replace', change_installed)
        with pytest.raises(gsa_fastq.GsaCorruptInputError, match='checksum mismatch'):
            gsa_fastq.prepare_run(args, row, downloader(good, calls))
    assert calls == [second] and (cache / first).read_bytes() == good[first]
    assert not (cache / 'validated.json').exists()
    stats = gsa_fastq.prepare_run(args, row, downloader(good, calls))
    assert calls == [second, second]
    assert gsa_fastq.prepare_run(args, row, downloader({}, calls), cache_only=True) == stats
    assert {name: (cache / name).read_bytes() for name in good} == good
    assert gsa_fastq.extract_run(args, {**row, **stats}, tmp_path, 1, 4) == (4, 80)
    assert gzip.decompress((tmp_path / 'CRR0001_2.fastq.gz').read_bytes()) == fastq_bytes(4, 2)


def test_duplicate_pair_suffixes_are_corrected_only_in_the_validated_stream(tmp_path, capsys):
    row = manifest_row(groups=2)
    files = json.loads(row['gsa_fastq_files'])
    args = SimpleNamespace(out_dir=str(tmp_path))
    payloads, expected = {}, {1: [], 2: []}
    for entry in files:
        mate = entry['mate']
        m = str(mate).encode()
        suffix = b'/' + m
        if entry['group'] == 0:
            records = [
                b'@0001' + suffix + b'\t' + m + b':N:0:AC  x/1/1\r\nAC\r\n+0001' + suffix + b'\tmore\r\n!I\r\n',
                b'@NA' + suffix + b' desc\nTG\n+@NA' + suffix + b' desc\nII\n',
            ]
            raw = (records[0].replace(b'0001' + suffix, b'0001' + suffix * 2)
                   + records[1].replace(b'NA' + suffix, b'NA' + suffix * 2))
        else:
            records = [
                b'@read.2' + suffix + b'\nGA\n+unrelated/1/1\n##\n',
                b'@normal' + suffix + b'\nCC\n+\nII\n',
                b'@plain description/1/1\nAA\n+\nII\n',
                b'@SRR1.2 2 length=2\nAA\n+\nII\n',
                b'@casava ' + m + b':N:0:T\nTT\n+\nII\n',
            ]
            raw = b''.join(records).replace(b'read.2' + suffix, b'read.2' + suffix * 2)
        expected[mate].extend(records)
        payload = gzip.compress(raw, mtime=0)
        payloads[entry['filename']] = payload
        entry.update(expected_md5=hashlib.md5(payload, usedforsecurity=False).hexdigest(), expected_bytes=len(payload))
    row['gsa_fastq_files'] = json.dumps(files)
    calls = []
    download = downloader(payloads, calls)
    stats = gsa_fastq.prepare_run(args, row, download)
    digests = {name: hashlib.sha256(payload).hexdigest() for name, payload in payloads.items()}
    assert stats == {
        'total_spots': 7, 'total_bases': 28, 'spot_length': 4, 'read_count_status': 'measured',
        'gsa_input_fingerprint': hashlib.sha256(json.dumps(digests, sort_keys=True).encode()).hexdigest(),
    }
    row.update(stats)
    assert gsa_fastq.prepare_run(args, row, download, cache_only=True) == stats
    assert calls == list(payloads)
    with gsa_fastq.open_validated_spots(args, row) as spots:
        assert [(b''.join(left), b''.join(right)) for left, right in spots] == list(zip(*expected.values(), strict=True))
    output = tmp_path / 'out'
    for start, end in [(2, 4), (1, 7), (2, 4)]:
        count = end - start + 1
        assert gsa_fastq.extract_run(args, row, output, start, end) == (count, count * 4)
        for mate in (1, 2):
            data = gzip.decompress((output / f'CRR0001_{mate}.fastq.gz').read_bytes())
            assert data == b''.join(expected[mate][start - 1:end])
    cache = Path(gsa_fastq.cache_directory(args, row))
    assert {name: (cache / name).read_bytes() for name in payloads} == payloads
    captured = capsys.readouterr()
    assert captured.out == 'Validated GSA input cache: CRR0001\n'
    assert len(captured.err.splitlines()) == 1
    assert 'CRR0001' in captured.err and '3 pairs' in captured.err and 'duplicated' in captured.err


@pytest.mark.parametrize('mate', [1, 2])
@pytest.mark.parametrize('copies', [1, 2])
def test_final_quality_cr_is_completed_before_joining_groups(tmp_path, capsys, mate, copies):
    args = SimpleNamespace(out_dir=str(tmp_path))
    row = manifest_row(groups=2)
    payloads, expected = {}, {1: [], 2: []}
    for entry in json.loads(row['gsa_fastq_files']):
        i, group = entry['mate'], entry['group']
        suffix = f'/{i}'.encode()
        record = fastq_bytes(1, i, offset=group).replace(b'\n', b'\r\n')
        expected[i].append(record)
        if group == 0:
            record = record.replace(suffix, suffix * copies)
            if i == mate:
                record = record[:-1]  # Only the final LF of this source file is absent.
        payloads[entry['filename']] = gzip.compress(record)
    with_provider_md5(row, payloads)
    calls = []
    download = downloader(payloads, calls)
    if copies == 1:
        _, _, stats = write_legacy_proof(args, row, payloads, 2, 40)
    else:
        stats = gsa_fastq.prepare_run(args, row, download)
    assert gsa_fastq.prepare_run(args, row, download, cache_only=True) == stats
    assert calls == ([] if copies == 1 else list(payloads))
    row.update(stats)
    with gsa_fastq.open_validated_spots(args, row) as spots:
        assert [tuple(map(b''.join, spot)) for spot in spots] == list(zip(*expected.values(), strict=True))
    for start in (1, 2, 1):
        assert gsa_fastq.extract_run(args, row, tmp_path, start, 2) == (3 - start, 20 * (3 - start))
        for i in (1, 2):
            path = tmp_path / f'CRR0001_{i}.fastq.gz'
            assert gzip.decompress(path.read_bytes()) == b''.join(expected[i][start - 1:])
    cache = Path(gsa_fastq.cache_directory(args, row))
    assert {name: (cache / name).read_bytes() for name in payloads} == payloads
    assert capsys.readouterr().err.count('corrected duplicated mate suffixes in 1 pair.') == copies - 1


def test_duplicate_suffixes_are_not_repaired_for_single_ends_or_non_gsa_pairs(tmp_path, capsys):
    row = manifest_row(False)
    args = SimpleNamespace(out_dir=str(tmp_path))
    paths = [tmp_path / 'r1.fq', tmp_path / 'r2.fq']
    for mate, path in enumerate(paths, 1):
        path.write_bytes(f'@a/{mate}/{mate}\nAC\n+\nII\n'.encode())
    payloads = {name: gzip.compress(paths[0].read_bytes()) for name in payloads_for_row(row)}
    row.update(gsa_fastq.prepare_run(args, row, downloader(payloads, [])))
    assert gsa_fastq.extract_run(args, row, tmp_path, 1, 1) == (1, 2)
    assert gzip.decompress((tmp_path / 'CRR0001.fastq.gz').read_bytes()) == paths[0].read_bytes()
    assert not capsys.readouterr().err
    with pytest.raises(ValueError, match='IDs/order differ'):
        list(getfastq_sampling.iter_spots(paths))


def test_corrected_pair_extraction_rolls_back_and_retries_from_cache(tmp_path, capsys):
    row = manifest_row()
    args = SimpleNamespace(out_dir=str(tmp_path), min_read_length=3)
    payloads = {}
    for mate, name in enumerate(payloads_for_row(row), 1):
        short = fastq_bytes(1, mate, length=mate * 2)
        raw = short + f'@x/{mate}/{mate}\nACGT\n+\nIIII\n'.encode()
        payloads[name] = gzip.compress(raw)
    row.update(gsa_fastq.prepare_run(args, row, downloader(payloads, [])))
    output = tmp_path / 'processed'
    output.mkdir()
    paths = [output / f'CRR0001_{mate}.fastq.gz' for mate in (1, 2)]
    for path in paths:
        path.write_bytes(b'previous')
    with pytest.raises(ValueError, match='exceeds validated input'):
        gsa_fastq.extract_run(args, row, output, 1, 3)
    assert set(output.iterdir()) == set(paths)
    assert all(path.read_bytes() == b'previous' for path in paths)
    stats = gsa_fastq.extract_run(args, row, output, 1, 2, return_stats=True)
    assert stats == {'num_dumped': 2, 'num_written': 1, 'num_rejected': 1,
                     'bp_dumped': 14, 'bp_written': 8, 'bp_rejected': 6}
    for mate, path in enumerate(paths, 1):
        assert gzip.decompress(path.read_bytes()) == f'@x/{mate}\nACGT\n+\nIIII\n'.encode()
    assert capsys.readouterr().err.count('in 1 pair.') == 1


@pytest.mark.parametrize('mismatch', [False, True])
def test_failed_writer_close_preserves_both_previous_mates_and_allows_retry(tmp_path, monkeypatch, mismatch):
    row = manifest_row()
    args = SimpleNamespace(out_dir=str(tmp_path))
    payloads = {name: gzip.compress(f'@x/{mate}/{mate}\nAC\n+\nII\n'.encode())
                for mate, name in enumerate(payloads_for_row(row), 1)}
    row.update(gsa_fastq.prepare_run(args, row, downloader(payloads, [])))
    output = tmp_path / 'output'
    output.mkdir()
    paths = [output / f'CRR0001_{mate}.fastq.gz' for mate in (1, 2)]
    for path in paths:
        path.write_bytes(b'previous')

    real_close = gzip.GzipFile.close
    writers = []

    def fail_last_close(handle):
        if not handle.closed and handle.writable():
            writers.append(handle)
            if len(writers) == 2:
                real_close(handle)
                raise OSError('failed to finish gzip')
        real_close(handle)

    with monkeypatch.context() as patch:
        patch.setattr(gzip.GzipFile, 'close', fail_last_close)
        if mismatch:
            original = gsa_fastq._open_fastq
            second = list(payloads)[1]

            def changed_mate(path):
                if Path(path).name == second:
                    return io.BytesIO(b'@x/1/2\nTG\n+\n!!\n')
                return original(path)

            patch.setattr(gsa_fastq, '_open_fastq', changed_mate)
        with pytest.raises(OSError, match='failed to finish gzip') as caught:
            gsa_fastq.extract_run(args, row, output, 1, 1)
    notes = getattr(caught.value, '__notes__', [])
    if mismatch:
        assert len(notes) == 1 and 'duplicated mate markers for CRR0001 at spot 1:' in notes[0]
        assert 'slash=1+1' in notes[0] and 'slash=1+2' in notes[0]
    else:
        assert not notes
    assert all(writer.closed for writer in writers)
    assert set(output.iterdir()) == set(paths)
    assert all(path.read_bytes() == b'previous' for path in paths)
    assert gsa_fastq.extract_run(args, row, output, 1, 1) == (1, 4)
    for mate, path in enumerate(paths, 1):
        assert gzip.decompress(path.read_bytes()) == f'@x/{mate}\nAC\n+\nII\n'.encode()


@pytest.mark.parametrize('copies', [1, 2])
@pytest.mark.parametrize('mate', [1, 2])
@pytest.mark.parametrize('problem', ['crc', 'extra'])
def test_extraction_checks_end_of_pair_before_publication(tmp_path, monkeypatch, copies, mate, problem):
    args = SimpleNamespace(out_dir=str(tmp_path))
    row = manifest_row()
    payloads = {}
    for i, name in enumerate(payloads_for_row(row), 1):
        raw = b'@x' + f'/{i}'.encode() * copies + b'\nACGT\n+\nIIII\n'
        payloads[name] = gzip.compress(raw, compresslevel=0)
    row.update(gsa_fastq.prepare_run(args, row, downloader(payloads, [])))
    cache = Path(gsa_fastq.cache_directory(args, row))
    proof = (cache / 'validated.json').read_bytes()
    out = tmp_path / 'out'
    assert gsa_fastq.extract_run(args, row, out, 1, 1) == (1, 8)
    before = {p: p.read_bytes() for p in out.iterdir()}
    bad = list(payloads)[mate - 1]
    if problem == 'crc':
        damaged = payloads[bad].replace(b'ACGT', b'ACGA')
        assert damaged != payloads[bad]
        error, reason = gsa_fastq.GsaCorruptInputError, 'compression stream.*spot 2'
    else:
        damaged = payloads[bad] + gzip.compress(fastq_bytes(1, mate))
        error, reason = ValueError, 'record counts differ.*spot 2'
    original = gsa_fastq._open_fastq

    def changed_after_validation(path):
        if Path(path).name == bad:
            return gzip.GzipFile(fileobj=io.BytesIO(damaged))
        return original(path)

    with monkeypatch.context() as patch:
        patch.setattr(gsa_fastq, '_open_fastq', changed_after_validation)
        with pytest.raises(error, match=reason):
            gsa_fastq.extract_run(args, row, out, 1, 1)
    assert {p: p.read_bytes() for p in out.iterdir()} == before
    assert gsa_fastq.extract_run(args, row, out, 1, 1) == (1, 8)
    for i in (1, 2):
        assert gzip.decompress((out / f'CRR0001_{i}.fastq.gz').read_bytes()) == f'@x/{i}\nACGT\n+\nIIII\n'.encode()
    assert (cache / 'validated.json').read_bytes() == proof
    assert {name: (cache / name).read_bytes() for name in payloads} == payloads


def mate_summary(base, mate, copies=1):
    digest = hashlib.sha256(base).hexdigest()[:12]
    markers = '+'.join([str(mate)] * copies) or 'none'
    return f'id#{digest} slash={markers}'


@pytest.mark.parametrize('left,right,reason', [
    (b'@x/1/1', b'@x/2', 'duplicated'),
    (b'@x/1', b'@x/2/2', 'duplicated'),
    (b'@x/1/1', b'@x/1/2', 'duplicated'),
    (b'@x/2/1', b'@x/2/2', 'duplicated'),
    (b'@x/2/2', b'@x/1/1', 'duplicated'),
    (b'@x/2/2', b'@x/2/2', 'duplicated'),
    (b'@x/2/1', b'@x/1/2', 'duplicated'),
    (b'@x/1/1/1', b'@x/2/2/2', 'duplicated'),
    (b'@x/2/1/1', b'@x/2/2/2', 'duplicated'),
    (b'@x/1/1/1', b'@x/2/2', 'duplicated'),
    (b'@x/1/1', b'@x/1/2/2', 'duplicated'),
    (b'@x/1/1', b'@x', 'duplicated'),
    (b'@x', b'@x/2/2', 'duplicated'),
    (b'@/1/1', b'@/2/2', 'duplicated'),
    (b'@/1', b'@/2', 'empty'),
    (b'@x/1/1', b'@y/2/2', 'IDs/order differ'),
    (b'@x/1/1 2:N:0:AC', b'@x/2/2 2:N:0:AC', 'contradicts its mate'),
    (b'@x/1/1 1:N:0:AC', b'@x/2/2 1:N:0:AC', 'contradicts its mate'),
    (b'@x/2', b'@x/1', 'contradicts its mate'),
    (b'@x 1:N:0:AC', b'@x 1:N:0:AC', 'contradicts its mate'),
    (b'@SRR1.1', b'@SRR1.2', 'IDs/order differ'),
    (None, b'@x/2/2', 'record counts differ'),
    (b'@x/1/1', None, 'record counts differ'),
])
def test_paired_input_errors_identify_mates_and_global_spot(tmp_path, left, right, reason):
    row = manifest_row(groups=2, run='CRR909')
    args = SimpleNamespace(out_dir=str(tmp_path))
    payloads = payloads_for_row(row, count=2)
    for name, header in zip(list(payloads)[2:], (left, right), strict=True):
        record = b'' if header is None else header + b'\nACTGCA\n+\n!#@!#@\n'
        payloads[name] = gzip.compress(fastq_bytes(1, offset=2) + record)
    calls = []
    with pytest.raises(ValueError, match=reason) as caught:
        gsa_fastq.prepare_run(args, row, downloader(payloads, calls))
    message = str(caught.value)
    assert 'CRR909' in message and 'spot 4' in message
    if left is not None and right is not None:
        same_key, consistent = paired_fastq_header_status(left, right)
        if not same_key:
            assert 'GSA paired FASTQ read IDs/order differ' in message
        elif not consistent:
            assert 'GSA FASTQ header contradicts its mate assignment' in message
    for i, header in enumerate((left, right), 1):
        if header is None:
            assert f'R{i}=<missing>' in message
            continue
        assert f'R{i}=id#' in message and header.decode() not in message
        if b' ' in header:
            assert f'CASAVA={header.decode().split()[1][0]}' in message
    if (left, right) == (b'@x/1/1', b'@y/2/2'):
        assert f"R1={mate_summary(b'x', 1, 2)}, R2={mate_summary(b'y', 2, 2)}" in message
    if (left, right) == (b'@x/2', b'@x/1'):
        assert f"R1={mate_summary(b'x', 2)}, R2={mate_summary(b'x', 1)}" in message
    assert 'ACTGCA' not in message and '!#@!#@' not in message
    assert calls == list(payloads)
    assert not (Path(gsa_fastq.cache_directory(args, row)) / 'validated.json').exists()


@pytest.mark.parametrize('boundary', [b'\t', b'\r'])
def test_paired_header_previews_are_bounded_and_safe(tmp_path, boundary):
    row = manifest_row()
    payloads = {name: gzip.compress(header + b'\x1b\x00\t\xff' + boundary + b'z' * 5000 + b'\nA\n+\nI\n')
                for name, header in zip(payloads_for_row(row), (b'@left', b'@right'), strict=True)}
    # A bare CR makes the record malformed before the ID comparison.
    error, reason = ((gsa_fastq.GsaCorruptInputError, 'Malformed or truncated.*carriage return')
                     if boundary == b'\r' else (ValueError, 'IDs/order differ'))
    with pytest.raises(error, match=reason) as caught:
        gsa_fastq.prepare_run(SimpleNamespace(out_dir=str(tmp_path)), row, downloader(payloads, []))
    message = caught.value.reason if boundary == b'\r' else str(caught.value)
    assert message.isprintable() and len(message) < 500
    assert '@left' not in message and '@right' not in message and 'zzz' not in message
    if boundary == b'\r':
        assert 'R1=<invalid>, R2=<invalid>' in message
    else:
        for i, base in enumerate((b'left\x1b\x00', b'right\x1b\x00'), 1):
            assert f'R{i}={mate_summary(base, i, 0)}' in message


@pytest.mark.parametrize('mate', [1, 2])
@pytest.mark.parametrize('problem', ['truncated', 'empty_id', 'not_header', 'quality', 'compression', 'cr', 'mixed'])
def test_persistent_malformed_pair_reports_both_headers_and_retries_only_bad_mate(tmp_path, mate, problem):
    row = manifest_row(groups=2, run='CRR909')
    args = SimpleNamespace(out_dir=str(tmp_path))
    cache = Path(gsa_fastq.cache_directory(args, row))
    good = payloads_for_row(row, count=2)
    headers = [b'@read3/1/1 desc', b'@read3/2/2 desc']
    body = b'ACTGCA\n+\n!#@!#@\n'
    names = list(good)[2:]
    for i, name in enumerate(names):
        good[name] = gzip.compress(fastq_bytes(1, i + 1, offset=2) + headers[i] + b'\n' + body)
    bad = names[mate - 1]
    if problem == 'empty_id':
        headers[mate - 1] = b'@'
    elif problem == 'not_header':
        headers[mate - 1] = b'ACTGCA'
    elif problem == 'quality':
        body = body.replace(b'!#@!#@', b'!#@!#')
    elif problem in ('truncated', 'compression'):
        body = b''
    bad_record = headers[mate - 1] + b'\n' + body
    if problem == 'cr':
        bad_record = bad_record.replace(b'\n', b'\r')
    elif problem == 'mixed':
        bad_record = headers[mate - 1] + b'\rACTGCA\r\n+\r!#@!#@\n'
    broken = gzip.compress(fastq_bytes(1, mate, offset=2) + bad_record)
    if problem == 'compression':
        broken += b'invalid gzip member'
    calls = []
    reason = 'Invalid GSA FASTQ compression stream' if problem == 'compression' else 'Malformed or truncated GSA FASTQ'
    with pytest.raises(gsa_fastq.GsaCorruptInputError, match=reason) as caught:
        gsa_fastq.prepare_run(args, row, downloader({**good, bad: broken}, calls))
    error = caught.value
    assert Path(error.path) == cache / bad
    assert calls == [*good, bad]
    assert not (cache / 'validated.json').exists() and not (cache / bad).exists()
    assert all((cache / name).read_bytes() == payload for name, payload in good.items() if name != bad)
    message = error.reason
    assert 'CRR909' in message and 'spot 4' in message
    for index, header in enumerate(headers, 1):
        preview = '<invalid>' if index == mate else mate_summary(b'read3', index, 2)
        assert f'R{index}={preview}' in message
        assert header.decode() not in message
    assert 'ACTGCA' not in message and '!#@!#' not in message
    row.update(gsa_fastq.prepare_run(args, row, downloader(good, calls)))
    assert calls == [*good, bad, bad]
    assert gsa_fastq.extract_run(args, row, tmp_path, 4, 4) == (1, 12)
    assert {name: (cache / name).read_bytes() for name in good} == good


def test_malformed_paired_stream_keeps_previous_extraction_and_cache(tmp_path, monkeypatch):
    row = manifest_row(groups=2)
    args = SimpleNamespace(out_dir=str(tmp_path))
    payloads = payloads_for_row(row, count=2)
    row.update(gsa_fastq.prepare_run(args, row, downloader(payloads, [])))
    cache = Path(gsa_fastq.cache_directory(args, row))
    proof = (cache / 'validated.json').read_bytes()
    output = tmp_path / 'out'
    assert gsa_fastq.extract_run(args, row, output, 1, 2) == (2, 40)
    previous = {p: p.read_bytes() for p in output.iterdir()}
    original_open = gsa_fastq._open_fastq

    def truncated(path):
        if Path(path).name == list(payloads)[-1]:
            return io.BytesIO(fastq_bytes(1, 2, offset=2) + b'@read3/2\x1b\t\xff' + b'z' * 5000 + b'\n')
        return original_open(path)

    with monkeypatch.context() as patch:
        patch.setattr(gsa_fastq, '_open_fastq', truncated)
        with pytest.raises(gsa_fastq.GsaCorruptInputError, match='Malformed or truncated') as caught:
            gsa_fastq.extract_run(args, row, output, 3, 4)
    message = str(caught.value)
    assert 'spot 4' in message and f"R1={mate_summary(b'read3', 1)}, R2=<invalid>" in message
    assert message.isprintable() and '@read3/2' not in message and len(message) - len(caught.value.path) < 350
    assert {p: p.read_bytes() for p in output.iterdir()} == previous
    assert gsa_fastq.extract_run(args, row, output, 3, 4) == (2, 40)
    for mate in (1, 2):
        assert gzip.decompress((output / f'CRR0001_{mate}.fastq.gz').read_bytes()) == fastq_bytes(2, mate, offset=2)
    assert (cache / 'validated.json').read_bytes() == proof
    assert {name: (cache / name).read_bytes() for name in payloads} == payloads


def assert_preserved_without_checksum(args, row, good, bad, damaged):
    cache = Path(gsa_fastq.cache_directory(args, row))
    calls = []
    inputs = {**good, bad: damaged}
    for _ in range(2):
        with pytest.raises(gsa_fastq.GsaCorruptInputError, match='Malformed or truncated.*<invalid>'):
            gsa_fastq.prepare_run(args, row, downloader(inputs, calls))
        assert calls == list(inputs)
        assert {p.name: p.read_bytes() for p in cache.iterdir()} == inputs


def broken_pair(row, mate, copies, problem):
    good = payloads_for_row(row, count=1)
    names = list(good)[-2:]
    merged = problem in ('eof', 'decoder')
    for i, name in enumerate(names, 1):
        title = (b'x' if merged else b'a') + f'/{i}'.encode() * copies + b' desc'
        seq, quality = (b'ACGTGGTT', b'@I@I@I@I') if merged else (b'ACGT', b'@!I#')
        raw = b'@' + title + b'\n' + seq + b'\n+' + title + b'\n' + quality + b'\n'
        if problem in ('split_next', 'split_missing_seq'):
            raw += f'@b/{i}\nGATT\n+\n!#@!\n'.encode()
        good[name] = gzip.compress(raw)
        if i == mate:
            if merged:
                damaged = gzip.compress(b'@' + title + seq + b'\n')
                if problem == 'decoder':
                    damaged += b'@!I#'
            else:
                shifted = raw.replace(b' desc\n@!I#', b' \ndesc\n@!I#')
                if problem == 'split_missing_seq':
                    # @b/1 is the same length as the next quality string. It
                    # must not pass as a sequence and make @!I# look like an ID.
                    shifted = shifted.replace(b'GATT\n', b'')
                damaged = gzip.compress(shifted)
    return good, names[mate - 1], damaged


AMBIGUOUS_CASES = ('merged_fields', 'split_joined', 'split_lost')
PRIVATE_FIELDS = ('ACGT', 'GCTAATGC', 'IIIIIIII', '!!!!####', '@!', 'GATT', '!#@!', 'PEER_TITLE_474')


def failure_report(error, captured):
    report = captured.out + captured.err + ''.join(traceback.format_exception(error))
    # Formatted tracebacks can omit suppressed context.
    pending, seen = [error], set()
    while pending:
        failure = pending.pop()
        if failure is None or failure in seen:
            continue
        seen.add(failure)
        report += repr(vars(failure)) + repr(failure)
        pending.extend((failure.__context__, failure.__cause__))
        pending.extend(getattr(failure, 'exceptions', ()))
    return report


def ambiguous_pair(row, mate, problem, *, checksum):
    """Lost boundaries can put read data in an apparently complete record."""
    files = json.loads(row['gsa_fastq_files'])
    good = {}
    for entry in files:
        i = entry['mate']
        if problem == 'merged_fields':
            raw = f'@x/{i}/{i}\nACGTGGTTGCTAATGC\n+x/{i}/{i}\nIIIIIIII!!!!####\n'.encode()
        else:
            raw = f'@a/{i} desc\nACGT\n+a/{i} desc\n@!I#\n@b/{i}\nGATT\n+b/{i}\n!#@!\n'.encode()
        if i != mate:
            raw = raw.replace(b'\nACGT', b' PEER_TITLE_474\nACGT').replace(b'\nGATT', b' PEER_TITLE_474\nGATT')
        good[entry['filename']] = gzip.compress(raw, mtime=0)
        if checksum:
            entry['expected_md5'] = hashlib.md5(good[entry['filename']], usedforsecurity=False).hexdigest()
    row['gsa_fastq_files'] = json.dumps(files)
    bad = files[mate - 1]['filename']
    if problem == 'merged_fields':
        damaged = f'@x/{mate}/{mate}ACGTGGTT\nGCTAATGC\n+x/{mate}/{mate}\nIIIIIIII\n!!!!####\n'.encode()
    else:
        following = f'@b/{mate}' if problem == 'split_joined' else ''
        damaged = f'@a/{mate} desc\nACGT\n+a/{mate} \ndesc\n@!I#{following}\nGATT\n+b/{mate}\n!#@!\n'.encode()
    return good, bad, gzip.compress(damaged)


@pytest.mark.parametrize('problem', AMBIGUOUS_CASES)
@pytest.mark.parametrize('mate', [1, 2])
@pytest.mark.parametrize('checksum', [False, True])
def test_ambiguous_pair_diagnostics_and_recovery(tmp_path, capsys, problem, mate, checksum):
    row = manifest_row()
    args = SimpleNamespace(out_dir=str(tmp_path))
    good, bad, damaged = ambiguous_pair(row, mate, problem, checksum=checksum)
    cache = Path(gsa_fastq.cache_directory(args, row))
    calls = []
    with pytest.raises(ValueError) as caught:
        gsa_fastq.prepare_run(args, row, downloader({**good, bad: damaged}, calls))
    error = caught.value
    position = 1 if problem == 'merged_fields' else 2
    diagnostic = error.__notes__[0] if checksum else str(error)
    assert f'CRR0001 at spot {position}:' in diagnostic and 'IDs/order differ' in diagnostic
    assert 'R1=' in diagnostic and 'R2=' in diagnostic
    report = failure_report(error, capsys.readouterr())
    assert not any(field in report for field in PRIVATE_FIELDS), diagnostic
    assert not (cache / 'validated.json').exists()
    if checksum:
        assert isinstance(caught.value, gsa_fastq.GsaCorruptInputError)
        assert 'checksum mismatch' in str(caught.value) and not (cache / bad).exists()
        assert calls == [*good, bad]
        row.update(gsa_fastq.prepare_run(args, row, downloader(good, calls)))
        assert calls == [*good, bad, bad]
        assert {name: (cache / name).read_bytes() for name in good} == good
        assert gsa_fastq.extract_run(args, row, tmp_path, 1, position) == (position, row['total_bases'])
    else:
        assert type(caught.value) is ValueError and calls == list(good)
        assert (cache / bad).read_bytes() == damaged


def test_paired_gzip_failure_at_eof_drops_decoder_context():
    raw = gzip.compress(fastq_bytes(1, 1)) + b'@!I#'
    with gzip.GzipFile(fileobj=io.BytesIO(raw)) as handle:
        records = gsa_fastq._records(handle, 'mate', paired=True)
        assert b''.join(next(records)) == fastq_bytes(1, 1)
        with pytest.raises(gsa_fastq.GsaCorruptInputError, match='compression stream') as caught:
            next(records)
    assert caught.value.__context__ is None and caught.value.__cause__ is None


@pytest.mark.parametrize('mate', [1, 2])
@pytest.mark.parametrize('copies', [1, 2])
@pytest.mark.parametrize('problem', ['eof', 'decoder', 'split', 'split_next', 'split_missing_seq'])
def test_unframed_input_never_reaches_paired_diagnostics(tmp_path, capsys, mate, copies, problem):
    row = manifest_row()
    args = SimpleNamespace(out_dir=str(tmp_path))
    good, bad, damaged = broken_pair(row, mate, copies, problem)
    if problem == 'split_missing_seq':
        assert_preserved_without_checksum(args, row, good, bad, damaged)
        with_provider_md5(row, good)
    calls = []
    with pytest.raises(gsa_fastq.GsaCorruptInputError) as caught:
        gsa_fastq.prepare_run(args, row, downloader({**good, bad: damaged}, calls))
    report = failure_report(caught.value, capsys.readouterr())
    assert not any(marker in report for marker in ('ACGT', 'GATT', '@!', '@I@I', '!#@!'))
    position = 2 if problem.startswith('split') else 1
    assert f'CRR0001 at spot {position}:' in str(caught.value)
    assert f'R{mate}=<invalid>' in str(caught.value)
    other = mate_summary(b'b', 3 - mate) if position == 2 else mate_summary(b'x', 3 - mate, copies)
    if problem == 'split':
        other = '<missing>'
    assert f'R{3 - mate}={other}' in str(caught.value)
    cache = Path(gsa_fastq.cache_directory(args, row))
    assert calls == [*good, bad] and not (cache / bad).exists() and not (cache / 'validated.json').exists()
    row.update(gsa_fastq.prepare_run(args, row, downloader(good, calls)))
    assert calls == [*good, bad, bad]
    assert {name: (cache / name).read_bytes() for name in good} == good
    with gsa_fastq.open_validated_spots(args, row) as spots:
        assert len(list(spots)) == (2 if problem in ('split_next', 'split_missing_seq') else 1)
    assert gsa_fastq.extract_run(args, row, tmp_path, 1, row['total_spots']) == (row['total_spots'], row['total_bases'])


@pytest.mark.parametrize('mate', [1, 2])
@pytest.mark.parametrize('description,echo', [(b' desc', True), (b'', False)])
@pytest.mark.parametrize('quality', [b'@I@I@I@I', b'+I+I+I+I'])
def test_merged_header_and_sequence_are_never_previewed(tmp_path, monkeypatch, mate, description, echo, quality):
    row = manifest_row()
    args = SimpleNamespace(out_dir=str(tmp_path))
    payloads = {}
    for i, name in enumerate(payloads_for_row(row), 1):
        title = f'x/{i}/{i}'.encode() + description
        data = b'@' + title + b'\nACGTGGTT\n+' + (title if echo else b'') + b'\n' + quality + b'\n'
        payloads[name] = gzip.compress(data)
    bad = list(payloads)[mate - 1]
    merged = gzip.decompress(payloads[bad]).replace(b'\n', b'', 1)
    calls = []
    cache = Path(gsa_fastq.cache_directory(args, row))
    with pytest.raises(gsa_fastq.GsaCorruptInputError, match='Malformed or truncated') as caught:
        gsa_fastq.prepare_run(args, row, downloader({**payloads, bad: gzip.compress(merged)}, calls))
    message = caught.value.reason
    assert 'CRR0001 at spot 1' in message and f"R{3 - mate}={mate_summary(b'x', 3 - mate, 2)}" in message
    assert f'R{mate}=<' in message and 'ACGTGGTT' not in message and quality.decode() not in message
    assert calls == [*payloads, bad] and not (cache / bad).exists() and not (cache / 'validated.json').exists()

    row.update(gsa_fastq.prepare_run(args, row, downloader(payloads, calls)))
    assert calls == [*payloads, bad, bad]
    proof = (cache / 'validated.json').read_bytes()
    out = tmp_path / 'out'
    assert gsa_fastq.extract_run(args, row, out, 1, 1) == (1, 16)
    previous = {p: p.read_bytes() for p in out.iterdir()}
    original = gsa_fastq._open_fastq
    with monkeypatch.context() as patch:
        patch.setattr(gsa_fastq, '_open_fastq', lambda path: io.BytesIO(merged) if Path(path).name == bad else original(path))
        with pytest.raises(gsa_fastq.GsaCorruptInputError) as caught:
            gsa_fastq.extract_run(args, row, out, 1, 1)
    assert caught.value.reason == message
    assert {p: p.read_bytes() for p in out.iterdir()} == previous
    assert gsa_fastq.extract_run(args, row, out, 1, 1) == (1, 16)
    for i, data in enumerate(payloads.values(), 1):
        expected = gzip.decompress(data).replace(f'/{i}/{i}'.encode(), f'/{i}'.encode())
        assert gzip.decompress((out / f'CRR0001_{i}.fastq.gz').read_bytes()) == expected
    assert (cache / 'validated.json').read_bytes() == proof
    assert {name: (cache / name).read_bytes() for name in payloads} == payloads


@pytest.mark.parametrize('mate', [1, 2])
@pytest.mark.parametrize('copies', [1, 2])
@pytest.mark.parametrize('groups', [1, 2])
def test_separator_cannot_shift_quality_into_paired_diagnostic(tmp_path, capsys, mate, copies, groups):
    row = manifest_row(groups=groups)
    args = SimpleNamespace(out_dir=str(tmp_path))
    good = payloads_for_row(row, count=2)
    names = list(good)[-2:]
    for i, name in enumerate(names, 1):
        suffix = f'/{i}'.encode() * copies
        good[name] = gzip.compress(b'@a' + suffix + b'\nA\n+\n!\n@b' + suffix + b'\nACGT\n+\n@!I#\n')
    bad = names[mate - 1]
    suffix = f'/{mate}'.encode() * copies
    shifted = b'@a' + suffix + b'\nA\n+\r!\r@b' + suffix + b'\rACGT\n+\n@!I#\n'
    calls = []
    assert_preserved_without_checksum(args, row, good, bad, gzip.compress(shifted))
    with_provider_md5(row, good)
    with pytest.raises(gsa_fastq.GsaCorruptInputError) as caught:
        gsa_fastq.prepare_run(args, row, downloader({**good, bad: gzip.compress(shifted)}, calls))
    message = str(caught.value)
    captured = capsys.readouterr()
    report = message + str(getattr(caught.value, '__notes__', [])) + captured.out + captured.err
    assert 'ACGT' not in report and '@!I#' not in report
    assert 'Malformed or truncated GSA FASTQ' in message
    assert f'CRR0001 at spot {2 * groups - 1}:' in message
    assert f'R{mate}=<invalid>' in message and f"R{3 - mate}={mate_summary(b'a', 3 - mate, copies)}" in message
    cache = Path(gsa_fastq.cache_directory(args, row))
    assert calls == [*good, bad] and not (cache / 'validated.json').exists()
    row.update(gsa_fastq.prepare_run(args, row, downloader(good, calls)))
    assert calls == [*good, bad, bad]
    assert gsa_fastq.extract_run(args, row, tmp_path, 2 * groups - 1, 2 * groups) == (2, 10)
    for i, name in enumerate(names, 1):
        expected = gzip.decompress(good[name]).replace(f'/{i}/{i}'.encode(), f'/{i}'.encode())
        assert gzip.decompress((tmp_path / f'CRR0001_{i}.fastq.gz').read_bytes()) == expected
        assert (cache / name).read_bytes() == good[name]


@pytest.mark.parametrize('mate', [1, 2])
@pytest.mark.parametrize('field', ['header', 'sequence', 'separator', 'quality'])
def test_embedded_cr_rejected_before_cache_or_extraction(tmp_path, monkeypatch, mate, field):
    args = SimpleNamespace(out_dir=str(tmp_path))
    row = manifest_row()
    names = list(payloads_for_row(row))
    good = {name: gzip.compress(f'@x/{i}/{i}\nGG\n+\nII\n'.encode()) for i, name in enumerate(names, 1)}
    bad = names[mate - 1]
    header = f'@x/{mate}/{mate}'.encode()
    raw = header + {
        'header': b'\rAC\r+\rII\r' + header.replace(b'x', b'y') + b'\nTT\n+\n##\n',
        'sequence': b'\r\nAC\rGT\n+\n!!!!!\n',
        'separator': b'\nGT\n+comment\r\r\n!!\n',
        'quality': b'\nACGTA\n+\r\n@!\rI#\n',
    }[field]
    assert_preserved_without_checksum(args, row, good, bad, gzip.compress(raw))
    with_provider_md5(row, good)
    cache = Path(gsa_fastq.cache_directory(args, row))
    with pytest.raises(gsa_fastq.GsaCorruptInputError, match='Malformed or truncated') as caught:
        gsa_fastq.prepare_run(args, row, downloader({**good, bad: gzip.compress(raw)}, []))
    message = caught.value.reason
    assert 'spot 1' in message and f'R{mate}=<invalid>' in message
    assert f"R{3 - mate}={mate_summary(b'x', 3 - mate, 2)}" in message
    assert not any(part in message for part in ('AC', '@y', 'TT', '##', '@!', 'comment'))
    assert not (cache / 'validated.json').exists()
    row.update(gsa_fastq.prepare_run(args, row, downloader(good, [])))
    proof = (cache / 'validated.json').read_bytes()
    out = tmp_path / 'out'
    assert gsa_fastq.extract_run(args, row, out, 1, 1) == (1, 4)
    before = {p: p.read_bytes() for p in out.iterdir()}
    original = gsa_fastq._open_fastq
    with monkeypatch.context() as patch:
        patch.setattr(gsa_fastq, '_open_fastq', lambda path: io.BytesIO(raw) if Path(path).name == bad else original(path))
        with pytest.raises(gsa_fastq.GsaCorruptInputError, match='spot 1'):
            gsa_fastq.extract_run(args, row, out, 1, 1)
    assert {p: p.read_bytes() for p in out.iterdir()} == before
    assert gsa_fastq.extract_run(args, row, out, 1, 1) == (1, 4)
    assert (cache / 'validated.json').read_bytes() == proof
    assert {name: (cache / name).read_bytes() for name in good} == good


@pytest.mark.parametrize('compression', ['gz', 'bz2', 'plain'])
def test_gzip_bzip2_and_plain_fastq_inputs(tmp_path, compression):
    row = manifest_row(False)
    files = json.loads(row['gsa_fastq_files'])
    entry = files[0]
    name = 'CRR0001.fq' + ('.' + compression if compression != 'plain' else '')
    entry['filename'] = name
    entry['sources'][0]['url'] = entry['sources'][0]['url'].rsplit('/', 1)[0] + '/' + name
    row['gsa_fastq_files'] = json.dumps(files)
    raw = fastq_bytes()
    payload = gzip.compress(raw) if compression == 'gz' else bz2.compress(raw) if compression == 'bz2' else raw
    stats = gsa_fastq.prepare_run(SimpleNamespace(out_dir=str(tmp_path)), row, downloader({name: payload}, []))
    assert stats['total_spots'] == 4
    assert stats['total_bases'] == 40


def test_provider_checksum_and_corruption_retry(tmp_path):
    row = manifest_row(False)
    files = json.loads(row['gsa_fastq_files'])
    payloads = payloads_for_row(row)
    name = files[0]['filename']
    files[0]['expected_md5'] = hashlib.md5(payloads[name]).hexdigest()
    files[0]['expected_bytes'] = len(payloads[name])
    row['gsa_fastq_files'] = json.dumps(files)
    calls = []
    def transfer(**kwargs):
        calls.append(kwargs)
        Path(kwargs['output_path']).write_bytes(b'bad bytes' if len(calls) == 1 else payloads[name])
        return True
    stats = gsa_fastq.prepare_run(SimpleNamespace(out_dir=str(tmp_path)), row, transfer)
    assert stats['total_spots'] == 4
    assert len(calls) == 2


def test_wrong_pair_with_provider_checksum_retries_the_corrupt_mate(tmp_path):
    row = manifest_row()
    files = json.loads(row['gsa_fastq_files'])
    payloads = payloads_for_row(row)
    mate = files[1]['filename']
    files[1]['expected_md5'] = hashlib.md5(payloads[mate], usedforsecurity=False).hexdigest()
    row['gsa_fastq_files'] = json.dumps(files)
    calls = []

    def transfer(**kwargs):
        name = kwargs['source_candidates'][0]['url'].rsplit('/', 1)[-1]
        calls.append(name)
        payload = gzip.compress(fastq_bytes(4, 2, offset=20)) if name == mate and calls.count(mate) == 1 else payloads[name]
        Path(kwargs['output_path']).write_bytes(payload)
        return True

    stats = gsa_fastq.prepare_run(SimpleNamespace(out_dir=str(tmp_path)), row, transfer)
    assert stats['total_spots'] == 4
    assert calls == [files[0]['filename'], mate, mate]


@pytest.mark.parametrize('persistent', [False, True])
def test_duplicate_suffix_error_preserves_checksum_recovery_and_retry_counts(tmp_path, capsys, persistent):
    row = manifest_row()
    args = SimpleNamespace(out_dir=str(tmp_path))
    files = json.loads(row['gsa_fastq_files'])
    payloads = {}
    for entry in files:
        mate = entry['mate']
        suffix = f'/{mate}'.encode()
        data = gzip.compress(fastq_bytes(2, mate).replace(suffix, suffix * 2))
        entry['expected_md5'] = hashlib.md5(data, usedforsecurity=False).hexdigest()
        payloads[entry['filename']] = data
    row['gsa_fastq_files'] = json.dumps(files)
    first, second = payloads
    corrupt = gzip.compress(gzip.decompress(payloads[second]).replace(b'@read1/2/2', b'@read1/1/2'))
    calls = []

    def transfer(**kwargs):
        data = dict(payloads)
        if persistent or second not in calls:
            data[second] = corrupt
        return downloader(data, calls)(**kwargs)

    directory = Path(gsa_fastq.cache_directory(args, row))
    if persistent:
        with pytest.raises(gsa_fastq.GsaCorruptInputError, match='checksum mismatch') as error:
            gsa_fastq.prepare_run(args, row, transfer)
        assert Path(error.value.path) == directory / second
        assert any('spot 2' in note and 'duplicated' in note for note in error.value.__notes__)
        assert not (directory / second).exists() and not (directory / 'validated.json').exists()
        assert not capsys.readouterr().err
        stats = gsa_fastq.prepare_run(args, row, downloader(payloads, calls))
    else:
        stats = gsa_fastq.prepare_run(args, row, transfer)
    assert calls == [first, second, second] + ([second] if persistent else [])
    assert stats['total_spots'] == 2
    assert all((directory / name).read_bytes() == payload for name, payload in payloads.items())
    assert capsys.readouterr().err.count('corrected duplicated mate suffixes in 2 pairs') == 1


def test_truncated_compression_is_not_published_as_valid_cache(tmp_path):
    row = manifest_row(False)
    payloads = payloads_for_row(row)
    payloads = {name: data[:-8] for name, data in payloads.items()}
    args = SimpleNamespace(out_dir=str(tmp_path))
    calls = []
    with pytest.raises(gsa_fastq.GsaCorruptInputError, match='compression'):
        gsa_fastq.prepare_run(args, row, downloader(payloads, calls))
    assert len(calls) == 2
    assert not (Path(gsa_fastq.cache_directory(args, row)) / 'validated.json').exists()


@pytest.mark.parametrize('problem', ['ids', 'count'])
def test_mismatched_pairs_fail_before_any_processed_fastq(tmp_path, problem):
    row = manifest_row()
    payloads = payloads_for_row(row)
    second = json.loads(row['gsa_fastq_files'])[1]['filename']
    payloads[second] = gzip.compress(fastq_bytes(3 if problem == 'count' else 4, mate=2, offset=1 if problem == 'ids' else 0))
    args = SimpleNamespace(out_dir=str(tmp_path))
    with pytest.raises(ValueError, match='counts differ|IDs/order differ'):
        gsa_fastq.prepare_run(args, row, downloader(payloads, []))
    assert not (Path(gsa_fastq.cache_directory(args, row)) / 'validated.json').exists()
    assert not (tmp_path / 'getfastq').exists()


def test_interrupted_download_preserves_part_and_retries_on_next_invocation(tmp_path):
    row = manifest_row(False)
    args = SimpleNamespace(out_dir=str(tmp_path))
    payload = next(iter(payloads_for_row(row).values()))
    def interrupt(**kwargs):
        Path(kwargs['output_path']).write_bytes(payload[:15])
        return False
    with pytest.raises(OSError, match='download failed'):
        gsa_fastq.prepare_run(args, row, interrupt)
    def resume(**kwargs):
        assert kwargs['resume_existing'] is True
        assert Path(kwargs['output_path']).read_bytes() == payload[:15]
        with open(kwargs['output_path'], 'ab') as handle:
            handle.write(payload[15:])
        return True
    assert gsa_fastq.prepare_run(args, row, resume)['total_spots'] == 4


def test_changed_manifest_is_a_separate_input_cache(tmp_path):
    row = manifest_row(False)
    args = SimpleNamespace(out_dir=str(tmp_path))
    first = gsa_fastq.cache_directory(args, row)
    files = json.loads(row['gsa_fastq_files'])
    files[0]['expected_bytes'] = 12
    row['gsa_fastq_files'] = json.dumps(files)
    assert gsa_fastq.cache_directory(args, row) != first


def test_changed_cached_bytes_trigger_validation_and_recovery(tmp_path):
    row = manifest_row(False)
    payloads = payloads_for_row(row)
    args = SimpleNamespace(out_dir=str(tmp_path))
    calls = []
    gsa_fastq.prepare_run(args, row, downloader(payloads, calls))
    path = Path(gsa_fastq.cache_directory(args, row)) / next(iter(payloads))
    path.write_bytes(b'bad cache')
    assert gsa_fastq.prepare_run(args, row, downloader(payloads, calls))['total_spots'] == 4
    assert len(calls) == 2


@pytest.mark.parametrize('mutate', [
    lambda files: files[0].update(filename='../escape.fastq.gz'),
    lambda files: files[0]['sources'][0].update(url='file:///etc/passwd'),
    lambda files: files[0]['sources'][0].update(url='https://other.example/CRR0001/input.fastq.gz'),
    lambda files: files[0].update(mate=2),
    lambda files: files[0].update(group=10),
    lambda files: files[0].update(expected_md5='bad'),
])
def test_invalid_manifest_rejected_before_download(mutate):
    row = manifest_row()
    files = json.loads(row['gsa_fastq_files'])
    mutate(files)
    row['gsa_fastq_files'] = json.dumps(files)
    with pytest.raises((ValueError, TypeError)):
        gsa_fastq.read_manifest(row)


def test_symlink_payload_never_overwrites_target(tmp_path):
    row = manifest_row(False)
    args = SimpleNamespace(out_dir=str(tmp_path))
    directory = Path(gsa_fastq.cache_directory(args, row))
    target = tmp_path / 'user-file'
    target.write_text('preserve')
    (directory / json.loads(row['gsa_fastq_files'])[0]['filename']).symlink_to(target)
    with pytest.raises(ValueError, match='regular file'):
        gsa_fastq.prepare_run(args, row, downloader(payloads_for_row(row), []))
    assert target.read_text() == 'preserve'


def test_measured_counts_replace_blanks_without_private_flag(tmp_path):
    row = manifest_row()
    metadata = Metadata.from_DataFrame(pandas.DataFrame([row]))
    result = gsa_fastq.prepare_gsa_metadata(SimpleNamespace(out_dir=str(tmp_path)), metadata, downloader(payloads_for_row(row), []))
    assert result.df.loc[0, 'total_spots'] == 4
    assert result.df.loc[0, 'total_bases'] == 80
    assert result.df.loc[0, 'spot_length'] == 20
    assert result.df.loc[0, 'private_file'] == 'no'


def test_preparing_multiple_gsa_runs_keeps_metadata_order_and_counts(tmp_path):
    first = manifest_row(False)
    second = {key: value.replace('CRR0001', 'CRR0002') if isinstance(value, str) else value
              for key, value in first.items()}
    rows = [second, first]
    metadata = Metadata.from_DataFrame(pandas.DataFrame(rows))
    payloads = {**payloads_for_row(first), **payloads_for_row(second)}
    barrier = threading.Barrier(2)
    transfer = downloader(payloads, [])

    def concurrent_download(**kwargs):
        barrier.wait(timeout=5)
        return transfer(**kwargs)

    args = SimpleNamespace(out_dir=str(tmp_path), gsa_download_max_concurrency=2)
    result = gsa_fastq.prepare_gsa_metadata(args, metadata, concurrent_download, max_workers=4)
    assert result.df['run'].tolist() == ['CRR0002', 'CRR0001']
    assert result.df['total_spots'].tolist() == [4, 4]
    assert result.df['total_bases'].tolist() == [40, 40]
    assert result.df['read_count_status'].tolist() == ['measured', 'measured']


def test_single_gsa_run_prefetches_mates_concurrently_with_one_shared_budget(tmp_path):
    row = manifest_row()
    payloads = payloads_for_row(row)
    option = SimpleNamespace(out_dir=str(tmp_path), threads=4, gsa_download_max_concurrency=2)
    metadata = Metadata.from_DataFrame(pandas.DataFrame([row]))
    barrier = threading.Barrier(2)
    transfer = downloader(payloads, [])

    def concurrent_download(**kwargs):
        barrier.wait(timeout=5)
        return transfer(**kwargs)

    result = gsa_fastq.prepare_gsa_metadata(option, metadata, concurrent_download, max_workers=1)
    assert result.df.loc[0, 'total_spots'] == 4
    assert result.df.loc[0, 'total_bases'] == 80
    assert result.df.loc[0, 'gsa_input_fingerprint'] == gsa_fastq.prepare_run(
        option, row, lambda **_: pytest.fail('verified mates were already cached'),
    )['gsa_input_fingerprint']


def test_gsa_parallel_failure_keeps_successful_mate_and_partial_bytes(tmp_path):
    row = manifest_row()
    payloads = payloads_for_row(row)
    first, second = list(payloads)
    option = SimpleNamespace(out_dir=str(tmp_path))
    transfer = downloader(payloads, [])

    def interrupted_download(**kwargs):
        if kwargs['source_candidates'][0]['url'].endswith(second):
            Path(kwargs['output_path']).write_bytes(payloads[second][:5])
            return False
        return transfer(**kwargs)

    with pytest.raises(OSError, match='GSA FASTQ download failed'):
        gsa_fastq.prepare_run(option, row, interrupted_download, max_file_workers=2)
    directory = Path(gsa_fastq.cache_directory(option, row))
    assert (directory / first).read_bytes() == payloads[first]
    assert (directory / (second + '.part')).read_bytes() == payloads[second][:5]
    assert not (directory / 'validated.json').exists()
    calls = []
    gsa_fastq.prepare_run(option, row, downloader(payloads, calls), max_file_workers=2)
    assert calls == [second]


def test_explicit_header_mates_must_match_manifest(tmp_path):
    row = manifest_row()
    payloads = payloads_for_row(row)
    second = json.loads(row['gsa_fastq_files'])[1]['filename']
    payloads[second] = gzip.compress(fastq_bytes(mate=1))
    with pytest.raises(ValueError, match='contradicts its mate'):
        gsa_fastq.prepare_run(SimpleNamespace(out_dir=str(tmp_path)), row, downloader(payloads, []))


def test_same_size_read_counts_do_not_hide_changed_input_contents(tmp_path):
    row = manifest_row(False)
    payloads = payloads_for_row(row)
    args = SimpleNamespace(out_dir=str(tmp_path))
    initial = gsa_fastq.prepare_run(args, row, downloader(payloads, []))
    path = Path(gsa_fastq.cache_directory(args, row)) / next(iter(payloads))
    path.write_bytes(gzip.compress(fastq_bytes().replace(b'AAAAAAAAAA', b'CCCCCCCCCC'), mtime=0))
    updated = gsa_fastq.prepare_run(args, row, downloader(payloads, []))
    assert initial['total_spots'] == updated['total_spots']
    assert initial['total_bases'] == updated['total_bases']
    assert initial['gsa_input_fingerprint'] != updated['gsa_input_fingerprint']


def test_staged_gsa_cache_is_reused_without_recovery_in_process_mode(tmp_path):
    row = manifest_row(False)
    payloads = payloads_for_row(row)
    calls = []
    args = SimpleNamespace(out_dir=str(tmp_path / 'prefetch'), prefetch_dir=str(tmp_path / 'raw'))
    download = downloader(payloads, calls)
    expected = gsa_fastq.prepare_run(args, row, download)
    args.out_dir = str(tmp_path / 'process')
    assert gsa_fastq.prepare_run(args, row, download, cache_only=True) == expected
    path = Path(gsa_fastq.cache_directory(args, row)) / next(iter(payloads))
    path.write_bytes(b'changed')
    with pytest.raises(ValueError, match='must be prefetched again'):
        gsa_fastq.prepare_run(args, row, download, cache_only=True)
    assert len(calls) == 1
