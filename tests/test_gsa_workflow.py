from contextlib import contextmanager
import errno
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from types import SimpleNamespace

import pandas
import pytest

from amalgkit import getfastq, getfastq_sampling as sampling, gsa, gsa_fastq, logging_utils
from amalgkit.gsa_select import defer_unknown_count_filter, defer_unknown_count_dedup, DEFERRED_COLUMN
from amalgkit.gsa_snapshot import publish_gsa_snapshot, preferred_gsa_snapshot, verified_gsa_snapshot
from amalgkit.main import build_main_parser, main
from amalgkit.metadata_utils import Metadata, load_metadata
from amalgkit.quant import build_quant_tasks
from tests.support.gsa import manifest_row, payloads_for_row, fake_pages, fastq_bytes
from tests.test_gsa_fastq import (
    AMBIGUOUS_CASES, PRIVATE_FIELDS, ambiguous_pair, broken_pair, downloader, legacy_paired_cache, mate_summary,
    with_provider_md5, write_legacy_proof,
)

pytestmark = pytest.mark.integration


def write_metadata(tmp_path, rows):
    directory = tmp_path / 'metadata'
    directory.mkdir(exist_ok=True)
    table = Metadata.from_DataFrame(pandas.DataFrame(rows))
    table.df.to_csv(directory / 'metadata.tsv', sep='\t', index=False)
    return table


def native_args(tmp_path, *extra):
    return build_main_parser().parse_args(['getfastq', '--out_dir', str(tmp_path), '--fastp', 'no',
                                          '--min_read_length', '1', '--threads', '1', '--internal_jobs', '1', *extra])


def paired_cli_argv(tmp_path, monkeypatch, jobs, *extra, debug=False):
    # main() reconfigures the application logger and sanitizes sys.path in place.
    monkeypatch.setattr(logging_utils, 'LOGGER_NAME', 'amalgkit.test_gsa_cli')
    monkeypatch.setattr(sys, 'path', sys.path.copy())
    # Exercise grouped reporting even when the test runner detects just one CPU.
    flags = ['--debug'] if debug else []
    return ['amalgkit', *flags, 'getfastq', '--out_dir', str(tmp_path), '--fastp', 'no',
            '--threads', '2', '--internal_cpu_budget', '2', '--internal_jobs', str(jobs), *extra]


def snapshot_args(tmp_path):
    args = native_args(tmp_path)
    args._capture_gsa_source = True
    load_metadata(args)
    return args


def forbid_sra(*args, **kwargs):
    raise AssertionError('Native GSA must not use Entrez, SRA download, fasterq-dump, or private FASTQ')


def install_native_inputs(monkeypatch, row, payloads=None):
    calls = []
    monkeypatch.setattr(getfastq, 'check_getfastq_dependency', lambda args: None)
    monkeypatch.setattr(getfastq, 'download_sra', forbid_sra)
    monkeypatch.setattr(getfastq, 'run_fasterq_dump', forbid_sra)
    monkeypatch.setattr(getfastq, 'sequence_extraction_private', forbid_sra)
    monkeypatch.setattr(getfastq, '_call_getfastq_getxml', forbid_sra)
    monkeypatch.setattr(getfastq, 'download_file_from_candidate_sources', downloader(payloads or payloads_for_row(row), calls))
    return calls


def unavailable_seqkit(**kwargs):
    raise OSError('exercise the Python rewrite')


def simulate_seqkit_rewrite(monkeypatch, branch):
    # Exercise rename_reads and the actual replace arguments. SeqKit writes LF
    # and bare separators. A failed process can leave a partial output behind.
    inputs = []

    def replace(command, **kwargs):
        assert command[1] == 'replace'
        raw = gzip.decompress(Path(command[-1]).read_bytes())
        inputs.append(raw)
        output = Path(command[command.index('-o') + 1])
        if branch == 'python':
            output.write_bytes(b'partial')
            return subprocess.CompletedProcess(command, 1, b'', b'interrupted')
        pattern = re.compile(command[command.index('-p') + 1])
        replacement = command[command.index('-r') + 1].replace('$1', r'\g<1>').replace('$2', r'\g<2>')
        lines = raw.decode().splitlines()
        for i in range(0, len(lines), 4):
            lines[i] = '@' + pattern.sub(replacement, lines[i][1:])
            lines[i + 2] = '+'
        output.write_bytes(gzip.compress(('\n'.join(lines) + '\n').encode()))
        return subprocess.CompletedProcess(command, 0, b'', b'')

    monkeypatch.setattr(getfastq.subprocess, 'run', replace)
    return inputs


@pytest.mark.parametrize('branch', ['python', 'seqkit'])
def test_identical_gsa_pairs_match_ordinary_trinity_output_after_conversion(tmp_path, monkeypatch, branch):
    inputs = simulate_seqkit_rewrite(monkeypatch, branch)
    outputs = []
    for copies in (2, 1):
        root = tmp_path / str(copies)
        root.mkdir()
        row = manifest_row()
        write_metadata(root, [row])
        payloads = {}
        for mate, name in enumerate(payloads_for_row(row), 1):
            suffix = f'/{mate}'.encode()
            title = b'x' + suffix * copies + b' desc'
            other = b'y' + suffix + b' notes'
            payloads[name] = gzip.compress(b'@' + title + b'\r\nAC\r\n+' + title + b'\r\nII\r\n'
                                           b'@' + other + b'\nTG\r\n+' + other + b'\n##\n')
        calls = install_native_inputs(monkeypatch, row, payloads)
        args = native_args(root, '--treat_identical_paired_as_single', 'yes', '--read_name', 'trinity')
        directory = root / 'getfastq/CRR0001'
        cache = Path(gsa_fastq.cache_directory(args, row))
        with monkeypatch.context() as patch:
            def interrupted(*args, **kwargs):
                raise OSError('interrupted after rewrite')

            patch.setattr(getfastq, 'rename_fastq', interrupted)
            with pytest.raises(OSError, match='interrupted after rewrite'):
                getfastq.getfastq_main(args)
        assert not list(directory.glob('*.amalgkit.fastq.gz'))
        proof = (cache / 'validated.json').read_bytes()
        assert {name: (cache / name).read_bytes() for name in payloads} == payloads
        getfastq.getfastq_main(args)
        output = directory / 'CRR0001.amalgkit.fastq.gz'
        assert list(directory.glob('*.amalgkit.fastq.gz')) == [output]
        outputs.append(gzip.decompress(output.read_bytes()))
        assert calls == list(payloads)
        assert (cache / 'validated.json').read_bytes() == proof
        assert {name: (cache / name).read_bytes() for name in payloads} == payloads

    assert inputs == [b'@x/1 desc\r\nAC\r\n+x/1 desc\r\nII\r\n@y/1 notes\nTG\r\n+y/1 notes\n##\n'] * 4
    expected = (b'@x/1\nAC\r\n+x/1 desc\r\nII\r\n@y/1\nTG\r\n+y/1 notes\n##\n' if branch == 'python'
                else b'@x/1\nAC\n+\nII\n@y/1\nTG\n+\n##\n')
    assert outputs == [expected, expected]


@pytest.mark.parametrize('branch', ['python', 'seqkit'])
@pytest.mark.parametrize('cleanup', [False, True])
@pytest.mark.parametrize('method', ['contiguous', 'random'])
def test_paired_rewrite_matches_ordinary_reads_after_partial_failure(tmp_path, monkeypatch, branch, cleanup, method):
    inputs = simulate_seqkit_rewrite(monkeypatch, branch)
    rewrite = getfastq.run_seqkit_replace_command

    def interrupted(**kwargs):
        if kwargs['suffix'] == '/2':
            raise KeyboardInterrupt()
        return rewrite(**kwargs)

    results = []
    for copies in (1, 2):
        root = tmp_path / str(copies)
        root.mkdir()
        row = manifest_row(groups=2)
        write_metadata(root, [row])
        payloads = {}
        for entry in gsa_fastq.read_manifest(row):
            mate, group = entry['mate'], entry['group']
            suffix = f'/{mate}'.encode()
            title = b'x' + suffix * copies + b' desc' if not group else b'y' + suffix + b' notes'
            seq = b'AC' if mate == 1 else b'TG'
            payloads[entry['filename']] = gzip.compress(
                b'@' + title + b'\r\n' + seq + b'\n+' + title + b'\r\n!I\n')
        calls = install_native_inputs(monkeypatch, row, payloads)
        args = native_args(root, '--sampling_method', method, '--read_name', 'trinity')
        args.remove_tmp = cleanup
        cache = Path(gsa_fastq.cache_directory(args, row))
        out = root / 'getfastq/CRR0001'
        # Interrupt rename_reads after a successful R1, before the R2 command.
        with monkeypatch.context() as patch:
            patch.setattr(getfastq, 'run_seqkit_replace_command', interrupted)
            with pytest.raises(KeyboardInterrupt):
                getfastq.getfastq_main(args)
        assert (out / 'CRR0001_1.rename.fastq.gz').is_file()
        assert not list(out.glob('*.amalgkit.fastq.gz'))
        proof = (cache / 'validated.json').read_bytes()
        assert {n: (cache / n).read_bytes() for n in payloads} == payloads
        getfastq.getfastq_main(args)
        paths = [out / f'CRR0001_{i}.amalgkit.fastq.gz' for i in (1, 2)]
        results.append([gzip.decompress(p.read_bytes()) for p in paths])
        for mate, data in enumerate(results[-1], 1):
            names = [f'{x}/{mate}'.encode() for x in ('x', 'y')]
            lines = data.splitlines()
            assert lines[::4] == [b'@' + name for name in names]
            assert lines[1::4] == [b'AC' if mate == 1 else b'TG'] * 2
            assert lines[2::4] == ([b'+'] * 2 if branch == 'seqkit'
                                   else [b'+' + names[0] + b' desc', b'+' + names[1] + b' notes'])
            assert lines[3::4] == [b'!I', b'!I']
            assert data.count(b'\r\n') == (2 if branch == 'python' and method == 'contiguous' else 0)
        assert getfastq.validate_paired_fastq_record_counts(
            {'sra_id': row['run'], 'layout': 'paired'}, str(out), '.amalgkit.fastq.gz') == (2, 2)
        assert (cache / 'validated.json').read_bytes() == proof
        assert {n: (cache / n).read_bytes() for n in payloads} == payloads
        assert calls == list(payloads)
    assert results[0] == results[1]
    assert len(inputs) == 6 and inputs[:3] == inputs[3:]


@pytest.mark.parametrize('copies', [1, 2])
def test_paired_rename_double_failure_retries_from_complete_inputs(tmp_path, monkeypatch, copies):
    args = native_args(tmp_path, '--read_name', 'trinity')
    args.remove_tmp = False
    row = manifest_row()
    payloads = {}
    for i, name in enumerate(payloads_for_row(row), 1):
        suffix = f'/{i}'.encode() * copies
        payloads[name] = gzip.compress(b''.join(
            b'@' + key + suffix + b' desc\r\nAC\n+' + key + suffix + b' desc\r\n!I\n' for key in (b'x', b'y')))
    row.update(gsa_fastq.prepare_run(args, row, downloader(payloads, [])))
    out = tmp_path / 'out'
    assert gsa_fastq.extract_run(args, row, out, 1, 2) == (2, 8)
    before = {p: p.read_bytes() for p in out.iterdir()}
    stat = dict(sra_id=row['run'], layout='paired', getfastq_sra_dir=str(out))
    close = gzip.GzipFile.close
    writers = []

    def fail_close(handle):
        writing = not handle.closed and handle.writable() and handle.name
        close(handle)
        if writing:
            writers.append(handle)
            if len(writers) == 2:
                raise OSError('writer close failed')

    def failed_seqkit(input_path, output_path, **kwargs):
        partial = gzip.decompress(Path(input_path).read_bytes()).splitlines(keepends=True)[:4]
        Path(output_path).write_bytes(gzip.compress(b''.join(partial)))
        raise OSError('SeqKit stopped early')

    monkeypatch.setattr(getfastq, 'run_seqkit_replace_command', failed_seqkit)
    with monkeypatch.context() as patch:
        patch.setattr(gzip.GzipFile, 'close', fail_close)
        with pytest.raises(OSError, match='writer close failed'):
            getfastq.rename_reads(stat.copy(), args, str(out))
    assert {p: p.read_bytes() for p in before} == before
    assert getfastq.get_newest_intermediate_file_extension(stat.copy(), str(out)) == '.fastq.gz'
    assert not (out / 'CRR0001_2.rename.fastq.gz').exists()
    getfastq.rename_reads(stat.copy(), args, str(out))
    for i in (1, 2):
        data = gzip.decompress((out / f'CRR0001_{i}.rename.fastq.gz').read_bytes())
        assert data == b''.join(f'@{key}/{i}\nAC\n+{key}/{i} desc\r\n!I\n'.encode() for key in ('x', 'y'))
    assert {p: p.read_bytes() for p in before} == before


@pytest.mark.parametrize('copies', [1, 2])
@pytest.mark.parametrize('differing_spot', [10002, 10004])
def test_paired_gsa_second_range_reuses_cache_after_interruption(tmp_path, monkeypatch, copies, differing_spot):
    row = manifest_row()
    write_metadata(tmp_path, [row])
    payloads = {}
    for entry in gsa_fastq.read_manifest(row):
        mate = entry['mate']
        raw = fastq_bytes(9999, mate)
        for spot in range(10000, 10021):
            length = 5 if spot < 10002 else 10
            title = f'spot{spot}' + f'/{mate}' * copies + ' desc'
            base = 'N' if mate == 2 and spot == differing_spot else 'A'
            raw += f'@{title}\r\n{base * length}\r\n+{title}\r\n{"I" * length}\r\n'.encode()
        payloads[entry['filename']] = gzip.compress(raw)
    calls = install_native_inputs(monkeypatch, row, payloads)
    args = native_args(tmp_path, '--max_bp', '80', '--min_read_length', '8')
    directory = tmp_path / 'getfastq/CRR0001'
    cache = Path(gsa_fastq.cache_directory(args, row))
    with monkeypatch.context() as patch:
        def interrupted(*args):
            raise OSError('interrupted merge')

        patch.setattr(getfastq, 'append_file_binary', interrupted)
        with pytest.raises(OSError, match='interrupted merge'):
            getfastq.getfastq_main(args)
    assert json.loads((directory / 'getfastq_run_state.json').read_text())['phase'] == (
        getfastq.GETFASTQ_PHASE_SECOND_ROUND_IN_PROGRESS)
    proof = (cache / 'validated.json').read_bytes()
    for mate in (1, 2):
        first = gzip.decompress((directory / f'CRR0001_{mate}.amalgkit_1st.fastq.gz').read_bytes())
        assert first.splitlines()[::4] == [f'@spot{i}/{mate} desc'.encode() for i in (10002, 10003)]
    getfastq.getfastq_main(args)
    stats = pandas.read_csv(directory / 'getfastq_stats.tsv', sep='\t').iloc[0]
    assert (stats.spot_start_1st, stats.spot_end_1st, stats.spot_start_2nd, stats.spot_end_2nd) == (
        10000, 10003, 10004, 10008)
    assert (stats.num_dumped, stats.num_written, stats.num_rejected, stats.bp_written) == (9, 7, 2, 140)
    for mate in (1, 2):
        data = gzip.decompress((directory / f'CRR0001_{mate}.amalgkit.fastq.gz').read_bytes())
        titles = [f'spot{i}/{mate} desc'.encode() for i in range(10002, 10009)]
        assert data.splitlines()[::4] == [b'@' + title for title in titles]
        assert data.splitlines()[2::4] == [b'+' + title for title in titles]
        assert data.splitlines()[1::4] == [
            (b'N' if mate == 2 and i == differing_spot else b'A') * 10 for i in range(10002, 10009)]
        assert data.count(b'\r\n') == 28
    assert calls == list(payloads)
    assert (cache / 'validated.json').read_bytes() == proof
    assert {name: (cache / name).read_bytes() for name in payloads} == payloads


@pytest.mark.parametrize('source', ['private', 'single_gsa', 'paired_gsa'])
def test_trinity_fallback_echo_scope_through_processing_and_retry(tmp_path, monkeypatch, source):
    private = source == 'private'
    paired = source != 'single_gsa'
    row = manifest_row(paired)
    options = ['--read_name', 'trinity']
    if private:
        row = dict(run='private', lib_layout='paired', private_file='yes', scientific_name='Example species',
                   total_spots=3, spot_length=4, total_bases=12, exclusion='no')
        options += ['--sampling_method', 'random', '--sampling_private', 'yes']
    payloads, expected = {}, {}
    for mate in ([1, 2] if paired else [0]):
        suffix = f'/{mate or 1}'.encode()
        token = b'x' + suffix * (1 if private else 2)
        raw = (b'@' + token + b' desc\r\nAC\r\n+' + token + b' desc\r\n!I\r\n'
               b'@plain desc\r\nTG\r\n+plain\tother\r\nII\r\n@id desc\r\nAA\r\n+id\r\n##\r\n')
        if private:
            path = tmp_path / f'private_{mate}.fq.gz'
            row[f'read{mate}_path'] = str(path)
            payloads[path.name] = gzip.compress(raw)
            path.write_bytes(payloads[path.name])
        else:
            name = json.loads(row['gsa_fastq_files'])[max(0, mate - 1)]['filename']
            payloads[name] = gzip.compress(raw)
        normalized = b'x' + suffix if source == 'paired_gsa' else token
        result = (b'@' + normalized + b'\nAC\r\n+' + normalized + b' desc\r\n!I\r\n'
                  b'@plain' + suffix + b'\nTG\r\n+plain\tother\r\nII\r\n'
                  b'@id' + suffix + b'\nAA\r\n+id\r\n##\r\n')
        if private:  # The private random sampler already normalizes line endings.
            result = result.replace(b'\r\n', b'\n')
        expected[f'_{mate}' if paired else ''] = result

    write_metadata(tmp_path, [row])
    calls = install_native_inputs(monkeypatch, row, payloads)
    monkeypatch.setattr(getfastq, 'run_seqkit_replace_command', unavailable_seqkit)
    args = native_args(tmp_path, *options)
    run = row['run']
    directory = tmp_path / 'getfastq' / run
    with monkeypatch.context() as patch:
        def interrupted(*args, **kwargs):
            raise OSError('interrupted finalization')

        patch.setattr(getfastq, 'rename_fastq', interrupted)
        with pytest.raises(OSError, match='interrupted finalization'):
            getfastq.getfastq_main(args)
    originals = tmp_path if private else Path(gsa_fastq.cache_directory(args, row))
    assert {name: (originals / name).read_bytes() for name in payloads} == payloads
    assert not list(directory.glob('*.amalgkit.fastq.gz'))
    getfastq.getfastq_main(args)
    for suffix, result in expected.items():
        assert gzip.decompress((directory / f'{run}{suffix}.amalgkit.fastq.gz').read_bytes()) == result
    assert {name: (originals / name).read_bytes() for name in payloads} == payloads
    assert calls == ([] if private else list(payloads))


@pytest.mark.parametrize('method', ['contiguous', 'random'])
@pytest.mark.parametrize('echo', [False, True])
def test_duplicated_mate_suffixes_through_trinity_rewrite_and_resume(tmp_path, monkeypatch, capsys, method, echo):
    row = manifest_row(groups=2)
    write_metadata(tmp_path, [row])
    payloads = {}
    for entry in json.loads(row['gsa_fastq_files']):
        mate = entry['mate']
        reads = b''
        for i in range(entry['group'] * 3, entry['group'] * 3 + 3):
            title = f'read{i}/{mate}/{mate} desc'.encode()
            reads += b'@' + title + b'\nAAAAAAAAAA\n+' + (title if echo else b'') + b'\nIIIIIIIIII\n'
        payloads[entry['filename']] = gzip.compress(reads, mtime=0)
    calls = install_native_inputs(monkeypatch, row, payloads)
    args = native_args(tmp_path, '--sampling_method', method, '--max_bp', '60', '--read_name', 'trinity')

    monkeypatch.setattr(getfastq, 'run_seqkit_replace_command', unavailable_seqkit)
    getfastq.getfastq_main(args)
    directory = tmp_path / 'getfastq/CRR0001'
    outputs = [directory / f'CRR0001_{mate}.amalgkit.fastq.gz' for mate in (1, 2)]
    records = [gzip.decompress(path.read_bytes()).splitlines() for path in outputs]
    headers = [lines[::4] for lines in records]
    assert len(headers[0]) == len(headers[1]) == 3
    ids = [header[:-2] for header in headers[0]]
    assert ids == sorted(set(ids)) and set(ids) <= {f'@read{i}'.encode() for i in range(6)}
    for mate, names in enumerate(headers, 1):
        assert names == [name + f'/{mate}'.encode() for name in ids]
        assert records[mate - 1][2::4] == [b'+' + name[1:] + b' desc' if echo else b'+' for name in names]
    timestamps = [path.stat().st_mtime_ns for path in outputs]
    getfastq.getfastq_main(args)
    assert [path.stat().st_mtime_ns for path in outputs] == timestamps
    assert calls == list(payloads)
    cache = Path(gsa_fastq.cache_directory(args, row))
    for name, payload in payloads.items():
        assert (cache / name).read_bytes() == payload
    captured = capsys.readouterr()
    assert captured.err.count('corrected duplicated mate suffixes in 6 pairs') == 1
    assert 'Falling back to Python FASTQ header rewrite' in captured.err
    assert 'Prepared GSA input CRR0001: 6 spots, 120 bp' in captured.out
    assert 'Validated GSA input cache: CRR0001' in captured.out


@pytest.mark.parametrize('method', ['contiguous', 'random'])
def test_mixed_mate_suffixes_reextract_from_the_same_prefetch_cache(tmp_path, monkeypatch, capsys, method):
    row = manifest_row(groups=2)
    write_metadata(tmp_path, [row])
    payloads = {}
    expected = {1: b'', 2: b''}
    for entry in json.loads(row['gsa_fastq_files']):
        group, mate = entry['group'], entry['mate']
        # The two corrected spots are on opposite sides of the group boundary.
        token = f'@read{2 + group}/{mate}'.encode()
        title = token + b' description'
        corrected = title + b'\r\nAAAAAAAAAA\r\n+' + title[1:] + b'\r\nIIIIIIIIII\r\n'
        plain = fastq_bytes(3, mate, offset=3 * group).replace(fastq_bytes(1, mate, offset=2 + group), corrected)
        expected[mate] += plain
        payloads[entry['filename']] = gzip.compress(plain.replace(token[1:], token[1:] + f'/{mate}'.encode()))
    calls = install_native_inputs(monkeypatch, row, payloads)
    shared = ['--prefetch_dir', str(tmp_path / 'originals')]
    prefetch = native_args(tmp_path, *shared, '--read_stage', 'prefetch')
    getfastq.getfastq_main(prefetch)
    cache = Path(gsa_fastq.cache_directory(prefetch, row))
    proof = (cache / 'validated.json').read_bytes()

    monkeypatch.setattr(getfastq, 'download_file_from_candidate_sources', forbid_sra)
    for redo in ('no', 'yes'):
        args = native_args(tmp_path, *shared, '--read_stage', 'process', '--max_bp', '120',
                           '--sampling_method', method, '--redo', redo)
        getfastq.getfastq_main(args)
        for mate in (1, 2):
            output = tmp_path / f'getfastq/CRR0001/CRR0001_{mate}.amalgkit.fastq.gz'
            data = expected[mate]
            assert gzip.decompress(output.read_bytes()) == (data.replace(b'\r\n', b'\n') if method == 'random' else data)
        if method == 'random':
            manifest = json.loads((output.parent / 'getfastq_sampling.json').read_bytes())
            canonical = b''.join(b'\n'.join(data.splitlines()[i:i + 4]) + b'\n'
                                 for i in range(0, 24, 4) for data in expected.values())
            assert manifest['input_sha256'] == hashlib.sha256(canonical).hexdigest()
        assert (cache / 'validated.json').read_bytes() == proof
        assert {name: (cache / name).read_bytes() for name in payloads} == payloads
    assert calls == list(payloads)
    captured = capsys.readouterr()
    assert captured.err.count('corrected duplicated mate suffixes in 2 pairs') == 1
    assert captured.out.count('Validated GSA input cache: CRR0001') == 2
    assert '--redo yes was specified' in captured.out


def test_random_corrected_pairs_keep_sampling_contract_across_failure_and_retry(tmp_path):
    row = manifest_row(groups=2)
    payloads = {}
    ordinary = [tmp_path / f'ordinary_{mate}.fq' for mate in (1, 2)]
    for entry in json.loads(row['gsa_fastq_files']):
        mate, group = entry['mate'], entry['group']
        reads = b''
        for i in range(group * 4, group * 4 + 4):
            title = f'read{i}/{mate} desc'.encode()
            size = 2 if mate == 2 and i in (2, 4) else 5
            reads += b'@' + title + b'\r\n' + b'A' * size + b'\r\n+' + title + b'\r\n' + b'I' * size + b'\r\n'
        with ordinary[mate - 1].open('ab') as handle:
            handle.write(reads)
        suffix = f'/{mate}'.encode()
        payloads[entry['filename']] = gzip.compress(reads.replace(suffix, suffix * 2))
    args = native_args(tmp_path, '--sampling_method', 'random', '--sampling_seed', '7', '--min_read_length', '3')
    row.update(gsa_fastq.prepare_run(args, row, downloader(payloads, [])))
    metadata = Metadata.from_DataFrame(pandas.DataFrame([row]))
    params = dict(num_bp_per_sra=40, max_bp=40)
    getfastq.initialize_columns(metadata, params)
    directory, reference = tmp_path / 'stream', tmp_path / 'reference'
    directory.mkdir()
    reference.mkdir()
    stat = dict(sra_id=row['run'], layout='paired', total_spot=8, metadata_idx=0, getfastq_sra_dir=str(directory))
    paths = [directory / f'CRR0001_{mate}.fastq.gz' for mate in (1, 2)]
    staged = [reference / path.name for path in paths]
    manifest = directory / sampling.MANIFEST
    for start, end in [(1, 4), (5, 8)]:
        if start > 1:
            saved = manifest.read_bytes()
            before = [path.read_bytes() for path in paths]
            for key, value, reason in [('seed', 8, 'manifest'), ('input_sha256', '0' * 64, 'input changed')]:
                altered = json.loads(saved)
                altered[key] = value
                manifest.write_text(json.dumps(altered))
                with pytest.raises(ValueError, match=reason):
                    getfastq.extract_random_spots(args, stat, metadata, params, start, end)
                assert [path.read_bytes() for path in paths] == before
                assert json.loads(manifest.read_bytes()) == altered
                assert metadata.df.at[0, 'num_dumped'] == 4
            manifest.write_bytes(saved)

        getfastq.extract_random_spots(args, stat, metadata, params, start, end)
        # The staged sampler is the independent reference for permutation,
        # LF-canonical hashing, length rejection and the saved round format.
        sampling.sample_fastqs(ordinary, staged, total=8, start=start, end=end, seed=7, run=row['run'],
                               min_length=3, run_dir=reference,
                               provenance=dict(target_bp_per_run=40, max_bp=40, budget_runs=None, source='gsa'))
        assert manifest.read_bytes() == (reference / sampling.MANIFEST).read_bytes()
        for path, expected in zip(paths, staged, strict=True):
            assert gzip.decompress(path.read_bytes()) == gzip.decompress(expected.read_bytes())
    assert metadata.df.at[0, 'num_dumped'] == 8
    assert metadata.df.at[0, 'num_rejected'] == 2
    assert metadata.df.at[0, 'bp_written'] == 60
    cache = Path(gsa_fastq.cache_directory(args, row))
    assert {name: (cache / name).read_bytes() for name in payloads} == payloads


def test_legacy_pair_error_blocks_resume_before_reusing_outputs(tmp_path, monkeypatch):
    row = manifest_row()
    write_metadata(tmp_path, [row])
    (tmp_path / 'downloads').mkdir(mode=0o700)
    calls = install_native_inputs(monkeypatch, row)
    args = native_args(tmp_path, '--max_bp', '20')
    getfastq.getfastq_main(args)
    directory = tmp_path / 'getfastq'
    before = {p: p.read_bytes() for p in directory.rglob('*') if p.is_file()}
    assert directory / 'CRR0001/getfastq_run_state.json' in before
    assert len(calls) == 2

    proof, payloads, _ = legacy_paired_cache(args, row, conflicting=True)
    previous_proof = proof.read_bytes()
    process = native_args(tmp_path, '--read_stage', 'process', '--prefetch_dir', str(tmp_path / 'downloads'),
                          '--max_bp', '20')
    for retry in (process, args):
        with pytest.raises(ValueError, match='duplicated.*spot 10001'):
            getfastq.getfastq_main(retry)
        assert proof.read_bytes() == previous_proof
        assert {name: (proof.parent / name).read_bytes() for name in payloads} == payloads
        assert {p: p.read_bytes() for p in directory.rglob('*') if p.is_file()} == before
        assert len(calls) == 2


@pytest.mark.parametrize('checksum', [True, False])
@pytest.mark.parametrize('field', [b'@AAAAAAAAA', b'+AAAAAAAAA', b'A\rAAAAAAAA'])
def test_legacy_revalidation_preserves_originals_partial_and_outputs(tmp_path, monkeypatch, checksum, field):
    row = manifest_row()
    good = payloads_for_row(row)
    first, second = good
    if checksum:
        files = json.loads(row['gsa_fastq_files'])
        for entry in files:
            entry['expected_md5'] = hashlib.md5(good[entry['filename']], usedforsecurity=False).hexdigest()
        row['gsa_fastq_files'] = json.dumps(files)
    write_metadata(tmp_path, [row])
    (tmp_path / 'downloads').mkdir(mode=0o700)
    calls = install_native_inputs(monkeypatch, row, good)
    args = native_args(tmp_path, '--max_bp', '80')
    getfastq.getfastq_main(args)
    directory = tmp_path / 'getfastq'
    outputs = {p: p.read_bytes() for p in directory.rglob('*') if p.is_file()}
    assert directory / 'CRR0001/getfastq_run_state.json' in outputs
    previous = gzip.compress(fastq_bytes(4, 2).replace(b'AAAAAAAAAA', field, 1))
    proof, _, _ = write_legacy_proof(args, row, {first: good[first], second: previous}, 4, 80)
    partial = proof.parent / (second + '.part')
    partial.write_bytes(good[second][:10])
    saved = {p: p.read_bytes() for p in proof.parent.iterdir()}
    for _ in range(2):
        with pytest.raises(gsa_fastq.GsaCorruptInputError, match='spot 1'):
            getfastq.getfastq_main(args)
        assert calls == [first, second]
        assert {p: p.read_bytes() for p in proof.parent.iterdir()} == saved
        assert {p: p.read_bytes() for p in directory.rglob('*') if p.is_file()} == outputs
    (proof.parent / second).write_bytes(good[second])
    getfastq.getfastq_main(args)
    assert calls == [first, second]
    assert partial.read_bytes() == saved[partial]
    assert gsa_fastq.prepare_run(args, row, forbid_sra, cache_only=True)['total_spots'] == 4
    for i, name in enumerate(good, 1):
        assert (proof.parent / name).read_bytes() == good[name]
        path = directory / f'CRR0001/CRR0001_{i}.amalgkit.fastq.gz'
        assert gzip.decompress(path.read_bytes()) == fastq_bytes(4, i)


@pytest.mark.parametrize('jobs', [1, 2])
@pytest.mark.parametrize('failure', ['unavailable', 'interrupted', 'invalid', 'wrong_pair'])
def test_paired_checksum_retry_preserves_cli_diagnostic(tmp_path, monkeypatch, capsys, jobs, failure):
    row, other = manifest_row(), manifest_row(run='CRR0002')
    files = json.loads(row['gsa_fastq_files'])
    first, second = [entry['filename'] for entry in files]
    good = {first: gzip.compress(b'@x/1/1 desc\nACTGCA\n+\n!#@!#@\n'),
            second: gzip.compress(b'@x/2/2 desc\nTGACTG\n+\n@!#@!#\n'), **payloads_for_row(other)}
    files[1]['expected_md5'] = hashlib.md5(good[second], usedforsecurity=False).hexdigest()
    row['gsa_fastq_files'] = json.dumps(files)
    write_metadata(tmp_path, [row, other])
    install_native_inputs(monkeypatch, row, good)
    calls = []
    transfer = downloader(good, calls)

    def interrupted(**kwargs):
        path = Path(kwargs['output_path'])
        if path.name != second + '.part' or calls.count(second) >= 2:
            return transfer(**kwargs)
        calls.append(second)
        if calls.count(second) == 1:
            path.write_bytes(gzip.compress(b'@x/1/2 desc\nTGACTG\n+\n@!#@!#\n'))
            return True
        if failure in ('invalid', 'wrong_pair'):
            path.write_bytes(b'bad gzip' if failure == 'invalid' else gzip.compress(fastq_bytes(1, 2)))
            return True
        path.write_bytes(good[second][:10])
        if failure == 'interrupted':
            raise OSError('interrupted transfer')
        return False

    monkeypatch.setattr(getfastq, 'download_file_from_candidate_sources', interrupted)
    argv = paired_cli_argv(tmp_path, monkeypatch, jobs, '--min_read_length', '1')
    assert main(argv) == 1
    captured = capsys.readouterr()
    assert 'duplicated mate markers' in captured.err and 'CRR0001 at spot 1:' in captured.err
    assert f"R1={mate_summary(b'x', 1, 2)}" in captured.err and 'slash=1+2' in captured.err
    assert not any(marker in captured.err + captured.out for marker in ('@x/', 'ACTGCA', 'TGACTG', '!#@', 'desc'))
    assert calls.count(first) == 1 and calls.count(second) == 2
    cache = Path(gsa_fastq.cache_directory(native_args(tmp_path), row))
    assert (cache / first).read_bytes() == good[first]
    assert not (cache / 'validated.json').exists() and not (tmp_path / 'getfastq/metadata.tsv').exists()
    if failure in ('unavailable', 'interrupted'):
        assert (cache / (second + '.part')).read_bytes() == good[second][:10]
    assert main(argv) == 0
    assert calls.count(first) == 1 and calls.count(second) == 3
    for i, name in enumerate((first, second), 1):
        assert (cache / name).read_bytes() == good[name]
        path = tmp_path / f'getfastq/CRR0001/CRR0001_{i}.amalgkit.fastq.gz'
        assert gzip.decompress(path.read_bytes()) == gzip.decompress(good[name]).replace(f'/{i}/{i}'.encode(), f'/{i}'.encode())


def paired_failure_cli(tmp_path, monkeypatch, jobs, groups, mate):
    """A normal spot then a duplicated pair, with one mate damaged in transit."""
    row, other = manifest_row(groups=groups), manifest_row(run='CRR0002')
    good = payloads_for_row(row, count=2 // groups)
    for entry in json.loads(row['gsa_fastq_files']):
        name, i = entry['filename'], entry['mate']
        token = f'@read1/{i}'.encode()
        good[name] = gzip.compress(gzip.decompress(good[name]).replace(token, token + f'/{i}'.encode()))
    bad = list(good)[-2:][mate - 1]
    damaged = gzip.compress(gzip.decompress(good[bad]).replace(f'/{mate}/{mate}'.encode(), f'/{3-mate}/{mate}'.encode()))
    with_provider_md5(row, good)
    write_metadata(tmp_path, [row, other])
    install_native_inputs(monkeypatch, row, payloads_for_row(other))
    argv = paired_cli_argv(tmp_path, monkeypatch, jobs, '--min_read_length', '1')
    return row, argv, good, bad, damaged


def assert_duplicate_diagnostic(report, mate):
    assert 'inconsistent duplicated mate markers' in report
    assert report.count('CRR0001 at spot 2:') == 1
    for i in (1, 2):
        summary = mate_summary(b'read1', i, 2)
        if i == mate:
            summary = summary.replace(f'={i}+', f'={3-i}+')
        assert f'R{i}={summary}' in report
    assert not any(data in report for data in ('@read1', 'AAAAAAAAAA', 'IIIIIIIIII'))


def fail_input_unlock(monkeypatch, cache):
    lock = cache / 'input.lock'
    remove = os.remove

    def fail(path, *args, **kwargs):
        if Path(path) == lock:
            raise OSError(errno.EIO, 'input lock removal failed')
        return remove(path, *args, **kwargs)

    monkeypatch.setattr(os, 'remove', fail)
    return lock


@pytest.mark.parametrize('jobs', [1, 2])
def test_legacy_pair_diagnostic_survives_lock_release(tmp_path, monkeypatch, capsys, jobs):
    row, other = manifest_row(), manifest_row(run='CRR0002')
    write_metadata(tmp_path, [row, other])
    calls = install_native_inputs(monkeypatch, row, payloads_for_row(other))
    args = native_args(tmp_path)
    first, second = payloads_for_row(row)
    payloads = {name: gzip.compress(f'@x/1/{i} private_title\nACTGCA\n+\n!#@!#@\n'.encode())
                for i, name in enumerate((first, second), 1)}
    proof, _, stats = write_legacy_proof(args, row, payloads, 1, 12)
    cache = proof.parent
    (cache / (second + '.part')).write_bytes(b'previous partial')
    saved = {p: (p.read_bytes(), p.stat().st_ctime_ns) for p in cache.iterdir()}
    argv = paired_cli_argv(tmp_path, monkeypatch, jobs, '--min_read_length', '1')
    with monkeypatch.context() as patch:
        lock = fail_input_unlock(patch, cache)
        with pytest.raises(OSError, match='input lock removal failed') as caught:
            if jobs == 1:
                gsa_fastq.prepare_run(args, row, forbid_sra)
            else:
                with gsa_fastq.open_validated_spots(args, {**row, **stats}):
                    pytest.fail('invalid legacy cache exposed to a reader')
        lock.unlink()  # Remove only the synthetic lock left by the injected failure.
        assert caught.value.errno == errno.EIO
        assert {p: (p.read_bytes(), p.stat().st_ctime_ns) for p in cache.iterdir()} == saved
        assert main(argv) == 1
        lock.unlink()
        captured = capsys.readouterr()
        assert ('input lock removal failed' if jobs == 1 else 'GSA input preparation failed') in captured.err
        assert captured.err.count('inconsistent duplicated mate markers for CRR0001 at spot 1:') == 1
        assert f"R1={mate_summary(b'x', 1, 2)}" in captured.err and 'R2=id#' in captured.err
        assert 'slash=1+2' in captured.err
        assert not any(raw in captured.out + captured.err for raw in ('@x/', 'private_title', 'ACTGCA', '!#@!#@'))
        assert len(caught.value.__notes__) == 1 and captured.err.count(caught.value.__notes__[0]) == 1
        assert not set(calls).intersection(payloads) and not (tmp_path / 'getfastq/metadata.tsv').exists()
        assert {p: (p.read_bytes(), p.stat().st_ctime_ns) for p in cache.iterdir()} == saved
    with pytest.raises(ValueError, match='duplicated mate markers.*spot 1'):
        gsa_fastq.prepare_run(args, row, forbid_sra, cache_only=True)
    (cache / second).write_bytes(gzip.compress(b'@x/2/2\nTGACTG\n+\n!!!!!!\n'))
    assert main(argv) == 0
    assert (cache / first).read_bytes() == payloads[first]
    assert (cache / (second + '.part')).read_bytes() == b'previous partial'


@pytest.mark.parametrize('recovered', [False, True])
def test_lock_release_reports_only_unresolved_retry(tmp_path, monkeypatch, recovered):
    row, _, good, bad, damaged = paired_failure_cli(tmp_path, monkeypatch, 1, 2, 2)
    args = native_args(tmp_path)
    cache = Path(gsa_fastq.cache_directory(args, row))
    for name, data in {**good, bad: damaged}.items():
        (cache / name).write_bytes(data)
    calls = []

    def retry(**kwargs):
        calls.append(Path(kwargs['output_path']).name)
        Path(kwargs['output_path']).write_bytes(good[bad] if recovered else good[bad][:10])
        return recovered

    with monkeypatch.context() as patch:
        lock = fail_input_unlock(patch, cache)
        with pytest.raises(OSError, match='input lock removal failed') as caught:
            gsa_fastq.prepare_run(args, row, retry)
        lock.unlink()
    assert calls == [bad + '.part'] and caught.value.errno == errno.EIO
    assert (cache / 'validated.json').exists() == recovered
    if recovered:
        assert not getattr(caught.value, '__notes__', ())
    else:
        assert (cache / (bad + '.part')).read_bytes() == good[bad][:10]
        assert_duplicate_diagnostic('\n'.join(caught.value.__notes__), 2)
    row.update(gsa_fastq.prepare_run(args, row, downloader(good, calls)))
    assert calls == [bad + '.part'] + ([] if recovered else [bad])
    assert {name: (cache / name).read_bytes() for name in good} == good
    assert gsa_fastq.extract_run(args, row, tmp_path, 1, 2) == (2, 40)


@pytest.mark.parametrize('handled', [False, True])
def test_stream_cleanup_only_reports_an_active_pair_failure(tmp_path, monkeypatch, handled):
    row = manifest_row()
    args = native_args(tmp_path)
    payloads = payloads_for_row(row)
    row.update(gsa_fastq.prepare_run(args, row, downloader(payloads, [])))
    cache = Path(gsa_fastq.cache_directory(args, row))
    original = gsa_fastq._open_fastq

    def changed_mate(path):
        if Path(path).name == next(iter(payloads)):
            return io.BytesIO(b'@read0/1/1\nAC\n+\n!!\n')
        return original(path)

    with monkeypatch.context() as patch:
        patch.setattr(gsa_fastq, '_open_fastq', changed_mate)
        lock = fail_input_unlock(patch, cache)
        with pytest.raises(OSError, match='input lock removal failed') as caught:
            with gsa_fastq.open_validated_spots(args, row) as spots:
                try:
                    next(spots)
                except ValueError:
                    if not handled:
                        raise OSError(errno.EIO, 'reader cleanup failed') from None
                raise OSError(errno.EIO, 'unrelated failure after handling the pair')
        lock.unlink()
    notes = getattr(caught.value, '__notes__', [])
    if handled:
        assert not notes
    else:
        assert len(notes) == 1 and 'duplicated mate markers' in notes[0] and 'CRR0001 at spot 1:' in notes[0]
    assert gsa_fastq.extract_run(args, row, tmp_path, 1, 4) == (4, 80)


@pytest.mark.parametrize('jobs', [1, 2])
@pytest.mark.parametrize('groups,mate', [(1, 2), (1, 1), (2, 2), (2, 1)])
def test_failed_second_file_retry_reports_current_pair(tmp_path, monkeypatch, capsys, jobs, groups, mate):
    row, argv, good, bad, damaged = paired_failure_cli(tmp_path, monkeypatch, jobs, groups, mate)
    cache = Path(gsa_fastq.cache_directory(native_args(tmp_path), row))
    repaired = list(good)[0 if mate == 2 else 1]
    for name, data in {**good, repaired: b'bad gzip', bad: damaged}.items():
        (cache / name).write_bytes(data)
    transfer = getfastq.download_file_from_candidate_sources
    calls = []

    def recover(**kwargs):
        path = Path(kwargs['output_path'])
        if path.parent != cache:
            return transfer(**kwargs)
        name = path.name.removesuffix('.part')
        calls.append(name)
        if name == bad and calls.count(bad) == 1:
            path.write_bytes(good[bad][:10])
            return False
        path.write_bytes(good[name])
        return True

    monkeypatch.setattr(getfastq, 'download_file_from_candidate_sources', recover)
    assert main(argv) == 1
    captured = capsys.readouterr()
    assert calls == [repaired, bad]
    assert captured.out.count('retrying the affected file once') == 2
    assert (cache / repaired).read_bytes() == good[repaired]
    assert (cache / (bad + '.part')).read_bytes() == good[bad][:10]
    assert not (cache / 'validated.json').exists() and not (tmp_path / 'getfastq/metadata.tsv').exists()
    assert ('GSA FASTQ download failed' if jobs == 1 else 'GSA input preparation failed') in captured.err
    assert_duplicate_diagnostic(captured.err, mate)
    assert 'spot 1:' not in captured.err and 'compression stream' not in captured.err
    assert main(argv) == 0
    assert calls == [repaired, bad, bad]
    assert {name: (cache / name).read_bytes() for name in good} == good
    assert capsys.readouterr().err.count('corrected duplicated mate suffixes in 1 pair.') == 1
    for i in (1, 2):
        path = tmp_path / f'getfastq/CRR0001/CRR0001_{i}.amalgkit.fastq.gz'
        assert gzip.decompress(path.read_bytes()) == fastq_bytes(2, i)


@pytest.mark.parametrize('jobs', [1, 2])
@pytest.mark.parametrize('stage', ['open', 'read'])
@pytest.mark.parametrize('peer', [False, True])
def test_replacement_io_error_reports_only_its_own_pair(tmp_path, monkeypatch, capsys, jobs, stage, peer):
    row, argv, good, bad, damaged = paired_failure_cli(tmp_path, monkeypatch, jobs, 2, 2)
    args = native_args(tmp_path)
    cache = Path(gsa_fastq.cache_directory(args, row))
    saved = {**good, bad: damaged}
    for name, data in saved.items():
        (cache / name).write_bytes(data)
    target = cache / (list(good)[-2] if peer else bad)
    target_info = None
    calls = []
    transfer = getfastq.download_file_from_candidate_sources

    def replace(**kwargs):
        nonlocal target_info
        partial = Path(kwargs['output_path'])
        if partial.parent != cache:
            return transfer(**kwargs)
        downloader(good if calls else saved, calls)(**kwargs)
        target_info = (target if peer else partial).stat()
        return True

    monkeypatch.setattr(getfastq, 'download_file_from_candidate_sources', replace)
    original_open, readinto = os.open, gsa_fastq.HashingInput.readinto

    def fail_open(path, *args, **kwargs):
        if calls and Path(path) == target:
            raise OSError(errno.EIO, 'verification open failed')
        return original_open(path, *args, **kwargs)

    def fail_read(stream, buffer):
        if target_info is not None and os.path.samestat(os.fstat(stream.source.fileno()), target_info):
            raise OSError(errno.EIO, 'verification read failed')
        return readinto(stream, buffer)

    with monkeypatch.context() as patch:
        if stage == 'open':
            patch.setattr(os, 'open', fail_open)
        else:
            patch.setattr(gsa_fastq.HashingInput, 'readinto', fail_read)
        assert main(argv) == 1
    captured = capsys.readouterr()
    assert (f'verification {stage} failed' if jobs == 1 else 'GSA input preparation failed for: CRR0001\n') in captured.err
    assert calls == [bad] and {p.name: p.read_bytes() for p in cache.iterdir()} == saved
    assert not (tmp_path / 'getfastq/metadata.tsv').exists()
    if peer:
        assert 'duplicated mate markers' not in captured.err and 'spot 2:' not in captured.err
    else:
        assert_duplicate_diagnostic(captured.err, 2)

    assert main(argv) == 0
    assert calls == [bad, bad] and {name: (cache / name).read_bytes() for name in good} == good
    report = capsys.readouterr().err
    assert 'duplicated mate markers' not in report and report.count('corrected duplicated mate suffixes') == 1
    assert gsa_fastq.prepare_run(args, row, forbid_sra, cache_only=True)['total_spots'] == 2


@pytest.mark.parametrize('jobs', [1, 2])
@pytest.mark.parametrize('legacy', [False, True])
@pytest.mark.parametrize('stage', ['checksum', 'close'])
def test_paired_scan_io_failure_preserves_diagnostic_and_inputs(tmp_path, monkeypatch, capsys, jobs, legacy, stage):
    row, argv, good, bad, damaged = paired_failure_cli(tmp_path, monkeypatch, jobs, 2, 2)
    args = native_args(tmp_path)
    proof, _, stats = write_legacy_proof(args, row, {**good, bad: damaged}, 2, 40)
    cache = proof.parent
    if not legacy:
        proof.unlink()
    (cache / (bad + '.part')).write_bytes(b'previous partial')
    saved = {p: (p.read_bytes(), p.stat().st_ctime_ns) for p in cache.iterdir()}
    original_md5, original_open = gsa_fastq.calculate_file_md5, gsa_fastq._open_fastq_stream

    def checksum(path):
        if Path(path).name == bad:
            raise OSError(errno.EIO, 'checksum read failed')
        return original_md5(path)

    @contextmanager
    def stream(raw, path):
        try:
            with original_open(raw, path) as handle:
                yield handle
        finally:
            if Path(path).name == bad:
                raise OSError(errno.EIO, 'stream close failed')

    with monkeypatch.context() as patch:
        if stage == 'checksum':
            patch.setattr(gsa_fastq, 'calculate_file_md5', checksum)
        else:
            patch.setattr(gsa_fastq, '_open_fastq_stream', stream)
        assert main(argv) == 1
        captured = capsys.readouterr()
        assert 'retrying' not in captured.out
        assert {p: (p.read_bytes(), p.stat().st_ctime_ns) for p in cache.iterdir()} == saved
        assert not (tmp_path / 'getfastq/metadata.tsv').exists()
        assert (f'[Errno {errno.EIO}]' if jobs == 1 else 'GSA input preparation failed') in captured.err
        assert_duplicate_diagnostic(captured.err, 2)
        if legacy:
            with pytest.raises(OSError) as caught:
                gsa_fastq.extract_run(args, {**row, **stats}, tmp_path, 1, 1)
            assert caught.value.errno == errno.EIO
            assert_duplicate_diagnostic('\n'.join(caught.value.__notes__), 2)
            assert {p: (p.read_bytes(), p.stat().st_ctime_ns) for p in cache.iterdir()} == saved
    (cache / bad).write_bytes(good[bad])
    assert main(argv) == 0
    assert (cache / (bad + '.part')).read_bytes() == b'previous partial'
    assert gsa_fastq.prepare_run(args, row, forbid_sra, cache_only=True)['total_spots'] == 2


@pytest.mark.parametrize('jobs', [1, 2])
@pytest.mark.parametrize('legacy', [False, True])
@pytest.mark.parametrize('compression', [False, True])
def test_second_mate_read_error_keeps_first_mate_failure(tmp_path, monkeypatch, capsys, jobs, legacy, compression):
    row, other = manifest_row(groups=2), manifest_row(run='CRR0002')
    good = payloads_for_row(row, count=1)
    first, second = list(good)[-2:]
    damaged = b'@!invalid gzip' if compression else gzip.compress(b'@read1/1\nACTGCA\n+\n!#@!#\n')
    reason = 'Invalid GSA FASTQ compression stream' if compression else 'Malformed or truncated GSA FASTQ'
    with_provider_md5(row, good)
    write_metadata(tmp_path, [row, other])
    calls = install_native_inputs(monkeypatch, row, {**good, **payloads_for_row(other)})
    args = native_args(tmp_path)
    proof, _, stats = write_legacy_proof(args, row, {**good, first: damaged}, 2, 40)
    if not legacy:
        proof.unlink()
    cache = proof.parent
    (cache / (second + '.part')).write_bytes(b'previous partial')
    saved = {p: (p.read_bytes(), p.stat().st_ctime_ns) for p in cache.iterdir()}
    target = (cache / second).stat()
    readinto = gsa_fastq.HashingInput.readinto

    def fail_read(stream, buffer):
        if os.path.samestat(os.fstat(stream.source.fileno()), target):
            raise OSError(errno.EIO, 'second mate read failed')
        return readinto(stream, buffer)

    argv = paired_cli_argv(tmp_path, monkeypatch, jobs, '--min_read_length', '1')
    expected = f'{reason} for CRR0001 at spot 2: R1=<invalid>, R2=<invalid>'
    with monkeypatch.context() as patch:
        patch.setattr(gsa_fastq.HashingInput, 'readinto', fail_read)
        assert main(argv) == 1
        captured = capsys.readouterr()
        assert ('second mate read failed' if jobs == 1 else 'GSA input preparation failed') in captured.err
        assert captured.err.count(expected) == 1
        assert not any(raw in captured.out + captured.err for raw in ('@read1', 'ACTGCA', '!#@!#', '@!'))
        with pytest.raises(OSError) as caught:
            if legacy:
                gsa_fastq.extract_run(args, {**row, **stats}, tmp_path, 1, 2)
            else:
                gsa_fastq.prepare_run(args, row, forbid_sra)
        assert caught.value.errno == errno.EIO and caught.value.__notes__ == [expected]
        assert not set(calls).intersection(good) and 'retrying' not in captured.out
        assert {p: (p.read_bytes(), p.stat().st_ctime_ns) for p in cache.iterdir()} == saved
        assert not (tmp_path / 'getfastq/metadata.tsv').exists()
    if legacy:
        (cache / first).write_bytes(good[first])
    assert main(argv) == 0
    assert [name for name in calls if name in good] == ([] if legacy else [first])
    assert {name: (cache / name).read_bytes() for name in good} == good
    assert (cache / (second + '.part')).read_bytes() == b'previous partial'
    assert gsa_fastq.prepare_run(args, row, forbid_sra, cache_only=True)['total_spots'] == 2


@pytest.mark.parametrize('change', ['groups', 'trinity'])
@pytest.mark.parametrize('interrupted', [False, True])
def test_paired_gsa_reextraction_matches_clean_run(tmp_path, monkeypatch, change, interrupted):
    row = manifest_row(groups=2)
    entries = json.loads(row['gsa_fastq_files'])
    payloads = {}
    for entry in entries:
        mate = entry['mate']
        if entry['group'] == 0:
            read = f'@new/{mate}/{mate}\nAC\n+\nII\n'
        else:
            name = f'old/{mate}' if change == 'groups' else 'old'
            read = f'@{name}\nTG\n+\n##\n'
        payloads[entry['filename']] = gzip.compress(read.encode(), mtime=0)
    calls = install_native_inputs(monkeypatch, row, payloads)
    monkeypatch.setattr(getfastq, 'run_seqkit_replace_command', unavailable_seqkit)
    write_metadata(tmp_path, [row])
    args = native_args(tmp_path, '--max_bp', '4')
    original_cache = Path(gsa_fastq.cache_directory(args, row))
    directory = tmp_path / 'getfastq/CRR0001'
    state = directory / 'getfastq_run_state.json'
    stats = directory / 'getfastq_stats.tsv'
    names = [f'CRR0001_{mate}.amalgkit.fastq.gz' for mate in (1, 2)]

    def reads(folder):
        return [gzip.decompress((folder / name).read_bytes()) for name in names]

    def interrupt(*args, **kwargs):
        raise OSError('interrupted before state publication')

    if interrupted:
        with monkeypatch.context() as patch:
            patch.setattr(getfastq, 'write_getfastq_run_state', interrupt)
            with pytest.raises(OSError, match='interrupted before state publication'):
                getfastq.getfastq_main(args)
        assert not state.exists()
    else:
        getfastq.getfastq_main(args)
        assert state.is_file()
    previous = getfastq.read_getfastq_stats_row(directory, row['run'])
    assert previous['spot_start_1st'] == previous['spot_end_1st'] == 2
    assert reads(directory) == ([f'@old/{i}\nTG\n+\n##\n'.encode() for i in (1, 2)]
                                if change == 'groups' else [b'@old\nTG\n+\n##\n'] * 2)

    options = ['--max_bp', '4']
    if change == 'groups':
        for entry in entries:
            entry['group'] = 1 - entry['group']
        row['gsa_fastq_files'] = json.dumps(entries)
        write_metadata(tmp_path, [row])
    else:
        options += ['--read_name', 'trinity']
    clean = tmp_path / 'clean'
    clean.mkdir()
    write_metadata(clean, [row])
    getfastq.getfastq_main(native_args(clean, *options))
    control = clean / 'getfastq/CRR0001'
    expected = reads(control)
    assert expected == [(f'@new/{i}\nAC\n+\nII\n' if change == 'groups' else f'@old/{i}\nTG\n+\n##\n').encode()
                        for i in (1, 2)]
    measured = getfastq.read_getfastq_stats_row(control, row['run'])
    assert measured['gsa_input_fingerprint'] == previous['gsa_input_fingerprint']
    current = json.loads((control / state.name).read_bytes())
    # An unmarked legacy output carries no record of the old options. Request
    # a fresh extraction explicitly when changing options after interruption.
    retry = native_args(tmp_path, *options)
    if interrupted:
        retry.redo = True
        with monkeypatch.context() as patch:
            def interrupted_extraction(*args, **kwargs):
                raise OSError('interrupted rebuild')

            patch.setattr(getfastq, 'extract_gsa_run', interrupted_extraction)
            with pytest.raises(OSError, match='interrupted rebuild'):
                getfastq.getfastq_main(retry)
        assert not state.exists() and not stats.exists()
        assert not list(directory.glob('*.amalgkit.fastq.gz'))
    getfastq.getfastq_main(retry)
    first = reads(directory)
    retry.redo = False
    published = state.read_bytes()
    getfastq.getfastq_main(retry)
    assert first == reads(directory) == expected
    assert state.read_bytes() == published
    assert json.loads(published)['fingerprint'] == current['fingerprint']
    restored = pandas.read_csv(stats, sep='\t').iloc[0]
    for key in ('gsa_fastq_files', 'gsa_input_fingerprint', 'spot_start_1st', 'spot_end_1st', 'num_written', 'bp_written'):
        assert restored[key] == measured[key]
    for cache in (original_cache, Path(gsa_fastq.cache_directory(retry, row))):
        assert {name: (cache / name).read_bytes() for name in payloads} == payloads
    assert len(calls) == len(payloads) * (3 if change == 'groups' else 2)


@pytest.mark.parametrize('option', [(), ('--sampling_method', 'random'), ('--treat_identical_paired_as_single', 'yes')])
def test_previous_paired_gsa_state_is_reusable(tmp_path, monkeypatch, option):
    row = manifest_row()
    write_metadata(tmp_path, [row])
    payloads = payloads_for_row(row)
    second = list(payloads)[1]
    payloads[second] = gzip.compress(gzip.decompress(payloads[second]).replace(b'AAAA', b'TTTT'))
    calls = install_native_inputs(monkeypatch, row, payloads)
    args = native_args(tmp_path, *option)
    getfastq.getfastq_main(args)
    directory = tmp_path / 'getfastq/CRR0001'
    state = directory / 'getfastq_run_state.json'
    prior = json.loads(state.read_bytes())
    prior['stats'].pop('gsa_input_fingerprint', None)
    state.write_text(json.dumps(prior))
    files = {p: p.stat().st_mtime_ns for p in directory.iterdir() if p.is_file()}
    getfastq.getfastq_main(args)
    assert {p: p.stat().st_mtime_ns for p in files} == files
    assert calls == list(payloads)


@pytest.mark.parametrize('copies', [1, 2])
def test_interrupted_paired_gsa_publication_preserves_unrelated_directory(tmp_path, monkeypatch, copies):
    row = manifest_row()
    write_metadata(tmp_path, [row])
    payloads = {name: gzip.compress(f'@x{f"/{i}" * copies}\nAC\n+\nII\n'.encode())
                for i, name in enumerate(payloads_for_row(row), 1)}
    calls = install_native_inputs(monkeypatch, row, payloads)
    args = native_args(tmp_path)
    directory = tmp_path / 'getfastq/CRR0001'
    state = directory / 'getfastq_run_state.json'
    unrelated = directory / 'unrelated' / 'sentinel'
    unrelated.parent.mkdir(parents=True)
    unrelated.write_bytes(b'keep')
    replace = getfastq.os.replace

    def interrupt(source, dest):
        if Path(dest) == state:
            raise OSError('interrupted state rename')
        return replace(source, dest)

    with monkeypatch.context() as patch:
        patch.setattr(getfastq.os, 'replace', interrupt)
        with pytest.raises(OSError, match='interrupted state rename'):
            getfastq.getfastq_main(args)
    assert not state.exists() and unrelated.read_bytes() == b'keep'
    before = {p: (p.stat().st_mtime_ns, p.read_bytes()) for p in directory.glob('*.amalgkit.fastq.gz')}
    assert len(before) == 2
    getfastq.getfastq_main(args)
    assert json.loads(state.read_bytes())['phase'] == 'complete'
    assert {p: (p.stat().st_mtime_ns, p.read_bytes()) for p in before} == before
    assert unrelated.read_bytes() == b'keep'
    args.redo = True
    getfastq.getfastq_main(args)
    assert unrelated.read_bytes() == b'keep'
    for i in (1, 2):
        path = directory / f'CRR0001_{i}.amalgkit.fastq.gz'
        assert gzip.decompress(path.read_bytes()) == f'@x/{i}\nAC\n+\nII\n'.encode()
    assert calls == list(payloads)


@pytest.mark.parametrize('style', ['spaces', 'indented'])
@pytest.mark.parametrize('copies', [1, 2])
def test_formatted_manifest_paired_gsa_workflow_and_resume(tmp_path, monkeypatch, style, copies):
    row = manifest_row(groups=2)
    manifest = row['gsa_fastq_files']
    entries = json.loads(manifest)
    row['gsa_fastq_files'] = '  ' + manifest + '  ' if style == 'spaces' else json.dumps(entries, indent=2)
    payloads = {}
    for entry in entries:
        suffix = f"/{entry['mate']}" * copies
        payloads[entry['filename']] = gzip.compress(f"@g{entry['group']}{suffix}\nAC\n+\nII\n".encode())
    write_metadata(tmp_path, [row])
    calls = install_native_inputs(monkeypatch, row, payloads)
    args = native_args(tmp_path)
    directory = tmp_path / 'getfastq/CRR0001'
    getfastq.getfastq_main(args)
    assert (directory.parent / 'getfastq_completion.json').is_file()
    assert json.loads(getfastq.read_getfastq_stats_row(directory, row['run'])['gsa_fastq_files']) == entries
    before = {p: (p.stat().st_mtime_ns, p.read_bytes()) for p in directory.iterdir() if p.is_file()}
    getfastq.getfastq_main(args)
    assert {p: (p.stat().st_mtime_ns, p.read_bytes()) for p in directory.iterdir() if p.is_file()} == before
    for mate in (1, 2):
        path = directory / f'CRR0001_{mate}.amalgkit.fastq.gz'
        assert gzip.decompress(path.read_bytes()) == b''.join(
            f'@g{i}/{mate}\nAC\n+\nII\n'.encode() for i in (0, 1))
    assert calls == list(payloads)


@pytest.mark.parametrize('saved', ['matching', 'changed', 'missing', 'previously_adopted'])
def test_legacy_paired_output_resume_and_explicit_reextraction(tmp_path, monkeypatch, capsys, saved):
    row = manifest_row()
    write_metadata(tmp_path, [row])
    args = native_args(tmp_path)
    cache = Path(gsa_fastq.cache_directory(args, row))
    names = list(payloads_for_row(row))
    current = {name: gzip.compress(f'@x/{i}/{i}\nAC\n+\nII\n'.encode()) for i, name in enumerate(names, 1)}
    calls = install_native_inputs(monkeypatch, row, current)
    directory = tmp_path / 'getfastq/CRR0001'
    state = directory / 'getfastq_run_state.json'
    stats = directory / 'getfastq_stats.tsv'
    outputs = [directory / f'CRR0001_{i}.amalgkit.fastq.gz' for i in (1, 2)]

    publication = []

    def interrupt(*args, **kwargs):
        publication.append((args, kwargs))
        raise OSError('interrupted before state publication')

    with monkeypatch.context() as patch:
        patch.setattr(getfastq, 'write_getfastq_run_state', interrupt)
        with pytest.raises(OSError, match='interrupted before state publication'):
            getfastq.getfastq_main(args)
    assert not state.exists() and stats.exists()
    measured = json.loads((cache / 'validated.json').read_bytes())['stats']['gsa_input_fingerprint']
    if saved != 'matching':
        # Recreate the old writer's files. Stripping one marker gave @x/1
        # for both mates. Only the R2 source bytes have since changed.
        old = {**current, names[1]: gzip.compress(b'@x/1/2\nAC\n+\nII\n')}
        for path, data in zip(outputs, old.values(), strict=True):
            path.write_bytes(data)
        assert getfastq.validate_paired_fastq_record_counts(
            {'sra_id': row['run'], 'layout': 'paired'}, str(directory), '.amalgkit.fastq.gz') == (1, 1)
        digests = {name: hashlib.sha256(data).hexdigest() for name, data in old.items()}
        fingerprint = hashlib.sha256(json.dumps(digests, sort_keys=True).encode()).hexdigest()
        assert measured != fingerprint
        table = pandas.read_csv(stats, sep='\t', dtype=str, keep_default_na=False)
        if saved == 'missing':
            table = table.drop(columns='gsa_input_fingerprint')
        else:
            table.loc[0, 'gsa_input_fingerprint'] = fingerprint
        table.to_csv(stats, sep='\t', index=False)
        if saved == 'previously_adopted':
            # Earlier adoption could bind the current cache to old stats and files.
            state_args, options = publication[0]
            getfastq.write_getfastq_run_state(*state_args, **options)
            assert state.exists()
    previous = [path.stat().st_mtime_ns for path in outputs]
    args.redo = saved != 'matching'
    getfastq.getfastq_main(args)
    args.redo = False
    assert [gzip.decompress(path.read_bytes()) for path in outputs] == [
        b'@x/1\nAC\n+\nII\n', b'@x/2\nAC\n+\nII\n']
    assert ('Adopted validated legacy' in capsys.readouterr().out) == (saved == 'matching')
    assert pandas.read_csv(stats, sep='\t').loc[0, 'gsa_input_fingerprint'] == measured
    assert json.loads(state.read_bytes())['phase'] == 'complete'
    times = [path.stat().st_mtime_ns for path in outputs]
    if saved == 'matching':
        assert times == previous
    getfastq.getfastq_main(args)
    assert [path.stat().st_mtime_ns for path in outputs] == times
    assert calls == names
    assert {name: (cache / name).read_bytes() for name in names} == current


@pytest.mark.parametrize('prior, distinct, empty', [
    ('paired', False, False), ('single', True, False), ('single', False, True),
    (pandas.NA, False, False), (float('nan'), False, True),
])
@pytest.mark.parametrize('copies', [1, 2])
def test_native_extraction_uses_manifest_mates_despite_prior_output_layout(
        tmp_path, prior, distinct, empty, copies):
    row = dict(manifest_row(), layout_amalgkit=prior)
    payloads = {}
    expected = {}
    for i, name in enumerate(payloads_for_row(row), 1):
        bases = b'TG' if distinct and i == 2 else b'AC'
        suffix = f'/{i}'.encode()
        data = b'@x' + suffix + b'\n' + bases + b'\n+\nII\n'
        payloads[name] = gzip.compress(data.replace(suffix, suffix * copies))
        expected[i] = b'' if empty else data
    args = native_args(tmp_path, '--min_read_length', '3' if empty else '1')
    calls = []
    row.update(gsa_fastq.prepare_run(args, row, downloader(payloads, calls)))
    cache = Path(gsa_fastq.cache_directory(args, row))
    proof = (cache / 'validated.json').read_bytes()
    out = tmp_path / 'out'
    for _ in range(2):
        stats = gsa_fastq.extract_run(args, row, out, 1, 1, return_stats=True)
        assert stats == dict(num_dumped=1, num_written=int(not empty), num_rejected=int(empty),
                             bp_dumped=4, bp_written=4 * int(not empty), bp_rejected=4 * int(empty))
        for i in (1, 2):
            assert gzip.decompress((out / f'CRR0001_{i}.fastq.gz').read_bytes()) == expected[i]
        assert {name: (cache / name).read_bytes() for name in payloads} == payloads
        assert (cache / 'validated.json').read_bytes() == proof
    assert calls == list(payloads)


@pytest.mark.parametrize('jobs', ['1', '2'])
def test_paired_failure_reaches_cli_before_snapshot_or_output(tmp_path, monkeypatch, capsys, jobs):
    bad = manifest_row()
    good = manifest_row(run='CRR0002')
    write_metadata(tmp_path, [bad, good])
    source = tmp_path / 'metadata/metadata.tsv'
    before = source.read_bytes()
    payloads = payloads_for_row(bad)
    second = list(payloads)[1]
    raw = gzip.decompress(payloads[second]).replace(b'@read1/2', b'@read2/2')
    payloads[second] = gzip.compress(raw)
    install_native_inputs(monkeypatch, bad, {**payloads, **payloads_for_row(good)})
    status = main(paired_cli_argv(tmp_path, monkeypatch, jobs))
    assert status == 1
    errors = capsys.readouterr().err
    assert 'CRR0001' in errors and 'spot 2' in errors and 'IDs/order differ' in errors
    assert f"R1={mate_summary(b'read1', 1)}, R2={mate_summary(b'read2', 2)}" in errors
    assert '@read1/1' not in errors and '@read2/2' not in errors
    assert 'AAAAAAAAAA' not in errors and 'IIIIIIIIII' not in errors
    assert source.read_bytes() == before
    assert not (tmp_path / 'getfastq/metadata.tsv').exists()
    assert not list((tmp_path / 'getfastq').glob('CRR*/*.amalgkit.fastq.gz'))


@pytest.mark.parametrize('paired', [True, False])
def test_metadata_to_getfastq_produces_standard_outputs_and_resumes(tmp_path, monkeypatch, paired):
    row = manifest_row(paired)
    write_metadata(tmp_path, [row])
    original = (tmp_path / 'metadata/metadata.tsv').read_bytes()
    calls = install_native_inputs(monkeypatch, row)
    args = native_args(tmp_path, '--max_bp', '1000')
    getfastq.getfastq_main(args)
    suffix = '_1' if paired else ''
    output = tmp_path / f'getfastq/CRR0001/CRR0001{suffix}.amalgkit.fastq.gz'
    assert gzip.decompress(output.read_bytes()).count(b'@read') == 4
    assert (tmp_path / 'metadata/metadata.tsv').read_bytes() == original
    stats = pandas.read_csv(tmp_path / 'getfastq/CRR0001/getfastq_stats.tsv', sep='\t')
    assert stats.loc[0, 'data_source'] == 'gsa'
    assert stats.loc[0, 'total_spots'] == 4
    assert stats.loc[0, 'num_written'] == 4
    state = json.loads((tmp_path / 'getfastq/CRR0001/getfastq_run_state.json').read_text())
    assert state['phase'] == 'complete'
    timestamp = output.stat().st_mtime_ns
    getfastq.getfastq_main(args)
    assert output.stat().st_mtime_ns == timestamp
    assert len(calls) == (2 if paired else 1)
    quant_args = SimpleNamespace(out_dir=str(tmp_path), metadata='inferred', _prefer_gsa_snapshot=True)
    metadata = load_metadata(quant_args)
    assert metadata.df.loc[0, 'total_spots'] == '4.0' or metadata.df.loc[0, 'total_spots'] == '4'
    assert build_quant_tasks(metadata) == [('CRR0001', 'Arabidopsis thaliana')]


@pytest.mark.parametrize('jobs', [1, 2])
@pytest.mark.parametrize('mate', [1, 2])
@pytest.mark.parametrize('problem,copies', [
    ('eof', 2), ('decoder', 2), ('split', 1), ('split_next', 2), ('split_missing_seq', 2),
    ('merged_fields', 2), ('split_joined', 1), ('split_lost', 1),
])
def test_unframed_mate_cli_and_retry(tmp_path, monkeypatch, capsys, jobs, mate, problem, copies):
    row, other = manifest_row(), manifest_row(run='CRR0002')
    if problem in AMBIGUOUS_CASES:
        good, bad, damaged = ambiguous_pair(row, mate, problem, checksum=True)
    else:
        good, bad, damaged = broken_pair(row, mate, copies, problem)
        if problem == 'split_missing_seq':
            with_provider_md5(row, good)
    write_metadata(tmp_path, [row, other][:jobs])
    payloads = {**good, bad: damaged, **payloads_for_row(other)}
    calls = install_native_inputs(monkeypatch, row, payloads)
    argv = paired_cli_argv(tmp_path, monkeypatch, jobs, '--min_read_length', '1', debug=True)
    assert main(argv) == 1
    captured = capsys.readouterr()
    assert not any(marker in captured.out + captured.err for marker in (*PRIVATE_FIELDS, '@I@I'))
    position = 2 if problem.startswith('split') else 1
    assert f'CRR0001 at spot {position}:' in captured.err
    if problem in AMBIGUOUS_CASES:
        assert 'checksum mismatch' in captured.err and 'IDs/order differ' in captured.err
    else:
        assert f'R{mate}=<invalid>' in captured.err
    assert calls.count(bad) == 2 and not (tmp_path / 'getfastq/metadata.tsv').exists()
    payloads[bad] = good[bad]
    assert main(argv) == 0
    assert calls.count(bad) == 3
    for i, payload in enumerate(good.values(), 1):
        output = tmp_path / f'getfastq/CRR0001/CRR0001_{i}.amalgkit.fastq.gz'
        suffix = f'/{i}'.encode()
        assert gzip.decompress(output.read_bytes()) == gzip.decompress(payload).replace(suffix * 2, suffix)


@pytest.mark.parametrize('jobs', ['1', '2'])
@pytest.mark.parametrize('problem', ['shifted', 'compression', 'truncated', 'merged1', 'merged2'])
def test_corrupt_pair_cli_does_not_disclose_read_data_and_retries(tmp_path, monkeypatch, capsys, jobs, problem):
    row, other = manifest_row(groups=2), manifest_row(run='CRR0002')
    payloads = payloads_for_row(row, count=1)
    left, bad = list(payloads)[-2:]
    payloads[left] = gzip.compress(b'@a/1/1\nC\n+\n!\n@b/1/1\nGATT\n+\n@!I#\n')
    repaired = gzip.compress(b'@a/2/2\r\nA\n+\n!\n@b/2/2\nACGT\n+\n@!I#\n')
    mate = 2
    if problem.startswith('merged'):
        mate = int(problem[-1])
        if mate == 1:
            left, bad = bad, left
        payloads[left] = gzip.compress(f'@x/{3-mate}/{3-mate} desc\nGATT\n+\nIIII\n'.encode())
        title = f'x/{mate}/{mate} desc'.encode()
        raw = b'@' + title + b'\nACGTGGTT\n+' + title + b'\n@I@I@I@I\n'
        repaired = gzip.compress(raw)
        payloads[bad] = gzip.compress(raw.replace(b'\n', b'', 1))
    elif problem == 'compression':
        # A bad gzip member can include data bytes in the decoder's own error.
        payloads[bad] = gzip.compress(b'@a/2/2\r\nACGT\n+\n') + b'@!I#'
    elif problem == 'truncated':
        payloads[bad] = gzip.compress(b'@a/2/2\r\nACGT\n+\n@!I')
    else:
        payloads[bad] = gzip.compress(b'@a/2/2\r\nA\n+\r!\r@b/2/2\rACGT\n+\n@!I#\n')
    if problem == 'shifted':
        with_provider_md5(row, {bad: repaired})
    write_metadata(tmp_path, [row, other])
    source = tmp_path / 'metadata/metadata.tsv'
    before = source.read_bytes()
    payloads.update(payloads_for_row(other))
    calls = install_native_inputs(monkeypatch, row, payloads)
    argv = paired_cli_argv(tmp_path, monkeypatch, jobs, '--min_read_length', '1',
                           debug=problem in ('compression', 'merged2'))
    assert main(argv) == 1
    captured = capsys.readouterr()
    assert not any(data in captured.err + captured.out for data in ('ACGT', 'GATT', '@!', '@I@I@I@I'))
    reason = 'Invalid GSA FASTQ compression stream' if problem == 'compression' else 'Malformed or truncated GSA FASTQ'
    assert reason in captured.err and 'CRR0001 at spot 2:' in captured.err
    base = b'x' if problem.startswith('merged') else b'a'
    assert f'R{mate}=<invalid>' in captured.err and f'R{3-mate}={mate_summary(base, 3-mate, 2)}' in captured.err
    assert '@a/' not in captured.err and '@x/' not in captured.err
    assert calls.count(bad) == 2 and calls.count(left) == 1
    assert source.read_bytes() == before
    assert not (tmp_path / 'getfastq/metadata.tsv').exists()
    payloads[bad] = repaired
    assert main(argv) == 0
    assert calls.count(bad) == 3 and calls.count(left) == 1
    output = tmp_path / f'getfastq/CRR0001/CRR0001_{mate}.amalgkit.fastq.gz'
    suffix = f'/{mate}'.encode()
    assert gzip.decompress(output.read_bytes()) == fastq_bytes(1, mate) + gzip.decompress(repaired).replace(suffix * 2, suffix)
    assert source.read_bytes() == before


def test_gsa_getfastq_id_resolves_remote_metadata_without_entrez(tmp_path, monkeypatch):
    pages = fake_pages()
    monkeypatch.setattr(gsa.GsaClient, 'read', lambda self, url: pages[url])
    resolved = gsa.fetch_gsa_metadata('CRR0001').df.iloc[0].to_dict()
    calls = install_native_inputs(monkeypatch, resolved)
    getfastq.getfastq_main(native_args(tmp_path, '--id', 'CRR0001'))
    assert len(calls) == 2
    assert (tmp_path / 'getfastq/CRR0001/CRR0001_1.amalgkit.fastq.gz').exists()


def test_native_minimum_read_length_preserves_pairs_and_second_round_reuses_inputs(tmp_path, monkeypatch):
    row = manifest_row()
    payloads = {}
    for entry in json.loads(row['gsa_fastq_files']):
        mate = entry['mate']
        raw = fastq_bytes(9999, mate=mate)
        raw += fastq_bytes(2, mate=mate, offset=9999, length=5)
        raw += fastq_bytes(19, mate=mate, offset=10001)
        payloads[entry['filename']] = gzip.compress(raw, mtime=0)
    write_metadata(tmp_path, [row])
    calls = install_native_inputs(monkeypatch, row, payloads)
    args = native_args(tmp_path, '--min_read_length', '8', '--max_bp', '80')
    getfastq.getfastq_main(args)
    stats = pandas.read_csv(tmp_path / 'getfastq/CRR0001/getfastq_stats.tsv', sep='\t').iloc[0]
    assert stats['num_rejected'] == 2
    assert stats['num_written'] >= 4
    assert stats['spot_start_2nd'] > stats['spot_end_1st']
    assert len(calls) == 2
    outputs = [gzip.decompress((tmp_path / f'getfastq/CRR0001/CRR0001_{mate}.amalgkit.fastq.gz').read_bytes()) for mate in (1, 2)]
    for output in outputs:
        headers = [line for line in output.splitlines() if line.startswith(b'@')]
        assert len(headers) == len(set(headers))
        assert b'@read9999/' not in output and b'@read10000/' not in output
    assert outputs[0].count(b'@') == outputs[1].count(b'@')


def test_native_dependency_probe_does_not_require_fasterq(monkeypatch):
    probes = []
    def probe(**kwargs):
        probes.append(kwargs['label'])
        return SimpleNamespace(stdout=b'', stderr=b'', returncode=0), '', ''
    monkeypatch.setattr(getfastq, 'probe_dependency_command', probe)
    args = SimpleNamespace(_requires_sra_toolkit=False, fastp=False, rrna_filter=False, contam_filter=False)
    getfastq.check_getfastq_dependency(args)
    assert 'seqkit' in probes
    assert 'fasterq-dump' not in probes


def deferred_table(rows, minimum=3, dedup=False):
    metadata = Metadata.from_DataFrame(pandas.DataFrame(rows))
    protected = pandas.Series(False, index=metadata.df.index)
    mask = defer_unknown_count_filter(metadata.df, 'total_spots', minimum, 'exclusion', 'low_nspots', protected)
    assert mask.any()
    if dedup:
        defer_unknown_count_dedup(metadata.df, {'target_column': 'total_spots', 'columns': ['bioproject', 'biosample'],
                                              'outcome': 'redundant_biosample'}, ~protected)
    return metadata


def test_unknown_counts_defer_only_gsa_and_keep_ncbi_unchanged():
    rows = [manifest_row(), dict(manifest_row(run='CRR0002'), data_source='ncbi')]
    table = deferred_table(rows)
    assert json.loads(table.df.loc[0, DEFERRED_COLUMN])[0]['threshold'] == 3
    assert table.df.loc[1, DEFERRED_COLUMN] == ''


def test_array_snapshots_aggregate_counts_without_changing_source_or_batch_ids(tmp_path):
    source = deferred_table([manifest_row(run='CRR0001'), manifest_row(run='CRR0002')], dedup=True)
    write_metadata(tmp_path, source.df.to_dict('records'))
    source_path = tmp_path / 'metadata/metadata.tsv'
    original = source_path.read_bytes()
    args = snapshot_args(tmp_path)
    first = Metadata.from_DataFrame(source.df.iloc[[0]])
    first.df['total_spots'] = 10
    first.df['total_bases'] = 200
    first.df['spot_length'] = 20
    first.df['read_count_status'] = 'measured'
    publish_gsa_snapshot(args, first)
    with pytest.raises(ValueError, match='pending input counts'):
        preferred_gsa_snapshot(args, str(source_path))
    second = Metadata.from_DataFrame(source.df.iloc[[1]])
    second.df['total_spots'] = 20
    second.df['total_bases'] = 400
    second.df['spot_length'] = 20
    second.df['read_count_status'] = 'measured'
    publish_gsa_snapshot(args, second)
    snapshot = pandas.read_csv(tmp_path / 'getfastq/metadata.tsv', sep='\t')
    assert snapshot['run'].tolist() == ['CRR0001', 'CRR0002']
    assert snapshot['exclusion'].tolist() == ['redundant_biosample', 'no']
    assert snapshot['is_sampled'].tolist() == ['yes', 'yes']
    # Repeating an earlier array job must not resurrect a redundant sample.
    publish_gsa_snapshot(args, first)
    repeated = pandas.read_csv(tmp_path / 'getfastq/metadata.tsv', sep='\t')
    assert repeated['exclusion'].tolist() == ['redundant_biosample', 'no']
    assert source_path.read_bytes() == original
    quant_args = SimpleNamespace(out_dir=str(tmp_path), metadata='inferred', _prefer_gsa_snapshot=True, batch=2)
    loaded = load_metadata(quant_args)
    assert loaded.df['run'].tolist() == ['CRR0002']
    published = tmp_path / 'published_reads'
    (tmp_path / 'getfastq').rename(published)
    assert verified_gsa_snapshot(published, str(source_path)) == str(published / 'metadata.tsv')
    published.rename(tmp_path / 'getfastq')
    source_path.write_text(source_path.read_text().replace('leaf', 'root'))
    assert preferred_gsa_snapshot(args, str(source_path)) == str(source_path)


def test_pending_count_threshold_is_applied_after_real_measurement(tmp_path, monkeypatch):
    source = deferred_table([manifest_row()], minimum=100)
    write_metadata(tmp_path, source.df.to_dict('records'))
    install_native_inputs(monkeypatch, manifest_row())
    with pytest.raises(ValueError, match='No eligible getfastq'):
        getfastq.getfastq_main(native_args(tmp_path))
    snapshot = pandas.read_csv(tmp_path / 'getfastq/metadata.tsv', sep='\t')
    assert snapshot.loc[0, 'total_spots'] == 4
    assert snapshot.loc[0, 'exclusion'] == 'low_nspots'
    assert not list((tmp_path / 'getfastq').glob('CRR*/*.amalgkit.fastq.gz'))


def test_native_workflow_uses_real_http_transfer(tmp_path, monkeypatch):
    from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
    import threading
    import urllib.parse
    import urllib.request
    row = manifest_row()
    payloads = payloads_for_row(row)
    requests = []
    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            name = self.path.rsplit('/', 1)[-1]
            requests.append(name)
            payload = payloads[name]
            self.send_response(200)
            self.send_header('Content-Length', str(len(payload)))
            self.end_headers()
            self.wfile.write(payload)
        def log_message(self, *args):
            pass
    server = ThreadingHTTPServer(('127.0.0.1', 0), Handler)
    worker = threading.Thread(target=server.serve_forever, kwargs={'poll_interval': 0.01})
    worker.start()
    real_transfer = getfastq.download_file_from_candidate_sources
    def open_fixture(url, timeout):
        assert urllib.parse.urlparse(url).hostname == 'download.cncb.ac.cn'
        path = urllib.parse.urlparse(url).path
        return urllib.request.urlopen(f'http://127.0.0.1:{server.server_port}{path}', timeout=timeout)
    try:
        write_metadata(tmp_path, [row])
        install_native_inputs(monkeypatch, row)
        monkeypatch.setattr(getfastq, 'download_file_from_candidate_sources', real_transfer)
        monkeypatch.setattr(getfastq, 'build_allowed_host_opener', lambda: SimpleNamespace(open=open_fixture))
        getfastq.getfastq_main(native_args(tmp_path, '--sra_download_method', 'urllib'))
    finally:
        server.shutdown()
        worker.join()
        server.server_close()
    assert sorted(requests) == sorted(payloads)
    output = tmp_path / 'getfastq/CRR0001/CRR0001_1.amalgkit.fastq.gz'
    assert gzip.decompress(output.read_bytes()).count(b'@read') == 4


def test_ncbi_second_round_preserves_allocated_range_after_checkpoint_restore(tmp_path, monkeypatch):
    from contextlib import nullcontext
    row = {'run': 'SRR001', 'scientific_name': 'Arabidopsis thaliana', 'lib_layout': 'paired',
           'total_spots': 20000, 'total_bases': 400000, 'spot_length': 20,
           'spot_start_2nd': 10010, 'spot_end_2nd': 10020}
    metadata = Metadata.from_DataFrame(pandas.DataFrame([row]))
    def restore(**kwargs):
        current = kwargs['metadata']
        current.df['spot_start_2nd'] = 0
        current.df['spot_end_2nd'] = 0
        return current, {'sra_id': 'SRR001', 'getfastq_sra_dir': str(tmp_path)}, {'phase': 'first_round'}, False
    ranges = []
    def extract(args, sra_stat, metadata, g, runtime_context=None):
        ranges.append(tuple(metadata.df.loc[0, ['spot_start_2nd', 'spot_end_2nd']]))
        return metadata
    monkeypatch.setattr(getfastq, '_inspect_getfastq_run_after_lock', restore)
    monkeypatch.setattr(getfastq, 'acquire_exclusive_lock', lambda **kwargs: nullcontext())
    monkeypatch.setattr(getfastq, 'write_getfastq_run_state', lambda *args, **kwargs: None)
    monkeypatch.setattr(getfastq, 'write_getfastq_stats', lambda *args, **kwargs: None)
    monkeypatch.setattr(getfastq, 'sequence_extraction_2nd_round', extract)
    getfastq._process_getfastq_second_round_run(native_args(tmp_path), 0, 'SRR001', metadata.df, {})
    assert ranges == [(10010, 10020)]


def test_corrupt_measured_snapshot_blocks_consumers_and_can_be_rebuilt(tmp_path):
    row = manifest_row()
    write_metadata(tmp_path, [row])
    measured = dict(row, total_spots=4, total_bases=80, spot_length=20, read_count_status='measured')
    metadata = Metadata.from_DataFrame(pandas.DataFrame([measured]))
    args = snapshot_args(tmp_path)
    publish_gsa_snapshot(args, metadata)
    snapshot = tmp_path / 'getfastq/metadata.tsv'
    snapshot.write_text('corrupt')
    with pytest.raises(ValueError, match='snapshot is invalid'):
        preferred_gsa_snapshot(args, str(tmp_path / 'metadata/metadata.tsv'))
    publish_gsa_snapshot(args, metadata)
    assert preferred_gsa_snapshot(args, str(tmp_path / 'metadata/metadata.tsv'), read_table=True).loc[0, 'run'] == 'CRR0001'
