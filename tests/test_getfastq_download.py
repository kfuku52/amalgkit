import pytest
import pandas
import numpy
import errno
import gzip
import hashlib
import http.client
import io
import ssl
import os
import stat
import subprocess
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager

import urllib.error
from pathlib import Path
from types import SimpleNamespace


from amalgkit import getfastq
from amalgkit.getfastq import (
    initialize_columns,
    sequence_extraction_2nd_round,
    build_sra_source_candidates,
    resolve_sra_download_sources,
    download_file_from_candidate_sources,
    download_file_from_source,
    download_public_original_fastq_files,
    download_with_curl,
    download_verified_original_fastq,
    _public_fastq_resume_directory,
    download_sra,
    run_fasterq_dump,
    count_fastq_records,
    apply_first_round_getfastq_results,
)
from amalgkit.util import Metadata



class TestRunFasterqDumpOutputValidation:
    @staticmethod
    def _metadata_for_extraction(sra_id):
        return Metadata.from_DataFrame(pandas.DataFrame({
            'run': [sra_id],
            'num_dumped': [0],
            'num_rejected': [0],
            'num_written': [0],
            'bp_dumped': [0],
            'bp_rejected': [0],
            'bp_written': [0],
            'layout_amalgkit': ['single'],
        }))

    @staticmethod
    def _args_for_fasterq_dump():
        class Args:
            threads = 1
            min_read_length = 25
            dump_print = False
            fasterq_dump_exe = 'fasterq-dump'
            fasterq_size_check = True
            fasterq_disk_limit = None
            fasterq_disk_limit_tmp = None
        return Args()

    def test_retries_then_fails_when_exit_zero_generates_no_fastq_files(self, tmp_path, monkeypatch):
        sra_id = 'SRR001'
        (tmp_path / '{}.sra'.format(sra_id)).write_text('initial')
        metadata = self._metadata_for_extraction(sra_id)
        sra_stat = {
            'sra_id': sra_id,
            'getfastq_sra_dir': str(tmp_path),
            'spot_length': 100,
            'layout': 'single',
        }
        args = self._args_for_fasterq_dump()

        run_calls = {'count': 0}

        def fake_run(cmd, stdout=None, stderr=None):
            run_calls['count'] += 1
            return subprocess.CompletedProcess(cmd, 0, stdout=b'', stderr=b'')

        def fake_download_sra(metadata, sra_stat, args, work_dir, overwrite=False):
            _ = (metadata, args)
            assert overwrite is True
            (tmp_path / '{}.sra'.format(sra_stat['sra_id'])).write_text('fresh')

        monkeypatch.setattr('amalgkit.getfastq.subprocess.run', fake_run)
        monkeypatch.setattr('amalgkit.getfastq.download_sra', fake_download_sra)
        monkeypatch.setattr(
            'amalgkit.getfastq.download_public_original_fastq_files',
            lambda **_kwargs: None,
        )

        with pytest.raises(RuntimeError, match='after re-download'):
            run_fasterq_dump(sra_stat, args, metadata, start=1, end=10)
        assert run_calls['count'] == 2

    @pytest.mark.parametrize('allow_fallback', [False, True])
    def test_retries_then_fails_when_exit_zero_generates_empty_fastq(self, tmp_path, monkeypatch, allow_fallback):
        sra_id = 'SRR001'
        (tmp_path / '{}.sra'.format(sra_id)).write_text('initial')
        metadata = self._metadata_for_extraction(sra_id)
        sra_stat = {
            'sra_id': sra_id,
            'getfastq_sra_dir': str(tmp_path),
            'spot_length': 100,
            'layout': 'single',
        }
        args = self._args_for_fasterq_dump()
        args.allow_read_format_fallback = allow_fallback
        run_calls = {'count': 0}
        fallback_calls = {'count': 0}

        def fake_run(cmd, stdout=None, stderr=None):
            run_calls['count'] += 1
            (tmp_path / '{}.fastq'.format(sra_id)).write_bytes(b'')
            return subprocess.CompletedProcess(cmd, 0, stdout=b'', stderr=b'')

        def fake_download_sra(metadata, sra_stat, args, work_dir, overwrite=False):
            _ = (metadata, args, work_dir)
            assert overwrite is True
            (tmp_path / '{}.sra'.format(sra_stat['sra_id'])).write_text('fresh')

        def fake_original_fastq_fallback(**_kwargs):
            fallback_calls['count'] += 1
            return None

        monkeypatch.setattr('amalgkit.getfastq.subprocess.run', fake_run)
        monkeypatch.setattr('amalgkit.getfastq.download_sra', fake_download_sra)
        monkeypatch.setattr(
            'amalgkit.getfastq.download_public_original_fastq_files',
            fake_original_fastq_fallback,
        )

        with pytest.raises(RuntimeError, match='after re-download'):
            run_fasterq_dump(sra_stat, args, metadata, start=1, end=10)

        assert run_calls['count'] == 2
        assert fallback_calls['count'] == int(allow_fallback)
        assert not (tmp_path / '{}.fastq'.format(sra_id)).exists()

    def test_raises_when_fasterq_dump_output_path_is_directory(self, tmp_path, monkeypatch):
        sra_id = 'SRR001'
        metadata = self._metadata_for_extraction(sra_id)
        sra_stat = {
            'sra_id': sra_id,
            'getfastq_sra_dir': str(tmp_path),
            'spot_length': 100,
            'layout': 'single',
        }
        args = self._args_for_fasterq_dump()
        (tmp_path / '{}.fastq'.format(sra_id)).mkdir()

        def fake_run(cmd, stdout=None, stderr=None):
            return subprocess.CompletedProcess(cmd, 0, stdout=b'', stderr=b'')

        monkeypatch.setattr('amalgkit.getfastq.subprocess.run', fake_run)

        with pytest.raises(IsADirectoryError, match='FASTQ artifact exists but is not a file'):
            run_fasterq_dump(sra_stat, args, metadata, start=1, end=10)


class TestSequenceExtractionSecondRound:
    def test_extracts_single_inclusive_spot_when_start_equals_end(self, tmp_path, monkeypatch):
        sra_id = 'SRR001'

        def write_fastq_gz(path, read_id):
            with gzip.open(path, 'wt') as handle:
                handle.write('@{}\nACGT\n+\nIIII\n'.format(read_id))

        write_fastq_gz(tmp_path / '{}.amalgkit.fastq.gz'.format(sra_id), 'first')
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': [sra_id],
            'spot_start_2nd': [2],
            'spot_end_2nd': [2],
            'bp_written': [100],
        }))
        sra_stat = {
            'sra_id': sra_id,
            'layout': 'single',
            'getfastq_sra_dir': str(tmp_path),
        }
        observed = {}

        def fake_sequence_extraction(args, sra_stat, metadata, g, start, end, runtime_context=None):
            observed['range'] = (start, end)
            write_fastq_gz(
                tmp_path / '{}.amalgkit.fastq.gz'.format(sra_id),
                'second',
            )
            return metadata

        monkeypatch.setattr('amalgkit.getfastq.sequence_extraction', fake_sequence_extraction)

        sequence_extraction_2nd_round(
            args=SimpleNamespace(threads=1),
            sra_stat=sra_stat,
            metadata=metadata,
            g={},
        )

        assert observed['range'] == (2, 2)
        assert count_fastq_records(str(tmp_path / '{}.amalgkit.fastq.gz'.format(sra_id))) == 2

    def test_raises_when_second_round_fastq_is_missing(self, tmp_path, monkeypatch):
        sra_id = 'SRR001'
        (tmp_path / '{}.amalgkit.fastq.gz'.format(sra_id)).write_text('AAAA\n')
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': [sra_id],
            'lib_layout': ['single'],
            'total_spots': [10],
            'total_bases': [1000],
            'spot_length': [100],
            'scientific_name': ['sp'],
            'exclusion': ['no'],
            'spot_start_2nd': [2],
            'spot_end_2nd': [5],
            'bp_written': [100],
        }))
        sra_stat = {
            'sra_id': sra_id,
            'layout': 'single',
            'getfastq_sra_dir': str(tmp_path),
        }
        args = SimpleNamespace()
        g = {}

        monkeypatch.setattr('amalgkit.getfastq.sequence_extraction', lambda *a, **k: metadata)

        with pytest.raises(FileNotFoundError, match='Dumped fastq not found'):
            sequence_extraction_2nd_round(args=args, sra_stat=sra_stat, metadata=metadata, g=g)

    def test_raises_when_second_round_fastq_path_is_directory(self, tmp_path, monkeypatch):
        sra_id = 'SRR001'
        (tmp_path / '{}.amalgkit.fastq.gz'.format(sra_id)).write_text('AAAA\n')
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': [sra_id],
            'lib_layout': ['single'],
            'total_spots': [10],
            'total_bases': [1000],
            'spot_length': [100],
            'scientific_name': ['sp'],
            'exclusion': ['no'],
            'spot_start_2nd': [2],
            'spot_end_2nd': [5],
            'bp_written': [100],
        }))
        sra_stat = {
            'sra_id': sra_id,
            'layout': 'single',
            'getfastq_sra_dir': str(tmp_path),
        }
        args = SimpleNamespace()
        g = {}

        def fake_sequence_extraction(*_args, **_kwargs):
            tmp_first = tmp_path / '{}.amalgkit_1st.fastq.gz'.format(sra_id)
            if tmp_first.exists():
                tmp_first.unlink()
            tmp_first.mkdir()
            return metadata

        monkeypatch.setattr('amalgkit.getfastq.sequence_extraction', fake_sequence_extraction)

        with pytest.raises(IsADirectoryError, match='Dumped fastq path exists but is not a file'):
            sequence_extraction_2nd_round(args=args, sra_stat=sra_stat, metadata=metadata, g=g)

    def test_paired_2nd_round_merges_subexts_with_parallel_workers(self, tmp_path, monkeypatch):
        sra_id = 'SRR001'

        def write_fastq_gz(path, read_name, seq):
            with gzip.open(path, 'wt') as handle:
                handle.write('@{}\n'.format(read_name))
                handle.write(seq + '\n')
                handle.write('+\n')
                handle.write('I' * len(seq) + '\n')

        def read_fastq_gz(path):
            with gzip.open(path, 'rt') as handle:
                return handle.read()

        write_fastq_gz(
            tmp_path / '{}_1.amalgkit.fastq.gz'.format(sra_id),
            'first 1:N:0:ACGT',
            'FIRST1',
        )
        write_fastq_gz(
            tmp_path / '{}_2.amalgkit.fastq.gz'.format(sra_id),
            'first 2:N:0:ACGT',
            'FIRST2',
        )
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': [sra_id],
            'lib_layout': ['paired'],
            'total_spots': [10],
            'total_bases': [1000],
            'spot_length': [100],
            'scientific_name': ['sp'],
            'exclusion': ['no'],
            'spot_start_2nd': [2],
            'spot_end_2nd': [5],
            'bp_written': [100],
        }))
        sra_stat = {
            'sra_id': sra_id,
            'layout': 'paired',
            'getfastq_sra_dir': str(tmp_path),
        }
        args = SimpleNamespace(threads=2)
        g = {}
        observed = {'max_workers': None, 'task_items': None}

        def fake_sequence_extraction(*_args, **_kwargs):
            write_fastq_gz(
                tmp_path / '{}_1.amalgkit.fastq.gz'.format(sra_id),
                'second 1:N:0:ACGT',
                'SECOND1',
            )
            write_fastq_gz(
                tmp_path / '{}_2.amalgkit.fastq.gz'.format(sra_id),
                'second 2:N:0:ACGT',
                'SECOND2',
            )
            return metadata

        def fake_run_tasks(task_items, task_fn, max_workers):
            observed['max_workers'] = max_workers
            observed['task_items'] = list(task_items)
            results = {}
            failures = []
            for task_item in task_items:
                try:
                    results[task_item] = task_fn(task_item)
                except Exception as exc:
                    failures.append((task_item, exc))
            return results, failures

        monkeypatch.setattr('amalgkit.getfastq.sequence_extraction', fake_sequence_extraction)
        monkeypatch.setattr('amalgkit.getfastq.run_tasks_with_optional_threads', fake_run_tasks)

        sequence_extraction_2nd_round(args=args, sra_stat=sra_stat, metadata=metadata, g=g)

        assert observed['max_workers'] == 2
        assert set(observed['task_items']) == {'_1', '_2'}
        assert read_fastq_gz(tmp_path / '{}_1.amalgkit.fastq.gz'.format(sra_id)) == (
            '@first 1:N:0:ACGT\nFIRST1\n+\nIIIIII\n'
            '@second 1:N:0:ACGT\nSECOND1\n+\nIIIIIII\n'
        )
        assert read_fastq_gz(tmp_path / '{}_2.amalgkit.fastq.gz'.format(sra_id)) == (
            '@first 2:N:0:ACGT\nFIRST2\n+\nIIIIII\n'
            '@second 2:N:0:ACGT\nSECOND2\n+\nIIIIIII\n'
        )


class TestDownloadSraUrlSchemes:
    @staticmethod
    def _make_metadata(
        sra_id,
        aws_link,
        gcp_link,
        ncbi_link,
        experiment='',
        ena_sra_link='',
        ddbj_sra_link='',
    ):
        return Metadata.from_DataFrame(pandas.DataFrame({
            'run': [sra_id],
            'experiment': [experiment],
            'AWS_Link': [aws_link],
            'GCP_Link': [gcp_link],
            'NCBI_Link': [ncbi_link],
            'ENA_SRA_Link': [ena_sra_link],
            'DDBJ_SRA_Link': [ddbj_sra_link],
        }))

    @staticmethod
    def _make_args(gcp_project='', sra_download_method='urllib', ena=False, ddbj=False):
        args = type('Args', (), {})()
        args.aws = True
        args.gcp = True
        args.ncbi = True
        args.ena = ena
        args.ddbj = ddbj
        args.gcp_project = gcp_project
        args.sra_download_method = sra_download_method
        args.ena_download_max_concurrency = 'auto'
        args.ddbj_download_max_concurrency = 'auto'
        return args

    def test_build_sra_source_candidates_uses_explicit_priority(self):
        source_candidates = build_sra_source_candidates({
            'DDBJ': 'https://example.invalid/ddbj.sra',
            'NCBI': 'https://example.invalid/ncbi.sra',
            'AWS': 'https://example.invalid/aws.sra',
            'ENA': 'https://example.invalid/ena.sra',
            'GCP': 'https://example.invalid/gcp.sra',
        })

        assert [source['source_name'] for source in source_candidates] == [
            'AWS',
            'GCP',
            'NCBI',
            'ENA',
            'DDBJ',
        ]

    def test_malformed_candidate_url_does_not_block_valid_fallback(self, tmp_path, monkeypatch):
        observed_urls = []

        def fake_download(source_url, output_path, timeout_seconds):
            observed_urls.append((source_url, timeout_seconds))
            with open(output_path, 'wb') as handle:
                handle.write(b'ok')

        monkeypatch.setattr('amalgkit.getfastq.download_with_urllib', fake_download)
        args = SimpleNamespace(
            sra_download_method='urllib',
            gcp_project='',
            sra_download_transfer_timeout_seconds=7,
        )

        downloaded = download_file_from_candidate_sources(
            sra_id='SRR001',
            source_candidates=[
                {'source_name': 'AWS', 'url': 'https://[invalid'},
                {'source_name': 'NCBI', 'url': 'https://example.org/valid.sra'},
            ],
            output_path=str(tmp_path / 'SRR001.sra'),
            args=args,
            artifact_label='SRA file',
        )

        assert downloaded is True
        assert observed_urls == [('https://example.org/valid.sra', 7.0)]
        assert (tmp_path / 'SRR001.sra').read_bytes() == b'ok'

    def test_urllib_empty_artifact_is_rejected(self, tmp_path, monkeypatch):
        def fake_empty_download(source_url, output_path, timeout_seconds):
            _ = (source_url, timeout_seconds)
            open(output_path, 'wb').close()

        monkeypatch.setattr('amalgkit.getfastq.download_with_urllib', fake_empty_download)
        downloaded = download_file_from_candidate_sources(
            sra_id='SRR001',
            source_candidates=[
                {'source_name': 'NCBI', 'url': 'https://example.org/empty.sra'},
            ],
            output_path=str(tmp_path / 'SRR001.sra'),
            args=SimpleNamespace(sra_download_method='urllib', gcp_project=''),
            artifact_label='SRA file',
        )

        assert downloaded is False
        assert not (tmp_path / 'SRR001.sra').exists()

    @pytest.mark.parametrize(
        'recoverable_error',
        [
            ConnectionResetError('connection reset'),
            ssl.SSLError('TLS failure'),
            http.client.IncompleteRead(b'partial', 100),
        ],
        ids=['connection-reset', 'ssl-error', 'incomplete-read'],
    )
    def test_recoverable_transport_error_tries_next_candidate(
        self,
        recoverable_error,
        tmp_path,
        monkeypatch,
    ):
        attempted_urls = []

        def fake_download(source_url, output_path, timeout_seconds):
            _ = timeout_seconds
            attempted_urls.append(source_url)
            if len(attempted_urls) == 1:
                with open(output_path, 'wb') as handle:
                    handle.write(b'partial')
                raise recoverable_error
            with open(output_path, 'wb') as handle:
                handle.write(b'complete')

        monkeypatch.setattr('amalgkit.getfastq.download_with_urllib', fake_download)
        output_path = tmp_path / 'SRR001.sra'

        downloaded = download_file_from_candidate_sources(
            sra_id='SRR001',
            source_candidates=[
                {'source_name': 'AWS', 'url': 'https://example.org/aws.sra'},
                {'source_name': 'NCBI', 'url': 'https://example.org/ncbi.sra'},
            ],
            output_path=str(output_path),
            args=SimpleNamespace(sra_download_method='urllib', gcp_project=''),
            artifact_label='SRA file',
        )

        assert downloaded is True
        assert attempted_urls == [
            'https://example.org/aws.sra',
            'https://example.org/ncbi.sra',
        ]
        assert output_path.read_bytes() == b'complete'
        assert list(tmp_path.glob('SRR001.sra.urllibtmp.*')) == []

    def test_empty_cached_sra_is_redownloaded(self, tmp_path, monkeypatch):
        sra_id = 'SRR001'
        output_path = tmp_path / '{}.sra'.format(sra_id)
        output_path.write_bytes(b'')
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='',
            gcp_link='',
            ncbi_link='https://example.org/run.sra',
        )
        args = self._make_args()

        def fake_download(source_url, output_path, timeout_seconds):
            _ = (source_url, timeout_seconds)
            with open(output_path, 'wb') as handle:
                handle.write(b'valid')

        monkeypatch.setattr('amalgkit.getfastq.download_with_urllib', fake_download)
        download_sra(
            metadata=metadata,
            sra_stat={'sra_id': sra_id},
            args=args,
            work_dir=str(tmp_path),
            overwrite=False,
        )

        assert output_path.read_bytes() == b'valid'

    def test_curl_timeout_and_empty_artifact_guard(self, tmp_path, monkeypatch):
        observed = {}
        monkeypatch.setattr('amalgkit.getfastq.shutil.which', lambda name: '/usr/bin/curl')

        def fake_run(cmd, stdout=None, stderr=None):
            observed['cmd'] = cmd
            output_path = cmd[cmd.index('-o') + 1]
            open(output_path, 'wb').close()
            return subprocess.CompletedProcess(cmd, 0, stdout=b'', stderr=b'')

        monkeypatch.setattr('amalgkit.getfastq.subprocess.run', fake_run)
        output_path = tmp_path / 'SRR001.sra'
        downloaded = download_with_curl(
            source_url='https://ftp.sra.ebi.ac.uk/empty.sra',
            output_path=str(output_path),
            args=SimpleNamespace(
                dump_print=False,
                sra_download_transfer_timeout_seconds=123,
            ),
            sra_source_name='NCBI',
            artifact_label='SRA file',
        )

        assert downloaded is False
        assert observed['cmd'][observed['cmd'].index('--max-time') + 1] == '123'
        assert not output_path.exists()

    def test_candidate_slot_wait_has_a_bounded_timeout(self, tmp_path, monkeypatch):
        @contextmanager
        def always_busy(*_args, **_kwargs):
            yield True, None

        monotonic_values = iter([10.0, 12.0])
        monkeypatch.setattr('amalgkit.getfastq.maybe_acquire_source_download_slot', always_busy)
        monkeypatch.setattr('amalgkit.getfastq.time.monotonic', lambda: next(monotonic_values))
        monkeypatch.setattr(
            'amalgkit.getfastq.time.sleep',
            lambda _seconds: pytest.fail('timeout should be detected before sleeping'),
        )

        downloaded = download_file_from_candidate_sources(
            sra_id='SRR001',
            source_candidates=[
                {'source_name': 'NCBI', 'url': 'https://example.org/run.sra'},
            ],
            output_path=str(tmp_path / 'SRR001.sra'),
            args=SimpleNamespace(sra_download_wait_timeout_seconds=1),
            artifact_label='SRA file',
        )

        assert downloaded is False

    def test_single_source_api_slot_wait_has_a_bounded_timeout(self, tmp_path, monkeypatch):
        acquire_wait_values = []

        @contextmanager
        def always_busy(*_args, **kwargs):
            acquire_wait_values.append(kwargs.get('wait'))
            yield True, None

        monotonic_values = iter([20.0, 22.0])
        monkeypatch.setattr('amalgkit.getfastq.maybe_acquire_source_download_slot', always_busy)
        monkeypatch.setattr('amalgkit.getfastq.time.monotonic', lambda: next(monotonic_values))
        monkeypatch.setattr(
            'amalgkit.getfastq.time.sleep',
            lambda _seconds: pytest.fail('timeout should be detected before sleeping'),
        )

        downloaded = download_file_from_source(
            sra_id='SRR001',
            sra_source_name='NCBI',
            source_url_original='https://example.org/run.sra',
            output_path=str(tmp_path / 'SRR001.sra'),
            args=SimpleNamespace(sra_download_wait_timeout_seconds=1),
            artifact_label='SRA file',
        )

        assert downloaded is False
        assert acquire_wait_values == [False]

    def test_raises_when_existing_sra_path_is_directory(self, tmp_path):
        sra_id = 'SRR_DIR'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='',
            gcp_link='',
            ncbi_link='https://example.invalid/path/to.sra',
        )
        sra_stat = {'sra_id': sra_id}
        args = self._make_args()
        (tmp_path / '{}.sra'.format(sra_id)).mkdir()

        with pytest.raises(IsADirectoryError, match='SRA path exists but is not a file'):
            download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=str(tmp_path), overwrite=False)

    def test_skips_non_http_schemes_before_urllib(self, tmp_path, monkeypatch, capsys):
        sra_id = 'SRR_SCHEME'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='s3://bucket/path/to.sra',
            gcp_link='gs://bucket/path/to.sra',
            ncbi_link='https://example.invalid/path/to.sra',
        )
        sra_stat = {'sra_id': sra_id}
        args = self._make_args()
        called_urls = []

        def fake_urlretrieve(url, _path):
            called_urls.append(url)
            raise urllib.error.URLError('network down')

        monkeypatch.setattr(
            'amalgkit.getfastq.download_with_urllib',
            lambda source_url, output_path, timeout_seconds: fake_urlretrieve(source_url, output_path),
        )

        with pytest.raises(FileNotFoundError):
            download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=str(tmp_path), overwrite=False)

        assert called_urls == [
            'https://storage.googleapis.com/bucket/path/to.sra',
            'https://example.invalid/path/to.sra',
        ]
        stderr = capsys.readouterr().err
        assert 'unsupported URL scheme for urllib: s3' in stderr

    def test_downloads_when_http_source_succeeds(self, tmp_path, monkeypatch):
        sra_id = 'SRR_OK'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='',
            gcp_link='',
            ncbi_link='https://example.invalid/path/to.sra',
        )
        sra_stat = {'sra_id': sra_id}
        args = self._make_args()
        out_path = tmp_path / '{}.sra'.format(sra_id)

        def fake_urlretrieve(_url, path):
            with open(path, 'w') as f:
                f.write('ok')
            return (path, None)

        monkeypatch.setattr(
            'amalgkit.getfastq.download_with_urllib',
            lambda source_url, output_path, timeout_seconds: fake_urlretrieve(source_url, output_path),
        )
        download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=str(tmp_path), overwrite=False)
        assert out_path.exists()

    def test_appends_user_project_for_gcp_requester_pays(self, tmp_path, monkeypatch):
        sra_id = 'SRR_GCP_PROJECT'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='',
            gcp_link='gs://bucket/path/to.sra',
            ncbi_link='',
        )
        sra_stat = {'sra_id': sra_id}
        args = self._make_args(gcp_project='test-project')
        called_urls = []

        def fake_urlretrieve(url, _path):
            called_urls.append(url)
            raise urllib.error.URLError('network down')

        monkeypatch.setattr(
            'amalgkit.getfastq.download_with_urllib',
            lambda source_url, output_path, timeout_seconds: fake_urlretrieve(source_url, output_path),
        )

        with pytest.raises(FileNotFoundError):
            download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=str(tmp_path), overwrite=False)

        assert called_urls == ['https://storage.googleapis.com/bucket/path/to.sra?userProject=test-project']

    def test_uses_curl_when_requested(self, tmp_path, monkeypatch):
        sra_id = 'SRR_CURL'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='',
            gcp_link='',
            ncbi_link='https://sra-downloadb.be-md.ncbi.nlm.nih.gov/path/to.sra',
        )
        sra_stat = {'sra_id': sra_id}
        args = self._make_args(sra_download_method='curl')
        observed = {'cmd': None}

        monkeypatch.setattr('amalgkit.getfastq.shutil.which', lambda exe: '/usr/bin/curl' if exe == 'curl' else None)

        def fail_urlretrieve(*_args, **_kwargs):
            raise AssertionError('urllib.request.urlretrieve should not be called when curl succeeds.')

        def fake_run(cmd, stdout=None, stderr=None):
            observed['cmd'] = cmd
            out_path = cmd[cmd.index('-o') + 1]
            with open(out_path, 'w') as fh:
                fh.write('ok')
            return subprocess.CompletedProcess(cmd, 0, stdout=b'', stderr=b'')

        monkeypatch.setattr(
            'amalgkit.getfastq.download_with_urllib',
            lambda source_url, output_path, timeout_seconds: fail_urlretrieve(source_url, output_path),
        )
        monkeypatch.setattr('amalgkit.getfastq.subprocess.run', fake_run)

        download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=str(tmp_path), overwrite=False)

        assert observed['cmd'][0] == '/usr/bin/curl'
        assert (tmp_path / '{}.sra'.format(sra_id)).exists()

    def test_acquires_ncbi_download_semaphore_for_ncbi_source(self, tmp_path, monkeypatch):
        sra_id = 'SRR_LIMITED'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='',
            gcp_link='',
            ncbi_link='https://example.invalid/path/to.sra',
        )
        sra_stat = {'sra_id': sra_id}
        args = self._make_args()
        args.download_lock_dir = str(tmp_path / 'locks')
        args.ncbi_download_max_concurrency = 4
        args.aws_download_max_concurrency = 'auto'
        args.gcp_download_max_concurrency = 'auto'
        observed = {}

        @contextmanager
        def fake_maybe_acquire(args, limit_attr, semaphore_name, lock_label, resolve_download_dir_fn=None, wait=True):
            observed['limit_attr'] = limit_attr
            observed['semaphore_name'] = semaphore_name
            observed['lock_label'] = lock_label
            observed['max_concurrency'] = args.ncbi_download_max_concurrency
            observed['wait'] = wait
            yield 'slot'

        def fake_urlretrieve(_url, path):
            with open(path, 'w') as f:
                f.write('ok')
            return (path, None)

        monkeypatch.setattr('amalgkit.getfastq.maybe_acquire_download_semaphore', fake_maybe_acquire)
        monkeypatch.setattr(
            'amalgkit.getfastq.download_with_urllib',
            lambda source_url, output_path, timeout_seconds: fake_urlretrieve(source_url, output_path),
        )

        download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=str(tmp_path), overwrite=False)

        assert observed == {
            'limit_attr': 'ncbi_download_max_concurrency',
            'semaphore_name': 'ncbi_download',
            'lock_label': 'NCBI download',
            'max_concurrency': 4,
            'wait': False,
        }

    def test_tries_next_source_when_first_source_slot_is_unavailable(self, tmp_path, monkeypatch):
        sra_id = 'SRR_FALLTHROUGH'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='https://example.invalid/aws.sra',
            gcp_link='',
            ncbi_link='https://example.invalid/ncbi.sra',
        )
        sra_stat = {'sra_id': sra_id}
        args = self._make_args()
        args.download_lock_dir = str(tmp_path / 'locks')
        args.aws_download_max_concurrency = 1
        args.ncbi_download_max_concurrency = 1
        args.gcp_download_max_concurrency = 'auto'
        observed = {
            'acquire_calls': [],
            'download_urls': [],
        }

        @contextmanager
        def fake_maybe_acquire(args, limit_attr, semaphore_name, lock_label, resolve_download_dir_fn=None, wait=True):
            observed['acquire_calls'].append((limit_attr, semaphore_name, wait))
            if limit_attr == 'aws_download_max_concurrency':
                yield None
                return
            yield 'slot'

        def fake_urlretrieve(url, path):
            observed['download_urls'].append(url)
            with open(path, 'w') as f:
                f.write('ok')
            return (path, None)

        monkeypatch.setattr('amalgkit.getfastq.maybe_acquire_download_semaphore', fake_maybe_acquire)
        monkeypatch.setattr(
            'amalgkit.getfastq.download_with_urllib',
            lambda source_url, output_path, timeout_seconds: fake_urlretrieve(source_url, output_path),
        )

        download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=str(tmp_path), overwrite=False)

        assert observed['acquire_calls'] == [
            ('aws_download_max_concurrency', 'aws_download', False),
            ('ncbi_download_max_concurrency', 'ncbi_download', False),
        ]
        assert observed['download_urls'] == ['https://example.invalid/ncbi.sra']
        assert (tmp_path / '{}.sra'.format(sra_id)).exists()

    def test_tries_ena_when_higher_priority_sources_are_at_concurrency_limit(self, tmp_path, monkeypatch):
        sra_id = 'SRR123456'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='https://example.invalid/aws.sra',
            gcp_link='https://example.invalid/gcp.sra',
            ncbi_link='https://example.invalid/ncbi.sra',
        )
        sra_stat = {'sra_id': sra_id}
        args = self._make_args(ena=True)
        args.download_lock_dir = str(tmp_path / 'locks')
        args.aws_download_max_concurrency = 1
        args.gcp_download_max_concurrency = 1
        args.ncbi_download_max_concurrency = 1
        args.ena_download_max_concurrency = 1
        observed = {
            'acquire_calls': [],
            'download_urls': [],
        }

        @contextmanager
        def fake_maybe_acquire(args, limit_attr, semaphore_name, lock_label, resolve_download_dir_fn=None, wait=True):
            observed['acquire_calls'].append((limit_attr, semaphore_name, wait))
            if limit_attr in {
                'aws_download_max_concurrency',
                'gcp_download_max_concurrency',
                'ncbi_download_max_concurrency',
            }:
                yield None
                return
            yield 'slot'

        def fake_urlretrieve(url, path):
            observed['download_urls'].append(url)
            with open(path, 'w') as f:
                f.write('ok')
            return (path, None)

        monkeypatch.setattr('amalgkit.getfastq.maybe_acquire_download_semaphore', fake_maybe_acquire)
        monkeypatch.setattr(
            'amalgkit.getfastq.fetch_ena_run_file_report',
            lambda run_accession, timeout: {
                'sra_urls': [
                    'https://ftp.sra.ebi.ac.uk/vol1/srr/SRR123/SRR123456/SRR123456.sra'
                ],
                'fastq_urls': [],
            },
        )
        monkeypatch.setattr(
            'amalgkit.getfastq.download_with_urllib',
            lambda source_url, output_path, timeout_seconds: fake_urlretrieve(source_url, output_path),
        )

        download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=str(tmp_path), overwrite=False)

        assert observed['acquire_calls'] == [
            ('aws_download_max_concurrency', 'aws_download', False),
            ('gcp_download_max_concurrency', 'gcp_download', False),
            ('ncbi_download_max_concurrency', 'ncbi_download', False),
            ('ena_download_max_concurrency', 'ena_download', False),
        ]
        assert observed['download_urls'] == [
            'https://ftp.sra.ebi.ac.uk/vol1/srr/SRR123/SRR123456/SRR123456.sra'
        ]
        assert (tmp_path / '{}.sra'.format(sra_id)).exists()

    def test_tries_ddbj_when_higher_priority_sources_are_at_concurrency_limit(self, tmp_path, monkeypatch):
        sra_id = 'DRR000001'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='https://example.invalid/aws.sra',
            gcp_link='https://example.invalid/gcp.sra',
            ncbi_link='https://example.invalid/ncbi.sra',
            experiment='DRX000001',
        )
        sra_stat = {'sra_id': sra_id}
        args = self._make_args(ddbj=True)
        args.download_lock_dir = str(tmp_path / 'locks')
        args.aws_download_max_concurrency = 1
        args.gcp_download_max_concurrency = 1
        args.ncbi_download_max_concurrency = 1
        args.ddbj_download_max_concurrency = 1
        observed = {
            'acquire_calls': [],
            'download_urls': [],
        }

        @contextmanager
        def fake_maybe_acquire(args, limit_attr, semaphore_name, lock_label, resolve_download_dir_fn=None, wait=True):
            observed['acquire_calls'].append((limit_attr, semaphore_name, wait))
            if limit_attr in {
                'aws_download_max_concurrency',
                'gcp_download_max_concurrency',
                'ncbi_download_max_concurrency',
            }:
                yield None
                return
            yield 'slot'

        def fake_urlretrieve(url, path):
            observed['download_urls'].append(url)
            with open(path, 'w') as f:
                f.write('ok')
            return (path, None)

        monkeypatch.setattr('amalgkit.getfastq.maybe_acquire_download_semaphore', fake_maybe_acquire)
        monkeypatch.setattr(
            'amalgkit.getfastq.download_with_urllib',
            lambda source_url, output_path, timeout_seconds: fake_urlretrieve(source_url, output_path),
        )

        download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=str(tmp_path), overwrite=False)

        assert observed['acquire_calls'] == [
            ('aws_download_max_concurrency', 'aws_download', False),
            ('gcp_download_max_concurrency', 'gcp_download', False),
            ('ncbi_download_max_concurrency', 'ncbi_download', False),
            ('ddbj_download_max_concurrency', 'ddbj_download', False),
        ]
        assert observed['download_urls'] == [
            'https://ddbj.nig.ac.jp/public/ddbj_database/dra/sra/ByExp/sra/DRX/'
            'DRX000/DRX000001/DRR000001/DRR000001.sra'
        ]
        assert (tmp_path / '{}.sra'.format(sra_id)).exists()

    def test_waits_until_any_deferred_source_slot_opens(self, tmp_path, monkeypatch):
        args = SimpleNamespace(
            aws_download_max_concurrency=1,
            ena_download_max_concurrency=1,
        )
        observed = {
            'acquire_calls': [],
            'download_sources': [],
            'sleep_calls': 0,
        }
        retry_state = {'allow_ena': False}

        @contextmanager
        def fake_maybe_acquire(args, limit_attr, semaphore_name, lock_label, resolve_download_dir_fn=None, wait=True):
            observed['acquire_calls'].append((limit_attr, wait, retry_state['allow_ena']))
            if limit_attr == 'ena_download_max_concurrency' and retry_state['allow_ena']:
                yield 'slot'
                return
            yield None

        def fake_download(*, sra_id, sra_source_name, source_url_original, output_path, args, artifact_label):
            observed['download_sources'].append(sra_source_name)
            return True

        def fake_sleep(_seconds):
            observed['sleep_calls'] += 1
            retry_state['allow_ena'] = True

        monkeypatch.setattr('amalgkit.getfastq.maybe_acquire_download_semaphore', fake_maybe_acquire)
        monkeypatch.setattr('amalgkit.getfastq._download_file_from_source_without_semaphore', fake_download)
        monkeypatch.setattr('amalgkit.getfastq.time.sleep', fake_sleep)

        is_downloaded = download_file_from_candidate_sources(
            sra_id='SRR_WAIT',
            source_candidates=[
                {'source_name': 'AWS', 'url': 'https://example.invalid/aws.sra'},
                {'source_name': 'ENA', 'url': 'https://ftp.sra.ebi.ac.uk/vol1/srr/SRR000/SRR_WAIT/SRR_WAIT.sra'},
            ],
            output_path=str(tmp_path / 'SRR_WAIT.sra'),
            args=args,
            artifact_label='SRA file',
        )

        assert is_downloaded is True
        assert observed['sleep_calls'] == 1
        assert observed['download_sources'] == ['ENA']

    def test_uses_ena_filereport_sra_url_when_enabled(self, tmp_path, monkeypatch):
        sra_id = 'SRR000001'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='',
            gcp_link='',
            ncbi_link='',
        )
        sra_stat = {'sra_id': sra_id}
        args = self._make_args(ena=True)
        args.aws = False
        args.gcp = False
        args.ncbi = False
        called_urls = []

        def fake_urlretrieve(url, path):
            called_urls.append(url)
            with open(path, 'w') as f:
                f.write('ok')
            return (path, None)

        monkeypatch.setattr(
            'amalgkit.getfastq.fetch_ena_run_file_report',
            lambda run_accession, timeout: {
                'sra_urls': [
                    'https://ftp.sra.ebi.ac.uk/vol1/srr/SRR000/SRR000001/SRR000001.sra'
                ],
                'fastq_urls': [],
            },
        )
        monkeypatch.setattr(
            'amalgkit.getfastq.download_with_urllib',
            lambda source_url, output_path, timeout_seconds: fake_urlretrieve(source_url, output_path),
        )

        download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=str(tmp_path), overwrite=False)

        assert called_urls == ['https://ftp.sra.ebi.ac.uk/vol1/srr/SRR000/SRR000001/SRR000001.sra']
        assert metadata.df.loc[0, 'ENA_SRA_Link'] == called_urls[0]
        assert (tmp_path / '{}.sra'.format(sra_id)).exists()

    def test_uses_ena_filereport_when_link_column_is_float_nan(self, tmp_path, monkeypatch):
        sra_id = 'SRR000001'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link=numpy.nan,
            gcp_link=numpy.nan,
            ncbi_link=numpy.nan,
            ena_sra_link=numpy.nan,
        )
        metadata.df['AWS_Link'] = pandas.Series([numpy.nan], dtype='float64')
        metadata.df['GCP_Link'] = pandas.Series([numpy.nan], dtype='float64')
        metadata.df['NCBI_Link'] = pandas.Series([numpy.nan], dtype='float64')
        metadata.df['ENA_SRA_Link'] = pandas.Series([numpy.nan], dtype='float64')
        sra_stat = {'sra_id': sra_id}
        args = self._make_args(ena=True)
        args.aws = True
        args.gcp = True
        args.ncbi = True
        called_urls = []

        def fake_urlretrieve(url, path):
            called_urls.append(url)
            with open(path, 'w') as f:
                f.write('ok')
            return (path, None)

        monkeypatch.setattr(
            'amalgkit.getfastq.fetch_ena_run_file_report',
            lambda run_accession, timeout: {
                'sra_urls': [
                    'https://ftp.sra.ebi.ac.uk/vol1/srr/SRR000/SRR000001/SRR000001.sra'
                ],
                'fastq_urls': [],
            },
        )
        monkeypatch.setattr(
            'amalgkit.getfastq.download_with_urllib',
            lambda source_url, output_path, timeout_seconds: fake_urlretrieve(source_url, output_path),
        )

        download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=str(tmp_path), overwrite=False)

        assert called_urls == ['https://ftp.sra.ebi.ac.uk/vol1/srr/SRR000/SRR000001/SRR000001.sra']
        assert metadata.df.loc[0, 'ENA_SRA_Link'] == called_urls[0]
        assert metadata.df['ENA_SRA_Link'].dtype == object
        assert (tmp_path / '{}.sra'.format(sra_id)).exists()

    def test_does_not_reuse_cached_ena_link_absent_from_filereport(self, monkeypatch):
        sra_id = 'SRR000001'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='',
            gcp_link='',
            ncbi_link='',
            ena_sra_link=(
                'https://ftp.sra.ebi.ac.uk/vol1/srr/SRR000/'
                'SRR000001/SRR000001.sra'
            ),
        )
        sra_stat = {'sra_id': sra_id}
        args = self._make_args(ena=True)
        args.aws = False
        args.gcp = False
        args.ncbi = False
        args.ddbj = False
        monkeypatch.setattr(
            'amalgkit.getfastq.fetch_ena_run_file_report',
            lambda run_accession, timeout: {
                'sra_urls': [],
                'fastq_urls': [],
            },
        )

        sources = resolve_sra_download_sources(
            metadata=metadata,
            sra_stat=sra_stat,
            args=args,
        )

        assert sources == {}
        assert metadata.df.loc[0, 'ENA_SRA_Link'] == ''

    def test_ena_fastq_only_report_reaches_original_fastq_fallback(self, tmp_path, monkeypatch):
        sra_id = 'SRR000001'
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': [sra_id],
            'experiment': ['SRX000001'],
            'AWS_Link': [''],
            'GCP_Link': [''],
            'NCBI_Link': [''],
            'ENA_SRA_Link': [''],
            'DDBJ_SRA_Link': [''],
            'lib_layout': ['paired'],
            'total_spots': [2],
            'total_bases': [16],
            'size': [16],
            'nominal_length': [4],
            'nominal_sdev': [0],
            'spot_length': [8],
            'scientific_name': ['Sp1'],
            'exclusion': ['no'],
        }))
        metadata = initialize_columns(metadata, {'num_bp_per_sra': 16})
        sra_stat = {
            'sra_id': sra_id,
            'layout': 'paired',
            'spot_length': 8,
            'total_spot': 2,
            'getfastq_sra_dir': str(tmp_path),
            'metadata_idx': 0,
        }
        args = self._make_args(ena=True)
        args.aws = False
        args.gcp = False
        args.ncbi = False
        args.ddbj = False
        args.min_read_length = 1
        args.threads = 1
        args.fasterq_size_check = True
        args.fasterq_disk_limit = None
        args.fasterq_disk_limit_tmp = None
        args.fastp = False
        args.rrna_filter = False
        args.contam_filter = False
        args.dump_print = False

        fastq_urls = [
            'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR000/SRR000001/SRR000001_1.fastq.gz',
            'https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR000/SRR000001/SRR000001_2.fastq.gz',
        ]
        monkeypatch.setattr(
            'amalgkit.getfastq.fetch_ena_run_file_report',
            lambda run_accession, timeout: {
                'sra_urls': [],
                'fastq_urls': fastq_urls,
            },
        )

        def fake_download(source_url, output_path, timeout_seconds):
            _ = (source_url, timeout_seconds)
            with gzip.open(output_path, 'wt') as handle:
                for spot in [1, 2]:
                    handle.write('@{}.{}\n'.format(sra_id, spot))
                    handle.write('ACGT\n+\nIIII\n')

        monkeypatch.setattr('amalgkit.getfastq.download_with_urllib', fake_download)
        monkeypatch.setattr(
            'amalgkit.getfastq.run_fasterq_dump_with_retry',
            lambda **_kwargs: pytest.fail('fasterq-dump must not run without an SRA file'),
        )

        result = download_sra(
            metadata=metadata,
            sra_stat=sra_stat,
            args=args,
            work_dir=str(tmp_path),
            overwrite=False,
        )
        metadata, sra_stat_out = run_fasterq_dump(
            sra_stat=sra_stat,
            args=args,
            metadata=metadata,
            start=1,
            end=2,
        )

        assert result == 'original-fastq'
        assert not (tmp_path / '{}.sra'.format(sra_id)).exists()
        assert count_fastq_records(str(tmp_path / '{}_1.fastq.gz'.format(sra_id))) == 2
        assert count_fastq_records(str(tmp_path / '{}_2.fastq.gz'.format(sra_id))) == 2
        assert metadata.df.loc[0, 'num_dumped'] == 2
        assert metadata.df.loc[0, 'num_written'] == 2
        assert sra_stat_out['layout'] == 'paired'

    def test_derives_ddbj_sra_url_when_enabled_for_drr(self, tmp_path, monkeypatch):
        sra_id = 'DRR000001'
        metadata = self._make_metadata(
            sra_id=sra_id,
            aws_link='',
            gcp_link='',
            ncbi_link='',
            experiment='DRX000001',
        )
        sra_stat = {'sra_id': sra_id}
        args = self._make_args(ddbj=True)
        args.aws = False
        args.gcp = False
        args.ncbi = False
        called_urls = []

        def fake_urlretrieve(url, path):
            called_urls.append(url)
            with open(path, 'w') as f:
                f.write('ok')
            return (path, None)

        monkeypatch.setattr(
            'amalgkit.getfastq.download_with_urllib',
            lambda source_url, output_path, timeout_seconds: fake_urlretrieve(source_url, output_path),
        )

        download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=str(tmp_path), overwrite=False)

        assert called_urls == [
            'https://ddbj.nig.ac.jp/public/ddbj_database/dra/sra/ByExp/sra/DRX/'
            'DRX000/DRX000001/DRR000001/DRR000001.sra'
        ]
        assert metadata.df.loc[0, 'DDBJ_SRA_Link'] == called_urls[0]
        assert (tmp_path / '{}.sra'.format(sra_id)).exists()

    def test_apply_first_round_results_writes_dynamic_sra_links_to_float_columns(self):
        sra_id = 'SRR000001'
        ena_url = 'https://ftp.sra.ebi.ac.uk/vol1/srr/SRR000/SRR000001/SRR000001.sra'
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': [sra_id],
            'lib_layout': ['paired'],
            'total_spots': [10],
            'total_bases': [1000],
            'spot_length': [100],
            'scientific_name': ['sp1'],
            'exclusion': ['no'],
            'ENA_SRA_Link': pandas.Series([numpy.nan], dtype='float64'),
        }))
        row_series = metadata.df.iloc[0].copy()
        row_series['ENA_SRA_Link'] = ena_url
        run_results_by_id = {
            sra_id: {
                'row': row_series,
                'flag_any_output_file_present': False,
                'flag_private_file': False,
                'getfastq_sra_dir': '/tmp/getfastq/{}'.format(sra_id),
            },
        }

        metadata, flag_private_file, flag_any_output_file_present, last_getfastq_sra_dir = (
            apply_first_round_getfastq_results(metadata, [(0, sra_id)], run_results_by_id)
        )

        assert metadata.df.loc[0, 'ENA_SRA_Link'] == ena_url
        assert metadata.df['ENA_SRA_Link'].dtype == object
        assert flag_private_file is False
        assert flag_any_output_file_present is False
        assert last_getfastq_sra_dir == '/tmp/getfastq/{}'.format(sra_id)

def test_download_with_curl_rejects_disallowed_host(tmp_path, monkeypatch):
    monkeypatch.setattr('amalgkit.getfastq.shutil.which', lambda name: '/usr/bin/curl')
    with pytest.raises(ValueError, match='not an allowed SRA/ENA/GSA/cloud download endpoint'):
        download_with_curl(
            source_url='http://169.254.169.254/latest/meta-data/',
            output_path=str(tmp_path / 'x.sra'),
            args=SimpleNamespace(sra_download_transfer_timeout_seconds=60),
            sra_source_name='NCBI',
            artifact_label='SRA file',
        )

def test_download_with_curl_rejects_redirect_to_disallowed_host(tmp_path, monkeypatch):
    monkeypatch.setattr('amalgkit.getfastq.shutil.which', lambda name: '/usr/bin/curl')
    requested_urls = []

    def fake_run(cmd, stdout=None, stderr=None):
        requested_urls.append(cmd[-1])
        out_path = cmd[cmd.index('-o') + 1]
        with open(out_path, 'wb') as fh:
            fh.write(b'data')
        return subprocess.CompletedProcess(
            cmd,
            0,
            stdout=(
                b'AMALGKIT_CURL_STATUS:302\n'
                b'AMALGKIT_CURL_REDIRECT:http://169.254.169.254/latest/meta-data/\n'
            ),
            stderr=b'',
        )

    monkeypatch.setattr('amalgkit.getfastq.subprocess.run', fake_run)
    output_path = tmp_path / 'SRR001.sra'
    downloaded = download_with_curl(
        source_url='https://ftp.sra.ebi.ac.uk/run.sra',
        output_path=str(output_path),
        args=SimpleNamespace(sra_download_transfer_timeout_seconds=60),
        sra_source_name='ENA',
        artifact_label='SRA file',
    )
    assert downloaded is False
    assert requested_urls == ['https://ftp.sra.ebi.ac.uk/run.sra']
    assert not output_path.exists()


def test_download_with_curl_validates_each_allowed_redirect_before_connecting(tmp_path, monkeypatch):
    monkeypatch.setattr('amalgkit.getfastq.shutil.which', lambda name: '/usr/bin/curl')
    requested_urls = []

    def fake_run(cmd, stdout=None, stderr=None):
        requested_urls.append(cmd[-1])
        out_path = cmd[cmd.index('-o') + 1]
        with open(out_path, 'wb') as handle:
            handle.write(b'final' if len(requested_urls) == 2 else b'redirect')
        if len(requested_urls) == 1:
            response = (
                b'AMALGKIT_CURL_STATUS:302\n'
                b'AMALGKIT_CURL_REDIRECT:https://sra-download.be-md.ncbi.nlm.nih.gov/final.sra\n'
            )
        else:
            response = b'AMALGKIT_CURL_STATUS:200\nAMALGKIT_CURL_REDIRECT:\n'
        return subprocess.CompletedProcess(cmd, 0, stdout=response, stderr=b'')

    monkeypatch.setattr('amalgkit.getfastq.subprocess.run', fake_run)
    output_path = tmp_path / 'SRR001.sra'
    assert download_with_curl(
        source_url='https://ftp.sra.ebi.ac.uk/run.sra',
        output_path=str(output_path),
        args=SimpleNamespace(sra_download_transfer_timeout_seconds=60),
        sra_source_name='ENA',
        artifact_label='SRA file',
    )
    assert requested_urls == [
        'https://ftp.sra.ebi.ac.uk/run.sra',
        'https://sra-download.be-md.ncbi.nlm.nih.gov/final.sra',
    ]
    assert output_path.read_bytes() == b'final'


def test_download_with_curl_resumes_only_a_matching_http_byte_range(tmp_path, monkeypatch):
    monkeypatch.setattr('amalgkit.getfastq.shutil.which', lambda name: '/usr/bin/curl')
    output_path = tmp_path / 'SRR001.fastq.gz'
    output_path.write_bytes(b'ab')

    def fake_run(cmd, stdout=None, stderr=None):
        assert cmd[cmd.index('--continue-at') + 1] == '-'
        header_path = cmd[cmd.index('--dump-header') + 1]
        with open(header_path, 'wb') as handle:
            handle.write(b'HTTP/1.1 206 Partial Content\r\nContent-Range: bytes 2-5/6\r\n\r\n')
        with open(cmd[cmd.index('-o') + 1], 'ab') as handle:
            handle.write(b'cdef')
        return subprocess.CompletedProcess(
            cmd,
            0,
            stdout=b'AMALGKIT_CURL_STATUS:206\nAMALGKIT_CURL_REDIRECT:\n',
            stderr=b'',
        )

    monkeypatch.setattr('amalgkit.getfastq.subprocess.run', fake_run)
    assert download_with_curl(
        source_url='https://ftp.sra.ebi.ac.uk/run.fastq.gz',
        output_path=str(output_path),
        args=SimpleNamespace(sra_download_transfer_timeout_seconds=60),
        sra_source_name='ENA',
        artifact_label='Original FASTQ file',
        resume_existing=True,
    )
    assert output_path.read_bytes() == b'abcdef'


def test_download_with_curl_restarts_when_server_ignores_range(tmp_path, monkeypatch):
    monkeypatch.setattr('amalgkit.getfastq.shutil.which', lambda name: '/usr/bin/curl')
    output_path = tmp_path / 'SRR001.fastq.gz'
    output_path.write_bytes(b'ab')
    commands = []

    def fake_run(cmd, stdout=None, stderr=None):
        commands.append(list(cmd))
        header_path = cmd[cmd.index('--dump-header') + 1]
        with open(header_path, 'wb') as handle:
            handle.write(b'HTTP/1.1 200 OK\r\n\r\n')
        if len(commands) == 1:
            return subprocess.CompletedProcess(
                cmd,
                33,
                stdout=b'AMALGKIT_CURL_STATUS:200\nAMALGKIT_CURL_REDIRECT:\n',
                stderr=b'',
            )
        with open(cmd[cmd.index('-o') + 1], 'wb') as handle:
            handle.write(b'fresh')
        return subprocess.CompletedProcess(
            cmd,
            0,
            stdout=b'AMALGKIT_CURL_STATUS:200\nAMALGKIT_CURL_REDIRECT:\n',
            stderr=b'',
        )

    monkeypatch.setattr('amalgkit.getfastq.subprocess.run', fake_run)
    assert download_with_curl(
        source_url='https://ftp.sra.ebi.ac.uk/run.fastq.gz',
        output_path=str(output_path),
        args=SimpleNamespace(sra_download_transfer_timeout_seconds=60),
        sra_source_name='ENA',
        artifact_label='Original FASTQ file',
        resume_existing=True,
    )
    assert '--continue-at' in commands[0]
    assert '--continue-at' not in commands[1]
    assert output_path.read_bytes() == b'fresh'


def test_download_with_curl_retains_partial_after_transfer_failure(tmp_path, monkeypatch):
    monkeypatch.setattr('amalgkit.getfastq.shutil.which', lambda name: '/usr/bin/curl')
    retry_delays = []
    monkeypatch.setattr('amalgkit.getfastq.time.sleep', retry_delays.append)
    output_path = tmp_path / 'SRR001.fastq.gz'
    output_path.write_bytes(b'ab')

    def fake_run(cmd, stdout=None, stderr=None):
        header_path = cmd[cmd.index('--dump-header') + 1]
        with open(header_path, 'wb') as handle:
            handle.write(b'HTTP/1.1 206 Partial Content\r\nContent-Range: bytes 2-2/6\r\n\r\n')
        with open(cmd[cmd.index('-o') + 1], 'ab') as handle:
            handle.write(b'c')
        return subprocess.CompletedProcess(
            cmd,
            28,
            stdout=b'AMALGKIT_CURL_STATUS:206\nAMALGKIT_CURL_REDIRECT:\n',
            stderr=b'',
        )

    monkeypatch.setattr('amalgkit.getfastq.subprocess.run', fake_run)
    assert not download_with_curl(
        source_url='https://ftp.sra.ebi.ac.uk/run.fastq.gz',
        output_path=str(output_path),
        args=SimpleNamespace(sra_download_transfer_timeout_seconds=60),
        sra_source_name='ENA',
        artifact_label='Original FASTQ file',
        resume_existing=True,
    )
    assert output_path.read_bytes() == b'abc'
    assert retry_delays == [1]


def test_original_fastq_resume_directory_survives_interruption(tmp_path):
    args = SimpleNamespace(sra_download_wait_timeout_seconds=5)
    with pytest.raises(RuntimeError, match='interrupt'):
        with _public_fastq_resume_directory(str(tmp_path), args) as resume_dir:
            payload = os.path.join(resume_dir, 'SRR001_1.fastq.gz')
            with open(payload, 'wb') as handle:
                handle.write(b'partial')
            raise RuntimeError('interrupt')
    with _public_fastq_resume_directory(str(tmp_path), args) as resume_dir:
        with open(os.path.join(resume_dir, 'SRR001_1.fastq.gz'), 'rb') as handle:
            assert handle.read() == b'partial'


def test_external_fastq_resume_isolated_by_output_with_real_locks(tmp_path, monkeypatch):
    output_a = tmp_path / 'output_a' / 'getfastq' / 'SRR001'
    output_b = tmp_path / 'output_b' / 'getfastq' / 'SRR001'
    alias = tmp_path / 'alias'
    for directory in (output_a, output_b):
        directory.mkdir(parents=True)
    alias.symlink_to(output_a, target_is_directory=True)
    scratch = tmp_path / 'scratch'
    args = SimpleNamespace(public_fastq_resume_dir=str(scratch), sra_download_wait_timeout_seconds=1)
    real_lock = getfastq.acquire_exclusive_lock
    monkeypatch.setattr(getfastq, 'acquire_exclusive_lock', lambda *a, **kw: real_lock(*a, **kw, poll_seconds=1))

    def check_other_output():
        with _public_fastq_resume_directory(str(output_b), args) as resume:
            assert not (Path(resume) / 'SRR001.fastq.gz').exists()
            assert Path(resume + '.lock').is_file()
            return resume

    def compete_for_same_output():
        with _public_fastq_resume_directory(str(alias), args):
            pytest.fail('two callers acquired the same lock')

    with ThreadPoolExecutor(max_workers=2) as pool, _public_fastq_resume_directory(str(output_a), args) as first:
        payload = Path(first) / 'SRR001.fastq.gz'
        payload.write_bytes(b'partial A')
        assert Path(first).is_relative_to(scratch)
        assert Path(first + '.lock').is_file()
        assert stat.S_IMODE(scratch.stat().st_mode) == 0o700
        assert stat.S_IMODE(Path(first).stat().st_mode) == 0o700
        different_output = pool.submit(check_other_output)
        same_output = pool.submit(compete_for_same_output)
        assert different_output.result(timeout=3) != first
        with pytest.raises(TimeoutError, match='original FASTQ resume lock'):
            same_output.result(timeout=3)
    with _public_fastq_resume_directory(str(alias), args) as reopened:
        assert Path(reopened, payload.name).read_bytes() == b'partial A'


@pytest.mark.parametrize('unsafe', ['wide_mode', 'symlink', 'wrong_owner', 'namespace_symlink', 'payload_symlink', 'lock_symlink'])
def test_external_fastq_resume_rejects_unsafe_paths(tmp_path, monkeypatch, unsafe):
    output = tmp_path / 'getfastq' / 'SRR001'
    output.mkdir(parents=True)
    scratch = tmp_path / 'scratch'
    args = SimpleNamespace(public_fastq_resume_dir=str(scratch))
    real = tmp_path / 'other'
    real.mkdir(mode=0o700)
    if unsafe in {'namespace_symlink', 'payload_symlink', 'lock_symlink'}:
        with _public_fastq_resume_directory(str(output), args) as resume:
            path = Path(resume)
        if unsafe == 'namespace_symlink':
            path.rmdir()
            path = path.parent
            path.rmdir()
        elif unsafe == 'payload_symlink':
            path.rmdir()
        else:
            path = Path(resume + '.lock')
        path.symlink_to(real, target_is_directory=True)
    elif unsafe == 'symlink':
        scratch.symlink_to(real, target_is_directory=True)
    else:
        scratch.mkdir(mode=0o700)
        if unsafe == 'wide_mode':
            scratch.chmod(0o777)
        else:
            monkeypatch.setattr(os, 'geteuid', lambda: scratch.stat().st_uid + 1)

    with pytest.raises(OSError, match='resume'):
        with _public_fastq_resume_directory(str(output), args):
            pytest.fail('accepted unsafe scratch storage')
    assert not list(real.iterdir())


@pytest.mark.parametrize('external', [False, True], ids=['default', 'external-cross-device'])
def test_paired_original_fastq_retry_reuses_the_verified_first_mate(tmp_path, monkeypatch, external):
    sra_id = 'SRR001'
    download_calls = []
    mate2_attempts = {'count': 0}

    def fake_download(**kwargs):
        output_path = kwargs['output_path']
        name = os.path.basename(output_path).split('.source-')[0].split('.expected-')[0]
        download_calls.append(name)
        if name.endswith('_2.fastq.gz'):
            mate2_attempts['count'] += 1
            if mate2_attempts['count'] == 1:
                return False
            payload = b'pair'
        else:
            payload = b'mate'
        with open(output_path, 'wb') as handle:
            handle.write(payload)
        return True

    monkeypatch.setattr('amalgkit.getfastq.download_file_from_candidate_sources', fake_download)
    monkeypatch.setattr('amalgkit.getfastq.validate_original_fastq_download', lambda path, entry: None)
    entries = [
        {
            'filename': '{}_1.fastq.gz'.format(sra_id),
            'expected_bytes': 4,
            'expected_md5': None,
            'sources': [{'source_name': 'ENA', 'url': 'https://ftp.sra.ebi.ac.uk/read1'}],
        },
        {
            'filename': '{}_2.fastq.gz'.format(sra_id),
            'expected_bytes': 4,
            'expected_md5': None,
            'sources': [{'source_name': 'ENA', 'url': 'https://ftp.sra.ebi.ac.uk/read2'}],
        },
    ]
    sra_stat = {
        'sra_id': sra_id,
        'getfastq_sra_dir': str(tmp_path),
        'total_spot': 1,
    }
    args = SimpleNamespace(sra_download_wait_timeout_seconds=5)
    resume_directory = tmp_path / '.amalgkit-original-fastq-resume'
    if external:
        scratch = tmp_path / 'local' / 'scratch'
        args.public_fastq_resume_dir = str(scratch)
        tmp_path.chmod(0o777)
        with _public_fastq_resume_directory(str(tmp_path), args) as resume:
            resume_directory = Path(resume)
        real_replace = os.replace
        real_copyfile = getfastq.shutil.copyfile
        failed_copy = False

        def cross_device_replace(src, dst):
            if Path(src).is_relative_to(scratch) and not Path(dst).is_relative_to(scratch):
                raise OSError(errno.EXDEV, 'different filesystem')
            return real_replace(src, dst)

        def interrupt_mate_copy(src, dst):
            nonlocal failed_copy
            if str(src).endswith('_2.fastq.gz') and not failed_copy:
                failed_copy = True
                Path(dst).write_bytes(b'partial copy')
                raise OSError(errno.ENOSPC, 'destination is full')
            return real_copyfile(src, dst)

        monkeypatch.setattr(os, 'replace', cross_device_replace)
        monkeypatch.setattr(getfastq.shutil, 'copyfile', interrupt_mate_copy)

    assert download_public_original_fastq_files(
        sra_stat=sra_stat,
        args=args,
        start=1,
        end=1,
        public_original_fastqs=entries,
        source_description='test',
    ) is None
    assert (resume_directory / '{}_1.fastq.gz'.format(sra_id)).read_bytes() == b'mate'

    if external:
        assert download_public_original_fastq_files(
            sra_stat=sra_stat, args=args, start=1, end=1, public_original_fastqs=entries,
        ) is None
        assert (resume_directory / f'{sra_id}_1.fastq.gz').read_bytes() == b'mate'
        assert (resume_directory / f'{sra_id}_2.fastq.gz').read_bytes() == b'pair'
        assert not list(tmp_path.glob('*.fastq.gz'))

    assert download_public_original_fastq_files(
        sra_stat=sra_stat,
        args=args,
        start=1,
        end=1,
        public_original_fastqs=entries,
        source_description='test',
    ) is not None
    assert download_calls.count('{}_1.fastq.gz'.format(sra_id)) == 1
    assert download_calls.count('{}_2.fastq.gz'.format(sra_id)) == 2
    assert (tmp_path / '{}_1.fastq.gz'.format(sra_id)).read_bytes() == b'mate'
    assert (tmp_path / '{}_2.fastq.gz'.format(sra_id)).read_bytes() == b'pair'
    assert not resume_directory.exists()
    assert not (tmp_path / '.amalgkit-original-fastq-resume').exists()


def test_verified_original_fastq_continues_short_partial(tmp_path, monkeypatch):
    output_path = tmp_path / 'SRR001_1.fastq.gz'
    url = 'https://ftp.sra.ebi.ac.uk/run.fastq.gz'
    key = hashlib.sha256(url.encode()).hexdigest()[:24]
    output_path.with_name(f'{output_path.name}.source-{key}').write_bytes(b'ab')
    observed = {}

    def fake_download(**kwargs):
        observed.update(kwargs)
        with open(kwargs['output_path'], 'ab') as handle:
            handle.write(b'cdef')
        return True

    monkeypatch.setattr('amalgkit.getfastq.download_file_from_candidate_sources', fake_download)
    monkeypatch.setattr('amalgkit.getfastq.validate_original_fastq_download', lambda path, entry: None)
    download_verified_original_fastq(
        'SRR001',
        {
            'expected_bytes': 6,
            'expected_md5': None,
            'sources': [{'source_name': 'ENA', 'url': url}],
        },
        str(output_path),
        SimpleNamespace(),
    )
    assert observed['resume_existing'] is True
    assert output_path.read_bytes() == b'abcdef'


def test_download_with_urllib_refuses_preexisting_symlink(tmp_path):
    from io import BytesIO

    from amalgkit.getfastq import download_with_urllib

    victim_path = tmp_path / 'victim'
    victim_path.write_bytes(b'original')
    output_path = tmp_path / 'output'
    output_path.symlink_to(victim_path)

    class _Response(BytesIO):
        def __enter__(self):
            return self

        def __exit__(self, *_args):
            self.close()

    with pytest.raises(FileExistsError):
        download_with_urllib(
            source_url='https://ftp.sra.ebi.ac.uk/run.sra',
            output_path=str(output_path),
            timeout_seconds=30,
            urlopen_fn=lambda _url, timeout: _Response(b'attacker-controlled'),
        )

    assert victim_path.read_bytes() == b'original'


def test_download_temp_path_is_inside_private_unpredictable_directory(tmp_path):
    from amalgkit.getfastq import _secure_download_temp_path

    output = str(tmp_path / 'SRR001.sra')
    with _secure_download_temp_path(output, '.urllibtmp') as first_path:
        first_parent = os.path.dirname(first_path)
        assert os.path.basename(first_path) == 'payload'
        assert not os.path.exists(first_path)
        assert stat.S_IMODE(os.stat(first_parent).st_mode) == 0o700
    assert not os.path.exists(first_parent)

    with _secure_download_temp_path(output, '.urllibtmp') as second_path:
        assert os.path.dirname(second_path) != first_parent


@pytest.mark.parametrize('bad_range', [False, True])
def test_ena_retries_bounded_ranges_after_open_ended_resume_fails(tmp_path, monkeypatch, bad_range):
    payload = b'abcdefgh'
    output = tmp_path / 'reads.fastq.gz'
    output.write_bytes(payload[:2])
    requested = []

    def fake_run(cmd, **kwargs):
        destination = Path(cmd[cmd.index('-o') + 1])
        headers = Path(cmd[cmd.index('--dump-header') + 1])
        if '--range' in cmd:
            requested.append(cmd[cmd.index('--range') + 1])
            headers.write_bytes(b'HTTP/1.1 206 Partial Content\r\nContent-Range: bytes 2-7/8\r\n\r\n')
            destination.write_bytes(payload[2:])
            if bad_range or len(requested) == 1:
                headers.write_bytes(b'HTTP/1.1 206 Partial Content\r\nContent-Range: bytes 1-7/8\r\n\r\n')
        else:
            headers.write_bytes(b'HTTP/1.1 206 Partial Content\r\nContent-Range: bytes 2-7/8\r\n\r\n')
        return subprocess.CompletedProcess(cmd, 0 if '--range' in cmd else 18,
                                           stdout=b'AMALGKIT_CURL_STATUS:206\n', stderr=b'')

    monkeypatch.setattr('amalgkit.getfastq.subprocess.run', fake_run)
    monkeypatch.setattr('amalgkit.getfastq.time.sleep', lambda _: None)
    result = download_with_curl(
        source_url='https://ftp.sra.ebi.ac.uk/run.fastq.gz',
        output_path=str(output),
        args=SimpleNamespace(sra_download_transfer_timeout_seconds=60),
        sra_source_name='ENA', artifact_label='Original FASTQ file', resume_existing=True,
    )
    assert result is (not bad_range)
    assert requested == ['2-7'] * (4 if bad_range else 2)
    assert output.read_bytes() == (payload[:2] if bad_range else payload)


@pytest.mark.parametrize('fault', [None, 'offset', 'total', 'etag', 'local_error', 'short_success'])
def test_bounded_transfer_resumes_only_verified_response_prefixes(tmp_path, monkeypatch, fault):
    payload = b'aa' + bytes(range(256)) * 4096
    output = tmp_path / 'reads.fastq.gz'
    output.write_bytes(payload[:2])
    starts = []

    def fake_run(cmd, **kwargs):
        start, end = map(int, cmd[cmd.index('--range') + 1].split('-'))
        starts.append(start)
        assert cmd[cmd.index('--header') + 1] == 'If-Range: "v1"'
        stop = min(start + 512 * 1024, end + 1)
        Path(cmd[cmd.index('-o') + 1]).write_bytes(payload[start:stop])
        tag = '"v2"' if fault == 'etag' else '"v1"'
        offset = start + int(fault == 'offset')
        total = len(payload) + int(fault == 'total')
        Path(cmd[cmd.index('--dump-header') + 1]).write_bytes((
            f'HTTP/1.1 206 Partial Content\r\nContent-Range: bytes {offset}-{end}/{total}\r\n'
            f'ETag: {tag}\r\n\r\n'
        ).encode())
        code = 0 if stop == end + 1 or fault == 'short_success' else (23 if fault == 'local_error' else 56)
        return subprocess.CompletedProcess(cmd, code, stdout=b'AMALGKIT_CURL_STATUS:206\n', stderr=b'')

    monkeypatch.setattr(getfastq.subprocess, 'run', fake_run)
    monkeypatch.setattr(getfastq.time, 'sleep', lambda _: None)
    result = getfastq._download_curl_ranges(
        'curl', 'https://ftp.sra.ebi.ac.uk/run.fastq.gz', str(output), str(tmp_path / 'headers'),
        len(payload), SimpleNamespace(), getfastq.time.monotonic() + 30, '"v1"',
    )
    if fault is None:
        assert result and starts == [2, 2 + 512 * 1024]
        assert output.read_bytes() == payload
    else:
        assert not result and set(starts) == {2}
        assert output.read_bytes() == payload[:2]


@pytest.mark.parametrize('changed_etag', [False, True])
def test_gsa_retries_shorter_ranges_and_binds_etag(tmp_path, monkeypatch, changed_etag):
    payload = b'ab' + bytes(range(256)) * (3 * 4096)
    output = tmp_path / 'reads.fastq.gz'
    output.write_bytes(payload[:2])
    ranges = []
    open_requests = 0
    etag = '"original"'

    def fake_run(cmd, **kwargs):
        nonlocal open_requests
        destination = Path(cmd[cmd.index('-o') + 1])
        headers = Path(cmd[cmd.index('--dump-header') + 1])
        if '--range' not in cmd:
            open_requests += 1
            if open_requests == 4:
                return subprocess.CompletedProcess(cmd, 56, stdout=b'AMALGKIT_CURL_STATUS:000\n', stderr=b'')
            start, end = 2, len(payload) - 1
            successful = False
        else:
            start, end = map(int, cmd[cmd.index('--range') + 1].split('-'))
            ranges.append((start, end))
            assert cmd[cmd.index('--header') + 1] == f'If-Range: {etag}'
            successful = end - start + 1 <= 2 * 1024**2
            if successful:
                destination.write_bytes(payload[start:end + 1])
        response_tag = '"changed"' if changed_etag and successful else etag
        headers.write_bytes((
            f'HTTP/1.1 206 Partial Content\r\nContent-Range: bytes {start}-{end}/{len(payload)}\r\n'
            f'ETag: {response_tag}\r\n\r\n'
        ).encode())
        return subprocess.CompletedProcess(cmd, 0 if successful else 56,
                                           stdout=b'AMALGKIT_CURL_STATUS:206\n', stderr=b'')

    monkeypatch.setattr('amalgkit.getfastq.subprocess.run', fake_run)
    monkeypatch.setattr('amalgkit.getfastq.time.sleep', lambda _: None)
    result = download_with_curl(
        source_url='https://download.cncb.ac.cn/gsa/CRA005425/CRR342283/CRR342283_f1.fastq.gz',
        output_path=str(output), args=SimpleNamespace(sra_download_transfer_timeout_seconds=60),
        sra_source_name='GSA', artifact_label='GSA original FASTQ', resume_existing=True,
    )
    assert result is (not changed_etag)
    assert ranges[:4] == [(2, len(payload) - 1)] * 4
    assert ranges[4][0] == 2 and ranges[4][1] < ranges[0][1]
    assert output.read_bytes() == (payload[:2] if changed_etag else payload)


@pytest.mark.parametrize('original', [False, True])
def test_staged_reads_survive_a_different_processing_workspace(tmp_path, monkeypatch, original):
    run = 'SRR001'
    raw = tmp_path / 'raw'
    raw.mkdir(mode=0o700)
    work = tmp_path / 'process'
    work.mkdir()
    args = TestRunFasterqDumpOutputValidation._args_for_fasterq_dump()
    args.prefetch_dir = str(raw)
    args.read_stage = 'prefetch'
    args.redo = False
    metadata = TestRunFasterqDumpOutputValidation._metadata_for_extraction(run)
    metadata.df['lib_layout'] = 'single'
    metadata.df['total_spots'] = 1
    metadata.df['spot_length'] = 30
    metadata.df['total_bases'] = 30
    fastq = b'@read\\n' + b'A' * 30 + b'\\n+\\n' + b'I' * 30 + b'\\n'
    payload = gzip.compress(fastq)
    calls = []

    def fetch_archive(_metadata, stats, _args, work_dir):
        calls.append(run)
        if original:
            stats['ena_public_original_fastqs'] = [{
                'filename': run + '.fastq.gz',
                'expected_bytes': len(payload),
                'expected_md5': hashlib.md5(payload).hexdigest(),
                'sources': [{'source_name': 'ENA', 'url': 'https://ftp.sra.ebi.ac.uk/reads'}],
            }]
            return 'original-fastq'
        (Path(work_dir) / (run + '.sra')).write_bytes(b'fixture SRA archive')

    def fetch_fastq(**kwargs):
        Path(kwargs['output_path']).write_bytes(payload)
        return True

    monkeypatch.setattr(getfastq, 'download_sra', fetch_archive)
    monkeypatch.setattr(getfastq, 'download_file_from_candidate_sources', fetch_fastq)
    getfastq.prefetch_public_run(args, metadata, run)
    getfastq.prefetch_public_run(args, metadata, run)
    assert calls == [run]

    def reject_network(*args, **kwargs):
        pytest.fail('Process mode attempted a raw read download')

    def extract(command, *_args, **_kwargs):
        assert not original
        assert Path(command[-1]) == raw / run / (run + '.sra')
        (work / (run + '.fastq')).write_bytes(fastq)
        result = subprocess.CompletedProcess(command, 0, b'', b'')
        return result, '', ''

    monkeypatch.setattr(getfastq, 'download_sra', reject_network)
    monkeypatch.setattr(getfastq, 'download_public_original_fastq_files', reject_network)
    monkeypatch.setattr(getfastq, 'execute_fasterq_dump_command', extract)
    monkeypatch.setattr(getfastq, 'should_compress_fasterq_output_before_filters', lambda _: False)
    args.read_stage = 'process'
    status = getfastq.get_sra_stat(run, metadata)
    status['getfastq_sra_dir'] = str(work)
    _, _, state = getfastq.run_fasterq_dump(status, args, metadata, 1, 1, return_file_state=True)
    fastq_name = run + ('.fastq.gz' if original else '.fastq')
    assert fastq_name in state.files
    assert (gzip.decompress((work / fastq_name).read_bytes()) if original
            else (work / fastq_name).read_bytes()) == fastq

    paths, identities = getfastq.read_prefetched_run(args, run)
    cache_path = Path(paths[0])
    args._prefetched_inputs = {run: identities}
    before = getfastq.build_getfastq_run_fingerprint(args, status, {'num_bp_per_sra': 30}, metadata)
    del args._prefetched_inputs[run]
    assert getfastq.build_getfastq_run_fingerprint(args, status, {'num_bp_per_sra': 30}, metadata) != before
    cache_path.write_bytes(b'amended')
    with pytest.raises(ValueError, match='Prefetched reads missing or invalid'):
        getfastq.run_fasterq_dump(status, args, metadata, 1, 1)


@pytest.mark.parametrize('first_result', ['interrupted', 'bad checksum', 'unverified'])
def test_mirror_resume_preserves_only_a_proven_shared_prefix(tmp_path, monkeypatch, first_result):
    payload = gzip.compress(b'@read\nACGT\n+\nIIII\n')
    first_url = 'https://ftp.sra.ebi.ac.uk/first/SRR001.fastq.gz'
    second_url = 'https://ftp.sra.ebi.ac.uk/second/SRR001.fastq.gz'
    identity = {'expected_bytes': len(payload), 'expected_md5': hashlib.md5(payload).hexdigest()}
    entries = getfastq._build_ena_original_fastq_entries(
        [first_url, second_url], {first_url: identity, second_url: identity},
    )
    assert len(entries) == 1
    entry = entries[0]
    if first_result == 'unverified':
        entry.pop('expected_md5')
    offsets = []

    def transfer(**kwargs):
        path = Path(kwargs['output_path'])
        offset = path.stat().st_size if path.exists() else 0
        url = kwargs['source_url_original']
        offsets.append((url, offset))
        if url == first_url:
            if first_result == 'bad checksum':
                path.write_bytes(b'x' * len(payload))
                return True
            path.write_bytes(payload[:10])
            return False
        with path.open('ab') as handle:
            handle.write(payload[offset:])
        return True

    monkeypatch.setattr(getfastq, '_download_file_from_source_without_semaphore', transfer)
    dest = tmp_path / 'SRR001.fastq.gz'
    download_verified_original_fastq('SRR001', entry, str(dest), SimpleNamespace())
    assert dest.read_bytes() == payload
    assert offsets == [(first_url, 0), (second_url, 10 if first_result == 'interrupted' else 0)]
    assert list(tmp_path.iterdir()) == [dest]


@pytest.mark.parametrize('corrupt', [False, True])
def test_complete_original_fastq_transfer_is_validated_before_provider_access(tmp_path, monkeypatch, corrupt):
    payload = gzip.compress(b'@read\nACGT\n+\nIIII\n')
    md5 = hashlib.md5(payload).hexdigest()
    out = tmp_path / 'SRR001.fastq.gz'
    staged = Path(f'{out}.expected-{md5}-{len(payload)}')
    staged.write_bytes(b'x' * len(payload) if corrupt else payload)
    sources = [{'source_name': 'ENA', 'url': 'https://ftp.sra.ebi.ac.uk/test/SRR001.fastq.gz'}]
    transfers = []

    def transfer(**kwargs):
        p = Path(kwargs['output_path'])
        assert not p.exists()
        p.write_bytes(payload)
        transfers.append(p)
        return True

    monkeypatch.setattr(getfastq, 'download_file_from_candidate_sources', transfer)
    download_verified_original_fastq(
        'SRR001', {'sources': sources, 'expected_bytes': len(payload), 'expected_md5': md5}, str(out), SimpleNamespace()
    )
    assert len(transfers) == int(corrupt)
    assert out.read_bytes() == payload
    assert not staged.exists()


@pytest.mark.parametrize('same_checksum', [False, True])
def test_retry_on_another_host_retains_partial_only_for_the_same_object(tmp_path, monkeypatch, same_checksum):
    first_url = 'https://ftp.sra.ebi.ac.uk/first/SRR001.fastq.gz'
    second_url = 'https://ftp.sra.ebi.ac.uk/second/SRR001.fastq.gz'
    payload = gzip.compress(b'@read\nACGT\n+\nIIII\n')
    offsets = []
    entry = {
        'expected_bytes': len(payload),
        'expected_md5': hashlib.md5(payload).hexdigest(),
        'sources': [{'source_name': 'ENA', 'url': first_url}],
    }

    def transfer(**kwargs):
        path = Path(kwargs['output_path'])
        offset = path.stat().st_size if path.exists() else 0
        offsets.append(offset)
        if kwargs['source_url_original'] == first_url:
            path.write_bytes(payload[:10])
            return False
        with path.open('ab') as handle:
            handle.write(payload[offset:])
        return True

    monkeypatch.setattr(getfastq, '_download_file_from_source_without_semaphore', transfer)
    dest = tmp_path / 'SRR001.fastq.gz'
    with pytest.raises(FileNotFoundError, match='Original FASTQ download failed'):
        download_verified_original_fastq('SRR001', entry, str(dest), SimpleNamespace())
    entry['sources'][0]['url'] = second_url
    if not same_checksum:
        payload = gzip.compress(b'@read\nTGCA\n+\nIIII\n')
        entry.update(expected_bytes=len(payload), expected_md5=hashlib.md5(payload).hexdigest())
    download_verified_original_fastq('SRR001', entry, str(dest), SimpleNamespace())
    assert dest.read_bytes() == payload
    assert offsets == [0, 10 if same_checksum else 0]


@pytest.mark.parametrize('allowed', [False, True])
@pytest.mark.parametrize('first_format', ['fastq', 'sra'])
def test_prefetch_switches_format_only_with_permission(tmp_path, monkeypatch, allowed, first_format):
    run = 'SRR001'
    raw = tmp_path / 'raw'
    raw.mkdir(mode=0o700)
    args = SimpleNamespace(
        prefetch_dir=str(raw), read_stage='prefetch', read_source_format=first_format,
        allow_read_format_fallback=allowed, redo=False, ncbi=True,
    )
    metadata = Metadata.from_DataFrame(pandas.DataFrame([{
        'run': run, 'lib_layout': 'single', 'total_spots': 1, 'spot_length': 4,
        'total_bases': 4,
    }]))
    calls = []

    def fastq(stats, _args, _start, _end):
        calls.append('fastq')
        if first_format == 'fastq':
            return None
        path = Path(stats['getfastq_sra_dir']) / f'{run}.fastq.gz'
        path.write_bytes(gzip.compress(b'@r\nACGT\n+\nIIII\n'))
        return getfastq.RunFileState(work_dir=str(path.parent))

    def archive(**kwargs):
        calls.append('sra')
        if first_format == 'sra':
            return False
        Path(kwargs['output_path']).write_bytes(b'SRA archive')
        return True

    monkeypatch.setattr(getfastq, 'resolve_sra_download_sources', lambda **_: {'NCBI': 'https://ncbi.nlm.nih.gov/SRR001.sra'})
    monkeypatch.setattr(getfastq, 'download_selected_original_fastqs', fastq)
    monkeypatch.setattr(getfastq, 'download_file_from_candidate_sources', archive)
    other = 'sra' if first_format == 'fastq' else 'fastq'
    if allowed:
        getfastq.prefetch_public_run(args, metadata, run)
        paths, _ = getfastq.read_prefetched_run(args, run)
        assert Path(paths[0]).name == f'{run}.' + ('sra' if other == 'sra' else 'fastq.gz')
        assert calls == [first_format, other]
        args.allow_read_format_fallback = False
        with pytest.raises(ValueError, match='Prefetched reads.*was requested'):
            getfastq.prefetch_public_run(args, metadata, run)
    else:
        with pytest.raises(FileNotFoundError, match='download failed'):
            getfastq.prefetch_public_run(args, metadata, run)
        assert calls == [first_format]
        assert not (raw / run / 'prefetched.json').exists()


def test_sra_candidate_selection_excludes_reduced_quality_archives():
    candidates = {
        'NCBI': 'https://sra-download.ncbi.nlm.nih.gov/SRR001/SRR001.sralite',
        'DDBJ': 'https://ddbj.nig.ac.jp/public/ddbj_database/dra/sralite/ByExp/litesra/SRR001.sra',
        'GCP': 'gs://sra-pub-run-1/SRR001/SRR001.noqual.1',
        'AWS': 'https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR001/SRR001',
    }
    assert getfastq.full_quality_sra_candidates(candidates) == [
        {'source_name': 'AWS', 'url': candidates['AWS']},
    ]


def test_permission_to_try_another_format_does_not_invalidate_processed_reads():
    run = 'SRR001'
    metadata = Metadata.from_DataFrame(pandas.DataFrame([{'run': run, 'total_bases': 4}]))
    stat = {'sra_id': run, 'layout': 'single', 'metadata_idx': 0}
    args = SimpleNamespace(read_source_format='fastq', allow_read_format_fallback=False)
    original = getfastq.build_getfastq_run_fingerprint(args, stat, {'num_bp_per_sra': 4}, metadata)
    args.allow_read_format_fallback = True
    assert getfastq.build_getfastq_run_fingerprint(args, stat, {'num_bp_per_sra': 4}, metadata) == original
    args.allow_read_format_fallback = 'auto'
    assert getfastq.build_getfastq_run_fingerprint(args, stat, {'num_bp_per_sra': 4}, metadata) == original


@pytest.mark.parametrize(('mode', 'status', 'layout', 'file_layout', 'preferred', 'locked', 'switch'), [
    ('auto', 404, 'single', 'single', 'auto', False, True),
    ('auto', 410, 'paired', 'paired', 'auto', False, True),
    ('auto', 503, 'single', 'single', 'auto', False, False),
    ('auto', 429, 'single', 'single', 'auto', False, False),
    ('auto', 404, 'paired', 'single', 'auto', False, False),
    ('auto', 404, 'paired', 'paired', 'auto', True, False),
    ('auto', 404, 'single', 'single', 'sra', False, False),
    (False, 404, 'single', 'single', 'auto', False, False),
    (True, 404, 'single', 'single', 'auto', False, True),
])
def test_verified_ena_switch_after_archive_exhaustion(
    tmp_path, monkeypatch, mode, status, layout, file_layout, preferred, locked, switch,
):
    run = 'SRR2976088'
    aws = f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}'
    ncbi = f'https://sra-download.ncbi.nlm.nih.gov/traces/sra43/{run}.sralite.1'
    gcp = f'gs://sra-pub-run-1/{run}/{run}.1'
    metadata = Metadata.from_DataFrame(pandas.DataFrame([
        {'run': run, 'AWS_Link': aws, 'GCP_Link': gcp, 'NCBI_Link': ncbi},
    ]))
    data = {
        f'https://ftp.sra.ebi.ac.uk/vol1/fastq/{run}/{run}{suffix}.fastq.gz':
            gzip.compress(b'@r\nACGT\n+\nIIII\n', mtime=0)
        for suffix in (('_1', '_2') if file_layout == 'paired' else ('',))
    }
    report = {
        'layout': file_layout,
        'sra_urls': [],
        'fastq_urls': list(data),
        'fastq_integrity': {
            url: {'expected_bytes': len(payload), 'expected_md5': hashlib.md5(payload).hexdigest()}
            for url, payload in data.items()
        },
    }
    monkeypatch.setattr(getfastq, 'fetch_ena_run_file_report', lambda **_: report)
    monkeypatch.setattr(getfastq.shutil, 'which', lambda _: '/bin/curl')
    monkeypatch.setattr(getfastq, '_download_with_curl_resumable', lambda **_: False)

    def curl(command, **_):
        code = status if command[-1] == aws else 400
        return SimpleNamespace(returncode=22), f'AMALGKIT_CURL_STATUS:{code}\nAMALGKIT_CURL_REDIRECT:\n', ''

    urllib_requests = []

    def urllib_download(source_url, output_path, timeout_seconds):
        urllib_requests.append(source_url)
        if source_url in data:
            Path(output_path).write_bytes(data[source_url])
        elif source_url == aws:
            raise urllib.error.HTTPError(source_url, status, 'archive unavailable', {}, io.BytesIO())
        elif source_url.startswith('https://storage.googleapis.com/'):
            raise urllib.error.HTTPError(source_url, 400, 'bad request', {}, io.BytesIO(b'UserProjectMissing'))
        else:
            pytest.fail(f'Unexpected download {source_url}')

    monkeypatch.setattr(getfastq, 'run_logged_command', curl)
    monkeypatch.setattr(getfastq, 'download_with_urllib', urllib_download)
    args = SimpleNamespace(
        aws=True, gcp=True, ncbi=True, ena=True, ddbj=False,
        allow_read_format_fallback=mode, read_source_format=preferred,
    )
    stat = {
        'sra_id': run, 'layout': layout, 'total_spot': 1, 'getfastq_sra_dir': str(tmp_path),
        'read_format_locked': locked,
    }
    if not switch:
        with pytest.raises(FileNotFoundError, match='Configured download sources were exhausted'):
            getfastq.download_sra(metadata, stat, args, str(tmp_path))
        assert not set(data) & set(urllib_requests)
        return

    assert getfastq.download_sra(metadata, stat, args, str(tmp_path)) == 'original-fastq'
    if mode == 'auto':
        assert aws not in urllib_requests
        assert stat['public_read_fallback'] == {
            'source': 'ENA', 'reason': f'AWS: HTTP {status}; GCP: GCP requester-pays requires --gcp_project',
        }
    assert getfastq.download_selected_original_fastqs(stat, args, 1, 1) is not None
    assert stat['original_fastq_identity']
    assert all((tmp_path / url.rsplit('/', 1)[1]).read_bytes() == payload for url, payload in data.items())


@pytest.mark.parametrize('probe', ['present', 'empty', 'timeout', 'forbidden'])
@pytest.mark.parametrize('run', ['SRR6668234', 'ERR16782153', 'DRR123456'])
def test_missing_link_discovers_confirmed_aws_before_verified_ena(tmp_path, monkeypatch, probe, run):
    url = f'https://sra-pub-run-odp.s3.amazonaws.com/sra/{run}/{run}'
    metadata = Metadata.from_DataFrame(pandas.DataFrame([{'run': run, 'AWS_Link': ''}]))
    args = SimpleNamespace(aws=True, ena=True, allow_read_format_fallback='auto')
    stat = {'sra_id': run, 'layout': 'single'}
    fastq = f'https://ftp.sra.ebi.ac.uk/vol1/fastq/{run}/{run}.fastq.gz'
    report = {
        'layout': 'single', 'sra_urls': [], 'fastq_urls': [fastq],
        'fastq_integrity': {fastq: {'expected_bytes': 42, 'expected_md5': 'a' * 32}},
    }
    monkeypatch.setattr(getfastq, 'fetch_ena_run_file_report', lambda **_: report)
    requests = []

    def lookup(request, timeout):
        requests.append((request.get_method(), request.full_url))
        if probe == 'timeout':
            raise TimeoutError
        if probe == 'forbidden':
            raise urllib.error.HTTPError(url, 403, 'Forbidden', {}, io.BytesIO())
        response = io.BytesIO()
        response.status = 200
        response.headers = {'Content-Length': '42' if probe == 'present' else '0'}
        return response

    def download(source_candidates, output_path, **_):
        if not source_candidates:
            return False
        assert source_candidates == [{'source_name': 'AWS', 'url': url}]
        Path(output_path).write_bytes(b'NCBI.sra')
        return True

    monkeypatch.setattr(getfastq, 'build_allowed_host_opener', lambda: SimpleNamespace(open=lookup))
    monkeypatch.setattr(getfastq, 'download_file_from_candidate_sources', download)
    result = download_sra(metadata, stat, args, str(tmp_path))
    assert requests == [('HEAD', url)]
    assert stat['public_read_format'] == ('sra' if probe == 'present' else 'fastq')
    assert result == (None if probe == 'present' else 'original-fastq')


@pytest.mark.parametrize('run, aws, fallback, locked', [
    ('SRR6668234', False, 'auto', False), ('SRR6668234', True, False, False),
    ('SRR6668234', True, 'auto', True), ('ERR123456', False, 'auto', False),
    ('ERR123456', True, 'auto', True), ('DRR123456', True, False, False),
    ('ERX123456', True, 'auto', False), ('DRR123/1', True, 'auto', False),
    ('ſRR123', True, 'auto', False), ('SRR123?x', True, 'auto', False), ('SRR１２３', True, 'auto', False),
])
def test_aws_discovery_respects_run_and_policy(tmp_path, monkeypatch, run, aws, fallback, locked):
    metadata = Metadata.from_DataFrame(pandas.DataFrame([{'run': run}]))
    args = SimpleNamespace(aws=aws, ncbi=True, allow_read_format_fallback=fallback)
    stat = {'sra_id': run, 'read_format_locked': locked}
    monkeypatch.setattr(getfastq, 'build_allowed_host_opener', lambda: pytest.fail('unexpected lookup'))
    with pytest.raises(FileNotFoundError):
        download_sra(metadata, stat, args, str(tmp_path))
