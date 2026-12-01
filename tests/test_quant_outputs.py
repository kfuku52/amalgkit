import os
import json
import pathlib
import builtins
from contextlib import contextmanager

import pytest
import numpy
import pandas

from amalgkit.output_utils import atomic_output_path
from amalgkit.quant import (
    _commit_index_with_ready_marker,
    _is_ready_index_file,
    _safely_remove_quant_fastq_files,
    _write_index_ready_marker,
    quant_output_exists,
    purge_existing_quant_outputs,
    parse_quant_option_args,
    adapt_oarfish_outputs,
)
from amalgkit.util import Metadata


@pytest.mark.parametrize('rollback_failure', [False, True])
def test_interrupted_index_publication_preserves_prior_index(tmp_path, monkeypatch, rollback_failure):
    index = tmp_path / 'ref.idx'
    marker = tmp_path / 'ref.idx.amalgkit.ready.json'
    index.write_bytes(b'old index')
    marker.write_bytes(b'old marker')
    replace = os.replace
    from tempfile import TemporaryDirectory
    with TemporaryDirectory(dir=tmp_path) as build:
        staged = pathlib.Path(build) / index.name
        staged_marker = pathlib.Path(build) / marker.name
        staged.write_bytes(b'new index')
        staged_marker.write_bytes(b'new marker')

        def interrupt_publication(src, dst):
            if rollback_failure and pathlib.Path(dst) == index and pathlib.Path(src) != staged:
                raise OSError('rollback failure')
            replace(src, dst)
            if pathlib.Path(src) == staged_marker:
                raise KeyboardInterrupt

        monkeypatch.setattr(os, 'replace', interrupt_publication)
        with pytest.raises(KeyboardInterrupt) as exc:
            _commit_index_with_ready_marker(str(staged), str(index), str(staged_marker))
    assert marker.read_bytes() == b'old marker'
    if rollback_failure:
        backup, = tmp_path.glob('.amalgkit_index_backup_*')
        assert (backup / index.name).read_bytes() == b'old index'
        assert str(backup) in '\n'.join(exc.value.__notes__)
    else:
        assert index.read_bytes() == b'old index'
        assert set(tmp_path.iterdir()) == {index, marker}


def write_valid_quant_outputs(output_dir, sra_id='SRR001', target_id='tx1'):
    os.makedirs(output_dir, exist_ok=True)
    pandas.DataFrame([{
        'target_id': target_id,
        'length': 100,
        'eff_length': 90,
        'est_counts': 5,
        'tpm': 1.0,
    }]).to_csv(os.path.join(output_dir, sra_id + '_abundance.tsv'), sep='\t', index=False)
    with open(os.path.join(output_dir, sra_id + '_run_info.json'), 'w', encoding='utf-8') as handle:
        json.dump({'p_pseudoaligned': 50.0}, handle)


def write_safely_removed_fastq_marker(out_dir, sra_id='SRR001'):
    run_dir = pathlib.Path(out_dir) / 'getfastq' / sra_id
    run_dir.mkdir(parents=True, exist_ok=True)
    marker = run_dir / (sra_id + '.fastq.gz.safely_removed')
    marker.write_text(
        'This fastq file was safely removed after `amalgkit quant`.',
        encoding='utf-8',
    )
    return marker


def make_single_run_quant_metadata():
    return Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001'],
        'scientific_name': ['Species A'],
        'lib_layout': ['single'],
        'total_spots': [10],
        'spot_length': [100],
        'total_bases': [1000],
        'nominal_length': [200],
        'exclusion': ['no'],
    }))


# ---------------------------------------------------------------------------
# quant_output_exists (checks for abundance.tsv in output directory)
# ---------------------------------------------------------------------------


class TestQuantOutputExists:
    def test_output_exists(self, tmp_path):
        """Returns True when both abundance.tsv and run_info.json exist."""
        write_valid_quant_outputs(tmp_path)
        assert quant_output_exists('SRR001', str(tmp_path)) is True

    def test_output_missing(self, tmp_path):
        """Returns False when required output files are missing."""
        assert quant_output_exists('SRR001', str(tmp_path)) is False

    def test_output_missing_run_info(self, tmp_path):
        (tmp_path / 'SRR001_abundance.tsv').write_text('target_id\tdata\n')
        assert quant_output_exists('SRR001', str(tmp_path)) is False

    def test_ignores_directory_named_as_abundance_file(self, tmp_path):
        (tmp_path / 'SRR001_abundance.tsv').mkdir()
        assert quant_output_exists('SRR001', str(tmp_path)) is False

    def test_rejects_header_only_abundance_table(self, tmp_path):
        (tmp_path / 'SRR001_abundance.tsv').write_text(
            'target_id\tlength\teff_length\test_counts\ttpm\n',
            encoding='utf-8',
        )
        (tmp_path / 'SRR001_run_info.json').write_text(
            '{"p_pseudoaligned": 50}',
            encoding='utf-8',
        )

        assert quant_output_exists('SRR001', str(tmp_path)) is False

    def test_rejects_duplicate_target_ids(self, tmp_path):
        write_valid_quant_outputs(tmp_path)
        abundance_path = tmp_path / 'SRR001_abundance.tsv'
        abundance = pandas.read_csv(abundance_path, sep='\t')
        pandas.concat([abundance, abundance], ignore_index=True).to_csv(
            abundance_path,
            sep='\t',
            index=False,
        )

        assert quant_output_exists('SRR001', str(tmp_path)) is False

    @pytest.mark.parametrize('pseudoaligned', [-1, 101, 'NaN'])
    def test_rejects_invalid_pseudoalignment_percentage(self, tmp_path, pseudoaligned):
        write_valid_quant_outputs(tmp_path)
        (tmp_path / 'SRR001_run_info.json').write_text(
            json.dumps({'p_pseudoaligned': pseudoaligned}),
            encoding='utf-8',
        )

        assert quant_output_exists('SRR001', str(tmp_path)) is False


@pytest.mark.parametrize(
    ('option_name', 'option_string'),
    [
        ('--kallisto_options', '--index=other.idx'),
        ('--kallisto_options', '-o other'),
        ('--kallisto_options', '--threads 99'),
        ('--kallisto_options', '-iother.idx'),
        ('--kallisto_options', '-oelsewhere'),
        ('--kallisto_options', '-t8'),
        ('--kallisto_options', '-l200'),
        ('--kallisto_options', '-s20'),
        ('--oarfish_options', '--reads=other.fastq'),
        ('--oarfish_options', '--seq-tech pacbio'),
        ('--oarfish_options', '--output elsewhere'),
        ('--oarfish_options', '-j8'),
        ('--oarfish_options', '-oelsewhere'),
    ],
)
def test_parse_quant_options_rejects_managed_options(option_name, option_string):
    with pytest.raises(ValueError, match='must not override'):
        parse_quant_option_args(option_string, option_name)


class TestPurgeExistingQuantOutputs:
    def test_removes_known_stale_outputs(self, tmp_path):
        for name in [
            'SRR001_abundance.tsv',
            'SRR001_run_info.json',
            'SRR001_abundance.h5',
            'abundance.tsv',
            'run_info.json',
            'abundance.h5',
        ]:
            (tmp_path / name).write_text('x')

        purge_existing_quant_outputs('SRR001', str(tmp_path))

        for name in [
            'SRR001_abundance.tsv',
            'SRR001_run_info.json',
            'SRR001_abundance.h5',
            'abundance.tsv',
            'run_info.json',
            'abundance.h5',
        ]:
            assert not (tmp_path / name).exists()

    def test_raises_when_stale_output_is_directory(self, tmp_path):
        (tmp_path / 'SRR001_abundance.tsv').mkdir()
        with pytest.raises(IsADirectoryError, match='not a file'):
            purge_existing_quant_outputs('SRR001', str(tmp_path))


def test_safe_fastq_cleanup_rolls_back_when_marker_write_fails(tmp_path, monkeypatch):
    fastq_paths = [tmp_path / 'R1.fastq.gz', tmp_path / 'R2.fastq.gz']
    for path in fastq_paths:
        path.write_bytes(b'reads')
    real_atomic_output_path = atomic_output_path
    calls = {'count': 0}

    @contextmanager
    def fail_second_marker(*args, **kwargs):
        calls['count'] += 1
        if calls['count'] == 2:
            raise OSError('marker failure')
        with real_atomic_output_path(*args, **kwargs) as temporary_path:
            yield temporary_path

    monkeypatch.setattr('amalgkit.quant.atomic_output_path', fail_second_marker)

    with pytest.raises(OSError, match='marker failure'):
        _safely_remove_quant_fastq_files([str(path) for path in fastq_paths])

    assert all(path.read_bytes() == b'reads' for path in fastq_paths)
    assert all(not (tmp_path / (path.name + '.safely_removed')).exists() for path in fastq_paths)


@pytest.mark.parametrize('interrupt', [False, True])
def test_private_link_cleanup_rollback_preserves_sources_and_old_markers(tmp_path, monkeypatch, interrupt):
    source = tmp_path / 'original.fastq.gz'
    source.write_bytes(b'original reads')
    work = tmp_path / 'work'
    work.mkdir()
    links = [work / 'R1.fastq.gz', work / 'R2.fastq.gz']
    for link in links:
        link.symlink_to('../original.fastq.gz')
        pathlib.Path(str(link) + '.safely_removed').write_text('old marker', encoding='utf-8')
    real_remove = os.remove

    def fail_second_removal(path, *args, **kwargs):
        if pathlib.Path(path).name == 'input_1':
            raise KeyboardInterrupt() if interrupt else OSError('unlink denied')
        return real_remove(path, *args, **kwargs)

    monkeypatch.setattr(os, 'remove', fail_second_removal)
    with pytest.raises(KeyboardInterrupt if interrupt else OSError):
        _safely_remove_quant_fastq_files([str(path) for path in links])

    for link in links:
        assert link.is_symlink()
        assert os.readlink(link) == '../original.fastq.gz'
        assert link.read_bytes() == b'original reads'
        assert pathlib.Path(str(link) + '.safely_removed').read_text(encoding='utf-8') == 'old marker'
    assert source.read_bytes() == b'original reads'
    assert not list(work.glob('.amalgkit_quant_cleanup_*'))


def test_index_ready_marker_invalidates_when_reference_changes(tmp_path):
    index_path = tmp_path / 'Species_A.idx'
    fasta_path = tmp_path / 'Species_A.fa'
    index_path.write_text('index', encoding='utf-8')
    fasta_path.write_text('>a\nAAAA\n', encoding='utf-8')
    _write_index_ready_marker(
        str(index_path),
        backend='kallisto',
        fasta_path=str(fasta_path),
    )

    assert _is_ready_index_file(
        str(index_path),
        backend='kallisto',
        require_ready_marker=True,
        fasta_path=str(fasta_path),
    )

    fasta_path.write_text('>a\nCCCC\n', encoding='utf-8')

    assert not _is_ready_index_file(
        str(index_path),
        backend='kallisto',
        require_ready_marker=True,
        fasta_path=str(fasta_path),
    )


@pytest.mark.parametrize(
    ('quant_rows', 'total_spot', 'error_match'),
    [
        ('tx1\t100\tNaN\n', 10, 'non-finite'),
        ('tx1\t100\t-1\n', 10, 'negative'),
        ('tx1\t100\t6\ntx1\t100\t1\n', 10, 'duplicate target_id'),
        ('tx1\t100\t11\n', 10, 'exceeds input_read_count'),
    ],
)
def test_adapt_oarfish_outputs_rejects_invalid_raw_values(
    tmp_path,
    quant_rows,
    total_spot,
    error_match,
):
    output_prefix = tmp_path / 'SRR001'
    output_prefix.with_suffix('.quant').write_text(
        'tname\tlen\tnum_reads\n' + quant_rows,
        encoding='utf-8',
    )
    output_prefix.with_suffix('.meta_info.json').write_text('{}', encoding='utf-8')

    with pytest.raises(ValueError, match=error_match):
        adapt_oarfish_outputs(
            output_dir=str(tmp_path),
            sra_id='SRR001',
            sra_stat={'total_spot': total_spot * 100},
            input_read_count=total_spot,
            output_prefix=str(output_prefix),
            seq_tech='ont-cdna',
        )


def test_adapt_oarfish_outputs_uses_utf8_for_json_io(tmp_path, monkeypatch):
    output_prefix = tmp_path / 'SRR001'
    output_prefix.with_suffix('.quant').write_text(
        'tname\tlen\tnum_reads\ntranscript葉\t100\t1\n',
        encoding='utf-8',
    )
    meta_info_path = output_prefix.with_suffix('.meta_info.json')
    meta_info_path.write_text(
        json.dumps({'note': '葉'}, ensure_ascii=False),
        encoding='utf-8',
    )
    run_info_path = tmp_path / 'SRR001_run_info.json'
    original_open = builtins.open
    observed = []

    def non_utf8_locale_open(file, *args, **kwargs):
        resolved = os.path.realpath(os.fspath(file))
        if resolved in {os.path.realpath(meta_info_path), os.path.realpath(run_info_path)}:
            observed.append((resolved, kwargs.get('encoding')))
            if 'encoding' not in kwargs:
                kwargs['encoding'] = 'ascii'
        return original_open(file, *args, **kwargs)

    monkeypatch.setattr(builtins, 'open', non_utf8_locale_open)

    adapt_oarfish_outputs(
        output_dir=str(tmp_path),
        sra_id='SRR001',
        sra_stat={'total_spot': 200},
        input_read_count=2,
        output_prefix=str(output_prefix),
        seq_tech='ont-cdna',
    )

    assert json.loads(run_info_path.read_text(encoding='utf-8'))['note'] == '葉'
    assert [encoding for _path, encoding in observed] == ['utf-8', 'utf-8']


def test_adapt_oarfish_outputs_uses_unlength_normalized_tpm(tmp_path):
    output_prefix = tmp_path / 'SRR001'
    output_prefix.with_suffix('.quant').write_text(
        'tname\tlen\tnum_reads\nshort\t100\t10\nlong\t1000\t10\n',
        encoding='utf-8',
    )
    output_prefix.with_suffix('.meta_info.json').write_text('{}', encoding='utf-8')

    adapt_oarfish_outputs(
        output_dir=str(tmp_path),
        sra_id='SRR001',
        sra_stat={'total_spot': 2000},
        input_read_count=20,
        output_prefix=str(output_prefix),
        seq_tech='ont-cdna',
    )

    abundance = pandas.read_csv(tmp_path / 'SRR001_abundance.tsv', sep='\t')
    run_info = json.loads((tmp_path / 'SRR001_run_info.json').read_text(encoding='utf-8'))
    assert list(abundance['length']) == [100, 1000]
    assert list(abundance['eff_length']) == [1.0, 1.0]
    assert list(abundance['est_counts']) == [10, 10]
    assert numpy.allclose(abundance['tpm'], [5.0e5, 5.0e5])
    assert run_info['quant_backend'] == 'oarfish'
    assert run_info['length_model'] == 'none'


def test_oarfish_accepts_roundoff_at_full_mapping(tmp_path):
    prefix = tmp_path / 'R1'
    prefix.with_suffix('.quant').write_text(
        'tname\tlen\tnum_reads\nt1\t100\t0.5\nt2\t100\t0.5000000000000002\n',
        encoding='utf-8',
    )
    prefix.with_suffix('.meta_info.json').write_text('{}', encoding='utf-8')

    adapt_oarfish_outputs(str(tmp_path), 'R1', {}, str(prefix), 'ont-drna', input_read_count=1)

    info = json.loads((tmp_path / 'R1_run_info.json').read_text(encoding='utf-8'))
    assert info['num_pseudoaligned'] == 1
    assert info['p_pseudoaligned'] == 100


@pytest.mark.parametrize('input_count', [None, 0, -1, 1.5, float('inf')])
def test_oarfish_requires_measured_integral_input_count(tmp_path, input_count):
    prefix = tmp_path / 'R1'
    prefix.with_suffix('.quant').write_text('tname\tlen\tnum_reads\nt1\t100\t1\n')
    prefix.with_suffix('.meta_info.json').write_text('{}')
    with pytest.raises(ValueError, match='input_read_count'):
        adapt_oarfish_outputs(str(tmp_path), 'R1', {'total_spot': 1000}, str(prefix), 'ont-cdna',
                             input_read_count=input_count)
