import json
import os
import pytest
import pandas
import numpy as np
from types import SimpleNamespace
from unittest.mock import Mock

from amalgkit.exceptions import AmalgkitExit
from amalgkit.sanity import (
    SANITY_CHECK_NAMES,
    _build_sanity_summary_row,
    _validate_fastq_file,
    _validate_merge_species_tables,
    _validate_nonempty_table,
    list_duplicates,
    parse_metadata,
    check_quant_output,
    check_quant_index,
    check_getfastq_outputs,
    run_sanity_check_busco,
    run_sanity_check_finalize,
    run_sanity_check_getfastq,
    run_sanity_check_index,
    run_sanity_check_merge,
    run_sanity_check_quant,
    sanity_main,
)
from amalgkit.util import Metadata


def make_sanity_args(tmp_path, **overrides):
    defaults = {
        'out_dir': str(tmp_path / 'out'),
        'metadata': 'metadata.tsv',
        'all': False,
        'getfastq': False,
        'index': False,
        'quant': False,
        'merge': False,
        'busco': False,
        'finalize': False,
        'check': None,
        'run': None,
        'species': None,
        'getfastq_dir': None,
        'index_dir': None,
        'quant_dir': None,
        'merge_dir': None,
        'busco_dir': None,
        'finalize_dir': None,
        'quiet': True,
        'verbose_runs': 0,
        'threads': 1,
        'strict': False,
        'strict_level': 'none',
    }
    defaults.update(overrides)
    return SimpleNamespace(**defaults)


def test_sanity_main_rejects_symbolic_link_output_root(tmp_path):
    outside = tmp_path / 'outside'
    outside.mkdir()
    linked_out = tmp_path / 'linked'
    linked_out.symlink_to(outside, target_is_directory=True)

    with pytest.raises(ValueError, match='symbolic-link sanity output root'):
        sanity_main(make_sanity_args(tmp_path, out_dir=str(linked_out)))


class TestListDuplicates:
    def test_finds_duplicates(self):
        assert sorted(list_duplicates([1, 2, 3, 2, 4, 3])) == [2, 3]

    def test_no_duplicates(self):
        assert list_duplicates([1, 2, 3, 4]) == []

class TestSanitySummaryRow:
    def test_global_error_marks_all_checked_items_unavailable(self, tmp_path):
        row = _build_sanity_summary_row(
            check_name='merge',
            target_type='species',
            checked_items=['Sp1', 'Sp2'],
            issues=[
                {
                    'check': 'merge',
                    'severity': 'error',
                    'issue_type': 'missing_output',
                    'target_type': 'global',
                    'target_id': 'merge',
                    'path': str(tmp_path / 'merge' / 'metadata.tsv'),
                    'message': 'merge metadata.tsv was not found.',
                    'suggested_action': 'rerun_merge',
                },
            ],
            scanned_path=str(tmp_path / 'merge'),
        )

        assert row['status'] == 'error'
        assert row['checked_count'] == 2
        assert row['unavailable_count'] == 2
        assert row['available_count'] == 0


def test_merge_sanity_reports_bad_measurements_after_preview(tmp_path):
    for metric, bad_value in [('eff_length', '-1'), ('est_counts', 'NA'), ('tpm', 'broken')]:
        path = tmp_path / f'A_{metric}.tsv'
        path.write_text('target_id\t0001\n' + ''.join(f'tx{i}\t1\n' for i in range(6)) + f'NA\t{bad_value}\n')
    issues = _validate_merge_species_tables('A', str(tmp_path), str(tmp_path / 'metadata.tsv'))
    assert len(issues) == 3
    assert all(issue['issue_type'] == 'invalid_content' and '0001' in issue['message'] for issue in issues)


def test_merge_sanity_reports_extra_field_at_default_chunk_boundary(tmp_path):
    for metric in ('eff_length', 'tpm'):
        (tmp_path / f'A_{metric}.tsv').write_text('target_id\tR1\nNA\t1\n')
    path = tmp_path / 'A_est_counts.tsv'
    path.write_text('target_id\tR1\n' + ''.join(f'tx{i}\t1\n' for i in range(10_000)) + 'NA\t2\t3\n')

    issues = _validate_merge_species_tables('A', str(tmp_path), str(tmp_path / 'metadata.tsv'))
    assert [(issue['issue_type'], issue['path']) for issue in issues] == [('invalid_content', str(path))]
    assert 'field' in issues[0]['message']


def test_table_validator_scans_numeric_values_after_first_five_rows(tmp_path):
    abundance_path = tmp_path / 'abundance.tsv'
    pandas.DataFrame({
        'target_id': ['tx{}'.format(index) for index in range(1, 7)],
        'length': [100] * 6,
        'eff_length': [90] * 6,
        'est_counts': [1] * 6,
        'tpm': [1, 1, 1, 1, 1, float('inf')],
    }).to_csv(abundance_path, sep='\t', index=False)

    error = _validate_nonempty_table(
        str(abundance_path),
        required_columns=['target_id', 'length', 'eff_length', 'est_counts', 'tpm'],
        context='quant abundance',
        numeric_nonnegative_columns=['length', 'eff_length', 'est_counts', 'tpm'],
    )

    assert 'non-finite values in "tpm"' in error


def test_fastq_validator_rejects_structurally_invalid_record(tmp_path):
    fastq_path = tmp_path / 'bad.fastq'
    fastq_path.write_text('@read1\nACGT\n-\nIII\n', encoding='utf-8')

    error = _validate_fastq_file(str(fastq_path))

    assert 'FASTQ stream validation failed' in error


# ---------------------------------------------------------------------------
# parse_metadata
# ---------------------------------------------------------------------------

class TestParseMetadata:
    def test_valid_metadata(self, sample_metadata):
        class Args:
            metadata = 'metadata.tsv'
        uni_species, sra_ids = parse_metadata(Args(), sample_metadata)
        assert len(uni_species) == 2  # Homo sapiens, Mus musculus
        assert len(sra_ids) == 5

    def test_duplicate_sra_ids_raises(self):
        """Issue: Duplicate SRA IDs should raise ValueError."""
        data = {
            'scientific_name': ['Sp1', 'Sp1'],
            'run': ['SRR001', 'SRR001'],  # duplicate
            'exclusion': ['no', 'no'],
        }
        m = Metadata.from_DataFrame(pandas.DataFrame(data))
        class Args:
            metadata = 'metadata.tsv'
        with pytest.raises(ValueError):
            parse_metadata(Args(), m)

    def test_raises_on_missing_run_ids(self):
        data = {
            'scientific_name': ['Sp1', 'Sp1', 'Sp1'],
            'run': ['SRR001', np.nan, '  '],
            'exclusion': ['no', 'no', 'no'],
        }
        m = Metadata.from_DataFrame(pandas.DataFrame(data))

        class Args:
            metadata = 'metadata.tsv'

        with pytest.raises(ValueError, match='without Run ID'):
            parse_metadata(Args(), m)

    def test_ignores_blank_scientific_names(self):
        data = {
            'scientific_name': ['Sp1', '', np.nan],
            'run': ['SRR001', 'SRR002', 'SRR003'],
            'exclusion': ['no', 'no', 'no'],
        }
        m = Metadata.from_DataFrame(pandas.DataFrame(data))

        class Args:
            metadata = 'metadata.tsv'

        uni_species, sra_ids = parse_metadata(Args(), m)
        assert uni_species.tolist() == ['Sp1']
        assert sra_ids.tolist() == ['SRR001', 'SRR002', 'SRR003']

    def test_raises_when_scientific_name_column_missing(self):
        data = {
            'run': ['SRR001'],
            'exclusion': ['no'],
        }
        m = Metadata.from_DataFrame(pandas.DataFrame(data))
        m.df = m.df.drop(columns=['scientific_name'])

        class Args:
            metadata = 'metadata.tsv'

        with pytest.raises(ValueError, match='Missing required metadata column\\(s\\): scientific_name'):
            parse_metadata(Args(), m)

    def test_raises_when_run_column_missing(self):
        data = {
            'scientific_name': ['Sp1'],
            'exclusion': ['no'],
        }
        m = Metadata.from_DataFrame(pandas.DataFrame(data))
        m.df = m.df.drop(columns=['run'])

        class Args:
            metadata = 'metadata.tsv'

        with pytest.raises(ValueError, match='Missing required metadata column\\(s\\): run'):
            parse_metadata(Args(), m)

    def test_rejects_unsafe_run_identifier(self):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'scientific_name': ['Sp1'],
            'run': ['../escape'],
            'exclusion': ['no'],
        }))

        class Args:
            metadata = 'metadata.tsv'

        with pytest.raises(ValueError, match='run ID'):
            parse_metadata(Args(), metadata)


# ---------------------------------------------------------------------------
# check_quant_output (filesystem checks)
# ---------------------------------------------------------------------------

class TestCheckQuantOutput:
    def test_all_outputs_present(self, tmp_path, sample_metadata):
        """When all quant outputs exist, all SRA IDs should be available."""
        class Args:
            out_dir = str(tmp_path)
            metadata = 'metadata.tsv'
        quant_dir = tmp_path / 'quant'
        # Create output files for first two SRA IDs
        for sra_id in ['SRR001', 'SRR002']:
            sra_dir = quant_dir / sra_id
            sra_dir.mkdir(parents=True)
            (sra_dir / f'{sra_id}_abundance.tsv').write_text('data')
            (sra_dir / f'{sra_id}_run_info.json').write_text('{}')

        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001', 'SRR002'])
        avail, unavail = check_quant_output(Args(), sra_ids, str(output_dir))
        assert avail == ['SRR001', 'SRR002']
        assert unavail == []

    def test_success_clears_stale_unavailable_report(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            metadata = 'metadata.tsv'

        run_dir = tmp_path / 'quant' / 'SRR001'
        run_dir.mkdir(parents=True)
        (run_dir / 'SRR001_abundance.tsv').write_text('data', encoding='utf-8')
        (run_dir / 'SRR001_run_info.json').write_text('{}', encoding='utf-8')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        report = output_dir / 'SRA_IDs_without_quant.txt'
        report.write_text('STALE_RUN\n', encoding='utf-8')

        available, unavailable = check_quant_output(
            Args(),
            pandas.Series(['SRR001']),
            str(output_dir),
        )

        assert available == ['SRR001']
        assert unavailable == []
        assert report.read_text(encoding='utf-8') == ''

    def test_missing_outputs(self, tmp_path):
        """Missing quant output should be reported as unavailable."""
        class Args:
            out_dir = str(tmp_path)
            metadata = 'metadata.tsv'
        quant_dir = tmp_path / 'quant'
        quant_dir.mkdir()
        # SRR001 has no output directory
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_quant_output(Args(), sra_ids, str(output_dir))
        assert avail == []
        assert unavail == ['SRR001']

    def test_partial_outputs(self, tmp_path):
        """Missing abundance.tsv should mark SRA as unavailable."""
        class Args:
            out_dir = str(tmp_path)
            metadata = 'metadata.tsv'
        quant_dir = tmp_path / 'quant'
        sra_dir = quant_dir / 'SRR001'
        sra_dir.mkdir(parents=True)
        # Only run_info.json present, missing abundance.tsv
        (sra_dir / 'SRR001_run_info.json').write_text('{}')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_quant_output(Args(), sra_ids, str(output_dir))
        assert 'SRR001' in unavail

    def test_missing_run_info_marks_unavailable(self, tmp_path):
        """Missing run_info.json should mark SRA as unavailable."""
        class Args:
            out_dir = str(tmp_path)
            metadata = 'metadata.tsv'
        quant_dir = tmp_path / 'quant'
        sra_dir = quant_dir / 'SRR001'
        sra_dir.mkdir(parents=True)
        (sra_dir / 'SRR001_abundance.tsv').write_text('data')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_quant_output(Args(), sra_ids, str(output_dir))
        assert avail == []
        assert unavail == ['SRR001']

    def test_directory_named_quant_output_file_is_ignored(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            metadata = 'metadata.tsv'
        quant_dir = tmp_path / 'quant'
        sra_dir = quant_dir / 'SRR001'
        sra_dir.mkdir(parents=True)
        (sra_dir / 'SRR001_abundance.tsv').mkdir()
        (sra_dir / 'SRR001_run_info.json').mkdir()
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_quant_output(Args(), sra_ids, str(output_dir))
        assert avail == []
        assert unavail == ['SRR001']

    def test_sra_entry_that_is_not_directory_is_unavailable(self, tmp_path):
        """If quant/SRRxxx is a file, treat output as unavailable without crashing."""
        class Args:
            out_dir = str(tmp_path)
            metadata = 'metadata.tsv'
        quant_dir = tmp_path / 'quant'
        quant_dir.mkdir()
        (quant_dir / 'SRR001').write_text('not a directory')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_quant_output(Args(), sra_ids, str(output_dir))
        assert avail == []
        assert unavail == ['SRR001']

    def test_no_quant_directory(self, tmp_path):
        """No quant directory at all."""
        class Args:
            out_dir = str(tmp_path)
            metadata = 'metadata.tsv'
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_quant_output(Args(), sra_ids, str(output_dir))
        assert avail == []
        assert unavail == ['SRR001']

    def test_respects_quant_dir_argument(self, tmp_path):
        """Custom --quant_dir should be used instead of out_dir/quant."""
        class Args:
            out_dir = str(tmp_path / 'out')
            quant_dir = str(tmp_path / 'custom_quant')
            metadata = 'metadata.tsv'

        custom_quant_dir = tmp_path / 'custom_quant'
        sra_dir = custom_quant_dir / 'SRR001'
        sra_dir.mkdir(parents=True)
        (sra_dir / 'SRR001_abundance.tsv').write_text('data')
        (sra_dir / 'SRR001_run_info.json').write_text('{}')

        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_quant_output(Args(), sra_ids, str(output_dir))
        assert avail == ['SRR001']
        assert unavail == []

    def test_quant_dir_file_path_marks_runs_unavailable(self, tmp_path):
        """If --quant_dir points to a file, mark all runs unavailable without crashing."""
        class Args:
            out_dir = str(tmp_path / 'out')
            quant_dir = str(tmp_path / 'quant_path')
            metadata = 'metadata.tsv'
        (tmp_path / 'quant_path').write_text('not a directory')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_quant_output(Args(), sra_ids, str(output_dir))
        assert avail == []
        assert unavail == ['SRR001']

    def test_suppresses_per_run_logs_when_verbose_runs_exceeded(self, tmp_path, capsys):
        class Args:
            out_dir = str(tmp_path)
            metadata = 'metadata.tsv'
            quiet = False
            verbose_runs = 1
        quant_dir = tmp_path / 'quant'
        quant_dir.mkdir()
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001', 'SRR002'])

        check_quant_output(Args(), sra_ids, str(output_dir))

        stdout = capsys.readouterr().out
        assert 'Per-run logs suppressed for 2 runs' in stdout
        assert 'Looking for SRR001' not in stdout

    def test_ignores_missing_run_ids(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            metadata = 'metadata.tsv'

        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001', np.nan, '  '])

        avail, unavail = check_quant_output(Args(), sra_ids, str(output_dir))

        assert avail == []
        assert unavail == ['SRR001']

    def test_creates_missing_output_dir_for_unavailable_report(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            metadata = 'metadata.tsv'

        sra_ids = pandas.Series(['SRR001'])
        output_dir = tmp_path / 'sanity'

        avail, unavail = check_quant_output(Args(), sra_ids, str(output_dir))

        assert avail == []
        assert unavail == ['SRR001']
        assert output_dir.exists()
        assert (output_dir / 'SRA_IDs_without_quant.txt').exists()

    def test_uses_parallel_workers_when_logs_suppressed(self, tmp_path, monkeypatch):
        class Args:
            out_dir = str(tmp_path)
            metadata = 'metadata.tsv'
            quiet = True
            verbose_runs = 0
            threads = 2

        quant_dir = tmp_path / 'quant'
        for sra_id in ['SRR001', 'SRR002']:
            sra_dir = quant_dir / sra_id
            sra_dir.mkdir(parents=True)
            (sra_dir / f'{sra_id}_abundance.tsv').write_text('data')
            (sra_dir / f'{sra_id}_run_info.json').write_text('{}')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        observed = {'max_workers': None}

        def fake_run_tasks(task_items, task_fn, max_workers=1):
            observed['max_workers'] = max_workers
            results = {}
            failures = []
            for task_item in task_items:
                try:
                    results[task_item] = task_fn(task_item)
                except Exception as exc:
                    failures.append((task_item, exc))
            return results, failures

        monkeypatch.setattr('amalgkit.sanity.run_tasks_with_optional_threads', fake_run_tasks)
        avail, unavail = check_quant_output(Args(), pandas.Series(['SRR001', 'SRR002']), str(output_dir))

        assert observed['max_workers'] == 2
        assert avail == ['SRR001', 'SRR002']
        assert unavail == []


# ---------------------------------------------------------------------------
# check_getfastq_outputs (filesystem checks)
# ---------------------------------------------------------------------------

class TestCheckGetfastqOutputs:
    @pytest.mark.parametrize('manifest_kind', ['file', 'directory', 'symlink'])
    def test_completion_manifest_is_not_an_orphan_run(self, tmp_path, manifest_kind):
        metadata_path = tmp_path / 'metadata.tsv'
        metadata_df = pandas.DataFrame({
            'scientific_name': ['Sp1'], 'run': ['RUN1'], 'lib_layout': ['single'],
            'total_spots': [1], 'spot_length': [4], 'total_bases': [4], 'exclusion': ['no'],
        })
        metadata_df.to_csv(metadata_path, sep='\t', index=False)
        metadata = Metadata.from_DataFrame(metadata_df)
        run_dir = tmp_path / 'getfastq' / 'RUN1'
        run_dir.mkdir(parents=True)
        (run_dir / 'RUN1.amalgkit.fastq.gz.safely_removed').write_text('removed', encoding='utf-8')
        manifest = run_dir.parent / 'getfastq_completion.json'
        if manifest_kind == 'file':
            manifest.write_text('{"status":"complete","run_count":1}', encoding='utf-8')
        elif manifest_kind == 'directory':
            manifest.mkdir()
        else:
            manifest.symlink_to(metadata_path)
        (run_dir.parent / 'unexpected-run').mkdir()
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()

        row, issues = run_sanity_check_getfastq(
            args=make_sanity_args(tmp_path, out_dir=str(tmp_path)),
            metadata=metadata, uni_species=['Sp1'], sra_ids=['RUN1'],
            output_dir=str(output_dir), metadata_path=str(metadata_path),
        )

        assert row['unavailable_count'] == 0
        assert not [issue for issue in issues if issue['severity'] == 'error']
        expected_orphans = {'unexpected-run'}
        if manifest_kind != 'file':
            expected_orphans.add(manifest.name)
        assert {issue['target_id'] for issue in issues if issue['issue_type'] == 'orphan_output'} == expected_orphans

    def test_outputs_present(self, tmp_path, sample_metadata):
        class Args:
            out_dir = str(tmp_path)
            getfastq_dir = None
            metadata = 'metadata.tsv'

        sra_dir = tmp_path / 'getfastq' / 'SRR001'
        sra_dir.mkdir(parents=True)
        (sra_dir / 'SRR001_1.fastq.gz').write_text('data')
        (sra_dir / 'SRR001_2.fastq.gz').write_text('data')

        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_getfastq_outputs(Args(), sra_ids, sample_metadata, str(output_dir))
        assert avail == ['SRR001']
        assert unavail == []

    def test_missing_fastq_files(self, tmp_path, sample_metadata):
        class Args:
            out_dir = str(tmp_path)
            getfastq_dir = None
            metadata = 'metadata.tsv'

        (tmp_path / 'getfastq' / 'SRR001').mkdir(parents=True)
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_getfastq_outputs(Args(), sra_ids, sample_metadata, str(output_dir))
        assert avail == []
        assert unavail == ['SRR001']

    def test_directory_named_fastq_file_is_ignored(self, tmp_path, sample_metadata):
        class Args:
            out_dir = str(tmp_path)
            getfastq_dir = None
            metadata = 'metadata.tsv'

        sra_dir = tmp_path / 'getfastq' / 'SRR001'
        sra_dir.mkdir(parents=True)
        (sra_dir / 'SRR001_1.fastq.gz').mkdir()
        (sra_dir / 'SRR001_2.fastq.gz').mkdir()
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_getfastq_outputs(Args(), sra_ids, sample_metadata, str(output_dir))
        assert avail == []
        assert unavail == ['SRR001']

    def test_sra_entry_that_is_not_directory_is_unavailable(self, tmp_path, sample_metadata):
        class Args:
            out_dir = str(tmp_path)
            getfastq_dir = None
            metadata = 'metadata.tsv'

        getfastq_root = tmp_path / 'getfastq'
        getfastq_root.mkdir(parents=True)
        (getfastq_root / 'SRR001').write_text('not a directory')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_getfastq_outputs(Args(), sra_ids, sample_metadata, str(output_dir))
        assert avail == []
        assert unavail == ['SRR001']

    def test_getfastq_dir_file_path_marks_runs_unavailable(self, tmp_path, sample_metadata):
        class Args:
            out_dir = str(tmp_path)
            getfastq_dir = str(tmp_path / 'getfastq_path')
            metadata = 'metadata.tsv'

        (tmp_path / 'getfastq_path').write_text('not a directory')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001'])
        avail, unavail = check_getfastq_outputs(Args(), sra_ids, sample_metadata, str(output_dir))
        assert avail == []
        assert unavail == ['SRR001']

    def test_suppresses_per_run_logs_when_quiet(self, tmp_path, sample_metadata, capsys):
        class Args:
            out_dir = str(tmp_path)
            getfastq_dir = None
            metadata = 'metadata.tsv'
            quiet = True
            verbose_runs = 99

        getfastq_dir = tmp_path / 'getfastq'
        getfastq_dir.mkdir()
        (getfastq_dir / 'SRR001').mkdir()
        (getfastq_dir / 'SRR002').mkdir()
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001', 'SRR002'])

        check_getfastq_outputs(Args(), sra_ids, sample_metadata, str(output_dir))

        stdout = capsys.readouterr().out
        assert 'Per-run logs suppressed for 2 runs' in stdout
        assert 'Looking for SRR001' not in stdout

    def test_ignores_missing_run_ids(self, tmp_path, sample_metadata):
        class Args:
            out_dir = str(tmp_path)
            getfastq_dir = None
            metadata = 'metadata.tsv'

        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        sra_ids = pandas.Series(['SRR001', np.nan, ''])

        avail, unavail = check_getfastq_outputs(Args(), sra_ids, sample_metadata, str(output_dir))

        assert avail == []
        assert unavail == ['SRR001']

    def test_handles_metadata_run_whitespace_without_crashing(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            getfastq_dir = None
            metadata = 'metadata.tsv'
            quiet = True
            verbose_runs = 0

        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'scientific_name': ['sp1'],
            'run': [' SRR001 '],
            'lib_layout': ['single'],
            'total_spots': [1],
            'spot_length': [100],
            'total_bases': [100],
            'exclusion': ['no'],
        }))
        getfastq_dir = tmp_path / 'getfastq' / 'SRR001'
        getfastq_dir.mkdir(parents=True)
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()

        avail, unavail = check_getfastq_outputs(Args(), metadata.df['run'], metadata, str(output_dir))

        assert avail == []
        assert unavail == ['SRR001']

    def test_metadata_run_whitespace_detects_existing_output(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            getfastq_dir = None
            metadata = 'metadata.tsv'
            quiet = True
            verbose_runs = 0

        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'scientific_name': ['sp1'],
            'run': [' SRR001 '],
            'lib_layout': ['single'],
            'total_spots': [1],
            'spot_length': [100],
            'total_bases': [100],
            'exclusion': ['no'],
        }))
        getfastq_dir = tmp_path / 'getfastq' / 'SRR001'
        getfastq_dir.mkdir(parents=True)
        (getfastq_dir / 'SRR001.fastq.gz').write_text('data')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()

        avail, unavail = check_getfastq_outputs(Args(), metadata.df['run'], metadata, str(output_dir))

        assert avail == ['SRR001']
        assert unavail == []

    def test_creates_missing_output_dir_for_getfastq_unavailable_report(self, tmp_path, sample_metadata, capsys):
        import shlex
        from amalgkit.main import build_main_parser

        class Args:
            out_dir = str(tmp_path / 'work space')
            getfastq_dir = None
            metadata = 'metadata.tsv'

        sra_ids = pandas.Series(['SRR001'])
        output_dir = tmp_path / 'sanity'

        avail, unavail = check_getfastq_outputs(Args(), sra_ids, sample_metadata, str(output_dir))

        assert avail == []
        assert unavail == ['SRR001']
        assert output_dir.exists()
        assert (output_dir / 'SRA_IDs_without_fastq.txt').exists()
        command = capsys.readouterr().out.split('To rerun the missing getfastq outputs: ')[1].strip()
        executable, subcommand, *options = shlex.split(command)
        args = build_main_parser().parse_args([subcommand, *options])
        assert (executable, subcommand, args.check, args.out_dir) == ('amalgkit', 'rerun', 'getfastq', Args.out_dir)

    def test_uses_parallel_workers_when_logs_suppressed(self, tmp_path, sample_metadata, monkeypatch):
        class Args:
            out_dir = str(tmp_path)
            getfastq_dir = None
            metadata = 'metadata.tsv'
            quiet = True
            verbose_runs = 0
            threads = 2

        for sra_id in ['SRR001', 'SRR002']:
            sra_dir = tmp_path / 'getfastq' / sra_id
            sra_dir.mkdir(parents=True)
            (sra_dir / f'{sra_id}_1.fastq.gz').write_text('data')
            (sra_dir / f'{sra_id}_2.fastq.gz').write_text('data')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        observed = {'max_workers': None}

        def fake_run_tasks(task_items, task_fn, max_workers=1):
            observed['max_workers'] = max_workers
            results = {}
            failures = []
            for task_item in task_items:
                try:
                    results[task_item] = task_fn(task_item)
                except Exception as exc:
                    failures.append((task_item, exc))
            return results, failures

        monkeypatch.setattr('amalgkit.sanity.run_tasks_with_optional_threads', fake_run_tasks)
        avail, unavail = check_getfastq_outputs(
            Args(),
            pandas.Series(['SRR001', 'SRR002']),
            sample_metadata,
            str(output_dir),
        )

        assert observed['max_workers'] == 2
        assert avail == ['SRR001', 'SRR002']
        assert unavail == []


# ---------------------------------------------------------------------------
# check_quant_index
# ---------------------------------------------------------------------------

class TestCheckQuantIndex:
    @pytest.mark.parametrize('suffix', ['idx', 'sfi'])
    def test_index_found(self, tmp_path, suffix):
        """Index file is found for a species."""
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'
        index_dir = tmp_path / 'index'
        index_dir.mkdir()
        (index_dir / ('Homo_sapiens.' + suffix)).write_text('ready')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        avail, unavail = check_quant_index(
            Args(), np.array(['Homo sapiens']), str(output_dir))
        assert 'Homo sapiens' in avail
        assert unavail == []

    def test_success_clears_stale_unavailable_report(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'

        index_dir = tmp_path / 'index'
        index_dir.mkdir()
        (index_dir / 'Homo_sapiens.idx').write_text('ready', encoding='utf-8')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        report = output_dir / 'species_without_index.txt'
        report.write_text('STALE_SPECIES\n', encoding='utf-8')

        available, unavailable = check_quant_index(
            Args(),
            np.array(['Homo sapiens']),
            str(output_dir),
        )

        assert available == ['Homo sapiens']
        assert unavailable == []
        assert report.read_text(encoding='utf-8') == ''

    def test_symbolic_link_index_is_not_accepted(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'

        outside = tmp_path / 'outside.idx'
        outside.write_text('ready', encoding='utf-8')
        index_dir = tmp_path / 'index'
        index_dir.mkdir()
        (index_dir / 'Homo_sapiens.idx').symlink_to(outside)
        output_dir = tmp_path / 'sanity'

        available, unavailable = check_quant_index(
            Args(),
            np.array(['Homo sapiens']),
            str(output_dir),
        )

        assert available == []
        assert unavailable == ['Homo sapiens']

    def test_subspecies_index_requires_exact_stem(self, tmp_path):
        """Gorilla_gorilla.idx must not satisfy Gorilla_gorilla_gorilla."""
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'
        index_dir = tmp_path / 'index'
        index_dir.mkdir()
        (index_dir / 'Gorilla_gorilla.idx').write_text('')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        avail, unavail = check_quant_index(
            Args(), np.array(['Gorilla gorilla gorilla']), str(output_dir))
        assert avail == []
        assert unavail == ['Gorilla gorilla gorilla']

    def test_index_not_found(self, tmp_path):
        """Missing index for a species."""
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'
        index_dir = tmp_path / 'index'
        index_dir.mkdir()
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        avail, unavail = check_quant_index(
            Args(), np.array(['Danio rerio']), str(output_dir))
        assert 'Danio rerio' in unavail

    def test_index_directory_named_idx_is_ignored(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'
        index_dir = tmp_path / 'index'
        index_dir.mkdir()
        (index_dir / 'Homo_sapiens.idx').mkdir()
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        avail, unavail = check_quant_index(
            Args(), np.array(['Homo sapiens']), str(output_dir))
        assert avail == []
        assert unavail == ['Homo sapiens']

    def test_inventory_accepts_coexisting_backend_specific_indices(self, tmp_path):
        """Indices for different backend targets can coexist."""
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'
        index_dir = tmp_path / 'index'
        index_dir.mkdir()
        (index_dir / 'Homo_sapiens.idx').write_text('ready')
        (index_dir / 'Homo_sapiens.ont-cdna.mmi').write_text('ready')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        avail, unavail = check_quant_index(
            Args(), np.array(['Homo sapiens']), str(output_dir))
        assert avail == ['Homo sapiens']
        assert unavail == []

    def test_does_not_match_similar_species_prefix(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'
        index_dir = tmp_path / 'index'
        index_dir.mkdir()
        (index_dir / 'Homo_sapiens2.idx').write_text('')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        avail, unavail = check_quant_index(
            Args(), np.array(['Homo sapiens']), str(output_dir))
        assert avail == []
        assert unavail == ['Homo sapiens']

    def test_index_dir_file_path_does_not_crash(self, tmp_path):
        """If --index_dir points to a file, check should not crash."""
        class Args:
            out_dir = str(tmp_path)
            index_dir = str(tmp_path / 'index_path')
            metadata = 'metadata.tsv'
        (tmp_path / 'index_path').write_text('not a directory')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        avail, unavail = check_quant_index(
            Args(), np.array(['Homo sapiens']), str(output_dir))
        assert avail == []
        assert unavail == ['Homo sapiens']

    def test_missing_index_dir_marks_all_species_unavailable(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        avail, unavail = check_quant_index(
            Args(), np.array(['Homo sapiens', 'Mus musculus']), str(output_dir))
        assert avail == []
        assert unavail == ['Homo sapiens', 'Mus musculus']
        report = output_dir / 'species_without_index.txt'
        assert report.exists()

    def test_species_with_dot_matches_quant_style_index_name(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'
        index_dir = tmp_path / 'index'
        index_dir.mkdir()
        (index_dir / 'Candidatus_sp._X.idx').write_text('ready')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()

        avail, unavail = check_quant_index(
            Args(), np.array(['Candidatus sp. X']), str(output_dir))

        assert avail == ['Candidatus sp. X']
        assert unavail == []

    def test_species_with_redundant_spaces_uses_normalized_exact_stem(self, tmp_path):
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'
        index_dir = tmp_path / 'index'
        index_dir.mkdir()
        (index_dir / 'Canis_lupus_familiaris.idx').write_text('ready')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()

        avail, unavail = check_quant_index(
            Args(), np.array(['Canis   lupus familiaris']), str(output_dir))

        assert avail == ['Canis   lupus familiaris']
        assert unavail == []

    def test_suppresses_per_species_logs_when_verbose_runs_exceeded(self, tmp_path, capsys):
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'
            quiet = False
            verbose_runs = 1
        index_dir = tmp_path / 'index'
        index_dir.mkdir()
        (index_dir / 'Species_alpha.idx').write_text('ready')
        (index_dir / 'Species_beta.idx').write_text('ready')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()

        check_quant_index(Args(), np.array(['Species alpha', 'Species beta']), str(output_dir))

        stdout = capsys.readouterr().out
        assert 'Per-species logs suppressed for 2 species' in stdout
        assert 'Looking for index file' not in stdout

    def test_uses_parallel_workers_when_logs_suppressed(self, tmp_path, monkeypatch):
        class Args:
            out_dir = str(tmp_path)
            index_dir = None
            metadata = 'metadata.tsv'
            quiet = True
            verbose_runs = 0
            threads = 2

        index_dir = tmp_path / 'index'
        index_dir.mkdir()
        (index_dir / 'Species_alpha.idx').write_text('ready')
        (index_dir / 'Species_beta.idx').write_text('ready')
        output_dir = tmp_path / 'sanity'
        output_dir.mkdir()
        observed = {'max_workers': None}

        def fake_run_tasks(task_items, task_fn, max_workers=1):
            observed['max_workers'] = max_workers
            results = {}
            failures = []
            for task_item in task_items:
                try:
                    results[task_item] = task_fn(task_item)
                except Exception as exc:
                    failures.append((task_item, exc))
            return results, failures

        monkeypatch.setattr('amalgkit.sanity.run_tasks_with_optional_threads', fake_run_tasks)

        avail, unavail = check_quant_index(
            Args(),
            np.array(['Species alpha', 'Species beta']),
            str(output_dir),
        )

        assert observed['max_workers'] == 2
        assert avail == ['Species alpha', 'Species beta']
        assert unavail == []


def previous_summary_row(**overrides):
    return {'check': 'quant', 'status': 'ok', 'unavailable_count': 0, 'warning_count': 0, **overrides}


class TestSanityMain:
    def test_rejects_out_dir_file_path(self, tmp_path):
        out_path = tmp_path / 'out_path'
        out_path.write_text('not a directory')

        class Args:
            out_dir = str(out_path)
            metadata = 'metadata.tsv'
            all = False
            getfastq = False
            index = False
            quant = False

        with pytest.raises(NotADirectoryError, match='Output path exists but is not a directory'):
            sanity_main(Args())

    def test_rejects_sanity_output_file_path(self, tmp_path, monkeypatch):
        out_dir = tmp_path / 'out'
        out_dir.mkdir()
        (out_dir / 'sanity').write_text('not a directory')
        args = make_sanity_args(tmp_path, out_dir=str(out_dir))

        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'scientific_name': ['Sp1'],
            'run': ['SRR001'],
            'exclusion': ['no'],
        }))
        monkeypatch.setattr('amalgkit.sanity.load_metadata', lambda _args: metadata)

        with pytest.raises(NotADirectoryError, match='Sanity output path exists but is not a directory'):
            sanity_main(args)

    @pytest.mark.parametrize('check', [None, 'MeRgE ALL,,quant'])
    def test_runs_all_checks_and_writes_summary(self, tmp_path, monkeypatch, check):
        out_dir = tmp_path / 'out'
        out_dir.mkdir()
        args = make_sanity_args(tmp_path, out_dir=str(out_dir), check=check)
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'scientific_name': ['Sp1'],
            'run': ['SRR001'],
            'exclusion': ['no'],
        }))
        call_order = []

        monkeypatch.setattr('amalgkit.sanity.load_metadata', lambda _args: metadata)

        def fake_runner(check_name, target_type):
            def _runner(args, metadata, uni_species, sra_ids, output_dir, metadata_path):
                _ = (args, metadata, uni_species, sra_ids, metadata_path)
                call_order.append(check_name)
                return {
                    'check': check_name,
                    'target_type': target_type,
                    'checked_count': 1,
                    'available_count': 1,
                    'unavailable_count': 0,
                    'warning_count': 0,
                    'issue_count': 0,
                    'status': 'ok',
                    'scanned_path': str(tmp_path / check_name),
                    'missing_report_path': '',
                    'rerun_manifest_path': '',
                    'example_targets': '',
                }, []
            return _runner

        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_getfastq', fake_runner('getfastq', 'runs'))
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_index', fake_runner('index', 'species'))
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_quant', fake_runner('quant', 'runs'))
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_merge', fake_runner('merge', 'species'))
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_busco', fake_runner('busco', 'species'))
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_finalize', fake_runner('finalize', 'species'))

        sanity_main(args)

        assert call_order == ['getfastq', 'index', 'quant', 'merge', 'busco', 'finalize']
        summary_df = pandas.read_csv(out_dir / 'sanity' / 'sanity_summary.tsv', sep='\t')
        assert summary_df['check'].tolist() == ['getfastq', 'index', 'quant', 'merge', 'busco', 'finalize']
        assert summary_df['status'].tolist() == ['ok', 'ok', 'ok', 'ok', 'ok', 'ok']
        assert (out_dir / 'sanity' / 'sanity_issues.tsv').exists()
        with open(out_dir / 'sanity' / 'sanity_report.json', 'r', encoding='utf-8') as handle:
            report_payload = json.load(handle)
        assert report_payload['schema_version'] == 1
        assert 'generated_at' not in report_payload
        assert report_payload['requested_checks'] == ['getfastq', 'index', 'quant', 'merge', 'busco', 'finalize']

    def test_strict_mode_raises_after_writing_summary(self, tmp_path, monkeypatch):
        out_dir = tmp_path / 'out'
        out_dir.mkdir()
        args = make_sanity_args(tmp_path, out_dir=str(out_dir), quant=True, strict=True)
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'scientific_name': ['Sp1'],
            'run': ['SRR001'],
            'exclusion': ['no'],
        }))
        monkeypatch.setattr('amalgkit.sanity.load_metadata', lambda _args: metadata)

        with pytest.raises(
            AmalgkitExit,
            match=r'Sanity checks reported 1 error\(s\) and 0 warning\(s\) at strict_level=error\.',
        ):
            sanity_main(args)

        assert (out_dir / 'sanity' / 'SRA_IDs_without_quant.txt').exists()
        assert (out_dir / 'sanity' / 'rerun_quant_run_ids.txt').exists()
        summary_df = pandas.read_csv(out_dir / 'sanity' / 'sanity_summary.tsv', sep='\t')
        assert summary_df.loc[0, 'check'] == 'quant'
        assert int(summary_df.loc[0, 'unavailable_count']) == 1
        assert summary_df.loc[0, 'status'] == 'error'

    @pytest.fixture
    def comparison_run(self, tmp_path, monkeypatch, sample_metadata):
        output_dir = tmp_path / 'out' / 'sanity'
        output_dir.mkdir(parents=True)
        issues = []

        def run_quant(**kwargs):
            return _build_sanity_summary_row('quant', 'runs', ['0001'], issues, tmp_path), issues

        monkeypatch.setattr('amalgkit.sanity.load_metadata', lambda args: sample_metadata)
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_quant', run_quant)
        return make_sanity_args(tmp_path, quant=True, strict_level='warning'), output_dir, issues

    @pytest.mark.parametrize('previous', [
        b'{private-value', b'\xff', [], {}, {'summary': None}, {'summary': []}, {'summary': [None]},
        {'summary': [{'check': 'quant', 'status': 'ok', 'unavailable_count': 0}]},
        {'summary': [previous_summary_row(check=['quant'])]},
        {'summary': [previous_summary_row(check='unknown')]},
        {'summary': [previous_summary_row(), previous_summary_row(check=' quant ')]},
        {'summary': [previous_summary_row(status='private-value')]},
        *[{'summary': [previous_summary_row(status='error', unavailable_count=count)]}
          for count in ('private-value', '2', None, False, -1, 1.5, 10**400)],
    ])
    def test_unusable_previous_report_skips_only_comparison(self, comparison_run, capsys, previous):
        args, output_dir, _ = comparison_run
        report = output_dir / 'sanity_report.json'
        report.write_bytes(previous if isinstance(previous, bytes) else json.dumps(previous).encode())
        comparison = output_dir / 'sanity_comparison.tsv'
        comparison.write_text('old comparison')

        sanity_main(args)

        fresh = json.loads(report.read_text())
        assert fresh['comparison_path'] == ''
        assert fresh['issues'] == []
        assert fresh['summary'][0]['status'] == 'ok'
        assert comparison.read_text() == 'old comparison'
        captured = capsys.readouterr()
        assert str(report) in captured.err
        assert 'warning' in captured.err.lower() and 'comparison' in captured.err.lower()
        assert 'private-value' not in captured.err + captured.out
        assert 'comparison_path=' not in captured.out

    def test_strict_failure_replaces_bad_baseline_for_next_comparison(self, comparison_run):
        args, output_dir, issues = comparison_run
        report = output_dir / 'sanity_report.json'
        bad_row = previous_summary_row(check='merge', warning_count='invalid')
        report.write_text(json.dumps({'summary': [previous_summary_row(), bad_row]}))
        issues.extend([{'severity': 'error', 'target_id': '0001'}, {'severity': 'warning', 'target_id': '0001'}])

        with pytest.raises(AmalgkitExit, match=r'1 error\(s\) and 1 warning\(s\)') as exc:
            sanity_main(args)
        assert exc.value.exit_code == 1
        fresh = json.loads(report.read_text())
        assert fresh['comparison_path'] == ''
        assert fresh['issues'] == issues
        assert pandas.read_csv(fresh['summary_path'], sep='\t').loc[0, 'status'] == 'error'
        assert pandas.read_csv(fresh['issues_path'], sep='\t')['severity'].tolist() == ['error', 'warning']
        assert os.path.isfile(fresh['runtime_log_path'])
        comparison = output_dir / 'sanity_comparison.tsv'
        assert not comparison.exists()

        issues.clear()
        sanity_main(args)
        assert json.loads(report.read_text())['comparison_path'] == str(comparison)
        delta = pandas.read_csv(comparison, sep='\t')
        assert delta['check'].tolist() == ['quant']
        assert delta.loc[0, 'delta_unavailable_count'] == -1
        assert delta.loc[0, 'delta_warning_count'] == -1

    def test_first_run_is_quiet_and_comparison_write_errors_propagate(self, comparison_run, capsys):
        args, output_dir, _ = comparison_run
        sanity_main(args)
        assert capsys.readouterr().err == ''
        (output_dir / 'sanity_comparison.tsv').mkdir()
        with pytest.raises(IsADirectoryError, match='sanity_comparison.tsv'):
            sanity_main(args)

    @pytest.fixture
    def destination_run(self, tmp_path, monkeypatch):
        metadata = tmp_path / 'metadata.tsv'
        metadata.write_text('run\tscientific_name\n0001\tSp1\n')
        output_dir = tmp_path / 'out' / 'sanity'
        output_dir.mkdir(parents=True)
        (output_dir / 'sanity_summary.tsv').write_text('old summary')
        runner = Mock(return_value=(_build_sanity_summary_row('quant', 'runs', ['0001'], [], tmp_path), []))
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_quant', runner)
        return make_sanity_args(tmp_path, metadata=str(metadata), check='quant'), output_dir, runner

    @pytest.mark.parametrize('check', ['all,merg', 'merg,ALL'])
    def test_all_rejects_unknown_check_before_writes_or_dispatch(self, destination_run, monkeypatch, check):
        args, output_dir, runner = destination_run
        args.check = check
        for name in SANITY_CHECK_NAMES:
            monkeypatch.setattr(f'amalgkit.sanity.run_sanity_check_{name}', runner)

        with pytest.raises(ValueError, match='Unknown sanity check "merg"'):
            sanity_main(args)

        runner.assert_not_called()
        assert {p.name: p.read_text() for p in output_dir.iterdir()} == {'sanity_summary.tsv': 'old summary'}

    @pytest.mark.parametrize('filename', ['sanity_report.json', 'sanity_runtime.log', 'sanity_issues.tsv'])
    def test_output_link_rejected_before_read_or_replacement(self, destination_run, tmp_path, capsys, filename):
        args, output_dir, runner = destination_run
        target = tmp_path / 'target'
        target.write_text('invalid JSON')
        link = output_dir / filename
        link.symlink_to(target)

        with pytest.raises(ValueError, match=filename):
            sanity_main(args)

        assert (output_dir / 'sanity_summary.tsv').read_text() == 'old summary'
        assert link.is_symlink() and target.read_text() == 'invalid JSON'
        assert 'Skipping comparison' not in capsys.readouterr().err
        runner.assert_not_called()

    @pytest.mark.parametrize('filename', [
        'sanity_report.json', 'sanity_comparison.tsv', 'SRA_IDs_without_quant.txt',
        'rerun_quant_run_ids.txt', 'rerun_merge_species.txt',
    ])
    def test_non_file_blocks_all_selected_checks(self, destination_run, monkeypatch, filename):
        args, output_dir, runner = destination_run
        args.check = 'quant,merge'
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_merge', runner)
        if filename == 'sanity_comparison.tsv':
            (output_dir / 'sanity_report.json').write_text(json.dumps({'summary': [previous_summary_row()]}))
        (output_dir / filename).mkdir()

        with pytest.raises(IsADirectoryError, match=filename):
            sanity_main(args)

        assert (output_dir / 'sanity_summary.tsv').read_text() == 'old summary'
        runner.assert_not_called()

    @pytest.mark.parametrize('alias', ['direct', 'symlink', 'hardlink'])
    def test_output_cannot_replace_metadata(self, destination_run, tmp_path, alias):
        args, output_dir, runner = destination_run
        metadata = tmp_path / 'metadata.tsv'
        original = metadata.read_bytes()
        log = output_dir / 'sanity_runtime.log'
        if alias == 'hardlink':
            log.hardlink_to(metadata)
        else:
            metadata.rename(log)
            if alias == 'symlink':
                metadata.symlink_to(log)
            else:
                args.metadata = str(log)

        with pytest.raises(ValueError, match='metadata'):
            sanity_main(args)

        assert log.read_bytes() == original
        assert os.path.samefile(args.metadata, log)
        assert (output_dir / 'sanity_summary.tsv').read_text() == 'old summary'
        runner.assert_not_called()

    @pytest.mark.parametrize('invalid_report', [False, True])
    def test_unused_destinations_and_linked_input_are_allowed(self, destination_run, tmp_path, invalid_report):
        args, output_dir, runner = destination_run
        metadata = tmp_path / 'metadata.tsv'
        linked_input = tmp_path / 'input'
        linked_input.symlink_to(metadata)
        args.metadata = str(linked_input)
        report = output_dir / 'sanity_report.json'
        if invalid_report:
            report.write_text('invalid')
        comparison = output_dir / 'sanity_comparison.tsv'
        comparison.symlink_to(metadata)
        (output_dir / 'rerun_merge_species.txt').mkdir()

        sanity_main(args)

        runner.assert_called_once()
        assert (output_dir / 'sanity_summary.tsv').read_text() != 'old summary'
        assert json.loads(report.read_text())['comparison_path'] == ''
        assert comparison.is_symlink() and linked_input.is_symlink()
        assert metadata.read_text() == 'run\tscientific_name\n0001\tSp1\n'

    def test_species_filter_matches_whole_scientific_names(self, tmp_path):
        from amalgkit.main import build_main_parser

        metadata = tmp_path / 'metadata.tsv'
        metadata.write_text(
            'run\tscientific_name\texclusion\tis_sampled\n'
            'R1\tSample A\tno\tyes\n'
            'R2\tSample B\tno\tyes\n'
            'R3\tSample\tno\tyes\n'
            'R4\tA\tno\tyes\n'
            'R5\tSample A\texcluded\tyes\n'
            'R6\tSample B\tno\tno\n'
        )
        args = build_main_parser().parse_args([
            'sanity', '--out_dir', str(tmp_path), '--metadata', str(metadata),
            '--species', ' Sample B, , Sample A ,Sample B,',
            '--run', 'R1 R2,R3 R4 R5 R6', '--check', 'merge quant',
        ])
        sanity_main(args)

        report = json.loads((tmp_path / 'sanity' / 'sanity_report.json').read_text())
        assert report['species_filters'] == ['Sample B', 'Sample A']
        assert report['run_filters'] == ['R1', 'R2', 'R3', 'R4', 'R5', 'R6']
        assert report['requested_checks'] == ['merge', 'quant']
        assert {(issue['check'], issue['target_id']) for issue in report['issues']} == {
            ('merge', 'Sample A'), ('merge', 'Sample B'), ('quant', 'R1'), ('quant', 'R2'),
        }

    def test_run_filter_keeps_other_eligible_outputs_out_of_orphan_reports(self, tmp_path):
        metadata = tmp_path / 'metadata.tsv'
        metadata.write_text(
            'run\tscientific_name\tspecies_token\texclusion\tis_sampled\tplatform\tlib_layout\ttotal_spots\tspot_length\n'
            'R1\tSelected species\tpicked\tno\tyes\tILLUMINA\tsingle\t1\t4\n'
            '0001\tOther species\tother__tag\tno\tyes\n'
            'NA\tThird species\t\tno\tyes\n'
            'old\tExcluded\t\texcluded\tyes\n'
            'skip\tUnsampled\t\tno\tno\n'
            'bad\tInvalid\tbad/token\tno\tyes\n'
        )
        for check in ('getfastq', 'quant'):
            for run in ('0001', 'NA', '1', 'old', 'skip'):
                (tmp_path / check / run).mkdir(parents=True)
        for check in ('merge', 'busco', 'finalize'):
            for token in ('other__tag', 'Third_species', 'Other_species', 'Excluded', 'Unsampled'):
                (tmp_path / check / token).mkdir(parents=True)
        for name in ('other__tag_busco.tsv', 'Third_species_busco.tsv', 'unknown_busco.tsv'):
            (tmp_path / 'busco' / name).touch()
        index = tmp_path / 'index'
        index.mkdir()
        for name in ('other_tag.idx', 'other_tag.idx.amalgkit.ready.json', 'Third_species.ont-cdna.mmi',
                     'Third_species.sfi', 'Other_species.idx', 'unknown.idx', 'other_tag.txt'):
            (index / name).touch()

        args = make_sanity_args(tmp_path, out_dir=str(tmp_path), metadata=str(metadata), run='R1')
        sanity_main(args)
        report = json.loads((tmp_path / 'sanity' / 'sanity_report.json').read_text())
        assert {row['check'] for row in report['summary']} == set(SANITY_CHECK_NAMES)
        assert all(row['checked_count'] == row['unavailable_count'] == 1 for row in report['summary'])
        orphans = {(i['check'], i['target_id']) for i in report['issues'] if i['issue_type'] == 'orphan_output'}
        assert orphans == (
            {(check, run) for check in ('getfastq', 'quant') for run in ('1', 'old', 'skip')}
            | {(check, token) for check in ('merge', 'busco', 'finalize')
               for token in ('Other_species', 'Excluded', 'Unsampled')}
            | {('busco', 'unknown_busco.tsv'), ('index', 'Other_species.idx'),
               ('index', 'unknown.idx'), ('index', 'other_tag.txt')}
        )
        args.run = 'bad'
        with pytest.raises(ValueError, match='species_token'):
            sanity_main(args)

    def test_species_filter_strict_warning_ignores_unselected_busco_contents(self, tmp_path):
        metadata, _ = _setup_busco_global_manifest_workspace(tmp_path)
        with metadata.open('a') as handle:
            handle.write('NA\tSpecies B\tno\n')
        busco = tmp_path / 'busco'
        (busco / 'Species_A_busco.tsv').touch()
        (busco / 'busco_completeness.pdf').touch()
        (busco / 'Species_B').mkdir()
        (busco / 'Species_B_busco.tsv').touch()
        args = make_sanity_args(tmp_path, out_dir=str(tmp_path), metadata=str(metadata), check='busco',
                                species='Species A', strict_level='warning')
        sanity_main(args)
        report = json.loads((tmp_path / 'sanity' / 'sanity_report.json').read_text())
        assert report['issues'] == []
        assert report['summary'][0]['available_count'] == 1

        (busco / 'unknown').mkdir()
        with pytest.raises(AmalgkitExit, match=r'0 error\(s\) and 1 warning\(s\)'):
            sanity_main(args)

    def test_filtered_merge_checks_global_plots_without_reading_other_species(self, tmp_path):
        metadata = tmp_path / 'metadata.tsv'
        metadata.write_text('run\tscientific_name\texclusion\n0001\tSpecies A\tno\nNA\tSpecies B\tno\n')
        merge = tmp_path / 'merge'
        for token in ('Species_A', 'Species_B'):
            (merge / token).mkdir(parents=True)
        (merge / 'metadata.tsv').write_text(metadata.read_text())
        for suffix in ('eff_length', 'est_counts', 'tpm'):
            (merge / 'Species_A' / f'Species_A_{suffix}.tsv').write_text('target_id\t0001\nx\t1\n')
        (merge / 'Species_B' / 'Species_B_est_counts.tsv').touch()

        sanity_main(make_sanity_args(tmp_path, out_dir=str(tmp_path), metadata=str(metadata),
                                     check='merge', run='0001'))
        report = json.loads((tmp_path / 'sanity' / 'sanity_report.json').read_text())
        assert {(i['target_type'], i['target_id']) for i in report['issues']} == {
            ('global', 'merge_exclusion'), ('global', 'merge_mean_expression_boxplot'),
        }

    def test_check_and_filter_options_limit_selected_runners_and_write_comparison(self, tmp_path, monkeypatch):
        out_dir = tmp_path / 'out'
        output_dir = out_dir / 'sanity'
        output_dir.mkdir(parents=True)
        previous_payload = {
            'summary': [
                {
                    'check': 'quant',
                    'status': 'error',
                    'unavailable_count': 1,
                    'warning_count': 0,
                },
            ],
        }
        (output_dir / 'sanity_report.json').write_text(json.dumps(previous_payload), encoding='utf-8')
        args = make_sanity_args(
            tmp_path,
            out_dir=str(out_dir),
            check='quant,merge',
            run='SRR001',
            species='Sp1',
        )
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'scientific_name': ['Sp1', 'Sp2'],
            'run': ['SRR001', 'SRR002'],
            'exclusion': ['no', 'no'],
        }))
        observed = {}

        monkeypatch.setattr('amalgkit.sanity.load_metadata', lambda _args: metadata)

        def fake_quant(args, metadata, uni_species, sra_ids, output_dir, metadata_path):
            observed['quant'] = {
                'species': list(uni_species),
                'runs': list(sra_ids),
                'metadata_runs': metadata.df['run'].tolist(),
                'metadata_species': metadata.df['scientific_name'].tolist(),
            }
            return {
                'check': 'quant',
                'target_type': 'runs',
                'checked_count': 1,
                'available_count': 1,
                'unavailable_count': 0,
                'warning_count': 0,
                'issue_count': 0,
                'status': 'ok',
                'scanned_path': str(tmp_path / 'quant'),
                'missing_report_path': '',
                'rerun_manifest_path': '',
                'example_targets': '',
            }, []

        def fake_merge(args, metadata, uni_species, sra_ids, output_dir, metadata_path):
            observed['merge'] = {
                'species': list(uni_species),
                'runs': list(sra_ids),
            }
            return {
                'check': 'merge',
                'target_type': 'species',
                'checked_count': 1,
                'available_count': 1,
                'unavailable_count': 0,
                'warning_count': 0,
                'issue_count': 0,
                'status': 'ok',
                'scanned_path': str(tmp_path / 'merge'),
                'missing_report_path': '',
                'rerun_manifest_path': '',
                'example_targets': '',
            }, []

        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_quant', fake_quant)
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_merge', fake_merge)
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_getfastq', lambda *args, **kwargs: pytest.fail('getfastq should not run'))
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_index', lambda *args, **kwargs: pytest.fail('index should not run'))
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_busco', lambda *args, **kwargs: pytest.fail('busco should not run'))
        monkeypatch.setattr('amalgkit.sanity.run_sanity_check_finalize', lambda *args, **kwargs: pytest.fail('finalize should not run'))

        sanity_main(args)

        assert observed['quant']['species'] == ['Sp1']
        assert observed['quant']['runs'] == ['SRR001']
        assert observed['quant']['metadata_runs'] == ['SRR001']
        assert observed['quant']['metadata_species'] == ['Sp1']
        assert observed['merge']['species'] == ['Sp1']
        comparison_df = pandas.read_csv(output_dir / 'sanity_comparison.tsv', sep='\t')
        assert comparison_df['check'].tolist() == ['quant', 'merge']
        assert comparison_df.loc[0, 'delta_unavailable_count'] == -1
        with open(output_dir / 'sanity_report.json', 'r', encoding='utf-8') as handle:
            report_payload = json.load(handle)
        assert report_payload['run_filters'] == ['SRR001']
        assert report_payload['species_filters'] == ['Sp1']
        assert report_payload['requested_checks'] == ['quant', 'merge']

    def test_quant_runner_reports_invalid_content_orphans_and_rerun_manifest(self, tmp_path):
        out_dir = tmp_path / 'out'
        quant_dir = out_dir / 'quant'
        output_dir = out_dir / 'sanity'
        quant_dir.mkdir(parents=True)
        output_dir.mkdir(parents=True)
        metadata_path = tmp_path / 'metadata.tsv'
        metadata_path.write_text(
            'scientific_name\trun\texclusion\n'
            'Sp1\tSRR001\tno\n',
            encoding='utf-8',
        )
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'scientific_name': ['Sp1'],
            'run': ['SRR001'],
            'exclusion': ['no'],
        }))
        sra_dir = quant_dir / 'SRR001'
        sra_dir.mkdir()
        (sra_dir / 'SRR001_abundance.tsv').write_text('bad_column\nx\n', encoding='utf-8')
        (sra_dir / 'SRR001_run_info.json').write_text('{}', encoding='utf-8')
        orphan_dir = quant_dir / 'SRR999'
        orphan_dir.mkdir()
        (orphan_dir / 'SRR999_abundance.tsv').write_text('target_id\tlength\teff_length\test_counts\ttpm\nx\t1\t1\t1\t1\n', encoding='utf-8')
        (orphan_dir / 'SRR999_run_info.json').write_text('{"p_pseudoaligned": 10}', encoding='utf-8')
        args = make_sanity_args(tmp_path, out_dir=str(out_dir), quant=True)

        row, issues = run_sanity_check_quant(
            args=args,
            metadata=metadata,
            uni_species=np.array(['Sp1']),
            sra_ids=pandas.Series(['SRR001']),
            output_dir=str(output_dir),
            metadata_path=str(metadata_path),
        )

        assert row['status'] == 'error'
        assert row['unavailable_count'] == 1
        assert row['warning_count'] == 1
        assert os.path.exists(row['rerun_manifest_path'])
        with open(row['rerun_manifest_path'], 'r', encoding='utf-8') as handle:
            assert handle.read().strip() == 'SRR001'
        issue_types = {(issue['issue_type'], issue['target_id']) for issue in issues}
        assert ('invalid_content', 'SRR001') in issue_types
        assert ('orphan_output', 'SRR999') in issue_types


def test_run_sanity_check_merge_accepts_current_root_plot_filenames(tmp_path, monkeypatch):
    metadata_path = tmp_path / 'metadata.tsv'
    metadata_df = pandas.DataFrame({
        'run': ['RUN1'],
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
    })
    metadata_df.to_csv(metadata_path, sep='\t', index=False)
    merge_dir = tmp_path / 'merge'
    species_dir = merge_dir / 'Species_A'
    species_dir.mkdir(parents=True)
    pandas.DataFrame({'run': ['RUN1']}).to_csv(merge_dir / 'metadata.tsv', sep='\t', index=False)
    for suffix in ['eff_length.tsv', 'est_counts.tsv', 'tpm.tsv']:
        pandas.DataFrame({'target_id': ['g1'], 'RUN1': [1.0]}).to_csv(
            species_dir / f'Species_A_{suffix}',
            sep='\t',
            index=False,
        )
    for filename in [
        'merge_mapping_rate.pdf',
        'merge_total_spots.pdf',
        'merge_total_bases.pdf',
        'merge_library_layout.pdf',
        'merge_mean_expression_boxplot.pdf',
        'merge_fastp_duplication_rate_histogram.pdf',
        'merge_fastp_insert_size_peak_histogram.pdf',
        'merge_exclusion.pdf',
    ]:
        (merge_dir / filename).write_text('pdf', encoding='utf-8')
    args = make_sanity_args(tmp_path, out_dir=str(tmp_path), merge=True)
    metadata = Metadata.from_DataFrame(metadata_df)

    monkeypatch.setattr('amalgkit.sanity._is_stale_output', lambda *_args, **_kwargs: False)

    row, issues = run_sanity_check_merge(
        args=args,
        metadata=metadata,
        uni_species=np.array(['Species A']),
        sra_ids=pandas.Series(['RUN1']),
        output_dir=str(tmp_path / 'sanity'),
        metadata_path=str(metadata_path),
    )

    assert row['status'] == 'ok'
    assert issues == []


def test_run_sanity_check_merge_reports_missing_required_root_plots(tmp_path, monkeypatch):
    metadata_path = tmp_path / 'metadata.tsv'
    metadata_df = pandas.DataFrame({
        'run': ['RUN1'],
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
        'mapping_rate': [90.0],
        'total_spots': [100.0],
        'total_bases': [1000.0],
        'lib_layout': ['paired'],
        'fastp_duplication_rate': [5.0],
        'fastp_insert_size_peak': [250.0],
    })
    metadata_df.to_csv(metadata_path, sep='\t', index=False)
    merge_dir = tmp_path / 'merge'
    species_dir = merge_dir / 'Species_A'
    species_dir.mkdir(parents=True)
    metadata_df.to_csv(merge_dir / 'metadata.tsv', sep='\t', index=False)
    for suffix in ['eff_length.tsv', 'est_counts.tsv', 'tpm.tsv']:
        pandas.DataFrame({'target_id': ['g1'], 'RUN1': [1.0]}).to_csv(
            species_dir / f'Species_A_{suffix}',
            sep='\t',
            index=False,
        )
    args = make_sanity_args(tmp_path, out_dir=str(tmp_path), merge=True)
    metadata = Metadata.from_DataFrame(metadata_df)

    monkeypatch.setattr('amalgkit.sanity._is_stale_output', lambda *_args, **_kwargs: False)

    row, issues = run_sanity_check_merge(
        args=args,
        metadata=metadata,
        uni_species=np.array(['Species A']),
        sra_ids=pandas.Series(['RUN1']),
        output_dir=str(tmp_path / 'sanity'),
        metadata_path=str(metadata_path),
    )

    assert row['status'] == 'error'
    missing_targets = {
        issue['target_id']
        for issue in issues
        if issue['issue_type'] == 'missing_output' and issue['target_type'] == 'global'
    }
    assert {
        'merge_mapping_rate',
        'merge_total_spots',
        'merge_total_bases',
        'merge_library_layout',
        'merge_mean_expression_boxplot',
        'merge_fastp_duplication_rate_histogram',
        'merge_fastp_insert_size_peak_histogram',
        'merge_exclusion',
    }.issubset(missing_targets)


@pytest.mark.parametrize(
    ('check_name', 'runner_name', 'setup_workspace', 'expected_manifest_line'),
    [
        (
            'merge',
            'run_sanity_check_merge',
            lambda root: _setup_merge_global_manifest_workspace(root),
            'merge',
        ),
        (
            'busco',
            'run_sanity_check_busco',
            lambda root: _setup_busco_global_manifest_workspace(root),
            'busco_completeness',
        ),
        (
            'finalize',
            'run_sanity_check_finalize',
            lambda root: _setup_finalize_global_manifest_workspace(root),
            'finalize_exclusion',
        ),
    ],
)
def test_global_only_issue_writes_rerun_manifest(tmp_path, monkeypatch, check_name, runner_name, setup_workspace, expected_manifest_line):
    metadata_path, metadata = setup_workspace(tmp_path)
    args = make_sanity_args(tmp_path, out_dir=str(tmp_path), **{check_name: True})

    monkeypatch.setattr('amalgkit.sanity._is_stale_output', lambda *_args, **_kwargs: False)

    runner = {
        'run_sanity_check_merge': run_sanity_check_merge,
        'run_sanity_check_busco': run_sanity_check_busco,
        'run_sanity_check_finalize': run_sanity_check_finalize,
    }[runner_name]
    row, issues = runner(
        args=args,
        metadata=metadata,
        uni_species=np.array(['Species A']),
        sra_ids=pandas.Series(['RUN1']),
        output_dir=str(tmp_path / 'sanity'),
        metadata_path=str(metadata_path),
    )

    assert row['rerun_manifest_path'] != ''
    assert os.path.exists(row['rerun_manifest_path'])
    with open(row['rerun_manifest_path'], 'r', encoding='utf-8') as handle:
        assert handle.read().strip() == expected_manifest_line
    assert any(issue['target_id'] == expected_manifest_line for issue in issues)


def _setup_merge_global_manifest_workspace(root):
    metadata_path = root / 'metadata.tsv'
    metadata_df = pandas.DataFrame({
        'run': ['RUN1'],
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
    })
    metadata_df.to_csv(metadata_path, sep='\t', index=False)
    species_dir = root / 'merge' / 'Species_A'
    species_dir.mkdir(parents=True)
    for suffix in ['eff_length.tsv', 'est_counts.tsv', 'tpm.tsv']:
        pandas.DataFrame({'target_id': ['g1'], 'RUN1': [1.0]}).to_csv(
            species_dir / f'Species_A_{suffix}',
            sep='\t',
            index=False,
        )
    return metadata_path, Metadata.from_DataFrame(metadata_df)


def _setup_busco_global_manifest_workspace(root):
    metadata_path = root / 'metadata.tsv'
    metadata_df = pandas.DataFrame({
        'run': ['RUN1'],
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
    })
    metadata_df.to_csv(metadata_path, sep='\t', index=False)
    busco_dir = root / 'busco'
    busco_dir.mkdir()
    (busco_dir / 'Species_A').mkdir()
    (busco_dir / 'Species_A_busco.tsv').write_text(
        'BUSCO_1\tComplete\tseq1\t100\t100\turl\tdesc\n',
        encoding='utf-8',
    )
    return metadata_path, Metadata.from_DataFrame(metadata_df)


def _setup_finalize_global_manifest_workspace(root):
    metadata_path = root / 'metadata.tsv'
    metadata_df = pandas.DataFrame({
        'run': ['RUN1'],
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
    })
    metadata_df.to_csv(metadata_path, sep='\t', index=False)
    finalize_dir = root / 'finalize'
    species_dir = finalize_dir / 'Species_A'
    species_dir.mkdir(parents=True)
    pandas.DataFrame({'run': ['RUN1']}).to_csv(finalize_dir / 'metadata.tsv', sep='\t', index=False)
    pandas.DataFrame({'run': ['RUN1']}).to_csv(species_dir / 'Species_A_metadata.tsv', sep='\t', index=False)
    pandas.DataFrame({'target_id': ['g1'], 'RUN1': [1.0]}).to_csv(species_dir / 'Species_A_expression.tsv', sep='\t', index=False)
    pandas.DataFrame({'scientific_name': ['Species A']}).to_csv(species_dir / 'Species_A_batch_effect_summary.tsv', sep='\t', index=False)
    pandas.DataFrame({'scientific_name': ['Species A']}).to_csv(species_dir / 'Species_A_curation_final_summary.tsv', sep='\t', index=False)
    return metadata_path, Metadata.from_DataFrame(metadata_df)
def test_index_sanity_honors_explicit_species_token_and_ready_marker(tmp_path):
    index_dir = tmp_path / 'index'
    output_dir = tmp_path / 'sanity'
    index_dir.mkdir()
    output_dir.mkdir()
    index_path = index_dir / 'custom-token.idx'
    index_path.write_text('index', encoding='utf-8')
    stat_result = index_path.stat()
    marker_path = index_dir / 'custom-token.idx.amalgkit.ready.json'
    marker_path.write_text(
        json.dumps({
            'schema_version': 1,
            'backend': 'kallisto',
            'index_size': stat_result.st_size,
            'index_mtime_ns': stat_result.st_mtime_ns,
        }),
        encoding='utf-8',
    )
    metadata_path = tmp_path / 'metadata.tsv'
    metadata_path.write_text(
        'run\tscientific_name\tspecies_token\nR1\tSpecies A\tcustom-token\n',
        encoding='utf-8',
    )
    metadata = Metadata.from_DataFrame(pandas.DataFrame([{
        'run': 'R1',
        'scientific_name': 'Species A',
        'species_token': 'custom-token',
        'platform': 'ILLUMINA',
    }]))
    args = make_sanity_args(tmp_path, index_dir=str(index_dir))

    _row, issues = run_sanity_check_index(
        args=args,
        metadata=metadata,
        uni_species=['Species A'],
        sra_ids=['R1'],
        output_dir=str(output_dir),
        metadata_path=str(metadata_path),
    )

    assert not [issue for issue in issues if issue['severity'] == 'error']
    assert not [issue for issue in issues if issue['issue_type'] == 'orphan_output']


@pytest.mark.parametrize('layout,contents,expected', [
    ('single', ['@read\nACGT\n+\nIIII\n'], []),
    ('paired', ['@read\nACGT\n+\nIIII\n', '@read\nTGCA\n+\nIIII\n'], []),
    ('paired', ['@read\nACGT\n+\nIIII\n', None], ['missing_output']),
    ('single', ['@read\nACGT\n+\nI\n'], ['invalid_content']),
])
def test_getfastq_content_validates_real_fastq_components(tmp_path, monkeypatch, layout, contents, expected):
    from amalgkit import sanity
    run_dir = tmp_path / 'RUN1'
    run_dir.mkdir()
    monkeypatch.setattr(sanity, 'get_sra_stat', lambda *a: {'layout': layout})
    monkeypatch.setattr(sanity, 'get_newest_intermediate_file_extension', lambda *a, **kw: '.fastq')
    metadata_path = tmp_path / 'metadata.tsv'
    metadata_path.write_text('metadata')
    os.utime(metadata_path, (1, 1))
    for index, content in enumerate(contents, 1):
        if content is not None:
            name = 'RUN1' + ('_' + str(index) if layout == 'paired' else '') + '.fastq'
            (run_dir / name).write_text(content)
    issues = sanity._validate_getfastq_content(None, 'RUN1', str(tmp_path), str(metadata_path), {})
    assert [issue['issue_type'] for issue in issues] == expected
    assert all(issue['severity'] == 'error' and issue['target_id'] == 'RUN1' for issue in issues)
    if not expected:
        os.utime(metadata_path, (2_000_000_000, 2_000_000_000))
        stale = sanity._validate_getfastq_content(None, 'RUN1', str(tmp_path), str(metadata_path), {})
        assert len(stale) == len(contents)
        assert all(issue['issue_type'] == 'stale_output' and issue['severity'] == 'warning' for issue in stale)


@pytest.mark.parametrize('stage,expected', [('metadata', 'metadata_inconsistency'), ('extension', 'invalid_content')])
def test_getfastq_content_reports_resolution_failures(tmp_path, monkeypatch, stage, expected):
    from amalgkit import sanity
    def fail(*args, **kwargs):
        raise ValueError('broken input')
    monkeypatch.setattr(sanity, 'get_sra_stat', fail if stage == 'metadata' else lambda *a: {'layout': 'single'})
    monkeypatch.setattr(sanity, 'get_newest_intermediate_file_extension', fail)
    issues = sanity._validate_getfastq_content(None, 'RUN1', str(tmp_path), '', {})
    assert len(issues) == 1
    assert issues[0]['issue_type'] == expected
    assert 'broken input' in issues[0]['message']


@pytest.mark.parametrize('sentinel', [False, True])
def test_getfastq_content_requires_removal_sentinel(tmp_path, monkeypatch, sentinel):
    from amalgkit import sanity
    monkeypatch.setattr(sanity, 'get_sra_stat', lambda *a: {'layout': 'single'})
    monkeypatch.setattr(sanity, 'get_newest_intermediate_file_extension', lambda *a, **kw: '.safely_removed')
    files = {'RUN1': {'RUN1.fastq.safely_removed'} if sentinel else set()}
    issues = sanity._validate_getfastq_content(None, 'RUN1', str(tmp_path), '', files)
    if sentinel:
        assert issues == []
    else:
        assert len(issues) == 1
        assert issues[0]['issue_type'] == 'invalid_content'


def test_index_check_cli_resolves_each_selected_run(tmp_path):
    from amalgkit.main import build_main_parser

    metadata = tmp_path / 'metadata.tsv'
    metadata.write_text(
        'run\tscientific_name\tplatform\texclusion\n'
        '0001\tSpecies alpha\tILLUMINA\tno\n'
        'NA\tSpecies alpha\tOXFORD_NANOPORE\tno\n'
    )
    index_dir = tmp_path / 'indices'
    index_dir.mkdir()
    (index_dir / 'Species_alpha.idx').write_text('short')
    (index_dir / 'Species_alpha.pac-bio.mmi').write_text('another technology')
    parser = build_main_parser()

    def check(*options):
        args = parser.parse_args(['sanity', '--out_dir', str(tmp_path), '--metadata', str(metadata),
                                  '--index_dir', str(index_dir), '--check', 'index', *options])
        sanity_main(args)
        report = json.loads((tmp_path / 'sanity' / 'sanity_report.json').read_text())
        return [issue['issue_type'] for issue in report['issues'] if issue['severity'] == 'error']

    assert check('--run', '0001') == []
    assert check() == ['missing_output']
    assert check('--quant_backend', 'kallisto') == []
    (index_dir / 'Species_alpha.ont-cdna.mmi').write_text('long')
    assert check() == []
    alias = index_dir / 'Species__alpha.ont-cdna.mmi'
    alias.write_text('duplicate')
    assert check('--run', 'NA') == ['ambiguous_output']

    fasta_dir = tmp_path / 'references'
    fasta_dir.mkdir()
    (fasta_dir / 'Species_alpha.fa').write_text('>tx\nACGT\n')
    spearfish = ['--run', 'NA', '--oarfish_options=--mapper=spearfish', '--fasta_dir', str(fasta_dir)]
    assert check(*spearfish) == []
    (index_dir / 'Species_alpha.sfi').write_text('prebuilt')
    (index_dir / 'Species__alpha.sfi').write_text('duplicate')
    assert check(*spearfish) == ['ambiguous_output']
