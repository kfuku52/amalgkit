import numpy
import pandas
import pytest
import json
import os
import pathlib
from types import SimpleNamespace

from amalgkit.merge import (
    collect_valid_run_ids,
    generate_merge_plot_pdfs,
    merge_fastp_stats_into_metadata,
    merge_species_quant_tables,
    merge_main,
    scan_quant_abundance_paths,
)
from amalgkit.util import Metadata


def write_run_info_for_quant_tables(quant_dir):
    for abundance_path in quant_dir.rglob('*_abundance.tsv'):
        run_id = abundance_path.name.removesuffix('_abundance.tsv')
        (abundance_path.parent / f'{run_id}_run_info.json').write_text(
            json.dumps({'p_pseudoaligned': 85.0, 'quant_backend': 'kallisto', 'length_model': 'effective'}),
            encoding='utf-8',
        )


class TestMergeFastpStatsIntoMetadata:
    def test_collect_valid_run_ids_filters_missing_entries(self):
        run_ids = collect_valid_run_ids([numpy.nan, 'SRR001', ' SRR001 ', '', 'SRR002'])
        assert run_ids == ['SRR001', 'SRR002']

    def test_collect_valid_run_ids_rejects_unsafe_identifier(self):
        with pytest.raises(ValueError, match='run ID'):
            collect_valid_run_ids(['../escape'])

    def test_merges_fastp_stats_tsv(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': ['SRR001', 'SRR002'],
            'scientific_name': ['sp1', 'sp1'],
            'exclusion': ['no', 'no'],
        }))
        srr001_dir = tmp_path / 'getfastq' / 'SRR001'
        srr001_dir.mkdir(parents=True)
        pandas.DataFrame([{
            'run': 'SRR001',
            'fastp_duplication_rate': 12.5,
            'fastp_insert_size_peak': 250.0,
        }]).to_csv(srr001_dir / 'fastp_stats.tsv', sep='\t', index=False)

        metadata = merge_fastp_stats_into_metadata(metadata, str(tmp_path))

        assert metadata.df.loc[0, 'fastp_duplication_rate'] == 12.5
        assert metadata.df.loc[0, 'fastp_insert_size_peak'] == 250.0
        assert numpy.isnan(metadata.df.loc[1, 'fastp_duplication_rate'])
        assert numpy.isnan(metadata.df.loc[1, 'fastp_insert_size_peak'])

    def test_merges_getfastq_stage_stats_tsv(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': ['SRR001'],
            'scientific_name': ['sp1'],
            'exclusion': ['no'],
        }))
        srr001_dir = tmp_path / 'getfastq' / 'SRR001'
        srr001_dir.mkdir(parents=True)
        pandas.DataFrame([{
            'run': 'SRR001',
            'num_dumped': 10,
            'num_rejected': 3,
            'num_written': 7,
            'bp_dumped': 1000,
            'bp_rejected': 300,
            'bp_written': 700,
            'bp_discarded': 500,
            'sec_sra_download': 0.5,
            'sec_fasterq_dump': 1.5,
            'sec_fastp': 2.5,
            'sec_rrna_filter': 3.5,
            'sec_rrna_search': 3.0,
            'sec_rrna_rewrite': 0.5,
            'sec_contam_filter': 4.5,
            'sec_ete_taxonomy': 1.25,
            'fastp_duplication_rate': 12.5,
            'fastp_insert_size_peak': 250.0,
            'percent_fastp_filtered': 14.2857,
            'percent_rrna_filtered': 16.6667,
            'percent_contam_filtered': 10.0,
        }]).to_csv(srr001_dir / 'getfastq_stats.tsv', sep='\t', index=False)

        metadata = merge_fastp_stats_into_metadata(metadata, str(tmp_path))

        assert metadata.df.loc[0, 'num_dumped'] == 10
        assert metadata.df.loc[0, 'num_rejected'] == 3
        assert metadata.df.loc[0, 'bp_dumped'] == 1000
        assert metadata.df.loc[0, 'bp_rejected'] == 300
        assert metadata.df.loc[0, 'bp_discarded'] == 500
        assert metadata.df.loc[0, 'sec_sra_download'] == 0.5
        assert metadata.df.loc[0, 'sec_fasterq_dump'] == 1.5
        assert metadata.df.loc[0, 'sec_fastp'] == 2.5
        assert metadata.df.loc[0, 'sec_rrna_filter'] == 3.5
        assert metadata.df.loc[0, 'sec_rrna_search'] == 3.0
        assert metadata.df.loc[0, 'sec_rrna_rewrite'] == 0.5
        assert metadata.df.loc[0, 'sec_contam_filter'] == 4.5
        assert metadata.df.loc[0, 'sec_ete_taxonomy'] == 1.25
        assert metadata.df.loc[0, 'fastp_duplication_rate'] == 12.5
        assert metadata.df.loc[0, 'fastp_insert_size_peak'] == 250.0
        assert metadata.df.loc[0, 'percent_fastp_filtered'] == pytest.approx(14.2857)
        assert metadata.df.loc[0, 'percent_rrna_filtered'] == pytest.approx(16.6667)
        assert metadata.df.loc[0, 'percent_contam_filtered'] == pytest.approx(10.0)

    def test_reimport_stats_from_saved_metadata(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({'run': ['R1', 'R2'], 'bp_dumped': ['8', '7']}))
        directory = tmp_path / 'getfastq' / 'R1'
        directory.mkdir(parents=True)
        (directory / 'getfastq_stats.tsv').write_text('run\tbp_dumped\nR1\t12\n')
        merge_fastp_stats_into_metadata(metadata, str(tmp_path), max_workers=1)
        assert pandas.to_numeric(metadata.df['bp_dumped']).tolist() == [12, 7]

    def test_skips_stats_with_duplicate_run_header(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({'run': ['R1'], 'bp_dumped': [8]}))
        directory = tmp_path / 'getfastq' / 'R1'
        directory.mkdir(parents=True)
        (directory / 'getfastq_stats.tsv').write_text('run\trun\tbp_dumped\nR1\tR2\t12\n')

        with pytest.warns(UserWarning, match='Skipping .*duplicate.*run'):
            merge_fastp_stats_into_metadata(metadata, str(tmp_path), max_workers=1)
        assert metadata.df.loc[0, 'bp_dumped'] == 8

    def test_only_imports_stats_for_the_requested_lexical_run(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({'run': ['0001', 'NA']}))
        for run in metadata.df['run']:
            directory = tmp_path / 'getfastq' / run
            directory.mkdir(parents=True)
            (directory / 'getfastq_stats.tsv').write_text('run\tbp_dumped\n1\t1000\n0001\t7\n')
        with pytest.warns(UserWarning, match='Run identity mismatch'):
            merge_fastp_stats_into_metadata(metadata, str(tmp_path), max_workers=1)
        assert metadata.df.loc[0, 'bp_dumped'] == 7
        assert pandas.isna(metadata.df.loc[1, 'bp_dumped'])

    def test_rejects_metadata_without_run_column(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'scientific_name': ['sp1'],
            'exclusion': ['no'],
        }))
        metadata.df = metadata.df.drop(columns=['run'])

        with pytest.raises(ValueError, match='Missing required metadata column\\(s\\) for merge fastp stats: run'):
            merge_fastp_stats_into_metadata(metadata, str(tmp_path))

    def test_avoids_getfastq_root_scandir(self, tmp_path, monkeypatch):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': ['SRR001'],
            'scientific_name': ['sp1'],
            'exclusion': ['no'],
        }))
        srr001_dir = tmp_path / 'getfastq' / 'SRR001'
        srr001_dir.mkdir(parents=True)
        pandas.DataFrame([{
            'run': 'SRR001',
            'fastp_duplication_rate': 10.0,
            'fastp_insert_size_peak': 111.0,
        }]).to_csv(srr001_dir / 'fastp_stats.tsv', sep='\t', index=False)
        getfastq_root = os.path.realpath(str(tmp_path / 'getfastq'))
        real_scandir = os.scandir

        def fail_on_root_scandir(path):
            if os.path.realpath(path) == getfastq_root:
                raise AssertionError('merge_fastp_stats_into_metadata should not scan getfastq root.')
            return real_scandir(path)

        monkeypatch.setattr('amalgkit.merge.os.scandir', fail_on_root_scandir)

        metadata = merge_fastp_stats_into_metadata(metadata, str(tmp_path))

        assert metadata.df.loc[0, 'fastp_duplication_rate'] == 10.0
        assert metadata.df.loc[0, 'fastp_insert_size_peak'] == 111.0

    def test_adds_columns_when_getfastq_dir_missing(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': ['SRR001'],
            'scientific_name': ['sp1'],
            'exclusion': ['no'],
        }))

        metadata = merge_fastp_stats_into_metadata(metadata, str(tmp_path))

        assert 'fastp_duplication_rate' in metadata.df.columns
        assert 'fastp_insert_size_peak' in metadata.df.columns
        assert 'num_rejected' in metadata.df.columns
        assert 'bp_rejected' in metadata.df.columns
        assert 'sec_sra_download' in metadata.df.columns
        assert 'sec_fasterq_dump' in metadata.df.columns
        assert 'sec_fastp' in metadata.df.columns
        assert 'sec_rrna_search' in metadata.df.columns
        assert 'sec_rrna_rewrite' in metadata.df.columns
        assert 'sec_ete_taxonomy' in metadata.df.columns
        assert 'percent_fastp_filtered' in metadata.df.columns
        assert 'percent_rrna_filtered' in metadata.df.columns
        assert 'percent_contam_filtered' in metadata.df.columns
        assert numpy.isnan(metadata.df.loc[0, 'fastp_duplication_rate'])
        assert numpy.isnan(metadata.df.loc[0, 'fastp_insert_size_peak'])
        assert numpy.isnan(metadata.df.loc[0, 'sec_sra_download'])
        assert numpy.isnan(metadata.df.loc[0, 'sec_fasterq_dump'])
        assert numpy.isnan(metadata.df.loc[0, 'sec_fastp'])
        assert numpy.isnan(metadata.df.loc[0, 'sec_rrna_search'])
        assert numpy.isnan(metadata.df.loc[0, 'sec_rrna_rewrite'])
        assert numpy.isnan(metadata.df.loc[0, 'sec_ete_taxonomy'])
        assert numpy.isnan(metadata.df.loc[0, 'percent_fastp_filtered'])
        assert numpy.isnan(metadata.df.loc[0, 'percent_rrna_filtered'])
        assert numpy.isnan(metadata.df.loc[0, 'percent_contam_filtered'])

    def test_rejects_getfastq_file_path(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': ['SRR001'],
            'scientific_name': ['sp1'],
            'exclusion': ['no'],
        }))
        (tmp_path / 'getfastq').write_text('not a directory')

        with pytest.raises(NotADirectoryError, match='getfastq path exists but is not a directory'):
            merge_fastp_stats_into_metadata(metadata, str(tmp_path))

    def test_rejects_symbolic_link_getfastq_run_directory(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': ['SRR001'],
            'scientific_name': ['sp1'],
            'exclusion': ['no'],
        }))
        getfastq_dir = tmp_path / 'getfastq'
        getfastq_dir.mkdir()
        outside = tmp_path / 'outside'
        outside.mkdir()
        pandas.DataFrame([{
            'run': 'SRR001',
            'fastp_duplication_rate': 99,
        }]).to_csv(outside / 'fastp_stats.tsv', sep='\t', index=False)
        (getfastq_dir / 'SRR001').symlink_to(outside, target_is_directory=True)

        with pytest.raises(ValueError, match='symbolic-link run ID'):
            merge_fastp_stats_into_metadata(metadata, str(tmp_path))

    def test_keeps_nan_when_column_missing_in_tsv(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': ['SRR001'],
            'scientific_name': ['sp1'],
            'exclusion': ['no'],
        }))
        srr001_dir = tmp_path / 'getfastq' / 'SRR001'
        srr001_dir.mkdir(parents=True)
        pandas.DataFrame([{
            'run': 'SRR001',
            'fastp_duplication_rate': 44.0,
        }]).to_csv(srr001_dir / 'fastp_stats.tsv', sep='\t', index=False)

        metadata = merge_fastp_stats_into_metadata(metadata, str(tmp_path))

        assert metadata.df.loc[0, 'fastp_duplication_rate'] == 44.0
        assert numpy.isnan(metadata.df.loc[0, 'fastp_insert_size_peak'])

    def test_ignores_non_directory_entries_in_getfastq_root(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': ['SRR001'],
            'scientific_name': ['sp1'],
            'exclusion': ['no'],
        }))
        getfastq_root = tmp_path / 'getfastq'
        getfastq_root.mkdir(parents=True)
        (getfastq_root / 'SRR001').write_text('not a directory')

        metadata = merge_fastp_stats_into_metadata(metadata, str(tmp_path))

        assert numpy.isnan(metadata.df.loc[0, 'fastp_duplication_rate'])
        assert numpy.isnan(metadata.df.loc[0, 'fastp_insert_size_peak'])

    def test_ignores_directory_named_fastp_stats_file(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': ['SRR001'],
            'scientific_name': ['sp1'],
            'exclusion': ['no'],
        }))
        srr001_dir = tmp_path / 'getfastq' / 'SRR001'
        srr001_dir.mkdir(parents=True)
        (srr001_dir / 'fastp_stats.tsv').mkdir()

        metadata = merge_fastp_stats_into_metadata(metadata, str(tmp_path))

        assert numpy.isnan(metadata.df.loc[0, 'fastp_duplication_rate'])
        assert numpy.isnan(metadata.df.loc[0, 'fastp_insert_size_peak'])

    def test_ignores_missing_run_ids_while_merging_fastp_stats(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': [numpy.nan, 'SRR001'],
            'scientific_name': ['sp1', 'sp1'],
            'exclusion': ['no', 'no'],
        }))
        srr001_dir = tmp_path / 'getfastq' / 'SRR001'
        srr001_dir.mkdir(parents=True)
        pandas.DataFrame([{
            'run': 'SRR001',
            'fastp_duplication_rate': 22.5,
            'fastp_insert_size_peak': 180.0,
        }]).to_csv(srr001_dir / 'fastp_stats.tsv', sep='\t', index=False)

        metadata = merge_fastp_stats_into_metadata(metadata, str(tmp_path))

        assert metadata.df.loc[1, 'fastp_duplication_rate'] == 22.5
        assert metadata.df.loc[1, 'fastp_insert_size_peak'] == 180.0

    def test_merges_fastp_stats_for_duplicate_run_rows(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': ['SRR001', 'SRR001'],
            'scientific_name': ['sp1', 'sp1'],
            'exclusion': ['no', 'no'],
        }))
        srr001_dir = tmp_path / 'getfastq' / 'SRR001'
        srr001_dir.mkdir(parents=True)
        pandas.DataFrame([{
            'run': 'SRR001',
            'fastp_duplication_rate': 7.5,
            'fastp_insert_size_peak': 175.0,
        }]).to_csv(srr001_dir / 'fastp_stats.tsv', sep='\t', index=False)

        metadata = merge_fastp_stats_into_metadata(metadata, str(tmp_path))

        assert metadata.df['fastp_duplication_rate'].tolist() == [7.5, 7.5]
        assert metadata.df['fastp_insert_size_peak'].tolist() == [175.0, 175.0]

    def test_merges_fastp_stats_for_whitespace_run_ids(self, tmp_path):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': [' SRR001 '],
            'scientific_name': ['sp1'],
            'exclusion': ['no'],
        }))
        srr001_dir = tmp_path / 'getfastq' / 'SRR001'
        srr001_dir.mkdir(parents=True)
        pandas.DataFrame([{
            'run': 'SRR001',
            'fastp_duplication_rate': 19.0,
            'fastp_insert_size_peak': 210.0,
        }]).to_csv(srr001_dir / 'fastp_stats.tsv', sep='\t', index=False)

        metadata = merge_fastp_stats_into_metadata(metadata, str(tmp_path))
        assert metadata.df.loc[0, 'fastp_duplication_rate'] == 19.0
        assert metadata.df.loc[0, 'fastp_insert_size_peak'] == 210.0

    def test_respects_max_workers_override(self, tmp_path, monkeypatch):
        metadata = Metadata.from_DataFrame(pandas.DataFrame({
            'run': ['SRR001', 'SRR002'],
            'scientific_name': ['sp1', 'sp1'],
            'exclusion': ['no', 'no'],
        }))
        for run_id in ['SRR001', 'SRR002']:
            run_dir = tmp_path / 'getfastq' / run_id
            run_dir.mkdir(parents=True)
            pandas.DataFrame([{
                'run': run_id,
                'fastp_duplication_rate': 1.0,
                'fastp_insert_size_peak': 100.0,
            }]).to_csv(run_dir / 'fastp_stats.tsv', sep='\t', index=False)
        observed = {}

        def fake_run_tasks(task_items, task_fn, max_workers):
            observed['max_workers'] = max_workers
            return {}, []

        monkeypatch.setattr('amalgkit.merge.run_tasks_with_optional_threads', fake_run_tasks)
        merge_fastp_stats_into_metadata(metadata, str(tmp_path), max_workers=1)
        assert observed['max_workers'] == 1


@pytest.mark.parametrize('extra_column', [False, True], ids=['exact-header', 'extra-column'])
def test_merge_species_quant_tables_single_pass_reads(tmp_path, monkeypatch, extra_column):
    quant_dir = tmp_path / 'quant'
    merge_dir = tmp_path / 'merge'
    (quant_dir / 'SRR001').mkdir(parents=True)
    (quant_dir / 'SRR002').mkdir(parents=True)
    selected = ['target_id', 'length', 'eff_length', 'est_counts', 'tpm']
    read_calls = {}
    for run, base in [('SRR001', 1.0), ('SRR002', 10.0)]:
        path = quant_dir / run / f'{run}_abundance.tsv'
        read_calls[path] = []
        table = pandas.DataFrame({
            'target_id': ['0001', 'NA'],
            'length': 100.0,
            'eff_length': [base + 0.1, base + 0.2],
            'est_counts': [base + 0.3, base + 0.4],
            'tpm': [base + 0.5, base + 0.6],
        })
        if extra_column:
            table.insert(1, 'note', 'quoted\ttext')
        table.to_csv(path, sep='\t', index=False)

    write_run_info_for_quant_tables(quant_dir)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001', 'SRR002'],
        'scientific_name': ['Species A', 'Species A'],
        'exclusion': ['no', 'no'],
    }))

    original_read_csv = pandas.read_csv

    def counting_read_csv(path, *args, **kwargs):
        frame = original_read_csv(path, *args, **kwargs)
        if str(path).endswith('_abundance.tsv'):
            read_calls[pathlib.Path(path)].append((kwargs, frame.columns.tolist()))
        return frame

    monkeypatch.setattr('amalgkit.merge.pandas.read_csv', counting_read_csv)
    n = merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))
    assert n == 2
    for calls in read_calls.values():
        assert len(calls) == 2
        (preview, _), (data, columns) = calls
        assert preview['sep'] == '\t'
        assert preview['header'] is None
        assert preview['nrows'] == 1
        assert preview.get('usecols') is None
        assert data.get('nrows') is None
        assert columns == selected
        if extra_column:
            assert data['usecols'] == selected
        else:
            assert data.get('usecols') is None
    assert (merge_dir / 'Species_A' / 'Species_A_eff_length.tsv').exists()
    assert (merge_dir / 'Species_A' / 'Species_A_est_counts.tsv').exists()
    assert (merge_dir / 'Species_A' / 'Species_A_tpm.tsv').exists()
    eff = pandas.read_csv(merge_dir / 'Species_A' / 'Species_A_eff_length.tsv', sep='\t', keep_default_na=False)
    assert list(eff.columns) == ['target_id', 'SRR001', 'SRR002']
    assert eff['target_id'].tolist() == ['0001', 'NA']


@pytest.mark.parametrize('species_name', ['Species A/B', '日本語'])
def test_merge_species_quant_tables_honors_explicit_species_token(tmp_path, species_name):
    quant_dir = tmp_path / 'quant'
    run_dir = quant_dir / 'SRR001'
    run_dir.mkdir(parents=True)
    pandas.DataFrame({
        'target_id': ['tx1'],
        'length': 100.0,
        'eff_length': [100.0],
        'est_counts': [3.0],
        'tpm': [1e6],
    }).to_csv(run_dir / 'SRR001_abundance.tsv', sep='\t', index=False)
    write_run_info_for_quant_tables(quant_dir)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001'],
        'scientific_name': [species_name],
        'species_token': ['Species_custom'],
        'exclusion': ['no'],
    }))

    assert merge_species_quant_tables(species_name, metadata, str(quant_dir), str(tmp_path / 'merge')) == 1
    result = pandas.read_csv(tmp_path / 'merge' / 'Species_custom' / 'Species_custom_est_counts.tsv', sep='\t')
    assert result.to_dict('list') == {'target_id': ['tx1'], 'SRR001': [3.0]}


def test_merge_species_quant_tables_rejects_unsafe_species_token(tmp_path):
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001'],
        'scientific_name': ['../escape'],
        'exclusion': ['no'],
    }))

    with pytest.raises(ValueError, match='merge token'):
        merge_species_quant_tables(
            '../escape',
            metadata,
            str(tmp_path / 'quant'),
            str(tmp_path / 'merge'),
        )

    assert not (tmp_path / 'escape').exists()


def test_merge_species_quant_tables_parallel_reads(tmp_path, monkeypatch):
    quant_dir = tmp_path / 'quant'
    merge_dir = tmp_path / 'merge'
    (quant_dir / 'SRR001').mkdir(parents=True)
    (quant_dir / 'SRR002').mkdir(parents=True)
    for run, base in [('SRR001', 1.0), ('SRR002', 10.0)]:
        pandas.DataFrame({
            'target_id': ['tx1', 'tx2'],
            'length': 100.0,
            'eff_length': [base + 0.1, base + 0.2],
            'est_counts': [base + 0.3, base + 0.4],
            'tpm': [base + 0.5, base + 0.6],
        }).to_csv(quant_dir / run / f'{run}_abundance.tsv', sep='\t', index=False)

    write_run_info_for_quant_tables(quant_dir)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001', 'SRR002'],
        'scientific_name': ['Species A', 'Species A'],
        'exclusion': ['no', 'no'],
    }))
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

    monkeypatch.setattr('amalgkit.merge.run_tasks_with_optional_threads', fake_run_tasks)
    n = merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))

    assert n == 2
    assert observed['max_workers'] == 1
    assert (merge_dir / 'Species_A' / 'Species_A_tpm.tsv').exists()


@pytest.mark.parametrize('second_ids, second_counts, error', [
    (['tx2', 'tx1'], [10.3, 10.4], 'Mismatched target_id rows across quant files'),
    (['tx1', ' tx1 '], [10.3, 10.4], 'duplicate target_id values: tx1'),
    (['tx1', ''], [10.3, 10.4], 'missing target_id values'),
    (['tx1', 'tx2'], [10.3, -1.0], 'negative values in "est_counts"'),
])
def test_merge_species_quant_tables_checks_later_table(tmp_path, second_ids, second_counts, error):
    quant_dir = tmp_path / 'quant'
    merge_dir = tmp_path / 'merge'
    (quant_dir / 'SRR001').mkdir(parents=True)
    (quant_dir / 'SRR002').mkdir(parents=True)
    pandas.DataFrame({
        'target_id': ['tx1', 'tx2'],
        'length': 100.0,
        'eff_length': [1.1, 1.2],
        'est_counts': [1.3, 1.4],
        'tpm': [1.5, 1.6],
    }).to_csv(quant_dir / 'SRR001' / 'SRR001_abundance.tsv', sep='\t', index=False)
    pandas.DataFrame({
        'target_id': second_ids,
        'length': 100.0,
        'eff_length': [10.1, 10.2],
        'est_counts': second_counts,
        'tpm': [10.5, 10.6],
    }).to_csv(quant_dir / 'SRR002' / 'SRR002_abundance.tsv', sep='\t', index=False)

    write_run_info_for_quant_tables(quant_dir)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001', 'SRR002'],
        'scientific_name': ['Species A', 'Species A'],
        'exclusion': ['no', 'no'],
    }))

    with pytest.raises(ValueError, match=error):
        merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))


def test_merge_species_quant_tables_rejects_duplicate_measurement_header(tmp_path):
    quant_dir = tmp_path / 'quant'
    merge_dir = tmp_path / 'merge'
    path = quant_dir / 'SRR001' / 'SRR001_abundance.tsv'
    path.parent.mkdir(parents=True)
    path.write_text(
        'target_id\tlength\teff_length\test_counts\ttpm\test_counts\n'
        'tx1\t1000\t900\t4.5\t750000\t99\n'
        'tx2\t1000\t900\t1.5\t250000\t42\n',
        encoding='utf-8',
    )
    write_run_info_for_quant_tables(quant_dir)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001'], 'scientific_name': ['Species A'], 'exclusion': ['no'],
    }))

    with pytest.raises(ValueError, match=r'run SRR001.*duplicate.*est_counts') as exc:
        merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))

    assert str(path) in str(exc.value)
    assert not list(merge_dir.rglob('*.tsv'))


@pytest.mark.integration
def test_merge_rejects_implicit_index_even_when_target_ids_match(tmp_path):
    quant_dir = tmp_path / 'quant'
    for run, prefix in [('R1', ''), ('R2', '0\t')]:
        path = quant_dir / run / f'{run}_abundance.tsv'
        path.parent.mkdir(parents=True)
        path.write_text(
            'target_id\tlength\teff_length\test_counts\ttpm\tnote\n'
            f'{prefix}0001\t1000\t900\t4.5\t750000\t"extra\ttext"\n',
            encoding='utf-8',
        )
    write_run_info_for_quant_tables(quant_dir)
    metadata = tmp_path / 'metadata.tsv'
    metadata.write_text('run\tscientific_name\texclusion\nR1\tSpecies A\tno\nR2\tSpecies A\tno\n')
    merge_dir = tmp_path / 'merge'
    (merge_dir / 'Species_A').mkdir(parents=True)
    prior = {
        merge_dir / 'metadata.tsv': 'previous metadata',
        merge_dir / 'Species_A' / 'Species_A_est_counts.tsv': 'previous counts',
    }
    for path, content in prior.items():
        path.write_text(content)

    args = SimpleNamespace(out_dir=str(tmp_path), metadata=str(metadata), internal_jobs=1)
    with pytest.raises(ValueError, match='run R2.*more fields than its header') as exc:
        merge_main(args)

    assert str(quant_dir / 'R2' / 'R2_abundance.tsv') in str(exc.value)
    assert {p: p.read_text() for p in merge_dir.rglob('*') if p.is_file()} == prior


def test_merge_species_quant_tables_reports_run_when_required_column_missing(tmp_path):
    quant_dir = tmp_path / 'quant'
    merge_dir = tmp_path / 'merge'
    (quant_dir / 'SRR001').mkdir(parents=True)
    pandas.DataFrame({
        'target_id': ['tx1', 'tx2'],
        'length': 100.0,
        'eff_length': [1.1, 1.2],
        'est_counts': [1.3, 1.4],
        # tpm column intentionally missing
    }).to_csv(quant_dir / 'SRR001' / 'SRR001_abundance.tsv', sep='\t', index=False)

    write_run_info_for_quant_tables(quant_dir)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001'],
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
    }))

    with pytest.raises(ValueError, match=r'Failed to read quant output table for run SRR001'):
        merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))


def test_merge_species_quant_tables_ignores_missing_run_ids(tmp_path):
    quant_dir = tmp_path / 'quant'
    merge_dir = tmp_path / 'merge'
    (quant_dir / 'SRR001').mkdir(parents=True)
    pandas.DataFrame({
        'target_id': ['tx1', 'tx2'],
        'length': 100.0,
        'eff_length': [1.1, 1.2],
        'est_counts': [1.3, 1.4],
        'tpm': [1.5, 1.6],
    }).to_csv(quant_dir / 'SRR001' / 'SRR001_abundance.tsv', sep='\t', index=False)

    write_run_info_for_quant_tables(quant_dir)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001', numpy.nan, ''],
        'scientific_name': ['Species A', 'Species A', 'Species A'],
        'exclusion': ['no', 'no', 'no'],
    }))

    n = merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))

    assert n == 1
    eff = pandas.read_csv(merge_dir / 'Species_A' / 'Species_A_eff_length.tsv', sep='\t')
    assert list(eff.columns) == ['target_id', 'SRR001']


def test_merge_species_quant_tables_handles_whitespace_species_and_exclusion(tmp_path):
    quant_dir = tmp_path / 'quant'
    merge_dir = tmp_path / 'merge'
    (quant_dir / 'SRR001').mkdir(parents=True)
    pandas.DataFrame({
        'target_id': ['tx1', 'tx2'],
        'length': 100.0,
        'eff_length': [1.1, 1.2],
        'est_counts': [1.3, 1.4],
        'tpm': [1.5, 1.6],
    }).to_csv(quant_dir / 'SRR001' / 'SRR001_abundance.tsv', sep='\t', index=False)

    write_run_info_for_quant_tables(quant_dir)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001'],
        'scientific_name': [' Species A '],
        'exclusion': [' no '],
    }))

    n = merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))

    assert n == 1
    eff = pandas.read_csv(merge_dir / 'Species_A' / 'Species_A_eff_length.tsv', sep='\t')
    assert list(eff.columns) == ['target_id', 'SRR001']


@pytest.mark.parametrize('exclusion,sampled,expected', [
    (['no', 'yes'], None, ['SRR001']),
    (['no', 'no'], [' Yes ', ' NO '], ['SRR001']),
    (['no', 'no'], ['yes', ''], ['SRR001']),
    (['no', 'no'], ['', ''], ['SRR001', 'SRR002']),
    (['no', 'no'], ['yes', 'typo'], None),
])
def test_merge_species_quant_tables_respects_selection(tmp_path, exclusion, sampled, expected):
    quant_dir = tmp_path / 'quant'
    merge_dir = tmp_path / 'merge'
    for run_id, base in [('SRR001', 1.0), ('SRR002', 10.0)]:
        run_dir = quant_dir / run_id
        run_dir.mkdir(parents=True)
        pandas.DataFrame({
            'target_id': ['tx1', 'tx2'],
            'length': 100.0,
            'eff_length': [base + 0.1, base + 0.2],
            'est_counts': [base + 0.3, base + 0.4],
            'tpm': [base + 0.5, base + 0.6],
        }).to_csv(run_dir / f'{run_id}_abundance.tsv', sep='\t', index=False)

    write_run_info_for_quant_tables(quant_dir)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001', 'SRR002'],
        'scientific_name': ['Species A', 'Species A'],
        'exclusion': exclusion,
    }))

    if sampled is not None:
        metadata.df['is_sampled'] = sampled
    if expected is None:
        with pytest.raises(ValueError, match='is_sampled.*typo'):
            merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))
        assert not merge_dir.exists()
        return

    n = merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))

    assert n == len(expected)
    eff = pandas.read_csv(merge_dir / 'Species_A' / 'Species_A_eff_length.tsv', sep='\t')
    assert list(eff.columns) == ['target_id', *expected]


def test_scan_quant_abundance_paths_filters_target_runs(tmp_path):
    quant_dir = tmp_path / 'quant'
    (quant_dir / 'SRR001').mkdir(parents=True)
    (quant_dir / 'SRR002').mkdir(parents=True)
    (quant_dir / 'OTHER').mkdir(parents=True)
    (quant_dir / 'SRR001' / 'SRR001_abundance.tsv').write_text('target_id\teff_length\test_counts\ttpm\n')
    (quant_dir / 'SRR002' / 'SRR002_abundance.tsv').write_text('target_id\teff_length\test_counts\ttpm\n')
    (quant_dir / 'OTHER' / 'OTHER_abundance.tsv').write_text('target_id\teff_length\test_counts\ttpm\n')

    detected = scan_quant_abundance_paths(str(quant_dir), target_runs={'SRR001', 'SRR002'})

    assert set(detected.keys()) == {'SRR001', 'SRR002'}
    assert detected['SRR001'].endswith('SRR001_abundance.tsv')
    assert detected['SRR002'].endswith('SRR002_abundance.tsv')


def test_scan_quant_abundance_paths_ignores_directory_named_abundance_file(tmp_path):
    quant_dir = tmp_path / 'quant'
    run_dir = quant_dir / 'SRR001'
    run_dir.mkdir(parents=True)
    (run_dir / 'SRR001_abundance.tsv').mkdir()

    detected = scan_quant_abundance_paths(str(quant_dir), target_runs={'SRR001'})

    assert detected == {}


def test_scan_quant_abundance_paths_rejects_file_path(tmp_path):
    quant_path = tmp_path / 'quant'
    quant_path.write_text('not a directory')

    with pytest.raises(NotADirectoryError, match='not a directory'):
        scan_quant_abundance_paths(str(quant_path))


def test_merge_main_rejects_nonpositive_species_jobs(tmp_path, monkeypatch):
    args = SimpleNamespace(out_dir=str(tmp_path), internal_jobs=0, metadata='inferred')
    with pytest.raises(ValueError, match='--internal_jobs must be > 0'):
        merge_main(args)


def test_merge_main_rejects_out_dir_file_path(tmp_path, monkeypatch):
    out_path = tmp_path / 'out_path'
    out_path.write_text('not a directory')
    args = SimpleNamespace(out_dir=str(out_path), internal_jobs=1, metadata='inferred')

    with pytest.raises(NotADirectoryError, match='Output path exists but is not a directory'):
        merge_main(args)


def test_merge_main_rejects_merge_path_file(tmp_path, monkeypatch):
    out_dir = tmp_path / 'out'
    out_dir.mkdir()
    (out_dir / 'merge').write_text('not a directory')
    args = SimpleNamespace(out_dir=str(out_dir), internal_jobs=1, metadata='inferred')

    with pytest.raises(NotADirectoryError, match='Merge path exists but is not a directory'):
        merge_main(args)


def test_merge_main_rejects_metadata_without_valid_scientific_name(tmp_path, monkeypatch):
    out_dir = tmp_path / 'out'
    out_dir.mkdir()
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['R1'],
        'scientific_name': ['   '],
        'exclusion': ['no'],
    }))
    args = SimpleNamespace(out_dir=str(out_dir), internal_jobs=1, metadata='inferred')
    monkeypatch.setattr('amalgkit.merge.load_metadata', lambda _args: metadata)

    with pytest.raises(ValueError, match='No valid scientific_name entries were found'):
        merge_main(args)


def test_merge_main_rejects_metadata_without_run_column(tmp_path, monkeypatch):
    out_dir = tmp_path / 'out'
    out_dir.mkdir()
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
    }))
    metadata.df = metadata.df.drop(columns=['run'])
    args = SimpleNamespace(out_dir=str(out_dir), internal_jobs=1, metadata='inferred')
    monkeypatch.setattr('amalgkit.merge.load_metadata', lambda _args: metadata)

    with pytest.raises(ValueError, match='Missing required metadata column\\(s\\) for merge: run'):
        merge_main(args)


def test_merge_main_raises_when_no_quant_abundance_detected(tmp_path, monkeypatch):
    out_dir = tmp_path / 'out'
    out_dir.mkdir()
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['R1'],
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
    }))
    args = SimpleNamespace(out_dir=str(out_dir), internal_jobs=1, metadata='inferred')

    monkeypatch.setattr('amalgkit.merge.load_metadata', lambda _args: metadata)
    monkeypatch.setattr('amalgkit.merge.merge_species_quant_tables', lambda **_kwargs: 0)
    monkeypatch.setattr(
        'amalgkit.merge.merge_fastp_stats_into_metadata',
        lambda *_args, **_kwargs: (_ for _ in ()).throw(AssertionError('should not run postprocess when no quant output exists')),
    )

    with pytest.raises(FileNotFoundError, match='No quant abundance file was detected for any species'):
        merge_main(args)


def test_merge_main_parallel_species_jobs(tmp_path, monkeypatch):
    out_dir = tmp_path / 'out'
    out_dir.mkdir()
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['R1', 'R2'],
        'scientific_name': ['Species A', 'Species B'],
        'exclusion': ['no', 'no'],
    }))
    args = SimpleNamespace(out_dir=str(out_dir), internal_jobs=2, metadata='inferred')
    processed = []

    def fake_merge_species(sp, metadata=None, quant_dir=None, merge_dir=None, run_abundance_paths=None, **options):
        processed.append(sp)
        return 1

    monkeypatch.setattr('amalgkit.merge.load_metadata', lambda _args: metadata)
    monkeypatch.setattr('amalgkit.merge.merge_species_quant_tables', fake_merge_species)
    monkeypatch.setattr('amalgkit.merge.merge_fastp_stats_into_metadata', lambda m, _d, max_workers='auto': m)
    monkeypatch.setattr('amalgkit.merge.write_updated_metadata',
                        lambda m, path, _a, max_workers='auto': m.df.to_csv(path, sep='\t', index=False))
    monkeypatch.setattr('amalgkit.merge.generate_merge_plot_pdfs', lambda merge_dir, path_metadata_merge: None)

    merge_main(args)

    assert set(processed) == {'Species A', 'Species B'}


def test_merge_main_cpu_budget_caps_species_jobs_to_serial(tmp_path, monkeypatch):
    out_dir = tmp_path / 'out'
    out_dir.mkdir()
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['R1', 'R2'],
        'scientific_name': ['Species A', 'Species B'],
        'exclusion': ['no', 'no'],
    }))
    args = SimpleNamespace(out_dir=str(out_dir), internal_jobs=4, internal_cpu_budget=1, metadata='inferred')
    processed = []

    def fake_merge_species(sp, metadata=None, quant_dir=None, merge_dir=None, run_abundance_paths=None, **options):
        assert options['read_workers'] == 1
        processed.append(sp)
        return 1

    def fail_if_called(*_args, **_kwargs):
        raise AssertionError('run_tasks_with_optional_threads should not be used when --internal_cpu_budget caps internal_jobs to 1.')

    monkeypatch.setattr('amalgkit.merge.load_metadata', lambda _args: metadata)
    monkeypatch.setattr('amalgkit.merge.merge_species_quant_tables', fake_merge_species)
    monkeypatch.setattr('amalgkit.merge.run_tasks_with_optional_threads', fail_if_called)
    monkeypatch.setattr('amalgkit.merge.merge_fastp_stats_into_metadata', lambda m, _d, max_workers='auto': m)
    monkeypatch.setattr('amalgkit.merge.write_updated_metadata',
                        lambda m, path, _a, max_workers='auto': m.df.to_csv(path, sep='\t', index=False))
    monkeypatch.setattr('amalgkit.merge.generate_merge_plot_pdfs', lambda merge_dir, path_metadata_merge: None)

    merge_main(args)

    assert set(processed) == {'Species A', 'Species B'}


def test_merge_main_runs_without_legacy_r_hooks(tmp_path, monkeypatch):
    out_dir = tmp_path / 'out'
    out_dir.mkdir()
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['R1'],
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
    }))
    args = SimpleNamespace(out_dir=str(out_dir), internal_jobs=1, metadata='inferred')
    monkeypatch.setattr('amalgkit.merge.load_metadata', lambda _args: metadata)
    monkeypatch.setattr('amalgkit.merge.merge_species_quant_tables', lambda **_kwargs: 1)
    monkeypatch.setattr('amalgkit.merge.merge_fastp_stats_into_metadata', lambda m, _d, max_workers='auto': m)
    monkeypatch.setattr('amalgkit.merge.write_updated_metadata',
                        lambda m, path, _a, max_workers='auto': m.df.to_csv(path, sep='\t', index=False))
    monkeypatch.setattr('amalgkit.merge.generate_merge_plot_pdfs', lambda merge_dir, path_metadata_merge: None)

    merge_main(args)


def test_merge_main_prunes_stale_species_outputs(tmp_path, monkeypatch):
    out_dir = tmp_path / 'out'
    out_dir.mkdir()
    stale_dir = out_dir / 'merge' / 'Stale_Species'
    stale_dir.mkdir(parents=True)
    (stale_dir / 'stale.tsv').write_text('old')
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['R1'],
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
    }))
    args = SimpleNamespace(out_dir=str(out_dir), internal_jobs=1, metadata='inferred')

    def fake_merge_species(sp, metadata=None, quant_dir=None, merge_dir=None, run_abundance_paths=None, **options):
        _ = (metadata, quant_dir, run_abundance_paths)
        species_dir = os.path.join(merge_dir, sp.replace(' ', '_'))
        os.makedirs(species_dir, exist_ok=True)
        pandas.DataFrame({'target_id': ['G1'], 'R1': [1.0]}).to_csv(
            os.path.join(species_dir, 'Species_A_tpm.tsv'),
            sep='\t',
            index=False,
        )
        return 1

    monkeypatch.setattr('amalgkit.merge.load_metadata', lambda _args: metadata)
    monkeypatch.setattr('amalgkit.merge.merge_species_quant_tables', fake_merge_species)
    monkeypatch.setattr('amalgkit.merge.merge_fastp_stats_into_metadata', lambda m, _d, max_workers='auto': m)
    monkeypatch.setattr(
        'amalgkit.merge.write_updated_metadata',
        lambda _m, path, _a, max_workers='auto': pandas.DataFrame({'run': ['R1']}).to_csv(path, sep='\t', index=False),
    )

    def fake_generate_merge_plots(merge_dir, path_metadata_merge):
        pathlib.Path(merge_dir, 'merge_summary.pdf').write_text('ok', encoding='utf-8')
        return path_metadata_merge

    monkeypatch.setattr(
        'amalgkit.merge.generate_merge_plot_pdfs',
        fake_generate_merge_plots,
    )

    merge_main(args)

    assert not stale_dir.exists()
    assert (out_dir / 'merge' / 'Species_A' / 'Species_A_tpm.tsv').exists()
    assert (out_dir / 'merge' / 'metadata.tsv').exists()
    assert (out_dir / 'merge' / 'merge_summary.pdf').exists()


@pytest.mark.slow
def test_generate_merge_plot_pdfs_writes_python_pdf_outputs(tmp_path):
    merge_dir = tmp_path / 'merge'
    merge_dir.mkdir()
    species_dir = merge_dir / 'human'
    species_dir.mkdir()
    pandas.DataFrame(
        {
            'target_id': ['G1', 'G2'],
            'RUN1': [10.0, 20.0],
            'RUN2': [30.0, 40.0],
        }
    ).to_csv(species_dir / 'human_est_counts.tsv', sep='\t', index=False)
    metadata_path = merge_dir / 'metadata.tsv'
    pandas.DataFrame(
        {
            'run': ['RUN1', 'RUN2', 'RUN3', 'RUN4'],
            'scientific_name': ['Species A', 'Species A', 'Species B', 'Species B'],
            'exclusion': ['no', 'no', 'no', 'yes'],
            'mapping_rate': [80.0, 90.0, 75.0, 50.0],
            'total_spots': [1000.0, 1200.0, 900.0, 800.0],
            'total_bases': [2000.0, 2400.0, 1800.0, 1600.0],
            'lib_layout': ['single', 'paired', 'single', 'paired'],
            'fastp_duplication_rate': [10.0, 20.0, 15.0, 25.0],
            'fastp_insert_size_peak': [180.0, 220.0, 200.0, 260.0],
        }
    ).to_csv(metadata_path, sep='\t', index=False)

    generate_merge_plot_pdfs(str(merge_dir), str(metadata_path))

    expected_paths = [
        merge_dir / 'merge_mapping_rate.pdf',
        merge_dir / 'merge_total_spots.pdf',
        merge_dir / 'merge_total_bases.pdf',
        merge_dir / 'merge_library_layout.pdf',
        merge_dir / 'merge_mean_expression_boxplot.pdf',
        merge_dir / 'merge_fastp_duplication_rate_histogram.pdf',
        merge_dir / 'merge_fastp_insert_size_peak_histogram.pdf',
        merge_dir / 'merge_exclusion.pdf',
    ]
    for path in expected_paths:
        assert path.exists()
        assert path.stat().st_size > 0


def test_merge_species_quant_tables_rejects_duplicate_target_ids_within_run(tmp_path):
    quant_dir = tmp_path / 'quant'
    merge_dir = tmp_path / 'merge'
    (quant_dir / 'SRR001').mkdir(parents=True)
    pandas.DataFrame({
        'target_id': ['g1', 'g1', 'g2'],
        'length': 100.0,
        'eff_length': [1.1, 1.2, 1.3],
        'est_counts': [2.1, 2.2, 2.3],
        'tpm': [3.1, 3.2, 3.3],
    }).to_csv(quant_dir / 'SRR001' / 'SRR001_abundance.tsv', sep='\t', index=False)

    write_run_info_for_quant_tables(quant_dir)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001'],
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
    }))

    with pytest.raises(ValueError, match='duplicate target_id values: g1'):
        merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))

    assert not list((merge_dir / 'Species_A').glob('*.tsv')) if (merge_dir / 'Species_A').exists() else True


def test_merge_species_quant_tables_rejects_missing_target_id_within_run(tmp_path):
    quant_dir = tmp_path / 'quant'
    merge_dir = tmp_path / 'merge'
    (quant_dir / 'SRR001').mkdir(parents=True)
    pandas.DataFrame({
        'target_id': ['g1', '', 'g2'],
        'length': 100.0,
        'eff_length': [1.1, 1.2, 1.3],
        'est_counts': [2.1, 2.2, 2.3],
        'tpm': [3.1, 3.2, 3.3],
    }).to_csv(quant_dir / 'SRR001' / 'SRR001_abundance.tsv', sep='\t', index=False)

    write_run_info_for_quant_tables(quant_dir)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001'],
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
    }))

    with pytest.raises(ValueError, match='missing target_id values'):
        merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))

    assert not list((merge_dir / 'Species_A').glob('*.tsv')) if (merge_dir / 'Species_A').exists() else True


def test_merge_species_quant_tables_normalizes_target_ids_before_comparison_and_output(tmp_path):
    quant_dir = tmp_path / 'quant'
    merge_dir = tmp_path / 'merge'
    for run_id, target_ids in [('SRR001', [' g1 ', 'g2']), ('SRR002', ['g1', 'g2'])]:
        run_dir = quant_dir / run_id
        run_dir.mkdir(parents=True)
        pandas.DataFrame({
            'target_id': target_ids,
            'length': 100.0,
            'eff_length': [1.1, 1.2],
            'est_counts': [2.1, 2.2],
            'tpm': [3.1, 3.2],
        }).to_csv(run_dir / (run_id + '_abundance.tsv'), sep='\t', index=False)

    write_run_info_for_quant_tables(quant_dir)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001', 'SRR002'],
        'scientific_name': ['Species A', 'Species A'],
        'exclusion': ['no', 'no'],
    }))

    merged_count = merge_species_quant_tables(
        'Species A',
        metadata,
        str(quant_dir),
        str(merge_dir),
    )

    assert merged_count == 2
    merged = pandas.read_csv(merge_dir / 'Species_A' / 'Species_A_est_counts.tsv', sep='\t')
    assert merged['target_id'].tolist() == ['g1', 'g2']


def test_merge_species_quant_tables_propagates_oarfish_length_model(tmp_path):
    quant_dir = tmp_path / 'quant'
    merge_dir = tmp_path / 'merge'
    run_dir = quant_dir / 'SRR001'
    run_dir.mkdir(parents=True)
    pandas.DataFrame({
        'target_id': ['short', 'long'],
        'length': [100, 1000],
        'eff_length': [1.0, 1.0],
        'est_counts': [10.0, 10.0],
        'tpm': [5.0e5, 5.0e5],
    }).to_csv(run_dir / 'SRR001_abundance.tsv', sep='\t', index=False)
    (run_dir / 'SRR001_run_info.json').write_text(
        json.dumps({'p_pseudoaligned': 95.0, 'quant_backend': 'oarfish', 'length_model': 'none'}),
        encoding='utf-8',
    )
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['SRR001'],
        'scientific_name': ['Species A'],
        'exclusion': ['no'],
    }))

    n = merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))

    assert n == 1
    model = pandas.read_csv(merge_dir / 'Species_A' / 'Species_A_quant_model.tsv', sep='\t')
    tpm = pandas.read_csv(merge_dir / 'Species_A' / 'Species_A_tpm.tsv', sep='\t')
    eff = pandas.read_csv(merge_dir / 'Species_A' / 'Species_A_eff_length.tsv', sep='\t')
    assert list(model['run']) == ['SRR001']
    assert list(model['backend']) == ['oarfish']
    assert list(model['length_model']) == ['none']
    assert numpy.allclose(tpm['SRR001'], [5.0e5, 5.0e5])
    assert numpy.allclose(eff['SRR001'], [1.0, 1.0])


@pytest.mark.parametrize('run_info,error', [
    (None, 'missing quant run-info JSON'),
    ('[]', 'must contain an object'),
    ('{"p_pseudoaligned": 200}', 'out-of-range'),
    ('{"p_pseudoaligned": 85, "quant_backend": "oarfish"}', 'backend/length_model'),
])
def test_merge_rejects_missing_or_invalid_selected_run_info(tmp_path, run_info, error):
    quant_dir = tmp_path / 'quant'
    run_dir = quant_dir / 'R1'
    run_dir.mkdir(parents=True)
    pandas.DataFrame({
        'target_id': ['g1'], 'length': [100], 'eff_length': [90],
        'est_counts': [2], 'tpm': [1e6],
    }).to_csv(run_dir / 'R1_abundance.tsv', sep='\t', index=False)
    if run_info is not None:
        (run_dir / 'R1_run_info.json').write_text(run_info, encoding='utf-8')
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['R1'], 'scientific_name': ['Species A'], 'exclusion': ['no'],
    }))
    merge_dir = tmp_path / 'merge'

    with pytest.raises(ValueError, match=error):
        merge_species_quant_tables('Species A', metadata, str(quant_dir), str(merge_dir))

    assert not list(merge_dir.rglob('*.tsv'))


def test_merge_explicit_legacy_kallisto_run_info_option(tmp_path):
    quant_dir = tmp_path / 'quant'
    run_dir = quant_dir / 'R1'
    run_dir.mkdir(parents=True)
    pandas.DataFrame({
        'target_id': ['g1'], 'length': [100], 'eff_length': [90],
        'est_counts': [2], 'tpm': [1e6],
    }).to_csv(run_dir / 'R1_abundance.tsv', sep='\t', index=False)
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['R1'], 'scientific_name': ['Species A'], 'exclusion': ['no'],
    }))
    merge_dir = tmp_path / 'merge'

    with pytest.warns(UserWarning, match='assuming legacy kallisto'):
        assert merge_species_quant_tables(
            'Species A', metadata, str(quant_dir), str(merge_dir), allow_legacy_kallisto=True,
        ) == 1

    model = pandas.read_csv(merge_dir / 'Species_A' / 'Species_A_quant_model.tsv', sep='\t')
    assert model[['backend', 'length_model']].iloc[0].tolist() == ['kallisto', 'effective']


def test_merge_legacy_option_rejects_existing_non_file_run_info(tmp_path):
    quant_dir = tmp_path / 'quant'
    run_dir = quant_dir / 'R1'
    run_dir.mkdir(parents=True)
    pandas.DataFrame({
        'target_id': ['g1'], 'length': [100], 'eff_length': [90],
        'est_counts': [2], 'tpm': [1e6],
    }).to_csv(run_dir / 'R1_abundance.tsv', sep='\t', index=False)
    (run_dir / 'R1_run_info.json').mkdir()
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['R1'], 'scientific_name': ['Species A'], 'exclusion': ['no'],
    }))

    with pytest.raises(ValueError, match='not a file'):
        merge_species_quant_tables(
            'Species A', metadata, str(quant_dir), str(tmp_path / 'merge'), allow_legacy_kallisto=True,
        )


@pytest.mark.parametrize('length,error', [(None, 'length'), (-1, 'negative values in "length"'),
                                         ('NaN', 'non-finite values in "length"')])
def test_merge_validates_reference_length_column(tmp_path, length, error):
    quant_dir = tmp_path / 'quant'
    run_dir = quant_dir / 'R1'
    run_dir.mkdir(parents=True)
    row = {'target_id': ['g1'], 'eff_length': [90], 'est_counts': [2], 'tpm': [1e6]}
    if length is not None:
        row['length'] = [length]
    pandas.DataFrame(row).to_csv(run_dir / 'R1_abundance.tsv', sep='\t', index=False)
    (run_dir / 'R1_run_info.json').write_text('{"p_pseudoaligned": 85}', encoding='utf-8')
    metadata = Metadata.from_DataFrame(pandas.DataFrame({
        'run': ['R1'], 'scientific_name': ['Species A'], 'exclusion': ['no'],
    }))

    with pytest.raises(ValueError, match=error):
        merge_species_quant_tables('Species A', metadata, str(quant_dir), str(tmp_path / 'merge'))


@pytest.mark.parametrize('dangling', [False, True])
def test_merge_refuses_symlink_output_without_touching_external_files(tmp_path, dangling):
    work = tmp_path / 'work'
    work.mkdir()
    external = tmp_path / 'external'
    if not dangling:
        external.mkdir()
        (external / 'keep.txt').write_text('unrelated data')
    (work / 'merge').symlink_to(external, target_is_directory=True)
    with pytest.raises(ValueError, match='symbolic-link'):
        merge_main(SimpleNamespace(out_dir=str(work), internal_jobs=1, metadata='inferred'))
    assert (work / 'merge').is_symlink()
    if not dangling:
        assert (external / 'keep.txt').read_text() == 'unrelated data'
        assert list(external.iterdir()) == [external / 'keep.txt']
    else:
        assert not external.exists()


def test_merge_reserved_run_fails_before_overwriting_gene_ids(tmp_path):
    from amalgkit.merge import write_species_merged_quant_tables
    previous = tmp_path / 'Species_A_est_counts.tsv'
    previous.write_text('previous result')
    with pytest.raises(ValueError, match='target_id.*reserved'):
        write_species_merged_quant_tables(str(tmp_path), 'Species_A', ['target_id'], ['geneA', 'geneB'],
                                         {'est_counts': [[3, 7]]}, ['est_counts'])
    assert previous.read_text() == 'previous result'
