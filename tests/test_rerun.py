import json
import os
import pathlib
from types import SimpleNamespace
from unittest.mock import Mock

import pandas
import pytest

from amalgkit.exceptions import AmalgkitExit
from amalgkit.rerun import (
    _collect_issue_targets,
    _commit_staged_paths,
    _has_global_issue,
    rerun_main,
)


@pytest.mark.parametrize(
    'include_warnings, expected_targets, expected_global',
    [(False, ['0001', 'NA'], False), (True, ['0001', 'NA', 'SRR002'], True)],
)
def test_report_issue_selection_preserves_normalization_and_order(
    include_warnings, expected_targets, expected_global,
):
    orphan = {'check': 'quant', 'severity': ' WARNING ', 'issue_type': ' Orphan_Output ', 'target_type': 'run'}
    report = {'issues': [
        {},
        {'check': 'merge', 'severity': 'error', 'target_type': 'run', 'target_id': 'other'},
        {'check': 'quant', 'target_type': 'run', 'target_id': 'missing-severity'},
        {'check': 'quant', 'severity': 'info', 'target_type': 'run', 'target_id': 'info'},
        dict(orphan, target_id='old'),
        dict(orphan, target_id='SRR002'),
        dict(orphan, target_id='0001'),
        {'check': ' QUANT ', 'severity': ' ERROR ', 'target_type': ' RUN ', 'target_id': ' 0001 '},
        dict(orphan, severity='error', target_id='NA'),
        {'check': 'quant', 'severity': 'error', 'target_type': 'run', 'target_id': '0001'},
        {'check': 'quant', 'severity': 'error', 'target_type': 'run', 'target_id': ' '},
        {'check': 'quant', 'severity': 'error', 'target_type': 'run'},
        {'check': 'quant', 'severity': 'warning', 'target_type': 'run', 'target_id': 'SRR002'},
        {'check': 'quant', 'severity': ' WARNING ', 'target_type': ' GLOBAL '},
        {'check': 'merge', 'severity': 'error', 'target_type': 'global'},
    ]}

    assert _collect_issue_targets(report, 'quant', 'run', include_warnings) == expected_targets
    assert _has_global_issue(report, 'quant', include_warnings) is expected_global
    assert _collect_issue_targets({}, 'quant', 'run', include_warnings) == []
    assert _has_global_issue({}, 'quant', include_warnings) is False


def test_global_issue_selection_stops_after_first_match():
    report = {'issues': [
        {'check': 'quant', 'severity': 'error', 'target_type': 'global'},
        None,
    ]}

    assert _has_global_issue(report, 'quant') is True


def _write_required_species_outputs(root, token, suffixes):
    species_dir = pathlib.Path(root) / token
    species_dir.mkdir(parents=True, exist_ok=True)
    for suffix in suffixes:
        (species_dir / '{}_{}'.format(token, suffix)).write_text(
            'data\n',
            encoding='utf-8',
        )


def _write_metadata(path_metadata):
    df = pandas.DataFrame(
        [
            {'scientific_name': 'Homo sapiens', 'run': 'SRR001', 'exclusion': 'no'},
            {'scientific_name': 'Mus musculus', 'run': 'SRR002', 'exclusion': 'no'},
            {'scientific_name': 'Homo sapiens', 'run': 'SRR003', 'exclusion': 'no'},
        ]
    )
    df.to_csv(path_metadata, sep='\t', index=False)


def _write_report(path_report, out_dir, metadata_path, summary, issues):
    payload = {
        'generated_at': '2026-03-25T00:00:00',
        'metadata_path': str(metadata_path),
        'out_dir': str(out_dir),
        'requested_checks': [row['check'] for row in summary],
        'summary': summary,
        'issues': issues,
    }
    with open(path_report, 'w', encoding='utf-8') as handle:
        json.dump(payload, handle, indent=2, sort_keys=True)


def _build_args(tmp_path, **overrides):
    data = {
        'out_dir': str(tmp_path),
        'report': 'inferred',
        'metadata': 'report',
        'manifest': 'inferred',
        'check': None,
        'run': None,
        'species': None,
        'redo': True,
        'dry_run': False,
        'include_warnings': False,
        'threads': 'auto',
        'internal_jobs': 'auto',
        'internal_cpu_budget': 'auto',
        'download_dir': 'inferred',
        'download_lock_dir': 'inferred',
    }
    data.update(overrides)
    return SimpleNamespace(**data)


def test_commit_staged_paths_preserves_old_target_when_stage_is_missing(tmp_path):
    target_root = tmp_path / 'target'
    staged_root = tmp_path / 'stage'
    target_root.mkdir()
    staged_root.mkdir()
    (target_root / 'summary.pdf').write_text('old-valid', encoding='utf-8')

    _commit_staged_paths(
        str(target_root),
        str(staged_root),
        ['summary.pdf'],
    )

    assert (target_root / 'summary.pdf').read_text(encoding='utf-8') == 'old-valid'


def test_commit_staged_paths_rejects_symbolic_link_target_root(tmp_path):
    outside = tmp_path / 'outside'
    outside.mkdir()
    linked_target = tmp_path / 'linked'
    linked_target.symlink_to(outside, target_is_directory=True)
    staged_root = tmp_path / 'stage'
    staged_root.mkdir()
    (staged_root / 'summary.pdf').write_text('new', encoding='utf-8')

    with pytest.raises(ValueError, match='symbolic-link rerun output root'):
        _commit_staged_paths(
            str(linked_target),
            str(staged_root),
            ['summary.pdf'],
        )

    assert not (outside / 'summary.pdf').exists()


@pytest.mark.integration
@pytest.mark.parametrize('run, expected', [('old,new', []), (None, ['active'])])
def test_rerun_selects_stale_but_not_orphan_quant_outputs(tmp_path, monkeypatch, run, expected):
    from amalgkit.sanity import sanity_main

    metadata = tmp_path / 'metadata.tsv'
    metadata.write_text('run\tscientific_name\texclusion\nactive\tSp1\tno\nold\tSp1\texcluded\n')
    quant = tmp_path / 'quant'
    (quant / 'old').mkdir(parents=True)
    (quant / 'new').touch()
    active = quant / 'active'
    active.mkdir()
    (active / 'active_run_info.json').write_text('{"p_pseudoaligned": 10}')
    table = active / 'active_abundance.tsv'
    table.write_text('target_id\tlength\teff_length\test_counts\ttpm\nx\t1\t1\t1\t1\n')
    os.utime(table, (1, 1))
    sanity_main(SimpleNamespace(out_dir=str(tmp_path), metadata=str(metadata), check='quant'))
    report = json.loads((tmp_path / 'sanity' / 'sanity_report.json').read_text())
    assert {(i['target_id'], i['issue_type']) for i in report['issues']} == {
        ('old', 'orphan_output'), ('new', 'orphan_output'), ('active', 'stale_output'),
    }

    # The extra file's name now matches an eligible run.
    with metadata.open('a') as handle:
        handle.write('new\tSp1\tno\n')
    dispatch = Mock()
    monkeypatch.setattr('amalgkit.rerun.rerun_quant_check', dispatch)
    rerun_main(_build_args(tmp_path, run=run, include_warnings=True))

    [plan] = json.loads((tmp_path / 'sanity' / 'rerun_manifest.json').read_text())['checks']
    assert plan['target_runs'] == expected
    assert plan['will_execute'] is bool(expected)
    if expected:
        dispatch.assert_called_once()
        assert dispatch.call_args.args[2] == expected
    else:
        dispatch.assert_not_called()


def test_rerun_run_checks_use_report_targets(tmp_path, monkeypatch):
    metadata_dir = tmp_path / 'metadata'
    metadata_dir.mkdir()
    metadata_path = metadata_dir / 'metadata.tsv'
    _write_metadata(metadata_path)

    sanity_dir = tmp_path / 'sanity'
    sanity_dir.mkdir()
    report_path = sanity_dir / 'sanity_report.json'
    _write_report(
        path_report=report_path,
        out_dir=tmp_path,
        metadata_path=metadata_path,
        summary=[
            {'check': 'getfastq'},
            {'check': 'quant'},
        ],
        issues=[
            {'check': 'getfastq', 'severity': 'error', 'target_type': 'run', 'target_id': 'SRR002'},
            {'check': 'getfastq', 'severity': 'error', 'target_type': 'run', 'target_id': 'SRR_STALE'},
            {'check': 'quant', 'severity': 'error', 'target_type': 'run', 'target_id': 'SRR003'},
        ],
    )

    observed = {}

    def fake_getfastq_main(args):
        df = pandas.read_csv(args.metadata, sep='\t')
        assert hasattr(args, 'fastp')
        observed['getfastq_runs'] = df['run'].tolist()
        observed['getfastq_redo'] = args.redo

    def fake_quant_main(args):
        df = pandas.read_csv(args.metadata, sep='\t')
        assert args.build_index is False and args.fasta_dir == 'inferred'
        observed['quant_runs'] = df['run'].tolist()
        observed['quant_redo'] = args.redo

    monkeypatch.setattr('amalgkit.rerun.getfastq_main', fake_getfastq_main)
    monkeypatch.setattr('amalgkit.rerun.quant_main', fake_quant_main)

    rerun_main(_build_args(tmp_path))

    assert observed['getfastq_runs'] == ['SRR002']
    assert observed['quant_runs'] == ['SRR003']
    assert observed['getfastq_redo'] is True
    assert observed['quant_redo'] is True


def test_rerun_run_checks_respect_redo_flag(tmp_path, monkeypatch):
    metadata_dir = tmp_path / 'metadata'
    metadata_dir.mkdir()
    metadata_path = metadata_dir / 'metadata.tsv'
    _write_metadata(metadata_path)

    sanity_dir = tmp_path / 'sanity'
    sanity_dir.mkdir()
    report_path = sanity_dir / 'sanity_report.json'
    _write_report(
        path_report=report_path,
        out_dir=tmp_path,
        metadata_path=metadata_path,
        summary=[
            {'check': 'getfastq'},
            {'check': 'quant'},
        ],
        issues=[
            {'check': 'getfastq', 'severity': 'error', 'target_type': 'run', 'target_id': 'SRR002'},
            {'check': 'quant', 'severity': 'error', 'target_type': 'run', 'target_id': 'SRR003'},
        ],
    )

    observed = {}

    def fake_getfastq_main(args):
        observed['getfastq_redo'] = args.redo

    def fake_quant_main(args):
        observed['quant_redo'] = args.redo

    monkeypatch.setattr('amalgkit.rerun.getfastq_main', fake_getfastq_main)
    monkeypatch.setattr('amalgkit.rerun.quant_main', fake_quant_main)

    rerun_main(_build_args(tmp_path, redo=False))

    assert observed['getfastq_redo'] is False
    assert observed['quant_redo'] is False


def test_rerun_busco_warning_repairs_summary_only(tmp_path, monkeypatch):
    metadata_dir = tmp_path / 'metadata'
    metadata_dir.mkdir()
    metadata_path = metadata_dir / 'metadata.tsv'
    _write_metadata(metadata_path)

    sanity_dir = tmp_path / 'sanity'
    sanity_dir.mkdir()
    report_path = sanity_dir / 'sanity_report.json'
    _write_report(
        path_report=report_path,
        out_dir=tmp_path,
        metadata_path=metadata_path,
        summary=[{'check': 'busco'}],
        issues=[
            {'check': 'busco', 'severity': 'warning', 'issue_type': ' Orphan_Output ',
             'target_type': 'species', 'target_id': 'Homo sapiens'},
            {'check': 'busco', 'severity': 'warning', 'target_type': 'global', 'target_id': 'busco_completeness'},
        ],
    )

    observed = {'process_calls': 0, 'plot_calls': 0}

    def fake_process_species_busco(*args, **kwargs):
        observed['process_calls'] += 1

    def fake_generate_busco_species_plot(*args, **kwargs):
        observed['plot_calls'] += 1
        observed['plot_out_path'] = kwargs['out_path']
        pathlib.Path(kwargs['out_path']).write_text('pdf')

    monkeypatch.setattr('amalgkit.rerun.process_species_busco', fake_process_species_busco)
    monkeypatch.setattr('amalgkit.rerun.generate_busco_species_plot', fake_generate_busco_species_plot)

    rerun_main(_build_args(tmp_path, check='busco', include_warnings=True))

    assert observed['process_calls'] == 0
    assert observed['plot_calls'] == 1
    assert (tmp_path / 'busco' / 'busco_completeness.pdf').read_text() == 'pdf'


def test_rerun_merge_global_issue_respects_species_filter_and_rebuilds_summary(tmp_path, monkeypatch):
    metadata_dir = tmp_path / 'metadata'
    metadata_dir.mkdir()
    metadata_path = metadata_dir / 'metadata.tsv'
    _write_metadata(metadata_path)

    sanity_dir = tmp_path / 'sanity'
    sanity_dir.mkdir()
    report_path = sanity_dir / 'sanity_report.json'
    _write_report(
        path_report=report_path,
        out_dir=tmp_path,
        metadata_path=metadata_path,
        summary=[{'check': 'merge'}],
        issues=[
            {'check': 'merge', 'severity': 'error', 'target_type': 'global', 'target_id': 'metadata'},
        ],
    )

    observed = {}

    def fake_scan_quant_abundance_paths(quant_dir, target_runs=None):
        observed['quant_dir'] = quant_dir
        observed['target_runs'] = sorted(target_runs)
        return {'SRR001': 'abundance1', 'SRR003': 'abundance3'}

    def fake_merge_species_quant_tables(sp, metadata, quant_dir, merge_dir, run_abundance_paths, **options):
        observed.setdefault('species_calls', []).append(sp)
        observed['merge_dir'] = merge_dir
        observed['run_abundance_paths'] = dict(run_abundance_paths)
        _write_required_species_outputs(
            merge_dir,
            sp.replace(' ', '_'),
            ('eff_length.tsv', 'est_counts.tsv', 'tpm.tsv'),
        )

    def fake_merge_fastp_stats_into_metadata(metadata, out_dir, max_workers=None):
        observed['fastp_out_dir'] = out_dir
        observed['fastp_runs'] = metadata.df['run'].tolist()
        return metadata

    def fake_write_updated_metadata(metadata, path, args, max_workers=None):
        observed['metadata_path'] = path
        observed['written_runs'] = metadata.df['run'].tolist()
        metadata.df.to_csv(path, sep='\t', index=False)

    def fake_generate_merge_plot_pdfs(merge_dir, path_metadata_merge):
        observed['plot_merge_dir'] = merge_dir
        observed['plot_metadata_path'] = path_metadata_merge

    monkeypatch.setattr('amalgkit.rerun.scan_quant_abundance_paths', fake_scan_quant_abundance_paths)
    monkeypatch.setattr('amalgkit.rerun.merge_species_quant_tables', fake_merge_species_quant_tables)
    monkeypatch.setattr('amalgkit.rerun.merge_fastp_stats_into_metadata', fake_merge_fastp_stats_into_metadata)
    monkeypatch.setattr('amalgkit.rerun.write_updated_metadata', fake_write_updated_metadata)
    monkeypatch.setattr('amalgkit.rerun.generate_merge_plot_pdfs', fake_generate_merge_plot_pdfs)

    rerun_main(_build_args(tmp_path, check='merge', species='Homo sapiens'))

    assert observed['species_calls'] == ['Homo sapiens']
    assert observed['target_runs'] == ['SRR001', 'SRR002', 'SRR003']
    assert observed['run_abundance_paths'] == {'SRR001': 'abundance1', 'SRR003': 'abundance3'}
    assert os.path.basename(observed['metadata_path']) == 'metadata.tsv'
    assert observed['plot_metadata_path'] == observed['metadata_path']


def test_rerun_merge_subset_keeps_global_plot_context(tmp_path, monkeypatch):
    merge_dir = tmp_path / 'merge'
    for species_token in ['Homo_sapiens', 'Mus_musculus']:
        species_dir = merge_dir / species_token
        species_dir.mkdir(parents=True)
        (species_dir / f'{species_token}_est_counts.tsv').write_text('target_id\tRUN1\ng1\t1\n', encoding='utf-8')
    (merge_dir / 'merge_mapping_rate.pdf').write_text('Homo_sapiens,Mus_musculus', encoding='utf-8')

    metadata_dir = tmp_path / 'metadata'
    metadata_dir.mkdir()
    metadata_path = metadata_dir / 'metadata.tsv'
    _write_metadata(metadata_path)

    sanity_dir = tmp_path / 'sanity'
    sanity_dir.mkdir()
    report_path = sanity_dir / 'sanity_report.json'
    _write_report(
        path_report=report_path,
        out_dir=tmp_path,
        metadata_path=metadata_path,
        summary=[{'check': 'merge'}],
        issues=[{'check': 'merge', 'severity': 'error', 'target_type': 'species', 'target_id': 'Mus musculus'}],
    )

    monkeypatch.setattr('amalgkit.rerun.scan_quant_abundance_paths', lambda quant_dir, target_runs=None: {'SRR001': 'a', 'SRR002': 'b', 'SRR003': 'c'})

    def fake_merge_species_quant_tables(sp, metadata, quant_dir, merge_dir, run_abundance_paths, **options):
        token = sp.replace(' ', '_')
        _write_required_species_outputs(
            merge_dir,
            token,
            ('eff_length.tsv', 'est_counts.tsv', 'tpm.tsv'),
        )

    monkeypatch.setattr('amalgkit.rerun.merge_species_quant_tables', fake_merge_species_quant_tables)
    monkeypatch.setattr('amalgkit.rerun.merge_fastp_stats_into_metadata', lambda metadata, out_dir, max_workers=None: metadata)
    monkeypatch.setattr(
        'amalgkit.rerun.write_updated_metadata',
        lambda metadata, path, args, max_workers=None: metadata.df.to_csv(path, sep='\t', index=False),
    )

    def fake_generate_merge_plot_pdfs(merge_dir, path_metadata_merge):
        species_dirs = sorted([
            name for name in os.listdir(merge_dir)
            if os.path.isdir(os.path.join(merge_dir, name))
        ])
        with open(os.path.join(merge_dir, 'merge_mapping_rate.pdf'), 'w', encoding='utf-8') as handle:
            handle.write(','.join(species_dirs))

    monkeypatch.setattr('amalgkit.rerun.generate_merge_plot_pdfs', fake_generate_merge_plot_pdfs)

    rerun_main(_build_args(tmp_path, check='merge', species='Mus musculus'))

    assert (merge_dir / 'merge_mapping_rate.pdf').read_text(encoding='utf-8') == 'Homo_sapiens,Mus_musculus'


def test_rerun_finalize_global_issue_respects_species_filter(tmp_path, monkeypatch):
    metadata_dir = tmp_path / 'metadata'
    metadata_dir.mkdir()
    metadata_path = metadata_dir / 'metadata.tsv'
    _write_metadata(metadata_path)

    sanity_dir = tmp_path / 'sanity'
    sanity_dir.mkdir()
    report_path = sanity_dir / 'sanity_report.json'
    _write_report(
        path_report=report_path,
        out_dir=tmp_path,
        metadata_path=metadata_path,
        summary=[{'check': 'finalize'}],
        issues=[
            {'check': 'finalize', 'severity': 'error', 'target_type': 'global', 'target_id': 'per_species_tables'},
        ],
    )

    existing = pandas.read_csv(metadata_path, sep='\t')
    existing['batch_skip_reason'] = 'old skip'
    existing['sample_group'] = ['0001', 'leaf', 'NA']
    (tmp_path / 'finalize').mkdir()
    existing.to_csv(tmp_path / 'finalize' / 'metadata.tsv', sep='\t', index=False)

    observed = {}

    def fake_resolve_per_species_input(args):
        return None, str(tmp_path / 'merge')

    def fake_build_per_species_args(args, input_dir, tmp_out_dir):
        observed['input_dir'] = input_dir
        observed['tmp_out_dir'] = tmp_out_dir
        return SimpleNamespace(batch_effect_alg='none')

    def fake_generate_per_species_tables(args, context):
        observed['selected_species'] = context.metadata.df['scientific_name'].drop_duplicates().tolist()

    def fake_copy_species_tables(per_species_dir, finalize_dir, batch_effect_alg):
        observed['copied_per_species_dir'] = per_species_dir
        observed['finalize_dir'] = finalize_dir
        observed['batch_effect_alg'] = batch_effect_alg
        _write_required_species_outputs(
            finalize_dir,
            'Mus_musculus',
            (
                'metadata.tsv',
                'expression.tsv',
                'batch_effect_summary.tsv',
                'curation_final_summary.tsv',
            ),
        )

    def fake_copy_per_species_pdfs(per_species_dir, dst_dir, species_subset=None):
        observed['pdf_src_dir'] = per_species_dir
        observed['pdf_dst_dir'] = dst_dir
        observed['pdf_species_subset'] = species_subset

    def fake_load_merged_per_species_metadata(per_species_dir):
        observed['loaded_per_species_dir'] = per_species_dir
        return pandas.DataFrame([{'run': 'SRR002', 'batch_skip_reason': pandas.NA}])

    def fake_save_exclusion_plot_pdf(df_metadata, out_pdf_path, y_label, font_size):
        observed['plot_runs'] = df_metadata['run'].tolist()
        observed['plot_path'] = out_pdf_path

    monkeypatch.setattr('amalgkit.rerun.resolve_per_species_input', fake_resolve_per_species_input)
    monkeypatch.setattr('amalgkit.rerun._build_per_species_args', fake_build_per_species_args)
    monkeypatch.setattr('amalgkit.rerun.generate_per_species_tables', fake_generate_per_species_tables)
    monkeypatch.setattr('amalgkit.rerun._copy_species_tables', fake_copy_species_tables)
    monkeypatch.setattr('amalgkit.rerun.copy_per_species_pdfs', fake_copy_per_species_pdfs)
    monkeypatch.setattr('amalgkit.rerun.load_merged_per_species_metadata', fake_load_merged_per_species_metadata)
    monkeypatch.setattr('amalgkit.rerun.save_exclusion_plot_pdf', fake_save_exclusion_plot_pdf)

    rerun_main(_build_args(tmp_path, check='finalize', species='Mus musculus'))

    assert observed['selected_species'] == ['Mus musculus']
    result = pandas.read_csv(tmp_path / 'finalize' / 'metadata.tsv', sep='\t', dtype=str, keep_default_na=False)
    assert result['sample_group'].tolist() == ['0001', 'leaf', 'NA']
    assert result['batch_skip_reason'].tolist() == ['old skip', '', 'old skip']
    assert observed['plot_runs'] == result['run'].tolist()
    assert os.path.basename(observed['plot_path']) == 'finalize_exclusion.pdf'
    assert (tmp_path / 'finalize' / 'metadata.tsv').exists()


def test_rerun_finalize_global_issue_overrides_species_subset_selection(tmp_path, monkeypatch):
    metadata_dir = tmp_path / 'metadata'
    metadata_dir.mkdir()
    metadata_path = metadata_dir / 'metadata.tsv'
    _write_metadata(metadata_path)

    sanity_dir = tmp_path / 'sanity'
    sanity_dir.mkdir()
    report_path = sanity_dir / 'sanity_report.json'
    _write_report(
        path_report=report_path,
        out_dir=tmp_path,
        metadata_path=metadata_path,
        summary=[{'check': 'finalize'}],
        issues=[
            {'check': 'finalize', 'severity': 'error', 'target_type': 'global', 'target_id': 'finalize'},
            {'check': 'finalize', 'severity': 'error', 'target_type': 'species', 'target_id': 'Mus musculus'},
        ],
    )

    observed = {}

    def fake_resolve_per_species_input(args):
        return None, str(tmp_path / 'merge')

    def fake_build_per_species_args(args, input_dir, tmp_out_dir):
        return SimpleNamespace(batch_effect_alg='none')

    def fake_generate_per_species_tables(args, context):
        observed['selected_species'] = context.metadata.df['scientific_name'].drop_duplicates().tolist()

    def fake_copy_species_tables(per_species_dir, finalize_dir, batch_effect_alg):
        observed['finalize_dir'] = finalize_dir
        for token in ('Homo_sapiens', 'Mus_musculus'):
            _write_required_species_outputs(
                finalize_dir,
                token,
                (
                    'metadata.tsv',
                    'expression.tsv',
                    'batch_effect_summary.tsv',
                    'curation_final_summary.tsv',
                ),
            )

    def fake_copy_per_species_pdfs(per_species_dir, dst_dir, species_subset=None):
        observed['pdf_dst_dir'] = dst_dir
        observed['pdf_species_subset'] = species_subset

    def fake_load_merged_per_species_metadata(per_species_dir):
        return pandas.DataFrame([
            {'run': 'SRR001', 'extra_metric': 1},
            {'run': 'SRR002', 'extra_metric': 2},
            {'run': 'SRR003', 'extra_metric': 3},
        ])

    def fake_merge_metadata_by_run(source_df, updated_metadata, **kwargs):
        return source_df.copy()

    def fake_save_exclusion_plot_pdf(df_metadata, out_pdf_path, y_label, font_size):
        observed['plot_path'] = out_pdf_path

    monkeypatch.setattr('amalgkit.rerun.resolve_per_species_input', fake_resolve_per_species_input)
    monkeypatch.setattr('amalgkit.rerun._build_per_species_args', fake_build_per_species_args)
    monkeypatch.setattr('amalgkit.rerun.generate_per_species_tables', fake_generate_per_species_tables)
    monkeypatch.setattr('amalgkit.rerun._copy_species_tables', fake_copy_species_tables)
    monkeypatch.setattr('amalgkit.rerun.copy_per_species_pdfs', fake_copy_per_species_pdfs)
    monkeypatch.setattr('amalgkit.rerun.load_merged_per_species_metadata', fake_load_merged_per_species_metadata)
    monkeypatch.setattr('amalgkit.rerun.merge_metadata_by_run', fake_merge_metadata_by_run)
    monkeypatch.setattr('amalgkit.rerun.save_exclusion_plot_pdf', fake_save_exclusion_plot_pdf)

    rerun_main(_build_args(tmp_path, check='finalize'))

    assert observed['selected_species'] == ['Homo sapiens', 'Mus musculus']
    assert os.path.basename(observed['plot_path']) == 'finalize_exclusion.pdf'


def test_rerun_dry_run_writes_manifest_without_creating_outputs(tmp_path):
    metadata_dir = tmp_path / 'metadata'
    metadata_dir.mkdir()
    metadata_path = metadata_dir / 'metadata.tsv'
    _write_metadata(metadata_path)

    sanity_dir = tmp_path / 'sanity'
    sanity_dir.mkdir()
    report_path = sanity_dir / 'sanity_report.json'
    _write_report(
        path_report=report_path,
        out_dir=tmp_path,
        metadata_path=metadata_path,
        summary=[
            {'check': 'getfastq'},
            {'check': 'merge'},
            {'check': 'busco'},
        ],
        issues=[
            {'check': 'getfastq', 'severity': 'error', 'target_type': 'run', 'target_id': 'SRR002'},
            {'check': 'merge', 'severity': 'error', 'target_type': 'global', 'target_id': 'metadata'},
            {'check': 'merge', 'severity': 'error', 'target_type': 'species', 'target_id': 'Mus musculus'},
            {'check': 'busco', 'severity': 'warning', 'target_type': 'global', 'target_id': 'busco_completeness'},
        ],
    )

    rerun_main(_build_args(tmp_path, dry_run=True, include_warnings=True))

    manifest_path = tmp_path / 'sanity' / 'rerun_manifest.json'
    assert manifest_path.exists()
    manifest = json.loads(manifest_path.read_text())
    assert manifest['dry_run'] is True
    log = sanity_dir / 'rerun_runtime.log'
    assert manifest['runtime_log_path'] == str(log)
    assert log.read_text().startswith('amalgkit rerun started at ')
    checks = {row['check']: row for row in manifest['checks']}
    assert checks['getfastq']['target_runs'] == ['SRR002']
    assert checks['merge']['target_species'] == ['Homo sapiens', 'Mus musculus']
    assert checks['merge']['selection_basis'] == 'global_issue_all_species'
    assert checks['busco']['rebuild_summary_only'] is True
    assert checks['busco']['selection_basis'] == 'global_issue_summary_rebuild'
    assert not (tmp_path / 'merge').exists()
    assert not (tmp_path / 'busco').exists()


@pytest.fixture
def planning_run(tmp_path, monkeypatch):
    report = tmp_path / 'report.json'
    metadata = tmp_path / 'metadata.tsv'
    _write_metadata(metadata)
    _write_report(report, tmp_path, metadata, [{'check': 'quant'}], [
        {'check': 'quant', 'severity': 'error', 'target_type': 'run', 'target_id': 'SRR001'},
    ])
    dispatched = []

    def record_dispatch(args, metadata, target_runs, dry_run):
        dispatched.append((target_runs, dry_run))

    monkeypatch.setattr('amalgkit.rerun.rerun_quant_check', record_dispatch)
    args = _build_args(tmp_path, report=str(report), manifest=str(tmp_path / 'plan.json'), dry_run=True)
    log = tmp_path / 'sanity' / 'rerun_runtime.log'
    log.parent.mkdir()
    return args, log, dispatched


@pytest.mark.parametrize('report, problem', [
    pytest.param('[]', 'object', id='root-array'),
    pytest.param('{"summary": {}}', 'summary', id='empty-summary-object'),
    pytest.param('{"summary": [{}, null]}', 'summary[1]', id='bad-summary-row'),
    pytest.param('{"summary": [{"check": false}]}', 'summary[0].check', id='summary-check'),
    pytest.param('{"issues": null}', 'issues', id='null-issues'),
    pytest.param('{"issues": ""}', 'issues', id='empty-issues-string'),
    pytest.param('{"issues": [{}, "private-detail"]}', 'issues[1]', id='bad-issue-row'),
    pytest.param('{"issues": [{"check": []}]}', 'issues[0].check', id='issue-check'),
    pytest.param('{"issues": [{"severity": 1}]}', 'issues[0].severity', id='severity'),
    pytest.param('{"issues": [{"issue_type": null}]}', 'issues[0].issue_type', id='issue-type'),
    pytest.param('{"issues": [{"target_type": {}}]}', 'issues[0].target_type', id='target-type'),
    pytest.param('{"out_dir": null}', 'out_dir', id='null-workspace'),
    pytest.param('{"metadata_path": ["private-detail"]}', 'metadata_path', id='metadata-array'),
    pytest.param('{"issues": [{"check": "other", "target_id": 1}]}', 'issues[0].target_id', id='unselected-id'),
    pytest.param(
        '{"issues": [{"check": "quant", "severity": "error", "target_type": "run", "target_id": null}]}',
        'issues[0].target_id', id='null-matches-literal-None',
    ),
    pytest.param('{"issues": [], "issues": []}', "duplicate key 'issues'", id='duplicate-collection'),
    pytest.param(
        r'{"issues": [{"check": "quant", "severity": "error", "target_type": "run", '
        r'"target_id": "private-detail", "target_\u0069d": "None"}]}',
        "duplicate key 'target_id'", id='conflicting-targets',
    ),
    pytest.param('{"extra": [{"x": 1, "x": 2}]}', "duplicate key 'x'", id='duplicate-extra-key'),
    pytest.param('{"extra": NaN}', 'NaN', id='invalid-constant'),
    pytest.param('{"note": "private-detail",\n"issues": [}', 'line 2 column', id='invalid-json'),
    pytest.param(b'{"note": "\xff"}', 'UTF-8', id='invalid-encoding'),
])
def test_invalid_sanity_report_stops_before_metadata_and_planning(
    tmp_path, planning_run, monkeypatch, report, problem,
):
    import amalgkit.rerun as rerun

    args, log, dispatched = planning_run
    args.dry_run = False
    args.check = 'quant'
    args.metadata = str(tmp_path / 'metadata.tsv')
    pathlib.Path(args.metadata).write_text('run\tscientific_name\nNone\tSpecies A\n')
    pathlib.Path(args.report).write_bytes(report if isinstance(report, bytes) else report.encode())
    manifest = pathlib.Path(args.manifest)
    manifest.write_bytes(b'previous plan')
    log.write_bytes(b'previous log')
    load = Mock(wraps=rerun._load_metadata_from_path)
    plan = Mock(wraps=rerun._build_rerun_plan)
    monkeypatch.setattr(rerun, '_load_metadata_from_path', load)
    monkeypatch.setattr(rerun, '_build_rerun_plan', plan)

    with pytest.raises(ValueError) as error:
        rerun_main(args)

    message = str(error.value)
    assert args.report in message
    assert problem.lower() in message.lower()
    assert 'private-detail' not in message
    load.assert_not_called()
    plan.assert_not_called()
    assert manifest.read_bytes() == b'previous plan'
    assert log.read_bytes() == b'previous log'
    assert dispatched == []


def test_legacy_sanity_report_preserves_lexical_targets_and_optional_fields(tmp_path, planning_run):
    args, _, dispatched = planning_run
    args.metadata = str(tmp_path / 'metadata.tsv')
    pathlib.Path(args.metadata).write_text('run\tscientific_name\nNA\tSpecies A\n0001\tSpecies A\nNone\tSpecies A\n')
    issue = {'check': ' QuAnt ', 'severity': ' ERROR ', 'target_type': ' Run ', 'extra': [1, None]}
    pathlib.Path(args.report).write_text(json.dumps({
        'summary': [{}, {'check': 'future'}, {'check': ' QUANT '}, {'check': 'quant'}],
        'issues': [
            {}, issue, {'check': 'future'}, {'check': 'quant', 'target_id': 'NA'},
            *(dict(issue, target_id=run) for run in (' ', ' None ', '0001', 'NA', '0001')),
        ],
        'extra': {'details': True},
    }))

    rerun_main(args)

    manifest = json.loads(pathlib.Path(args.manifest).read_text())
    assert manifest['requested_checks'] == ['quant']
    assert dispatched == [(['None', '0001', 'NA'], True)]


@pytest.mark.parametrize('report', [{}, {'summary': [], 'issues': []}, {'summary': [{'check': 'future'}]}])
def test_empty_sanity_report_plans_no_work(tmp_path, planning_run, report):
    args, _, dispatched = planning_run
    args.metadata = str(tmp_path / 'metadata.tsv')
    pathlib.Path(args.report).write_text(json.dumps(report))

    rerun_main(args)

    manifest = json.loads(pathlib.Path(args.manifest).read_text())
    assert manifest['requested_checks'] == ['getfastq', 'index', 'quant', 'merge', 'busco', 'finalize']
    assert not any(item['will_execute'] for item in manifest['checks'])
    assert dispatched == []


@pytest.mark.parametrize('check', ['all,merg', 'merg,ALL'])
def test_all_rejects_unknown_check_before_writes_or_dispatch(planning_run, check):
    args, log, dispatched = planning_run
    args.check = check

    with pytest.raises(ValueError, match=r'Unknown rerun check\(s\): merg\.'):
        rerun_main(args)

    assert not pathlib.Path(args.manifest).exists()
    assert not log.exists()
    assert dispatched == []


def test_all_with_known_checks_expands_in_default_order(planning_run):
    args, _, dispatched = planning_run
    args.check = ' MeRgE, ,ALL,quant'
    rerun_main(args)

    manifest = json.loads(pathlib.Path(args.manifest).read_text())
    assert manifest['requested_checks'] == ['getfastq', 'index', 'quant', 'merge', 'busco', 'finalize']
    assert dispatched == [(['SRR001'], True)]


@pytest.mark.parametrize('destination', ['report.json', 'metadata.tsv', 'sanity/rerun_runtime.log', 'sanity'])
def test_manifest_rejection_preserves_inputs_and_log(tmp_path, planning_run, destination):
    args, log, dispatched = planning_run
    log.write_bytes(b'previous log')
    originals = {path: path.read_bytes() for path in (tmp_path / 'report.json', tmp_path / 'metadata.tsv', log)}
    args.manifest = str(tmp_path / destination)

    with pytest.raises((ValueError, IsADirectoryError)):
        rerun_main(args)

    assert {path: path.read_bytes() for path in originals} == originals
    assert dispatched == []


@pytest.mark.parametrize('destination', [
    'café/sanity/rerun_runtime.log', 'café/sanity/RERUN_RUNTIME.LOG', 'cafe\u0301/sanity/rerun_runtime.log',
    'café/sanity/rerun_runtime.log/plan.json', 'café/sanity',
])
def test_manifest_cannot_use_missing_runtime_log_path(tmp_path, planning_run, destination):
    args, _, dispatched = planning_run
    workspace = tmp_path / 'café'
    args.out_dir = str(workspace)
    args.manifest = str(tmp_path / destination)
    with pytest.raises(ValueError, match='manifest.*runtime log'):
        rerun_main(args)
    assert not workspace.exists()
    assert dispatched == []


@pytest.mark.parametrize('component', ['sanity', 'sanity/rerun_runtime.log'])
def test_custom_manifest_rejects_linked_runtime_path(tmp_path, planning_run, component):
    args, log, dispatched = planning_run
    args.dry_run = False
    manifest = pathlib.Path(args.manifest)
    manifest.write_bytes(b'previous plan')
    log.write_bytes(b'keep me')
    link = tmp_path / component
    target = link.rename(tmp_path / 'external')
    link.symlink_to(target)

    with pytest.raises(ValueError, match='symbolic-link'):
        rerun_main(args)

    assert link.is_symlink()
    assert log.read_bytes() == b'keep me'
    assert manifest.read_bytes() == b'previous plan'
    assert dispatched == []


@pytest.mark.parametrize('source', ['report.json', 'metadata.tsv'])
def test_runtime_log_cannot_alias_input(tmp_path, planning_run, source):
    args, log, dispatched = planning_run
    log.hardlink_to(tmp_path / source)
    original = log.read_bytes()

    with pytest.raises(ValueError):
        rerun_main(args)

    assert log.read_bytes() == (tmp_path / source).read_bytes() == original
    assert not pathlib.Path(args.manifest).exists()
    assert dispatched == []


def test_custom_manifest_replaces_log_without_writing_through_hard_link(tmp_path, planning_run, monkeypatch):
    args, log, dispatched = planning_run
    other = tmp_path / 'other'
    other.write_bytes(b'keep me')
    log.hardlink_to(other)
    manifest = pathlib.Path(args.manifest)
    plans = []
    for timestamp in ('2026-01-01T00:00:00', '2026-01-01T00:00:01'):
        monkeypatch.setattr('amalgkit.rerun._now_iso_for_runtime_log', lambda ts=timestamp: ts)
        rerun_main(args)
        assert other.read_bytes() == b'keep me'
        assert log.read_text() == f'amalgkit rerun started at {timestamp}\n'
        plans.append(manifest.read_bytes())

    assert plans[0] == plans[1]
    assert json.loads(plans[0])['runtime_log_path'] == str(log)
    assert dispatched == [(['SRR001'], True)] * 2


def test_manifest_none_skips_both_planning_files(tmp_path, planning_run):
    args, log, dispatched = planning_run
    args.manifest = 'none'
    target = log.parent.rename(tmp_path / 'external')
    log.parent.symlink_to(target, target_is_directory=True)
    rerun_main(args)
    assert not list(target.iterdir())
    assert dispatched == [(['SRR001'], True)]


def test_rerun_merge_honors_redo_no_for_existing_outputs(tmp_path, monkeypatch):
    merge_dir = tmp_path / 'merge'
    species_dir = merge_dir / 'Homo_sapiens'
    species_dir.mkdir(parents=True)
    (species_dir / 'Homo_sapiens_est_counts.tsv').write_text('OLD\n', encoding='utf-8')
    (merge_dir / 'merge_mapping_rate.pdf').write_text('OLD\n', encoding='utf-8')

    metadata = pandas.DataFrame([
        {'scientific_name': 'Homo sapiens', 'run': 'SRR001', 'exclusion': 'no'},
    ])
    metadata_path = tmp_path / 'metadata.tsv'
    metadata.to_csv(metadata_path, sep='\t', index=False)
    report_path = tmp_path / 'sanity_report.json'
    _write_report(
        path_report=report_path,
        out_dir=tmp_path,
        metadata_path=metadata_path,
        summary=[{'check': 'merge'}],
        issues=[{'check': 'merge', 'severity': 'error', 'target_type': 'species', 'target_id': 'Homo sapiens'}],
    )

    monkeypatch.setattr('amalgkit.rerun.merge_species_quant_tables', lambda *args, **kwargs: pytest.fail('merge rerun should not execute'))

    with pytest.raises(AmalgkitExit, match='--redo is set to "no". Exiting.'):
        rerun_main(_build_args(tmp_path, report=str(report_path), metadata=str(metadata_path), check='merge', redo=False))


def test_rerun_merge_failure_keeps_existing_outputs_unchanged(tmp_path, monkeypatch):
    merge_dir = tmp_path / 'merge'
    species_dir = merge_dir / 'Homo_sapiens'
    species_dir.mkdir(parents=True)
    (species_dir / 'Homo_sapiens_est_counts.tsv').write_text('OLD\n')
    pandas.DataFrame([
        {'run': 'SRR001', 'scientific_name': 'Homo sapiens', 'state': 'old'},
    ]).to_csv(merge_dir / 'metadata.tsv', sep='\t', index=False)

    metadata = pandas.DataFrame([
        {'scientific_name': 'Homo sapiens', 'run': 'SRR001', 'exclusion': 'no'},
    ])
    metadata_path = tmp_path / 'metadata.tsv'
    metadata.to_csv(metadata_path, sep='\t', index=False)
    report_path = tmp_path / 'sanity_report.json'
    _write_report(
        path_report=report_path,
        out_dir=tmp_path,
        metadata_path=metadata_path,
        summary=[{'check': 'merge'}],
        issues=[{'check': 'merge', 'severity': 'error', 'target_type': 'species', 'target_id': 'Homo sapiens'}],
    )

    monkeypatch.setattr('amalgkit.rerun.scan_quant_abundance_paths', lambda quant_dir, target_runs=None: {'SRR001': 'abundance'})

    def fake_merge_species_quant_tables(sp, metadata, quant_dir, merge_dir, run_abundance_paths, **options):
        species_dir = os.path.join(merge_dir, 'Homo_sapiens')
        os.makedirs(species_dir, exist_ok=True)
        with open(os.path.join(species_dir, 'Homo_sapiens_est_counts.tsv'), 'w', encoding='utf-8') as handle:
            handle.write('NEW\n')

    monkeypatch.setattr('amalgkit.rerun.merge_species_quant_tables', fake_merge_species_quant_tables)
    monkeypatch.setattr('amalgkit.rerun.merge_fastp_stats_into_metadata', lambda metadata, out_dir, max_workers=None: metadata)
    monkeypatch.setattr('amalgkit.rerun.write_updated_metadata', lambda *args, **kwargs: (_ for _ in ()).throw(RuntimeError('boom')))
    monkeypatch.setattr('amalgkit.rerun.generate_merge_plot_pdfs', lambda *args, **kwargs: None)

    with pytest.raises(RuntimeError, match='boom'):
        rerun_main(_build_args(tmp_path, report=str(report_path), metadata=str(metadata_path), check='merge'))

    assert (species_dir / 'Homo_sapiens_est_counts.tsv').read_text() == 'OLD\n'
    assert pandas.read_csv(merge_dir / 'metadata.tsv', sep='\t').loc[0, 'state'] == 'old'


def test_rerun_finalize_failure_keeps_existing_outputs_unchanged(tmp_path, monkeypatch):
    finalize_dir = tmp_path / 'finalize'
    species_dir = finalize_dir / 'Homo_sapiens'
    species_dir.mkdir(parents=True)
    (species_dir / 'Homo_sapiens_expression.tsv').write_text('OLD\n')
    pandas.DataFrame([
        {'run': 'SRR001', 'scientific_name': 'Homo sapiens', 'state': 'old'},
    ]).to_csv(finalize_dir / 'metadata.tsv', sep='\t', index=False)

    metadata = pandas.DataFrame([
        {'scientific_name': 'Homo sapiens', 'run': 'SRR001', 'exclusion': 'no'},
    ])
    metadata_path = tmp_path / 'metadata.tsv'
    metadata.to_csv(metadata_path, sep='\t', index=False)
    report_path = tmp_path / 'sanity_report.json'
    _write_report(
        path_report=report_path,
        out_dir=tmp_path,
        metadata_path=metadata_path,
        summary=[{'check': 'finalize'}],
        issues=[{'check': 'finalize', 'severity': 'error', 'target_type': 'species', 'target_id': 'Homo sapiens'}],
    )

    monkeypatch.setattr('amalgkit.rerun.resolve_per_species_input', lambda args: (None, str(tmp_path / 'merge')))
    monkeypatch.setattr(
        'amalgkit.rerun._build_per_species_args',
        lambda args, input_dir, tmp_out_dir: SimpleNamespace(batch_effect_alg='none', tmp_out_dir=tmp_out_dir),
    )

    def fake_generate_per_species_tables(args, context):
        tables_dir = os.path.join(args.tmp_out_dir, 'per_species', 'Homo_sapiens', 'tables')
        os.makedirs(tables_dir, exist_ok=True)
        with open(os.path.join(tables_dir, 'Homo_sapiens.metadata.tsv'), 'w', encoding='utf-8') as handle:
            handle.write('run\tstate\nSRR001\tnew\n')
        with open(os.path.join(tables_dir, 'Homo_sapiens.none.tc.tsv'), 'w', encoding='utf-8') as handle:
            handle.write('target_id\tSRR001\ng1\t1\n')

    monkeypatch.setattr('amalgkit.rerun.generate_per_species_tables', fake_generate_per_species_tables)
    monkeypatch.setattr(
        'amalgkit.rerun.load_merged_per_species_metadata',
        lambda per_species_dir: (_ for _ in ()).throw(RuntimeError('boom')),
    )

    with pytest.raises(RuntimeError, match='boom'):
        rerun_main(_build_args(tmp_path, report=str(report_path), metadata=str(metadata_path), check='finalize'))

    assert (species_dir / 'Homo_sapiens_expression.tsv').read_text() == 'OLD\n'
    assert pandas.read_csv(finalize_dir / 'metadata.tsv', sep='\t').loc[0, 'state'] == 'old'

# ---------------------------------------------------------------------------
# Regression: the rerun manifest must be reproducible and interrupted
# backup/commit transactions must recover without discarding the old outputs.
# ---------------------------------------------------------------------------

def test_rerun_manifest_has_explicit_deterministic_schema_version():
    from amalgkit.rerun import RERUN_MANIFEST_SCHEMA_VERSION, _build_rerun_manifest

    manifest = _build_rerun_manifest(
        report_path='report.json',
        out_dir='out',
        metadata_path='metadata.tsv',
        requested_checks=['merge'],
        allowed_runs={'SRR001'},
        allowed_species={'Homo sapiens'},
        include_warnings=False,
        dry_run=True,
        plan=[{'check': 'merge', 'will_execute': True}],
    )
    assert manifest['schema_version'] == RERUN_MANIFEST_SCHEMA_VERSION
    assert 'generated_at' not in manifest
    # Two identical invocations yield byte-identical manifests (after re-serialization).
    manifest2 = _build_rerun_manifest(
        report_path='report.json',
        out_dir='out',
        metadata_path='metadata.tsv',
        requested_checks=['merge'],
        allowed_runs={'SRR001'},
        allowed_species={'Homo sapiens'},
        include_warnings=False,
        dry_run=True,
        plan=[{'check': 'merge', 'will_execute': True}],
    )
    assert json.dumps(manifest, sort_keys=True) == json.dumps(manifest2, sort_keys=True)


def test_commit_staged_paths_preserves_unjournaled_backup_for_manual_recovery(tmp_path):
    from amalgkit.rerun import _commit_staged_paths

    target_root = tmp_path / 'target'
    staged_root = tmp_path / 'stage'
    target_root.mkdir()
    staged_root.mkdir()
    (target_root / 'summary.pdf').write_text('old', encoding='utf-8')
    (staged_root / 'summary.pdf').write_text('new', encoding='utf-8')
    parent_dir = tmp_path

    # An unknown backup may contain the only copy of user output and must not be deleted.
    stale = parent_dir / 'amalgkit_rerun_backup_stale'
    stale.mkdir()
    (stale / 'orphan.txt').write_text('x', encoding='utf-8')

    with pytest.raises(RuntimeError, match='Unjournaled rerun backup was preserved'):
        _commit_staged_paths(str(target_root), str(staged_root), ['summary.pdf'])

    assert (stale / 'orphan.txt').read_text(encoding='utf-8') == 'x'
    assert (target_root / 'summary.pdf').read_text(encoding='utf-8') == 'old'


@pytest.mark.parametrize('field, raw_value', [
    pytest.param('state', '"installing", "state": "committed"', id='duplicate-state'),
    pytest.param('paths', '[{"path": "result", "had_original": true, "had_original": false}]',
                 id='duplicate-had-original'),
    pytest.param('paths', r'[{"path": "result", "pa\u0074h": "other", "had_original": false}]',
                 id='duplicate-escaped-path'),
    pytest.param('extra', '{"nested": {"key": 1, "key": 1}}', id='duplicate-nested-key'),
    pytest.param('extra', 'NaN', id='invalid-json-constant'),
    pytest.param(None, 'null', id='null-journal'),
    pytest.param(None, '[]', id='array-journal'),
    pytest.param('schema_version', 'true', id='boolean-version'),
    pytest.param('schema_version', '1.0', id='float-version'),
    pytest.param('state', '[]', id='array-state'),
    pytest.param('state', '{}', id='object-state'),
    pytest.param('target_root', '[]', id='array-target'),
    pytest.param('target_root', r'"/bad\u0000target"', id='nul-in-target'),
    pytest.param('target_root', '"target"', id='relative-target'),
    pytest.param('paths', '{}', id='object-paths'),
    pytest.param('paths', '[]', id='empty-paths'),
    pytest.param('paths', '[[]]', id='array-entry'),
    pytest.param('paths', '[{"path": "result", "had_original": 1}]', id='numeric-had-original'),
    pytest.param('paths', '[{"path": "../result", "had_original": true}]', id='unsafe-path'),
    pytest.param('paths', '[{"path": " other ", "had_original": false}]', id='padded-path'),
    pytest.param('paths', r'[{"path": "\ud800", "had_original": false}]', id='unencodable-path'),
])
def test_recovery_preserves_invalid_transaction(tmp_path, field, raw_value):
    import amalgkit.rerun as rerun_module

    target = tmp_path / 'target'
    backup = tmp_path / (rerun_module.BACKUP_TEMP_PREFIX + 'interrupted')
    target.mkdir()
    backup.mkdir()
    (target / 'result').write_bytes(b'installed')
    (target / 'other').write_bytes(b'unrelated')
    (backup / 'result').write_bytes(b'only original')
    journal = backup / rerun_module.TRANSACTION_MANIFEST_FILENAME

    # Keep repeated keys in the input, including those inside path entries.
    fields = {
        'schema_version': '1',
        'target_root': json.dumps(str(target)),
        'state': '"installing"',
        'paths': '[{"path": "result", "had_original": true}]',
    }
    if field is None:
        text = raw_value
    else:
        fields[field] = raw_value
        text = '{' + ', '.join(f'"{key}": {value}' for key, value in fields.items()) + '}'
    original = text.encode('utf-8')
    journal.write_bytes(original)

    with pytest.raises(RuntimeError) as error:
        rerun_module._recover_target_transactions(str(target))
    assert str(backup) in str(error.value)
    assert journal.read_bytes() == original
    assert (backup / 'result').read_bytes() == b'only original'
    assert (target / 'result').read_bytes() == b'installed'
    assert (target / 'other').read_bytes() == b'unrelated'


class _SimulatedCrash(BaseException):
    pass


def test_failed_rerun_rollback_preserves_original_error_and_recoverable_backup(tmp_path, monkeypatch):
    import amalgkit.rerun as rerun_module

    target = tmp_path / 'target'
    stage = tmp_path / 'stage'
    target.mkdir()
    stage.mkdir()
    (target / 'summary.pdf').write_text('old')
    (stage / 'summary.pdf').write_text('new')
    real_rename = rerun_module._durable_rename
    install_error = OSError('installation failed')

    def fail_install_and_rollback(source, destination):
        if pathlib.Path(source).parent == stage:
            raise install_error
        if pathlib.Path(source).parent.name.startswith(rerun_module.BACKUP_TEMP_PREFIX):
            raise PermissionError('rollback denied')
        return real_rename(source, destination)

    monkeypatch.setattr(rerun_module, '_durable_rename', fail_install_and_rollback)
    with pytest.raises(OSError, match='installation failed') as error:
        _commit_staged_paths(str(target), str(stage), ['summary.pdf'])
    assert error.value is install_error
    backup, = tmp_path.glob(rerun_module.BACKUP_TEMP_PREFIX + '*')
    assert (backup / 'summary.pdf').read_text() == 'old'
    notes = '\n'.join(error.value.__notes__)
    assert 'rollback denied' in notes
    assert str(backup) in notes

    monkeypatch.setattr(rerun_module, '_durable_rename', real_rename)
    rerun_module._recover_target_transactions(str(target))
    assert (target / 'summary.pdf').read_text() == 'old'
    assert not backup.exists()


def _install_rename_crash(monkeypatch, rename_number):
    import amalgkit.rerun as rerun_module

    original_rename = rerun_module._durable_rename
    call_count = {'value': 0}

    def crash_after_rename(source_path, destination_path):
        original_rename(source_path, destination_path)
        call_count['value'] += 1
        if call_count['value'] == rename_number:
            raise _SimulatedCrash()

    monkeypatch.setattr(rerun_module, '_durable_rename', crash_after_rename)
    return rerun_module, original_rename


def _assert_no_transaction_dirs(parent_dir):
    leftovers = [
        name for name in os.listdir(parent_dir)
        if name.startswith('amalgkit_rerun_backup_')
        or name.startswith('amalgkit_rerun_cleanup_')
    ]
    assert leftovers == []


def test_commit_staged_paths_can_retry_after_rejecting_later_symlink(tmp_path):
    target = tmp_path / 'target'
    stage = tmp_path / 'stage'
    target.mkdir()
    stage.mkdir()
    outside = tmp_path / 'outside.txt'
    outside.write_text('untouched', encoding='utf-8')
    (target / 'a.txt').write_text('old-a', encoding='utf-8')
    link = target / 'b.txt'
    link.symlink_to(outside)
    paths = ['a.txt', 'b.txt']
    (stage / 'a.txt').write_text('new-a', encoding='utf-8')
    (stage / 'b.txt').write_text('new-b', encoding='utf-8')

    with pytest.raises(ValueError, match='symbolic-link rerun relative path'):
        _commit_staged_paths(str(target), str(stage), paths)

    assert (target / 'a.txt').read_text(encoding='utf-8') == 'old-a'
    assert link.readlink() == outside
    assert outside.read_text(encoding='utf-8') == 'untouched'
    assert (stage / 'a.txt').read_text(encoding='utf-8') == 'new-a'
    assert (stage / 'b.txt').read_text(encoding='utf-8') == 'new-b'
    _assert_no_transaction_dirs(tmp_path)

    link.unlink()
    _commit_staged_paths(str(target), str(stage), paths)
    assert (target / 'a.txt').read_text(encoding='utf-8') == 'new-a'
    assert (target / 'b.txt').read_text(encoding='utf-8') == 'new-b'
    assert outside.read_text(encoding='utf-8') == 'untouched'
    _assert_no_transaction_dirs(tmp_path)


def test_commit_staged_paths_recovers_crash_after_original_is_backed_up(tmp_path, monkeypatch):
    target_root = tmp_path / 'target'
    staged_root = tmp_path / 'stage'
    target_root.mkdir()
    staged_root.mkdir()
    (target_root / 'summary.pdf').write_text('old', encoding='utf-8')
    (staged_root / 'summary.pdf').write_text('new', encoding='utf-8')
    rerun_module, original_rename = _install_rename_crash(monkeypatch, rename_number=1)

    with pytest.raises(_SimulatedCrash):
        rerun_module._commit_staged_paths(
            str(target_root),
            str(staged_root),
            ['summary.pdf'],
        )

    monkeypatch.setattr(rerun_module, '_durable_rename', original_rename)
    rerun_module._recover_interrupted_transactions(str(tmp_path), str(target_root))
    assert (target_root / 'summary.pdf').read_text(encoding='utf-8') == 'old'
    _assert_no_transaction_dirs(tmp_path)


@pytest.mark.parametrize('had_original', [False, True], ids=['new', 'backed-up'])
@pytest.mark.parametrize('output', ['result', 'result/data.txt'], ids=['file', 'directory'])
def test_prepared_recovery_preserves_later_conflict_before_restoring_anything(
    tmp_path, monkeypatch, had_original, output,
):
    target = tmp_path / 'target'
    stage = tmp_path / 'stage'
    target.mkdir()
    stage.mkdir()
    paths = ['first.txt', 'result', 'last.txt']
    for name in ['first.txt', 'last.txt']:
        (target / name).write_text('old-' + name)
        (stage / name).write_text('new-' + name)
    if had_original:
        (target / output).parent.mkdir(exist_ok=True)
        (target / output).write_text('original')
    (stage / output).parent.mkdir(exist_ok=True)
    (stage / output).write_text('staged')

    # Leave first.txt backed up and last.txt still in place.
    with monkeypatch.context() as crash:
        rerun_module, _ = _install_rename_crash(crash, rename_number=2 if had_original else 1)
        with pytest.raises(_SimulatedCrash):
            _commit_staged_paths(str(target), str(stage), paths)

    backup, = tmp_path.glob(rerun_module.BACKUP_TEMP_PREFIX + '*')
    journal = backup / rerun_module.TRANSACTION_MANIFEST_FILENAME
    prepared = journal.read_bytes()
    assert json.loads(prepared)['state'] == 'prepared'
    (target / output).parent.mkdir(exist_ok=True)
    (target / output).write_text('competing')

    with pytest.raises(RuntimeError) as error:
        rerun_module._recover_target_transactions(str(target))
    assert str(target / 'result') in str(error.value)
    assert str(backup / 'result' if had_original else backup) in str(error.value)
    with pytest.raises(RuntimeError):
        _commit_staged_paths(str(target), str(stage), paths)
    assert journal.read_bytes() == prepared
    assert not (target / 'first.txt').exists()
    assert (backup / 'first.txt').read_text() == 'old-first.txt'
    assert (target / 'last.txt').read_text() == 'old-last.txt'
    assert (target / output).read_text() == 'competing'
    assert (stage / output).read_text() == 'staged'
    if had_original:
        assert (backup / output).read_text() == 'original'

    saved = tmp_path / 'saved'
    saved.mkdir()
    (target / 'result').rename(saved / 'result')
    rerun_module._recover_target_transactions(str(target))
    assert (target / 'first.txt').read_text() == 'old-first.txt'
    assert (target / 'last.txt').read_text() == 'old-last.txt'
    if had_original:
        assert (target / output).read_text() == 'original'
    else:
        assert not (target / 'result').exists()
    _assert_no_transaction_dirs(tmp_path)

    _commit_staged_paths(str(target), str(stage), paths)
    assert (target / output).read_text() == 'staged'
    assert (saved / output).read_text() == 'competing'
    _assert_no_transaction_dirs(tmp_path)


def test_commit_staged_paths_recovers_crash_after_new_output_is_installed(tmp_path, monkeypatch):
    target_root = tmp_path / 'target'
    staged_root = tmp_path / 'stage'
    target_root.mkdir()
    staged_root.mkdir()
    (target_root / 'summary.pdf').write_text('old', encoding='utf-8')
    (staged_root / 'summary.pdf').write_text('new', encoding='utf-8')
    (staged_root / 'new.tsv').write_text('new-only', encoding='utf-8')
    rerun_module, original_rename = _install_rename_crash(monkeypatch, rename_number=3)

    with pytest.raises(_SimulatedCrash):
        rerun_module._commit_staged_paths(
            str(target_root),
            str(staged_root),
            ['summary.pdf', 'new.tsv'],
        )

    assert (target_root / 'summary.pdf').read_text(encoding='utf-8') == 'new'
    assert (target_root / 'new.tsv').read_text(encoding='utf-8') == 'new-only'
    monkeypatch.setattr(rerun_module, '_durable_rename', original_rename)
    rerun_module._recover_interrupted_transactions(str(tmp_path), str(target_root))
    assert (target_root / 'summary.pdf').read_text(encoding='utf-8') == 'old'
    assert not (target_root / 'new.tsv').exists()
    _assert_no_transaction_dirs(tmp_path)


def test_interrupted_rollback_can_resume_safely(tmp_path, monkeypatch):
    target_root = tmp_path / 'target'
    staged_root = tmp_path / 'stage'
    target_root.mkdir()
    staged_root.mkdir()
    for filename in ['a.pdf', 'b.tsv']:
        (target_root / filename).write_text('old-' + filename, encoding='utf-8')
        (staged_root / filename).write_text('new-' + filename, encoding='utf-8')

    rerun_module, original_rename = _install_rename_crash(monkeypatch, rename_number=3)
    with pytest.raises(_SimulatedCrash):
        rerun_module._commit_staged_paths(
            str(target_root),
            str(staged_root),
            ['a.pdf', 'b.tsv'],
        )
    monkeypatch.setattr(rerun_module, '_durable_rename', original_rename)

    rerun_module, recovery_rename = _install_rename_crash(monkeypatch, rename_number=1)
    with pytest.raises(_SimulatedCrash):
        rerun_module._recover_interrupted_transactions(str(tmp_path), str(target_root))
    monkeypatch.setattr(rerun_module, '_durable_rename', recovery_rename)

    rerun_module._recover_interrupted_transactions(str(tmp_path), str(target_root))
    assert (target_root / 'a.pdf').read_text(encoding='utf-8') == 'old-a.pdf'
    assert (target_root / 'b.tsv').read_text(encoding='utf-8') == 'old-b.tsv'
    _assert_no_transaction_dirs(tmp_path)


def test_commit_staged_paths_keeps_new_output_after_committed_crash(tmp_path, monkeypatch):
    import amalgkit.rerun as rerun_module

    target_root = tmp_path / 'target'
    staged_root = tmp_path / 'stage'
    target_root.mkdir()
    staged_root.mkdir()
    (target_root / 'summary.pdf').write_text('old', encoding='utf-8')
    (staged_root / 'summary.pdf').write_text('new', encoding='utf-8')
    original_retire = rerun_module._retire_transaction_dir

    def crash_before_cleanup(_backup_root):
        raise _SimulatedCrash()

    monkeypatch.setattr(rerun_module, '_retire_transaction_dir', crash_before_cleanup)
    with pytest.raises(_SimulatedCrash):
        rerun_module._commit_staged_paths(
            str(target_root),
            str(staged_root),
            ['summary.pdf'],
        )

    monkeypatch.setattr(rerun_module, '_retire_transaction_dir', original_retire)
    rerun_module._recover_interrupted_transactions(str(tmp_path), str(target_root))
    assert (target_root / 'summary.pdf').read_text(encoding='utf-8') == 'new'
    _assert_no_transaction_dirs(tmp_path)


def test_commit_staged_paths_does_not_leave_backup_dirs_on_success(tmp_path):
    from amalgkit.rerun import _commit_staged_paths

    target_root = tmp_path / 'target'
    staged_root = tmp_path / 'stage'
    target_root.mkdir()
    staged_root.mkdir()
    (target_root / 'a.pdf').write_text('old-a', encoding='utf-8')
    (staged_root / 'a.pdf').write_text('new-a', encoding='utf-8')
    (staged_root / 'b.tsv').write_text('new-b', encoding='utf-8')

    _commit_staged_paths(str(target_root), str(staged_root), ['a.pdf', 'b.tsv'])

    assert (target_root / 'a.pdf').read_text(encoding='utf-8') == 'new-a'
    assert (target_root / 'b.tsv').read_text(encoding='utf-8') == 'new-b'
    leftovers = [
        name for name in os.listdir(tmp_path)
        if name.startswith('amalgkit_rerun_backup_')
    ]
    assert leftovers == []


# ---------------------------------------------------------------------------
# Regression: the sanity report schema must be deterministic and the wall-clock
# run time must live in a separate non-reproducible runtime log.
# ---------------------------------------------------------------------------

def test_sanity_report_schema_is_deterministic_and_runtime_log_is_separate(tmp_path):
    from amalgkit.sanity import SANITY_REPORT_SCHEMA_VERSION, _write_sanity_runtime_log

    assert SANITY_REPORT_SCHEMA_VERSION == 1

    runtime_log_path = _write_sanity_runtime_log(str(tmp_path), '2026-01-01T00:00:00')
    assert os.path.basename(runtime_log_path) == 'sanity_runtime.log'
    with open(runtime_log_path, encoding='utf-8') as handle:
        content = handle.read()
    assert '2026-01-01T00:00:00' in content


def test_rerun_species_busco_requires_original_lineage_and_uses_command_defaults(tmp_path, monkeypatch):
    from amalgkit.main import build_main_parser

    metadata_path = tmp_path / 'metadata.tsv'
    _write_metadata(metadata_path)
    report = tmp_path / 'report.json'
    _write_report(report, tmp_path, metadata_path, [{'check': 'busco'}], [
        {'check': 'busco', 'severity': 'error', 'target_type': 'species', 'target_id': 'Mus musculus'}
    ])
    fasta_dir = tmp_path / 'fasta'
    fasta_dir.mkdir()
    (fasta_dir / 'Mus_musculus.fa').write_text('>tx\nATGC\n')
    parser = build_main_parser()
    command = ['rerun', '--out_dir', str(tmp_path), '--report', str(report), '--threads', '1']
    with pytest.raises(ValueError, match='--lineage'):
        rerun_main(parser.parse_args(command))

    observed = []
    def process(*, sp, args, fasta_path, tool, **_):
        observed.append((sp, args.lineage, args.threads, pathlib.Path(fasta_path).name, tool))
    monkeypatch.setattr('amalgkit.rerun.select_busco_tool', lambda args: args.tool)
    monkeypatch.setattr('amalgkit.rerun.process_species_busco', process)
    monkeypatch.setattr('amalgkit.rerun.generate_busco_species_plot',
                        lambda **kwargs: pathlib.Path(kwargs['out_path']).write_bytes(b'plot'))
    rerun_main(parser.parse_args([*command, '--lineage', 'mammalia_odb12', '--tool', 'busco']))
    assert observed == [('Mus musculus', 'mammalia_odb12', 1, 'Mus_musculus.fa', 'busco')]
