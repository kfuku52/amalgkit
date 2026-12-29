"""Exercise the standalone merge export with local quantification files."""

from contextlib import contextmanager
import csv
import gzip
import json
import os
from pathlib import Path
import subprocess
import sys

import pytest

from amalgkit.cstmm import get_count_files
from amalgkit.filter_utils import infer_latest_filter_metadata
from amalgkit.main import build_main_parser
from amalgkit.merge import _find_fastp_stats_candidates, merge_main
from amalgkit.per_species_tables import resolve_per_species_input
from amalgkit.rerun import _load_existing_metadata_table, rerun_main
from amalgkit.sanity import sanity_main


pytestmark = pytest.mark.integration


@pytest.fixture
def workspace(tmp_path, monkeypatch):
    monkeypatch.setattr('amalgkit.merge.generate_merge_plot_pdfs', lambda **kwargs: None)
    (tmp_path / 'metadata').mkdir()
    (tmp_path / 'metadata/metadata.tsv').write_text(
        'run\tscientific_name\texclusion\n0001\tSpecies A\tno\n')
    run = tmp_path / 'quant/0001'
    run.mkdir(parents=True)
    (run / '0001_abundance.tsv').write_text(
        'target_id\tlength\teff_length\test_counts\ttpm\nNA\t100\t90\t2\t1000000\n')
    (run / '0001_run_info.json').write_text('{"p_pseudoaligned": 85}')
    return tmp_path


def _export_args(workspace):
    return build_main_parser().parse_args(['merge', '--out_dir', str(workspace), '--gzip'])


def _state(root):
    def entry(path):
        stat = path.lstat()
        content = path.readlink() if path.is_symlink() else path.read_bytes() if path.is_file() else None
        return stat.st_ino, stat.st_mode, content

    return {p.relative_to(root): entry(p) for p in root.rglob('*')}


def _check_new_export(workspace, previous):
    current = _state(workspace)
    [name] = {path.parts[0] for path in current.keys() - previous.keys()}
    assert {p: data for p, data in current.items() if p.parts[0] != name} == previous
    _check_export(workspace / name / 'tables', 85)


def _check_export(export, rate):
    assert export.name == 'tables' and export.parent.name.startswith('merge_gzip_')
    assert export.parent.stat().st_mode & 0o777 == 0o700
    assert list(export.parent.iterdir()) == [export]
    return _check_tables(export, rate)


def _check_tables(export, rate):
    tables = [export / 'metadata.tsv'] + [
        export / 'Species_A' / f'Species_A_{suffix}.tsv'
        for suffix in ('eff_length', 'est_counts', 'tpm', 'quant_model')
    ]
    assert set(export.rglob('*.tsv')) == set(tables)
    assert set(export.rglob('*.gz')) == {p.with_suffix('.tsv.gz') for p in tables}
    for table in tables:
        assert gzip.decompress(table.with_suffix('.tsv.gz').read_bytes()) == table.read_bytes()
    with tables[0].open() as handle:
        [row] = csv.DictReader(handle, delimiter='\t')
    assert row['run'] == '0001' and float(row['mapping_rate']) == rate
    assert tables[1].read_bytes() == b'target_id\t0001\nNA\t90\n'
    assert tables[2].read_bytes() == b'target_id\t0001\nNA\t2\n'
    assert tables[3].read_bytes() == b'target_id\t0001\nNA\t1000000\n'
    assert tables[4].read_bytes() == b'run\tbackend\tlength_model\n0001\tkallisto\teffective\n'
    return tables


@pytest.mark.slow
def test_cli_reports_distinct_exports_without_changing_plain_merge(workspace):
    live = workspace / 'merge'
    command = [sys.executable, '-B', '-m', 'amalgkit', 'merge', '--out_dir', str(workspace)]

    def run(*options):
        result = subprocess.run([*command, *options], cwd=Path(__file__).resolve().parents[1],
                                text=True, capture_output=True)
        assert result.returncode == 0, result.stdout + result.stderr
        return result.stdout

    output = run('--gzip')
    assert not live.exists()
    [first] = workspace.glob('merge_gzip_*/tables')
    assert str(first) in output
    tables = _check_export(first, 85)
    assert (first / 'merge_mapping_rate.pdf').read_bytes().startswith(b'%PDF')
    saved = _state(first.parent)

    run()
    for table in tables:
        assert (live / table.relative_to(first)).read_bytes() == table.read_bytes()

    (workspace / 'quant/0001/0001_run_info.json').write_text('{"p_pseudoaligned": 70}')
    run()
    assert not list(live.rglob('*.gz'))
    assert (live / 'metadata.tsv').read_bytes() != tables[0].read_bytes()
    previous = _state(live)
    output = run('--gzip')
    [second] = set(workspace.glob('merge_gzip_*/tables')) - {first}
    assert str(second) in output
    for table in _check_export(second, 70):
        assert (live / table.relative_to(second)).read_bytes() == table.read_bytes()
    assert _state(live) == previous
    assert _state(first.parent) == saved


def test_export_leaves_pipeline_and_pending_repairs_alone(workspace):
    for name in ('merge/metadata.tsv', 'sanity/sanity_report.json', 'amalgkit_rerun_backup_pending/metadata.tsv',
                 'merge_gzip/metadata.tsv.gz', 'merge_gzip_previous/tables/metadata.tsv.gz'):
        path = workspace / name
        path.parent.mkdir(parents=True)
        path.write_bytes(b'keep')
    previous = _state(workspace)
    merge_main(_export_args(workspace))
    _check_new_export(workspace, previous)


def test_export_does_not_activate_sibling_links(workspace):
    stats = workspace / 'getfastq/0001'
    stats.mkdir(parents=True)
    (stats / 'fastp_stats.tsv').write_text('run\tfastp_duplication_rate\n0001\t0.25\n')
    (workspace / 'saved').mkdir()
    for name, target in (
        ('csfilter/metadata.tsv', '../merge_gzip/metadata.tsv'),
        ('finalize/metadata.tsv', '../merge_gzip/metadata.tsv'),
        ('getfastq/0001/getfastq_stats.tsv', '../../merge_gzip/metadata.tsv'),
        ('getfastq/x', '../merge_gzip/../saved'),
    ):
        link = workspace / name
        link.parent.mkdir(exist_ok=True)
        link.symlink_to(target)

    def check_inputs():
        assert infer_latest_filter_metadata(workspace) is None
        assert _load_existing_metadata_table(workspace / 'finalize/metadata.tsv') is None
        assert _find_fastp_stats_candidates(str(stats.parent), ['0001']) == [('0001', str(stats / 'fastp_stats.tsv'))]
        assert not (workspace / 'getfastq/x').exists()

    check_inputs()
    for _ in range(2):
        previous = _state(workspace)
        merge_main(_export_args(workspace))
        check_inputs()
        _check_new_export(workspace, previous)


def test_sanity_and_rerun_ignore_export_when_live_merge_is_missing(workspace):
    merge_main(_export_args(workspace))
    [snapshot] = workspace.glob('merge_gzip_*')
    saved = _state(snapshot)
    parser = build_main_parser()
    options = ['--out_dir', str(workspace), '--check', 'merge']
    sanity_main(parser.parse_args(['sanity', *options]))
    report = json.loads((workspace / 'sanity/sanity_report.json').read_text())
    [issue] = report['issues']
    assert issue['issue_type'] == 'missing_output'
    assert issue['path'] == str(workspace / 'merge')

    (workspace / 'quant/0001/0001_run_info.json').write_text('{"p_pseudoaligned": 70}')
    rerun_main(parser.parse_args(['rerun', *options]))
    with (workspace / 'merge/metadata.tsv').open() as handle:
        [row] = csv.DictReader(handle, delimiter='\t')
    assert float(row['mapping_rate']) == 70
    assert not list((workspace / 'merge').rglob('*.gz'))
    assert _state(snapshot) == saved


@pytest.mark.parametrize('filename', ['metadata.tsv.gz', 'Species_A_est_counts.tsv.gz'])
@pytest.mark.parametrize('error', [OSError, KeyboardInterrupt])
def test_compression_failure_never_publishes_partial_export(workspace, monkeypatch, filename, error):
    previous = _state(workspace)
    write = gzip.GzipFile.write

    def fail_write(stream, data):
        result = write(stream, data)
        if Path(stream.name).name == filename:
            assert not list(workspace.glob('merge_gzip*'))
            raise error('cannot compress')
        return result

    monkeypatch.setattr(gzip.GzipFile, 'write', fail_write)
    with pytest.raises(error, match='cannot compress'):
        merge_main(_export_args(workspace))
    assert not list(workspace.glob('merge_gzip*'))
    assert not list(workspace.glob('amalgkit_merge_stage_*'))
    assert _state(workspace) == previous


def test_export_requires_metadata_after_plotting(workspace, monkeypatch):
    def remove_metadata(merge_dir, path_metadata_merge):
        Path(path_metadata_merge).unlink()

    monkeypatch.setattr('amalgkit.merge.generate_merge_plot_pdfs', remove_metadata)
    with pytest.raises(FileNotFoundError, match='metadata.tsv'):
        merge_main(_export_args(workspace))
    assert not list(workspace.glob('merge_gzip*'))
    assert not list(workspace.glob('amalgkit_merge_stage_*'))


@pytest.mark.parametrize('damage', ['truncated', 'different'])
def test_export_checks_compressed_contents_before_publication(workspace, monkeypatch, damage):
    live = workspace / 'merge'
    live.mkdir()
    (live / 'metadata.tsv').write_bytes(b'keep')
    previous = _state(workspace)
    gzip_open = gzip.open

    @contextmanager
    def corrupt_copy(path, mode):
        with gzip_open(path, mode) as stream:
            yield stream
        if mode == 'xb' and Path(path).name == 'metadata.tsv.gz':
            copy = Path(path)
            data = copy.read_bytes()
            copy.write_bytes(data[:-4] if damage == 'truncated' else gzip.compress(b'other data'))

    monkeypatch.setattr(gzip, 'open', corrupt_copy)
    with pytest.raises((EOFError, ValueError), match='metadata.tsv|end-of-stream'):
        merge_main(_export_args(workspace))
    assert not list(workspace.glob('merge_gzip*'))
    assert not list(workspace.glob('amalgkit_merge_stage_*'))
    assert _state(workspace) == previous


@pytest.mark.parametrize('token', ['metadata.tsv.gz', 'Metadata.tsv.gz'])
def test_export_rejects_species_colliding_with_metadata_copy(workspace, token):
    (workspace / 'metadata/metadata.tsv').write_text(
        'run\tscientific_name\texclusion\tspecies_token\n'
        f'0001\tSpecies A\tno\t{token}\n')
    with pytest.raises((FileExistsError, ValueError), match='metadata.tsv.gz'):
        merge_main(_export_args(workspace))
    assert not list(workspace.glob('merge_gzip*'))
    assert not list(workspace.glob('amalgkit_merge_stage_*'))


def test_writer_failure_does_not_clean_up_a_replaced_stage(workspace, monkeypatch):
    def replace_stage(merge_dir, **kwargs):
        stage = Path(merge_dir)
        stage.rename(workspace / 'moved')
        stage.mkdir()
        (stage / 'keep').write_bytes(b'original')
        raise OSError('writer failed')

    monkeypatch.setattr('amalgkit.merge.generate_merge_plot_pdfs', replace_stage)
    with pytest.raises(OSError, match='writer failed'):
        merge_main(_export_args(workspace))
    [replacement] = workspace.glob('amalgkit_merge_stage_*')
    assert (replacement / 'keep').read_bytes() == b'original'
    assert not list(workspace.glob('merge_gzip*'))


def test_interrupted_directory_creation_never_blocks_retry(workspace, monkeypatch):
    mkdir = os.mkdir

    def interrupt(path, *args, **kwargs):
        mkdir(path, *args, **kwargs)
        if Path(path).name.startswith('merge_gzip'):
            raise KeyboardInterrupt

    with monkeypatch.context() as patch:
        patch.setattr(os, 'mkdir', interrupt)
        with pytest.raises(KeyboardInterrupt):
            merge_main(_export_args(workspace))
    assert not list(workspace.glob('amalgkit_merge_stage_*'))
    assert not list(workspace.glob('merge_gzip*/*'))
    merge_main(_export_args(workspace))
    [export] = workspace.glob('merge_gzip_*/tables')
    _check_export(export, 85)


def test_failed_identity_lookup_never_removes_unverified_directory(workspace, monkeypatch):
    lstat = os.lstat
    replacement = None

    def fail_lookup(path, *args, **kwargs):
        nonlocal replacement
        if replacement is None and Path(path).name.startswith('merge_gzip_'):
            parent = Path(path)
            parent.rename(workspace / 'moved')
            parent.mkdir()
            replacement = parent.stat()
            raise OSError('identity unavailable')
        return lstat(path, *args, **kwargs)

    monkeypatch.setattr(os, 'lstat', fail_lookup)
    with pytest.raises(OSError, match='identity unavailable'):
        merge_main(_export_args(workspace))
    [other] = workspace.glob('merge_gzip_*')
    assert os.path.samestat(replacement, other.stat())
    assert not list(other.iterdir())
    assert not list(workspace.glob('amalgkit_merge_stage_*'))


@pytest.mark.parametrize('error', [OSError, KeyboardInterrupt])
@pytest.mark.parametrize('replace', [False, True])
def test_failed_publication_preserves_unrelated_directories(workspace, monkeypatch, error, replace):
    rename = os.rename
    private = workspace / 'merge_gzip'
    private.mkdir(mode=0o700)
    previous = _state(workspace)
    replacement = None

    def fail_publish(source, target):
        nonlocal replacement
        if Path(target).name == 'tables':
            parent = Path(target).parent
            assert parent.name.startswith('merge_gzip_') and not list(parent.iterdir())
            _check_tables(Path(source), 85)
            if replace:
                rename(parent, workspace / 'moved')
                parent.mkdir()
                replacement = parent.stat()
            raise error('cannot publish')
        return rename(source, target)

    monkeypatch.setattr(os, 'rename', fail_publish)
    with pytest.raises(error, match='cannot publish'):
        merge_main(_export_args(workspace))
    assert not list(workspace.glob('amalgkit_merge_stage_*'))
    assert not list(workspace.glob('merge_gzip_*/tables'))
    if replace:
        [other] = workspace.glob('merge_gzip_*')
        assert os.path.samestat(replacement, other.stat())
    else:
        assert _state(workspace) == previous


@pytest.mark.parametrize('destination', ['merge_gzip', 'merge_gzip/Species_A'])
def test_export_leaves_dangling_pipeline_alias_alone(workspace, destination):
    live = workspace / 'merge'
    live.symlink_to(destination, target_is_directory=True)
    previous = _state(workspace)
    merge_main(_export_args(workspace))
    assert live.readlink() == Path(destination) and not live.exists()
    _check_new_export(workspace, previous)


@pytest.mark.parametrize('late', [False, True])
def test_export_keeps_recursive_sanity_and_rerun_input_dangling(workspace, monkeypatch, late):
    link = workspace / 'merge/Species_A/saved/Species_A/Species_A_est_counts.tsv'
    link.parent.mkdir(parents=True)
    (link.parent / 'keep').write_bytes(b'live')
    target = workspace / 'merge_gzip/Species_A/Species_A_est_counts.tsv'

    def add_link(**kwargs):
        link.symlink_to(target)

    if late:
        monkeypatch.setattr('amalgkit.merge.generate_merge_plot_pdfs', add_link)
    else:
        add_link()
    previous = (link.parent / 'keep').stat()
    merge_main(_export_args(workspace))
    assert link.readlink() == target and not link.exists()
    assert not (workspace / 'merge_gzip').exists()
    assert not list(workspace.glob('amalgkit_merge_stage_*'))
    assert os.path.samestat(previous, (link.parent / 'keep').stat())
    assert (link.parent / 'keep').read_bytes() == b'live'


@pytest.mark.parametrize(('name', 'target'), [
    ('cstmm', 'merge_gzip'),
    ('cstmm/Species_A', '../merge_gzip/Species_A'),
    ('metadata', 'merge_gzip'),
    ('metadata/metadata.tsv', '../merge_gzip/metadata.tsv'),
    ('merge/metadata.tsv', '../merge_gzip/../metadata.tsv'),
])
def test_export_cannot_change_inferred_inputs(workspace, name, target):
    args = _export_args(workspace)
    source = workspace / 'metadata.tsv'
    (workspace / 'metadata/metadata.tsv').rename(source)
    (workspace / 'metadata').rmdir()
    args.metadata = str(source)
    args.input_dir = 'inferred'
    live = workspace / 'merge'
    live.mkdir()
    link = workspace / name
    link.parent.mkdir(exist_ok=True)
    link.symlink_to(target)
    previous = _state(workspace)
    assert not link.exists()
    before = resolve_per_species_input(args)[1]
    merge_main(args)
    assert resolve_per_species_input(args)[1] == before
    assert link.readlink() == Path(target) and not link.exists()
    _check_new_export(workspace, previous)


def test_export_never_scans_linked_species_directory(workspace, monkeypatch):
    live = workspace / 'merge'
    live.mkdir()
    linked = live / 'Species_A'
    linked.symlink_to(workspace / 'quant/0001', target_is_directory=True)
    scandir = os.scandir

    def guard(path):
        if path in (str(live), str(linked)):
            pytest.fail('Scanned the ordinary merge directory')
        return scandir(path)

    monkeypatch.setattr(os, 'scandir', guard)
    merge_main(_export_args(workspace))
    assert not (workspace / 'merge_gzip').exists()


@pytest.mark.parametrize('links', [
    {'metadata.tsv': '../merge_gzip/metadata.tsv', 'Species_A': '../merge_gzip/Species_A'},
    {'metadata.tsv': '../merge_gzip/metadata.tsv'},
    {'Species_A': '../merge_gzip/Species_A'},
    {'Species_B/alias_est_counts.tsv': '../../merge_gzip/Species_A/Species_A_est_counts.tsv'},
])
def test_export_cannot_activate_links_inside_merge(workspace, links):
    live = workspace / 'merge'
    (live / 'Species_B').mkdir(parents=True)
    counts = live / 'Species_B/Species_B_est_counts.tsv'
    counts.write_bytes(b'keep')
    for name, target in links.items():
        (live / name).symlink_to(target, target_is_directory=name == 'Species_A')
    previous = _state(workspace)
    assert get_count_files(live) == [str(counts)]
    merge_main(_export_args(workspace))
    for name, target in links.items():
        assert (live / name).readlink() == Path(target) and not (live / name).exists()
    assert get_count_files(live) == [str(counts)]
    _check_new_export(workspace, previous)


def test_plain_merge_preserves_native_metadata_filename_handling(workspace):
    source = workspace / 'metadata/metadata.tsv'
    source.write_text('run\tscientific_name\texclusion\tspecies_token\n0001\tSpecies A\tno\tMetadata.tsv\n')
    args = build_main_parser().parse_args(['merge', '--out_dir', str(workspace)])
    live = workspace / 'merge'
    if source.with_name('Metadata.tsv').exists():
        # A case-insensitive filesystem cannot hold both names.
        with pytest.raises(IsADirectoryError, match='metadata.tsv'):
            merge_main(args)
        assert not live.exists()
    else:
        merge_main(args)
        assert (live / 'metadata.tsv').is_file()
        assert (live / 'Metadata.tsv/Metadata.tsv_est_counts.tsv').is_file()
    assert not list(workspace.glob('amalgkit_merge_stage_*'))


def test_direct_matrix_export_keeps_plain_workflow_and_rolls_back(workspace, monkeypatch):
    from amalgkit.merge_plots import _collect_est_count_summaries

    parser = build_main_parser()
    args = ['merge', '--out_dir', str(workspace)]
    merge_main(parser.parse_args(args))
    live = workspace / 'merge'
    previous = _state(live)
    dest = workspace / 'merge_gzip_matrices'
    direct = parser.parse_args([*args, '--gzip-matrices'])
    with pytest.raises(SystemExit):
        parser.parse_args([*args, '--gzip', '--gzip-matrices'])

    def check_stage(merge_dir, **kwargs):
        root = Path(merge_dir)
        assert sorted(p.name for p in root.rglob('*.tsv')) == ['Species_A_quant_model.tsv', 'metadata.tsv']
        assert len(list(root.rglob('*.tsv.gz'))) == 3
        assert _collect_est_count_summaries(root).equals(_collect_est_count_summaries(live))

    monkeypatch.setattr('amalgkit.merge.generate_merge_plot_pdfs', check_stage)
    merge_main(direct)
    assert _state(live) == previous
    for path in dest.rglob('*.tsv.gz'):
        assert gzip.decompress(path.read_bytes()) == (live / path.relative_to(dest).with_suffix('')).read_bytes()
    assert (dest / 'metadata.tsv').read_bytes() == (live / 'metadata.tsv').read_bytes()
    summary = _collect_est_count_summaries(dest)
    assert not summary.empty and summary.equals(_collect_est_count_summaries(live))
    before = _state(dest)

    def break_stage(merge_dir, **kwargs):
        path = next(Path(merge_dir).rglob('*_est_counts.tsv.gz'))
        path.write_bytes(path.read_bytes()[:-5])
        _collect_est_count_summaries(merge_dir)

    monkeypatch.setattr('amalgkit.merge.generate_merge_plot_pdfs', break_stage)
    with pytest.raises(EOFError):
        merge_main(direct)
    assert _state(dest) == before and _state(live) == previous


def test_direct_matrix_plot_reads_checked_chunks(tmp_path):
    import pandas
    from amalgkit.merge_plots import _read_est_count_summary

    plain = tmp_path / 'Species_A_est_counts.tsv'
    compressed = tmp_path / 'Species_A_est_counts.tsv.gz'
    content = b'target_id\t001\t002\n' + b'gene\t0.12345678901234567\t\n' * 5000
    plain.write_bytes(content + b'last\t2\t1\n')
    compressed.write_bytes(gzip.compress(plain.read_bytes()))
    assert _read_est_count_summary(compressed).equals(_read_est_count_summary(plain))
    compressed.write_bytes(gzip.compress(content + b'last\t2\t1\textra\n'))
    with pytest.raises(pandas.errors.ParserError, match='Extra fields'):
        _read_est_count_summary(compressed, strict=True)
