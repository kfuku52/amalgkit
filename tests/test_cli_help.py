import subprocess
import sys
from pathlib import Path

import pytest


pytestmark = pytest.mark.slow


REPO_ROOT = Path(__file__).resolve().parents[1]


def run_cli(*args):
    return subprocess.run(
        [sys.executable, '-m', 'amalgkit'] + list(args),
        cwd=REPO_ROOT,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
    )


def test_help_command_exits_zero():
    out = run_cli('help')
    assert out.returncode == 0
    assert 'usage:' in out.stdout.lower()


def test_root_help_documents_debug_tracebacks():
    out = run_cli('--help')
    assert out.returncode == 0
    assert '--debug' in out.stdout
    assert '--log_level' in out.stdout
    assert '--log_file' in out.stdout
    assert 'full traceback' in out.stdout.lower()


def test_help_topic_quant_mentions_backend_specific_index_building():
    out = run_cli('help', 'quant')
    assert out.returncode == 0
    merged = ' '.join((out.stdout + '\n' + out.stderr).lower().split())
    assert '--build_index' in merged
    assert 'kallisto .idx or oarfish .mmi' in merged
    assert '.fa.gz' in merged
    assert '.fasta.gz' in merged


def test_help_topic_quant_works_without_site_packages():
    out = subprocess.run(
        [sys.executable, '-E', '-S', '-B', '-m', 'amalgkit', 'help', 'quant'],
        cwd=REPO_ROOT,
        capture_output=True,
        text=True,
    )
    assert out.returncode == 0, out.stderr
    assert 'usage: amalgkit quant' in out.stdout
    assert '--quant_backend' in out.stdout


def test_help_rejects_legacy_csca_command():
    out = run_cli('help', 'csca')
    assert out.returncode != 0
    merged = (out.stdout + '\n' + out.stderr).lower()
    assert 'invalid choice' in merged


def test_unknown_command_reports_public_choices():
    out = run_cli('unknown')
    assert out.returncode == 2
    assert 'invalid choice' in out.stderr
    assert 'quant' in out.stderr
    assert '_amalgkit_command' not in out.stderr


@pytest.mark.parametrize('command, option, reason', [
    ([], '--unknown', 'unrecognized arguments'),
    ([], '--log_level', 'invalid choice'),
    (['quant'], '--index_lock_poll', 'invalid int value'),
])
def test_parse_errors_redact_url_parts(command, option, reason):
    url = 'https://guest@example.org/data?page=2#section3'
    out = run_cli(*command, f'{option}={url}')

    assert out.returncode == 2
    assert out.stdout == ''
    assert 'usage: amalgkit' in out.stderr
    assert option in out.stderr and reason in out.stderr
    for part in ('guest', 'page=2', 'section3'):
        assert part not in out.stderr
    assert 'https://example.org/data' in out.stderr


def test_dataset_list_skips_runtime_banner():
    out = run_cli('dataset', '--list')
    assert out.returncode == 0
    assert 'available datasets:' in out.stdout.lower()
    assert 'amalgkit dependency' not in out.stdout.lower()
    assert 'amalgkit tool' not in out.stdout.lower()


def test_global_logging_preserves_command_banner(tmp_path):
    # Stop at output path validation, before any analysis or external tool runs.
    invalid_dir = tmp_path / 'file'
    invalid_dir.touch()
    out = run_cli('--log_level', 'WARNING', 'quant', '--out_dir', str(invalid_dir))

    assert out.returncode == 1
    assert 'Output path exists but is not a directory' in out.stderr
    assert 'AMALGKIT dependency numpy:' in out.stdout
    assert 'AMALGKIT tool kallisto:' in out.stdout
    assert 'AMALGKIT tool fastp:' not in out.stdout


@pytest.mark.parametrize('command, option, original', [
    ('sanity', '--metadata', b'run\tscientific_name\n'),
    ('rerun', '--report', b'{}\n'),
])
def test_log_file_cannot_append_to_command_input(tmp_path, command, option, original):
    data = tmp_path / 'input'
    data.write_bytes(original)
    out = run_cli('--log_file', str(data), command, '--out_dir', str(tmp_path), option, str(data))

    assert data.read_bytes() == original
    assert out.returncode == 1
    assert out.stdout == ''
    assert out.stderr.startswith('ERROR: Cannot configure logging: ')
    assert '--log_file' in out.stderr and option in out.stderr


@pytest.mark.parametrize('command, relative, override, label', [
    ('rerun', 'sanity/sanity_report.json', '--metadata', '--report'),
    ('sanity', 'sanity/sanity_report.json', '--metadata', 'sanity_report.json'),
    ('sanity', 'metadata/metadata.tsv', None, '--metadata'),
    ('select', 'metadata/metadata.tsv', '--select_rules_tsv', '--metadata'),
    ('select', 'metadata/metadata_original.tsv', None, 'metadata_original.tsv'),
    ('select', 'metadata/metadata.tsv', '--metadata', 'metadata.tsv'),
    ('select', 'metadata/metadata_original.tsv', '--metadata', 'metadata_original.tsv'),
    ('select', 'metadata/pivot_qualified.tsv', '--metadata', 'pivot_qualified.tsv'),
    ('select', 'metadata/pivot_selected.tsv', '--metadata', 'pivot_selected.tsv'),
    ('select', 'select_rules.tsv', '--metadata', '--select_rules_tsv'),
    ('select', 'select_rules.tsv', '--species_tsv', '--select_rules_tsv'),
])
def test_log_alias_cannot_append_to_workspace_file(tmp_path, command, relative, override, label):
    data = tmp_path / relative
    data.parent.mkdir(exist_ok=True)
    data.write_bytes(b'original\n')
    alias = tmp_path / 'events.jsonl'
    alias.hardlink_to(data)
    options = [override, str(tmp_path / 'other.tsv')] if override else []
    out = run_cli('--log_file', str(alias), command, '--out_dir', str(tmp_path), *options)

    assert data.read_bytes() == b'original\n'
    assert out.returncode == 1
    assert out.stdout == ''
    assert out.stderr.startswith('ERROR: Cannot configure logging: ')
    assert '--log_file' in out.stderr and label in out.stderr


@pytest.mark.parametrize('command, relative, label', [
    ('sanity', 'sanity/sanity_report.json', 'sanity_report.json'),
    ('rerun', 'real/sanity/sanity_report.json', '--report'),
    ('sanity', 'real/metadata/metadata.tsv', '--metadata'),
])
def test_log_file_protects_defaults_with_symlink_dotdot(tmp_path, command, relative, label):
    nested = tmp_path / 'real' / 'nested'
    nested.mkdir(parents=True)
    alias = tmp_path / 'alias'
    alias.symlink_to(nested, target_is_directory=True)
    data = tmp_path / relative
    data.parent.mkdir()
    data.write_bytes(b'original\n')
    out = run_cli('--log_file', str(data), command, '--out_dir', str(alias / '..'))

    assert data.read_bytes() == b'original\n'
    assert out.returncode == 1
    assert out.stdout == ''
    assert out.stderr.startswith('ERROR: Cannot configure logging: ')
    assert '--log_file' in out.stderr and label in out.stderr


def test_existing_log_still_records_invalid_workspace(tmp_path):
    log = tmp_path / 'events.jsonl'
    log.touch()
    invalid_dir = tmp_path / 'file'
    invalid_dir.touch()
    out = run_cli('--log_file', str(log), 'select', '--out_dir', str(invalid_dir))

    assert out.returncode == 1
    assert 'Output path exists but is not a directory' in out.stderr
    assert 'command_failed' in log.read_text(encoding='utf-8')


@pytest.mark.parametrize('debug', [False, True])
def test_log_file_directory_fails_before_dispatch(tmp_path, debug):
    options = ['--debug'] if debug else []
    out = run_cli(*options, '--log_file', str(tmp_path), 'dataset', '--list')

    assert out.returncode == 1
    assert out.stdout == ''
    assert str(tmp_path.resolve()) in out.stderr
    if debug:
        assert 'Traceback (most recent call last)' in out.stderr
        assert 'IsADirectoryError' in out.stderr
    else:
        assert 'Traceback' not in out.stderr
        assert out.stderr.startswith('ERROR: ')
