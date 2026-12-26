from types import SimpleNamespace
import json
import subprocess

import pytest

import amalgkit.main as main_module
from amalgkit.logging_utils import configure_logging
from amalgkit.parallel_utils import raise_task_failures
from amalgkit.subprocess_utils import run_logged_command


class _FailingParser:
    def __init__(self, debug):
        self.debug = debug

    def parse_args(self, _argv):
        def fail(_args):
            raise ValueError('diagnostic failure')

        return SimpleNamespace(debug=self.debug, handler=fail)

    def print_help(self):
        raise AssertionError('handler should have been called')


def test_main_debug_mode_prints_traceback(monkeypatch, capsys):
    monkeypatch.setattr(main_module, 'build_main_parser', lambda: _FailingParser(debug=True))

    assert main_module.main(['amalgkit', 'fake']) == 1

    stderr = capsys.readouterr().err
    assert 'Traceback (most recent call last)' in stderr
    assert 'ValueError: diagnostic failure' in stderr


def test_main_default_error_output_remains_concise(monkeypatch, capsys):
    monkeypatch.setattr(main_module, 'build_main_parser', lambda: _FailingParser(debug=False))

    assert main_module.main(['amalgkit', 'fake']) == 1

    stderr = capsys.readouterr().err
    assert stderr == 'ERROR: diagnostic failure\n'


def test_main_reports_nested_task_notes_in_order(monkeypatch, capsys):
    output = OSError('raw output error')
    output.add_note('Output rollback failed: https://guest@example.org/backup?page=2#section3')
    output.add_note('Previous output preserved for recovery at: /work/backup')
    cleanup = OSError('raw cleanup error')
    cleanup.add_note('Temporary output cleanup failed for /work/staging: permission denied')
    with pytest.raises(RuntimeError) as inner:
        raise_task_failures([('write', output)], 'inner failure')

    def handler(_args):
        try:
            raise_task_failures([('batch', inner.value), ('cleanup', cleanup)], 'outer failure')
        except RuntimeError as summary:
            summary.add_note('Check the output directory.')
            raise

    monkeypatch.setattr('amalgkit.dataset.dataset_main', handler)
    assert main_module.main(['amalgkit', 'dataset', '--list']) == 1
    assert capsys.readouterr().err == (
        'ERROR: outer failure\n'
        'Check the output directory.\n'
        'Output rollback failed: https://example.org/backup\n'
        'Previous output preserved for recovery at: /work/backup\n'
        'Temporary output cleanup failed for /work/staging: permission denied\n'
    )


def test_main_visits_shared_task_causes_once_and_ignores_context(monkeypatch, capsys):
    original = OSError('raw failure')
    original.add_note('Previous index files preserved for recovery at: /work/index-backup')
    wrapper = RuntimeError('wrapped failure')
    wrapper.__cause__ = original
    original.__cause__ = wrapper
    original.__context__ = ValueError('unrelated error')
    original.__context__.add_note('Unrelated context note')

    def handler(_args):
        raise_task_failures([('first', wrapper), ('second', wrapper)], 'tasks failed')

    monkeypatch.setattr('amalgkit.dataset.dataset_main', handler)
    assert main_module.main(['amalgkit', 'dataset', '--list']) == 1
    assert capsys.readouterr().err == (
        'ERROR: tasks failed\n'
        'Previous index files preserved for recovery at: /work/index-backup\n'
    )


@pytest.mark.parametrize('debug', [False, True])
def test_timeout_secrets_never_reach_cli_or_jsonl(tmp_path, monkeypatch, capsys, debug):
    log_path = tmp_path / 'log.jsonl'
    url = 'https://USER_SECRET:PASS_SECRET@example.org/data?token=QUERY_SECRET#FRAGMENT_SECRET'

    def runner(command, **_kwargs):
        # Execution still receives the complete, usable URL.
        assert command[-1] == url
        raise subprocess.TimeoutExpired(command, 2, stderr=('fetch failed: ' + url).encode())

    def handler(_args):
        run_logged_command(['curl', url], runner=runner, timeout_seconds=2)

    args = SimpleNamespace(debug=debug, log_level='DEBUG', log_file=str(log_path), handler=handler)
    monkeypatch.setattr(main_module, 'build_main_parser', lambda: SimpleNamespace(parse_args=lambda _argv: args))
    try:
        assert main_module.main(['amalgkit', 'fake']) == 1
        captured = capsys.readouterr()
        all_output = captured.out + captured.err + log_path.read_text(encoding='utf-8')
        for secret in ('USER_SECRET', 'PASS_SECRET', 'QUERY_SECRET', 'FRAGMENT_SECRET'):
            assert secret not in all_output
        assert 'https://example.org/data' in all_output
        records = [json.loads(line) for line in log_path.read_text(encoding='utf-8').splitlines()]
        assert any('TimeoutExpired' in record.get('exception', '') for record in records)
        if debug:
            assert 'Traceback (most recent call last)' in captured.err
    finally:
        configure_logging()


def test_command_error_and_jsonl_redact_urls_with_apostrophes(tmp_path, monkeypatch, capsys):
    log_path = tmp_path / 'log.jsonl'
    command = ['tool', "https://example.org/O'Neil?page=2#intro", 'https://guest@example.org/list?sort=name']
    displayed = ['tool', "https://example.org/O'Neil", 'https://example.org/list']

    def runner(argv, **_kwargs):
        assert argv == command
        raise subprocess.CalledProcessError(2, argv)

    def handler(_args):
        run_logged_command(command.copy(), runner=runner)

    monkeypatch.setattr('amalgkit.dataset.dataset_main', handler)
    try:
        assert main_module.main(['amalgkit', '--log_file', str(log_path), 'dataset', '--list']) == 1
    finally:
        configure_logging()

    captured = capsys.readouterr()
    log = log_path.read_text(encoding='utf-8')
    records = [json.loads(line) for line in log.splitlines()]
    assert ' '.join(displayed) in captured.out
    assert repr(displayed) in captured.err
    assert repr(displayed) in records[-1]['exception']
    for part in ('page=2', '#intro', 'guest@', 'sort=name'):
        assert part not in captured.out + captured.err + log
