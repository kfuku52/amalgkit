import os
from pathlib import Path
from types import SimpleNamespace

import pandas
import pytest

from amalgkit import output_utils
from amalgkit.table_io import read_identifier_tsv


@pytest.mark.parametrize('suffix', ['.tsv', '.tsv.gz', '.tsv.bz2', '.tsv.xz', '.tar.gz'])
def test_atomic_dataframe_roundtrip_preserves_compression_and_identifiers(tmp_path, suffix):
    output = tmp_path / ('metadata' + suffix)
    frame = pandas.DataFrame({'run': ['0001', '1', 'NA'], 'count': [1, 2, 3]})
    output_utils.atomic_write_dataframe(frame, output, sep='\t', index=False)
    pandas.testing.assert_frame_equal(read_identifier_tsv(output), frame)


@pytest.mark.parametrize('dtype', ['object', 'string', 'category'])
def test_atomic_tsv_cleans_text_consistently_across_dtypes(tmp_path, dtype):
    output = tmp_path / 'labels.tsv'
    frame = pandas.DataFrame({
        'id': ['0001', '1', 'NA', '0002', '0003'],
        'label': ['  a\t\r\nb ', 'a b', 'a\rb', '\t ', None],
    }, dtype=dtype)
    original = frame.copy()

    output_utils.atomic_write_dataframe(frame, output, sep='\t', index=False, na_rep='<missing>')

    assert output.read_bytes() == (
        b'id\tlabel\n0001\ta b\n1\ta b\nNA\ta b\n0002\t\n0003\t<missing>\n'
    )
    pandas.testing.assert_frame_equal(frame, original)


def test_atomic_tsv_cleans_only_strings_in_mixed_categories(tmp_path):
    output = tmp_path / 'mixed.tsv'
    timestamp = pandas.Timestamp('2024-01-01')
    frame = pandas.DataFrame({
        'label': pandas.Categorical(
            [(3, 4), ' x\ny ', None, 'x y'], categories=[(3, 4), ' x\ny ', 'x y'], ordered=True,
        ),
        'number': pandas.Categorical([2**60 + 1, None, 1, 1], categories=[1, 2**60 + 1, 'unused\tlabel']),
        'when': pandas.Categorical([timestamp, None, None, timestamp], categories=[timestamp, 'unused\tlabel']),
        'count': pandas.Categorical([1, 2, None, 2]),
        'flag': pandas.Categorical([True, None, False, True]),
        'value': pandas.array([1, None, 3, 4], dtype='Int64'),
    })
    original = frame.copy()
    expected = frame.copy()
    expected['label'] = [(3, 4), 'x y', None, 'x y']
    options = dict(sep='\t', index=False, na_rep='<missing>')

    output_utils.atomic_write_dataframe(frame, output, **options)

    assert output.read_bytes() == expected.to_csv(**options).encode()
    pandas.testing.assert_frame_equal(frame, original)


def test_atomic_tsv_cleans_repeated_column_names_independently(tmp_path):
    output = tmp_path / 'labels.tsv'
    frame = pandas.DataFrame({
        'first': pandas.Categorical(['  a\tb ', None]),
        'second': ['c\nd', '0001'],
    })
    frame.columns = ['label', 'label']

    output_utils.atomic_write_dataframe(frame, output, sep='\t', index=False)

    assert output.read_bytes() == b'label\tlabel\na b\tc d\n\t0001\n'


def test_atomic_csv_leaves_categorical_text_unchanged(tmp_path):
    output = tmp_path / 'labels.csv'
    frame = pandas.DataFrame({'label': pandas.Categorical(['  a\tb ', 'c\r\nd', None])})
    expected = frame.to_csv(index=False)

    output_utils.atomic_write_dataframe(frame, output, index=False)

    assert output.read_bytes() == expected.encode()


def test_atomic_output_cleans_temporary_file_when_mode_probe_fails(tmp_path, monkeypatch):
    output = tmp_path / 'metadata.tsv'
    output.write_text('previous data\n')

    def fail_mode_probe(*args, **kwargs):
        raise OSError('mode probe failed')

    monkeypatch.setattr(output_utils, 'get_default_creation_mode', fail_mode_probe)
    with pytest.raises(OSError, match='mode probe failed'):
        with output_utils.atomic_output_path(output):
            pytest.fail('writer must not start after preparation failed')
    assert output.read_text() == 'previous data\n'
    assert list(tmp_path.iterdir()) == [output]


@pytest.fixture
def output_os(monkeypatch):
    # Keep fault injection local to output_utils, including when pytest closes its own fds.
    local_os = SimpleNamespace(**vars(os))
    monkeypatch.setattr(output_utils, 'os', local_os)
    return local_os


@pytest.mark.parametrize('fail_at, removal', [(1, 'unlink'), (2, 'remove')], ids=['temporary', 'probe'])
@pytest.mark.parametrize('error_type', [OSError, KeyboardInterrupt])
@pytest.mark.parametrize('cleanup_fails', [False, True])
def test_atomic_output_close_failure(tmp_path, output_os, fail_at, removal, error_type, cleanup_fails):
    output = tmp_path / 'result'
    output.write_bytes(b'original')
    output.chmod(0o640)
    primary = error_type('close failed')
    closed = []
    leftovers = []

    def close(fd):
        closed.append(fd)
        assert len(closed) <= fail_at
        os.close(fd)
        if len(closed) == fail_at:
            raise primary

    def fail_removal(path):
        leftovers.append(Path(path))
        raise PermissionError('removal denied')

    output_os.close = close
    if cleanup_fails:
        setattr(output_os, removal, fail_removal)
    with pytest.raises(error_type) as caught:
        with output_utils.atomic_output_path(output):
            pytest.fail('writer entered after a failed close')

    assert caught.value is primary
    assert len(closed) == fail_at
    assert output.read_bytes() == b'original'
    assert output.stat().st_mode & 0o777 == 0o640
    assert set(tmp_path.iterdir()) == {output, *leftovers}
    if cleanup_fails:
        (path,) = leftovers
        assert any(str(path) in note and 'removal denied' in note for note in primary.__notes__)


@pytest.mark.parametrize('directory', [False, True], ids=['file', 'directory'])
@pytest.mark.parametrize('mode_fails', [False, True])
def test_mode_probe_removal_failure(tmp_path, output_os, directory, mode_fails):
    primary = KeyboardInterrupt('mode read interrupted')
    cleanup = PermissionError('removal denied')

    # Interrupt the mode read after the probe's identity has been established.
    class InterruptedStat:
        def __init__(self, path_or_fd):
            info = os.lstat(path_or_fd) if directory else os.fstat(path_or_fd)
            self.st_dev = info.st_dev
            self.st_ino = info.st_ino

        @property
        def st_mode(self):
            raise primary

    def fail_removal(path):
        raise cleanup

    if mode_fails:
        setattr(output_os, 'lstat' if directory else 'fstat', InterruptedStat)
    setattr(output_os, 'rmdir' if directory else 'remove', fail_removal)
    expected = primary if mode_fails else cleanup
    with pytest.raises(type(expected)) as caught:
        output_utils.get_default_creation_mode(tmp_path, is_directory=directory)

    assert caught.value is expected
    (probe,) = tmp_path.iterdir()
    assert probe.is_dir() == directory
    if mode_fails:
        assert any(str(probe) in note and str(cleanup) in note for note in primary.__notes__)


@pytest.mark.parametrize('directory', [False, True], ids=['file', 'directory'])
def test_mode_probe_creation_collision_preserves_existing_entry(tmp_path, monkeypatch, directory):
    monkeypatch.setattr(output_utils, 'uuid', SimpleNamespace(uuid4=lambda: SimpleNamespace(hex='fixed')))
    existing = tmp_path / '.amalgkit_mode_probe_fixed'
    if directory:
        existing.mkdir()
    else:
        existing.write_bytes(b'untouched')

    with pytest.raises(FileExistsError):
        output_utils.get_default_creation_mode(tmp_path, is_directory=directory)
    assert existing.exists()
    if not directory:
        assert existing.read_bytes() == b'untouched'


@pytest.mark.parametrize('stat_fails', [False, True])
def test_mode_probe_never_recurses(tmp_path, output_os, stat_fails):
    def populate_probe(path, mode):
        os.mkdir(path, mode)
        Path(path, 'keep').write_bytes(b'untouched')

    def fail_stat(path):
        raise OSError('stat failed')

    output_os.mkdir = populate_probe
    if stat_fails:
        output_os.lstat = fail_stat
    with pytest.raises(OSError) as caught:
        output_utils.get_default_creation_mode(tmp_path, is_directory=True)
    (probe,) = tmp_path.iterdir()
    assert (probe / 'keep').read_bytes() == b'untouched'
    if stat_fails:
        assert str(caught.value) == 'stat failed'
        assert any(str(probe) in note and 'ownership' in note for note in caught.value.__notes__)
    else:
        assert caught.value.filename == str(probe)


@pytest.mark.parametrize('probe', [False, True], ids=['temporary', 'probe'])
@pytest.mark.parametrize('symlink', [False, True], ids=['replacement', 'symlink'])
@pytest.mark.parametrize('failure', ['fstat', 'close'])
def test_preparation_failure_preserves_replaced_entry(tmp_path, output_os, probe, symlink, failure):
    moved = tmp_path / 'moved'
    primary = OSError(f'{failure} failed')
    closed = []

    def replace_and_fail(fd):
        (path,) = tmp_path.iterdir()
        path.rename(moved)
        if symlink:
            path.symlink_to(moved)
        else:
            path.write_bytes(b'untouched')
        raise primary

    def close(fd):
        closed.append(fd)
        assert len(closed) == 1
        os.close(fd)
        if failure == 'close':
            replace_and_fail(fd)

    if failure == 'fstat':
        output_os.fstat = replace_and_fail
    output_os.close = close
    with pytest.raises(OSError) as caught:
        if probe:
            output_utils.get_default_creation_mode(tmp_path, is_directory=False)
        else:
            with output_utils.atomic_output_path(tmp_path / 'result'):
                pytest.fail('writer entered after a preparation failure')
    assert caught.value is primary
    assert len(closed) == 1
    (replacement,) = set(tmp_path.iterdir()) - {moved}
    assert moved.read_bytes() == b''
    if symlink:
        assert replacement.readlink() == moved
    else:
        assert replacement.read_bytes() == b'untouched'
    assert any(str(replacement) in note for note in primary.__notes__)


@pytest.mark.parametrize('fail_at', [1, 2], ids=['temporary', 'probe'])
def test_failed_descriptor_stat_still_closes_once(tmp_path, output_os, fail_at):
    primary = OSError('fstat failed')
    closed = []

    def fail_stat(fd):
        if len(closed) + 1 == fail_at:
            raise primary
        return os.fstat(fd)

    def close(fd):
        closed.append(fd)
        assert len(closed) <= fail_at
        os.close(fd)
        if len(closed) == fail_at:
            raise KeyboardInterrupt('close interrupted')

    output_os.fstat = fail_stat
    output_os.close = close
    with pytest.raises(OSError) as caught:
        with output_utils.atomic_output_path(tmp_path / 'result'):
            pytest.fail('writer entered after a failed descriptor stat')
    assert caught.value is primary
    assert len(closed) == fail_at
    (leftover,) = tmp_path.iterdir()
    assert leftover.name.startswith('amalgkit_atomic_' if fail_at == 1 else '.amalgkit_mode_probe_')
    assert any(str(leftover) in note and 'close interrupted' in note for note in primary.__notes__)
    assert any(str(leftover) in note and 'ownership' in note for note in primary.__notes__)
