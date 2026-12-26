"""Exact identifier inventories across memory and SQL batch boundaries."""

import os
import sqlite3
from functools import partial

import pytest

from amalgkit.identifier_validation import TargetIdTracker


@pytest.mark.parametrize('limit', [0, 2, 50_000])
def test_inventory_retains_every_lexical_identifier_across_batches(limit):
    ids = ['0001', '1', 'NA', 'a\x00b', 'é', 'e\u0301', "x'); DROP TABLE ids; --"]
    ids += [f'gene_{i:08d}' for i in range(1601)]
    with TargetIdTracker(memory_limit=limit) as tracker:
        assert tracker.add(ids) == set()
        for start in range(0, len(ids), 137):
            batch = ids[start:start + 137]
            assert tracker.add(batch) == set(batch)
        assert tracker.add(['new']) == set()
        assert tracker.add(['new']) == {'new'}


@pytest.mark.parametrize('limit', [2, 50000])
def test_duplicate_batch_does_not_insert_any_new_ids(limit):
    with TargetIdTracker(memory_limit=limit) as tracker:
        assert tracker.add(['first', 'last', 'NA']) == set()
        values = [f'new_{i}' for i in range(1601)]
        values[501], values[1500] = 'first', 'last'
        assert tracker.add(values) == {'first', 'last'}
        novel = [value for value in values if value not in {'first', 'last'}]
        assert tracker.add(novel) == set()
        assert tracker.add(novel) == set(novel)


@pytest.mark.parametrize('raise_error', [False, True])
def test_spilled_inventory_is_removed_after_success_or_failure(raise_error):
    scratch = None
    try:
        with TargetIdTracker(memory_limit=1) as tracker:
            tracker.add([f'ID{i}' for i in range(1001)])
            assert tracker._db.execute('PRAGMA cache_size').fetchone()[0] == -2048
            assert len(tracker._seen) <= tracker.memory_limit
            scratch = tracker._scratch.name
            assert os.path.isdir(scratch)
            if raise_error:
                raise ValueError('controlled failure')
    except ValueError as exc:
        assert raise_error and str(exc) == 'controlled failure'
    assert scratch is not None
    assert not os.path.exists(scratch)


@pytest.mark.parametrize('scan_error_type,close_error_type', [
    (None, sqlite3.OperationalError),
    (ValueError, sqlite3.OperationalError),
    (KeyboardInterrupt, sqlite3.OperationalError),
    (None, KeyboardInterrupt),
])
@pytest.mark.parametrize('cleanup_fails', [False, True])
def test_spill_close_failure_still_attempts_cleanup_and_keeps_primary(
    monkeypatch, request, scan_error_type, close_error_type, cleanup_fails,
):
    close_error = close_error_type('injected close error')
    scan_error = scan_error_type('bad row') if scan_error_type else None

    class FailingConnection(sqlite3.Connection):
        def close(self):
            super().close()
            raise close_error

    def fail_cleanup():
        raise PermissionError('injected removal error')

    monkeypatch.setattr(sqlite3, 'connect', partial(sqlite3.connect, factory=FailingConnection))
    primary = scan_error if scan_error is not None else close_error
    with pytest.raises(type(primary)) as caught, TargetIdTracker(memory_limit=0) as tracker:
        tracker.add(['0001'])
        scratch = tracker._scratch
        request.addfinalizer(scratch.cleanup)
        assert os.path.isfile(os.path.join(scratch.name, 'ids.sqlite3'))
        if cleanup_fails:
            monkeypatch.setattr(scratch, 'cleanup', fail_cleanup)
        if scan_error is not None:
            raise scan_error

    assert caught.value is primary
    assert str(primary) == ('bad row' if scan_error is not None else 'injected close error')
    assert os.path.exists(scratch.name) is cleanup_fails
    notes = getattr(primary, '__notes__', ())
    if scan_error is not None:
        assert any('SQLite' in note and 'injected close error' in note for note in notes)
    if cleanup_fails:
        assert any(scratch.name in note and 'injected removal error' in note for note in notes)
