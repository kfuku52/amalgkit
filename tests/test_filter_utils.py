import json
import os
from pathlib import Path

import pandas
import pytest

from amalgkit.filter_utils import (
    FILTER_METADATA_STATE_FILENAME,
    get_filter_metadata_state_path,
    infer_latest_filter_metadata,
    merge_metadata_by_run,
    save_exclusion_plot_pdf,
    staged_output_dir,
    write_filter_metadata_state,
)
from amalgkit.output_utils import atomic_output_path


def _write_filter_metadata(out_dir, command):
    metadata_path = out_dir / command / 'metadata.tsv'
    metadata_path.parent.mkdir(parents=True, exist_ok=True)
    metadata_path.write_text('run\texclusion\nR1\tno\n', encoding='utf-8')
    return metadata_path


def test_filter_metadata_state_tracks_last_completed_filter_independent_of_mtime(tmp_path):
    ws_metadata = _write_filter_metadata(tmp_path, 'wsfilter')
    cs_metadata = _write_filter_metadata(tmp_path, 'csfilter')
    write_filter_metadata_state(tmp_path, 'csfilter')
    os.utime(ws_metadata, (2_000_000_000, 2_000_000_000))
    os.utime(cs_metadata, (1_000_000_000, 1_000_000_000))

    assert infer_latest_filter_metadata(tmp_path) == str(cs_metadata)

    write_filter_metadata_state(tmp_path, 'wsfilter')
    os.utime(cs_metadata, (2_000_000_000, 2_000_000_000))
    os.utime(ws_metadata, (1_000_000_000, 1_000_000_000))

    assert infer_latest_filter_metadata(tmp_path) == str(ws_metadata)
    state = json.loads((tmp_path / FILTER_METADATA_STATE_FILENAME).read_text(encoding='utf-8'))
    assert state == {
        'command': 'wsfilter',
        'metadata_path': 'wsfilter/metadata.tsv',
        'schema_version': 1,
    }


def test_filter_metadata_legacy_fallback_is_deterministic_and_warns(tmp_path):
    ws_metadata = _write_filter_metadata(tmp_path, 'wsfilter')
    cs_metadata = _write_filter_metadata(tmp_path, 'csfilter')
    os.utime(ws_metadata, (2_000_000_000, 2_000_000_000))
    os.utime(cs_metadata, (1_000_000_000, 1_000_000_000))

    with pytest.warns(UserWarning, match='legacy deterministic fallback.*csfilter/metadata.tsv'):
        selected = infer_latest_filter_metadata(tmp_path)

    assert selected == str(cs_metadata)


def test_filter_metadata_invalid_state_cannot_escape_expected_stage_path(tmp_path):
    ws_metadata = _write_filter_metadata(tmp_path, 'wsfilter')
    state_path = get_filter_metadata_state_path(tmp_path)
    with open(state_path, 'w', encoding='utf-8') as handle:
        json.dump(
            {
                'schema_version': 1,
                'command': 'wsfilter',
                'metadata_path': '../outside.tsv',
            },
            handle,
        )

    with pytest.warns(UserWarning, match='metadata_path does not match.*legacy deterministic fallback'):
        selected = infer_latest_filter_metadata(tmp_path)

    assert selected == str(ws_metadata)


def test_write_filter_metadata_state_rejects_unknown_command_and_missing_output(tmp_path):
    with pytest.raises(ValueError, match='Unknown filter command'):
        write_filter_metadata_state(tmp_path, 'unknown')
    with pytest.raises(FileNotFoundError, match='Filter metadata was not generated'):
        write_filter_metadata_state(tmp_path, 'wsfilter')


def test_merge_metadata_by_run_rejects_update_runs_absent_from_source():
    source_df = pandas.DataFrame(
        {
            'run': ['R1', 'R2'],
            'mapping_rate': [0.1, 0.2],
        }
    )
    update_df = pandas.DataFrame(
        {
            'run': ['R1', 'R3'],
            'mapping_rate': [0.5, 0.7],
        }
    )

    with pytest.raises(ValueError, match='absent from source metadata: R3'):
        merge_metadata_by_run(source_df, update_df)


def test_merge_metadata_by_run_preserves_numeric_dtype_for_numeric_strings():
    source_df = pandas.DataFrame(
        {
            'run': ['R1', 'R2'],
            'mapping_rate': [0.1, 0.2],
        }
    )
    update_df = pandas.DataFrame(
        {
            'run': ['R1'],
            'mapping_rate': pandas.Series(['0.5'], dtype='object'),
        }
    )

    observed = merge_metadata_by_run(source_df, update_df)

    assert pandas.api.types.is_float_dtype(observed['mapping_rate'].dtype)
    assert observed['mapping_rate'].tolist() == [0.5, 0.2]


def test_merge_metadata_by_run_warns_before_promoting_incompatible_numeric_column():
    source_df = pandas.DataFrame(
        {
            'run': ['R1', 'R2'],
            'mapping_rate': [0.1, 0.2],
        }
    )
    update_df = pandas.DataFrame(
        {
            'run': ['R1'],
            'mapping_rate': ['not_available'],
        }
    )

    with pytest.warns(UserWarning, match='mapping_rate.*float64.*object.*R1'):
        observed = merge_metadata_by_run(source_df, update_df)

    assert pandas.api.types.is_object_dtype(observed['mapping_rate'].dtype)
    assert observed['mapping_rate'].tolist() == ['not_available', 0.2]


def test_merge_metadata_by_run_stringifies_updates_for_string_dtype():
    source_df = pandas.DataFrame(
        {
            'run': pandas.Series(['R1', 'R2'], dtype='string'),
            'total_spots': pandas.Series(['100', '200'], dtype='string'),
        }
    )
    update_df = pandas.DataFrame(
        {
            'run': ['R1'],
            'total_spots': [300],
        }
    )

    observed = merge_metadata_by_run(source_df, update_df)

    assert pandas.api.types.is_string_dtype(observed['total_spots'].dtype)
    assert not pandas.api.types.is_object_dtype(observed['total_spots'].dtype)
    assert observed['total_spots'].tolist() == ['300', '200']


@pytest.mark.slow
def test_save_exclusion_plot_pdf_writes_pdf(tmp_path):
    metadata_df = pandas.DataFrame(
        {
            'scientific_name': [
                'Homo_sapiens',
                'Homo_sapiens',
                'Mus_musculus',
                'Mus_musculus',
                'Danio_rerio',
            ],
            'exclusion': ['no', 'yes', 'no', 'no', 'yes'],
        }
    )
    out_pdf_path = tmp_path / 'exclusion.pdf'

    save_exclusion_plot_pdf(
        df_metadata=metadata_df,
        out_pdf_path=str(out_pdf_path),
        y_label='Sample count',
        font_size=8,
    )

    assert out_pdf_path.exists()
    assert out_pdf_path.stat().st_size > 0


def test_save_exclusion_plot_pdf_warns_and_skips_for_missing_columns(tmp_path):
    metadata_df = pandas.DataFrame({'scientific_name': ['Homo_sapiens']})
    out_pdf_path = tmp_path / 'missing.pdf'

    with pytest.warns(UserWarning, match='Missing scientific_name/exclusion columns'):
        save_exclusion_plot_pdf(
            df_metadata=metadata_df,
            out_pdf_path=str(out_pdf_path),
            y_label='Sample count',
            font_size=8,
        )

    assert not out_pdf_path.exists()


def test_atomic_outputs_use_shareable_default_permissions(tmp_path):
    previous_umask = os.umask(0o022)
    try:
        output_path = tmp_path / 'result.tsv'
        with atomic_output_path(str(output_path)) as temporary_path:
            with open(temporary_path, 'w', encoding='utf-8') as handle:
                handle.write('ready\n')
    finally:
        os.umask(previous_umask)

    assert os.stat(output_path).st_mode & 0o777 == 0o644


def test_staged_output_directory_uses_shareable_default_permissions(tmp_path):
    previous_umask = os.umask(0o022)
    try:
        output_dir = tmp_path / 'result'
        with staged_output_dir(str(output_dir), redo=True) as stage_dir:
            with open(os.path.join(stage_dir, 'ready.txt'), 'w', encoding='utf-8') as handle:
                handle.write('ready\n')
    finally:
        os.umask(previous_umask)

    assert os.stat(output_dir).st_mode & 0o777 == 0o755


def test_staged_output_directory_rechecks_no_redo_at_commit(tmp_path):
    output_dir = tmp_path / 'result'

    with pytest.raises(FileExistsError, match='Use --redo yes'):
        with staged_output_dir(str(output_dir), redo=False) as first_stage:
            with open(os.path.join(first_stage, 'writer.txt'), 'w', encoding='utf-8') as handle:
                handle.write('first\n')
            with staged_output_dir(str(output_dir), redo=False) as second_stage:
                with open(os.path.join(second_stage, 'writer.txt'), 'w', encoding='utf-8') as handle:
                    handle.write('second\n')

    assert (output_dir / 'writer.txt').read_text(encoding='utf-8') == 'second\n'


@pytest.mark.parametrize('interrupt_after_backup', [False, True])
@pytest.mark.parametrize('rollback_fails', [False, True])
def test_staged_output_preserves_previous_data_on_failed_commit(
    tmp_path, monkeypatch, interrupt_after_backup, rollback_fails,
):
    output_dir = tmp_path / 'result'
    output_dir.mkdir()
    (output_dir / 'old.txt').write_text('irreplaceable', encoding='utf-8')
    real_rename = os.rename

    def fail_rename(source, destination):
        if Path(source) == output_dir:
            real_rename(source, destination)
            if interrupt_after_backup:
                raise KeyboardInterrupt('after backup rename')
        elif 'backup_' in Path(source).name:
            if rollback_fails:
                raise PermissionError('rollback denied')
            real_rename(source, destination)
        else:
            raise PermissionError('commit denied')

    monkeypatch.setattr(os, 'rename', fail_rename)
    expected_error = KeyboardInterrupt if interrupt_after_backup else PermissionError
    with pytest.raises(expected_error) as caught:
        with staged_output_dir(str(output_dir), redo=True) as stage:
            (Path(stage) / 'new.txt').write_text('new', encoding='utf-8')

    if rollback_fails:
        backups = list(tmp_path.glob('amalgkit_stage_backup_*'))
        assert len(backups) == 1
        assert (backups[0] / 'old.txt').read_text(encoding='utf-8') == 'irreplaceable'
        assert str(backups[0]) in '\n'.join(caught.value.__notes__)
    else:
        assert (output_dir / 'old.txt').read_text(encoding='utf-8') == 'irreplaceable'
        assert not list(tmp_path.glob('amalgkit_stage_backup_*'))
    assert not Path(stage).exists()


def test_atomic_and_staged_outputs_respect_restrictive_umask(tmp_path):
    previous_umask = os.umask(0o077)
    try:
        output_path = tmp_path / 'private.tsv'
        with atomic_output_path(str(output_path)) as temporary_path:
            with open(temporary_path, 'w', encoding='utf-8') as handle:
                handle.write('private\n')
        output_dir = tmp_path / 'private-dir'
        with staged_output_dir(str(output_dir), redo=True):
            pass
    finally:
        os.umask(previous_umask)

    assert os.stat(output_path).st_mode & 0o777 == 0o600
    assert os.stat(output_dir).st_mode & 0o777 == 0o700


def test_atomic_output_can_replace_read_only_file_and_preserves_mode(tmp_path):
    output_path = tmp_path / 'read-only.tsv'
    output_path.write_text('old\n', encoding='utf-8')
    os.chmod(output_path, 0o444)

    with atomic_output_path(str(output_path)) as temporary_path:
        with open(temporary_path, 'w', encoding='utf-8') as handle:
            handle.write('new\n')

    assert output_path.read_text(encoding='utf-8') == 'new\n'
    assert os.stat(output_path).st_mode & 0o777 == 0o444


@pytest.mark.parametrize('staged', [False, True], ids=['file', 'directory'])
@pytest.mark.parametrize('dangling', [False, True])
@pytest.mark.parametrize('writer_fails', [False, True])
def test_output_removes_temporary_symlink_without_changing_target(tmp_path, staged, dangling, writer_fails):
    def make_entry(root, content, mode):
        if staged:
            root.mkdir()
        data = root / 'data' if staged else root
        data.write_bytes(content)
        root.chmod(mode)
        return data

    output = tmp_path / 'result'
    external = tmp_path / 'external'
    original = make_entry(output, b'original', 0o750)
    if not dangling:
        untouched = make_entry(external, b'untouched', 0o700)

    context = staged_output_dir(output, redo=True) if staged else atomic_output_path(output)
    error = RuntimeError('writer failed')
    with pytest.raises(RuntimeError if writer_fails else ValueError) as caught:
        with context as temporary:
            if staged:
                os.rmdir(temporary)
            else:
                os.unlink(temporary)
            os.symlink(external, temporary, target_is_directory=staged)
            if writer_fails:
                raise error

    if writer_fails:
        assert caught.value is error
    assert not os.path.lexists(temporary)
    assert not output.is_symlink()
    assert original.read_bytes() == b'original'
    assert output.stat().st_mode & 0o777 == 0o750
    if dangling:
        assert not os.path.lexists(external)
    else:
        assert untouched.read_bytes() == b'untouched'
        assert external.stat().st_mode & 0o777 == 0o700


@pytest.mark.parametrize('dangling', [False, True])
def test_atomic_output_rechecks_destination_symlink_after_write(tmp_path, dangling):
    output = tmp_path / 'result'
    external = tmp_path / 'external'
    if not dangling:
        external.write_bytes(b'original')
    with pytest.raises(ValueError, match='symbolic-link output path'):
        with atomic_output_path(output) as temporary:
            Path(temporary).write_bytes(b'new')
            output.symlink_to(external)
    assert output.readlink() == external
    assert not os.path.lexists(temporary)
    if dangling:
        assert not os.path.lexists(external)
    else:
        assert external.read_bytes() == b'original'


@pytest.mark.parametrize('writer_fails', [False, True])
def test_atomic_output_leaves_unexpected_directory_intact(tmp_path, writer_fails):
    output = tmp_path / 'result'
    output.write_bytes(b'original')
    output.chmod(0o750)
    error = RuntimeError('writer failed')
    with pytest.raises(RuntimeError if writer_fails else ValueError) as caught:
        with atomic_output_path(output) as temporary:
            path = Path(temporary)
            path.unlink()
            path.mkdir()
            (path / 'keep').write_bytes(b'untouched')
            path.chmod(0o700)
            if writer_fails:
                raise error
    if writer_fails:
        assert caught.value is error
    assert (path / 'keep').read_bytes() == b'untouched'
    assert path.stat().st_mode & 0o777 == 0o700
    assert output.read_bytes() == b'original'


def test_staged_output_rejects_regular_file_before_backup(tmp_path):
    output = tmp_path / 'result'
    output.mkdir()
    (output / 'old').write_bytes(b'original')
    with pytest.raises(ValueError):
        with staged_output_dir(output, redo=True) as temporary:
            path = Path(temporary)
            path.rmdir()
            path.write_bytes(b'new')
    assert (output / 'old').read_bytes() == b'original'
    assert list(tmp_path.iterdir()) == [output]


def test_staged_output_does_not_clean_up_another_directory_on_writer_error(tmp_path):
    other = tmp_path / 'other'
    other.mkdir()
    (other / 'keep').write_bytes(b'untouched')
    with pytest.raises(RuntimeError, match='writer failed'):
        with staged_output_dir(tmp_path / 'result') as temporary:
            Path(temporary).rmdir()
            other.rename(temporary)
            raise RuntimeError('writer failed')
    assert Path(temporary, 'keep').read_bytes() == b'untouched'


def test_output_allows_regular_file_replacement_and_internal_links(tmp_path):
    output = tmp_path / 'result'
    with staged_output_dir(output) as stage:
        with atomic_output_path(Path(stage, 'data')) as temporary:
            replacement = Path(stage, 'replacement')
            replacement.write_bytes(b'new')
            replacement.replace(temporary)
        Path(stage, 'link').symlink_to('data')
    assert (output / 'link').is_symlink()
    assert (output / 'link').read_bytes() == b'new'


def test_merge_metadata_by_run_rejects_duplicate_source_run_ids():
    source_df = pandas.DataFrame(
        {
            'run': ['R1', 'R1', 'R2'],
            'mapping_rate': [0.1, 0.2, 0.3],
        }
    )
    update_df = pandas.DataFrame(
        {
            'run': ['R1'],
            'mapping_rate': [0.9],
        }
    )

    with pytest.raises(ValueError, match='Source metadata contains duplicate run IDs: R1'):
        merge_metadata_by_run(source_df, update_df)


def test_merge_metadata_by_run_rejects_empty_source_run_ids():
    source_df = pandas.DataFrame(
        {
            'run': ['R1', '', 'R2'],
            'mapping_rate': [0.1, 0.2, 0.3],
        }
    )
    update_df = pandas.DataFrame(
        {
            'run': ['R1'],
            'mapping_rate': [0.9],
        }
    )

    with pytest.raises(ValueError, match='Source metadata contains empty run IDs'):
        merge_metadata_by_run(source_df, update_df)


def test_merge_metadata_by_run_rejects_duplicate_update_run_ids():
    source_df = pandas.DataFrame(
        {
            'run': ['R1', 'R2'],
            'mapping_rate': [0.1, 0.2],
        }
    )
    update_df = pandas.DataFrame(
        {
            'run': ['R1', 'R1'],
            'mapping_rate': [0.7, 0.9],
        }
    )

    with pytest.raises(ValueError, match='Updated metadata contains duplicate run IDs: R1'):
        merge_metadata_by_run(source_df, update_df)


def test_merge_metadata_by_run_rejects_empty_update_run_ids():
    source_df = pandas.DataFrame(
        {
            'run': ['R1', 'R2'],
            'mapping_rate': [0.1, 0.2],
        }
    )
    update_df = pandas.DataFrame(
        {
            'run': ['R1', ''],
            'mapping_rate': [0.9, 0.8],
        }
    )

    with pytest.raises(ValueError, match='Updated metadata contains empty run IDs'):
        merge_metadata_by_run(source_df, update_df)


@pytest.mark.parametrize('dtype, values', [('float64', [1., 2.]), ('Int64', [1, 2]),
                                          ('boolean', [True, False]), ('string', ['old', 'keep'])])
def test_merge_explicit_missing_scores_replace_stale_values_only_for_updated_rows(dtype, values):
    source = pandas.DataFrame({'run': ['R1', 'R2'], 'score': pandas.Series(values, dtype=dtype),
                               'annotation': ['preserve', 'other']})
    update = pandas.DataFrame({'run': ['R1'], 'score': [None], 'annotation': [None]})
    result = merge_metadata_by_run(source, update, overwrite_columns=['score'])
    assert pandas.isna(result.loc[0, 'score'])
    assert result.loc[1, 'score'] == values[1]
    assert result.loc[0, 'annotation'] == 'preserve'
    # Backwards-compatible default for non-generated annotations.
    assert merge_metadata_by_run(source, update).loc[0, 'score'] == values[0]


@pytest.mark.parametrize(
    'dtype, original, replacements',
    [
        ('int8', [1, 2, 3], [7, 8]),
        ('uint64', [2**63 + 1, 2**63 + 2, 2**63 + 3], [2**63 + 7, 2**63 + 8]),
        ('float32', [1.25, 2.5, 3.75], [7.25, 8.5]),
        ('float64', [1.25, 2.5, 3.75], [7.25, 8.5]),
        ('complex128', [1 + 2j, 2 + 3j, 3 + 4j], [7 + 8j, 8 + 9j]),
        ('bool', [True, False, True], [False, True]),
    ],
)
def test_merge_numeric_shuffled_updates_preserve_dtype_order_and_inputs(dtype, original, replacements):
    source = pandas.DataFrame({'run': [' 0001 ', 'NA', '1'], 'score': pandas.Series(original, dtype=dtype)})
    update = pandas.DataFrame({'run': ['1', '0001'], 'score': pandas.Series(replacements, dtype=dtype)})
    source_before = source.copy(deep=True)
    update_before = update.copy(deep=True)
    expected = pandas.DataFrame(
        {'run': ['0001', 'NA', '1'], 'score': pandas.Series([replacements[1], original[1], replacements[0]], dtype=dtype)}
    )

    observed = merge_metadata_by_run(source, update)

    pandas.testing.assert_frame_equal(observed, expected)
    pandas.testing.assert_frame_equal(source, source_before)
    pandas.testing.assert_frame_equal(update, update_before)


def test_merge_numeric_shuffled_updates_preserve_widening_and_missing_policies():
    source = pandas.DataFrame({'run': ['0001', 'NA', '1'], 'score': pandas.Series([1, 2, 3], dtype='int8')})
    update = pandas.DataFrame({'run': ['1', '0001'], 'score': ['8.5', None]})

    observed = merge_metadata_by_run(source, update, overwrite_columns=['score'])

    expected = pandas.DataFrame({'run': ['0001', 'NA', '1'], 'score': [float('nan'), 2., 8.5]})
    pandas.testing.assert_frame_equal(observed, expected)
    expected.loc[0, 'score'] = 1.
    pandas.testing.assert_frame_equal(merge_metadata_by_run(source, update), expected)


def test_merge_string_shuffled_updates_preserve_missing_policies_and_inputs():
    source = pandas.DataFrame(
        {'run': ['0001', 'NA', '1'], 'annotation': pandas.Series(['a', 'b', 'c'], dtype='string[python]')}
    )
    update = pandas.DataFrame({'run': ['1', '0001'], 'annotation': [8, None]})
    source_before = source.copy(deep=True)
    update_before = update.copy(deep=True)
    expected = pandas.DataFrame(
        {'run': ['0001', 'NA', '1'], 'annotation': pandas.Series([None, 'b', '8.0'], dtype='string[python]')}
    )

    pandas.testing.assert_frame_equal(merge_metadata_by_run(source, update, overwrite_columns=['annotation']), expected)
    expected.loc[0, 'annotation'] = 'a'
    pandas.testing.assert_frame_equal(merge_metadata_by_run(source, update), expected)
    pandas.testing.assert_frame_equal(source, source_before)
    pandas.testing.assert_frame_equal(update, update_before)


def test_deprecated_output_helpers_remain_callable(tmp_path):
    from amalgkit.filter_utils import copy_per_species_plots, prepare_output_dir

    plots = tmp_path / 'source' / 'Species' / 'plots'
    with pytest.warns(DeprecationWarning, match='prepare_output_dir'):
        prepare_output_dir(plots)
    (plots / 'plot.pdf').write_bytes(b'plot')
    with pytest.warns(DeprecationWarning, match='copy_per_species_plots'):
        copy_per_species_plots(tmp_path / 'source', tmp_path / 'published')
    assert (tmp_path / 'published' / 'Species' / 'plot.pdf').read_bytes() == b'plot'
