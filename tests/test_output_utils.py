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
