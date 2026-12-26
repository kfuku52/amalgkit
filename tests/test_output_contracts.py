import bz2
import gzip
import json
import os

import pandas
import pytest

from amalgkit import output_contracts
from amalgkit.identifier_validation import TargetIdTracker
from amalgkit.table_io import read_annotation_tsv, read_identifier_tsv


@pytest.fixture(params=['target_id', 'length', 'eff_length', 'est_counts', 'tpm'])
def ambiguous_abundance(tmp_path, request):
    path = tmp_path / 'R1_abundance.tsv'
    path.write_text(
        f'target_id\tlength\teff_length\test_counts\ttpm\t"{request.param}"\n'
        '0001\t1000\t900\t4.5\t750000\t999\n'
        'NA\t1000\t900\t1.5\t250000\t888\n',
        encoding='utf-8',
    )
    return path, request.param


def test_quant_validator_rejects_duplicate_headers(ambiguous_abundance):
    path, column = ambiguous_abundance
    (path.parent / 'R1_run_info.json').write_text('{"p_pseudoaligned": 90}', encoding='utf-8')

    valid, error = output_contracts.validate_quant_output_files('R1', str(path.parent))

    assert not valid
    assert 'quant abundance table' in error and str(path) in error
    assert 'duplicate' in error and column in error


def test_quant_reader_rejects_duplicate_headers(ambiguous_abundance):
    path, column = ambiguous_abundance
    context = f'quant output for R1 ({path})'
    values = ['est_counts'] if column == 'target_id' else [column]

    with pytest.raises(ValueError) as exc:
        output_contracts.read_quant_abundance(str(path), values, context)

    assert context in str(exc.value)
    assert 'duplicate' in str(exc.value) and column in str(exc.value)


@pytest.mark.parametrize('prefix,values', [
    ('0\t', output_contracts.QUANT_ABUNDANCE_NUMERIC_COLUMNS),
    ('0\t', ['est_counts']),
    ('0\t42\t', ['est_counts']),
])
def test_quant_reader_rejects_surplus_leading_fields(tmp_path, prefix, values):
    path = tmp_path / 'R1_abundance.tsv'
    path.write_text(
        'target_id\tlength\teff_length\test_counts\ttpm\n'
        f'{prefix}0001\t1000\t900\t4.5\t750000\n',
        encoding='utf-8',
    )
    context = f'quant output for R1 ({path})'

    with pytest.raises(ValueError, match='more fields than its header') as exc:
        output_contracts.read_quant_abundance(str(path), values, context)

    assert context in str(exc.value)


@pytest.mark.parametrize('values', [
    output_contracts.QUANT_ABUNDANCE_NUMERIC_COLUMNS,
    ['length'],
], ids=['full', 'partial'])
def test_quant_reader_distinguishes_leading_measurements_from_implicit_index(tmp_path, values):
    path = tmp_path / 'R1_abundance.tsv'
    header = 'length\ttarget_id\teff_length\test_counts\ttpm\n'
    rows = ['1000\t0001\t900\t4.5\t750000\n', '1200\tNA\t1100\t1.5\t250000\n']
    path.write_text(header + ''.join(rows))
    frame = output_contracts.read_quant_abundance(str(path), values, 'quant output')
    assert frame['target_id'].tolist() == ['0001', 'NA']
    assert frame['length'].tolist() == [1000, 1200]

    path.write_text(header + ''.join(f'{i}\t{row}' for i, row in enumerate(rows)))
    with pytest.raises(ValueError, match='quant output.*more fields than its header'):
        output_contracts.read_quant_abundance(str(path), values, 'quant output')


@pytest.fixture
def surplus_after_preview(tmp_path):
    path = tmp_path / 'R1_abundance.tsv'
    # All requested names, in a different order. Truncation would yield a count of 900.
    path.write_text(
        'length\ttarget_id\teff_length\test_counts\ttpm\n'
        '1000\tNA\t900\t1.5\t250000\n'
        '0\t1000\t0001\t900\t4.5\t750000\n',
        encoding='utf-8',
    )
    return path


def test_quant_reader_rejects_surplus_fields_after_preview(surplus_after_preview):
    path = surplus_after_preview
    context = f'quant output for R1 ({path})'
    with pytest.raises(ValueError) as exc:
        output_contracts.read_quant_abundance(str(path), output_contracts.QUANT_ABUNDANCE_NUMERIC_COLUMNS, context)

    assert context in str(exc.value) and 'field' in str(exc.value)


@pytest.mark.parametrize('chunk_size', [1, 2])
def test_streamed_quant_rejects_surplus_fields_after_preview(surplus_after_preview, chunk_size):
    path = surplus_after_preview
    context = f'quant abundance table {path}'
    error = output_contracts.validate_nonempty_table(
        str(path), output_contracts.QUANT_ABUNDANCE_REQUIRED_COLUMNS, context,
        numeric_nonnegative_columns=output_contracts.QUANT_ABUNDANCE_NUMERIC_COLUMNS,
        chunk_size=chunk_size,
    )

    assert context in error and 'field' in error


@pytest.mark.parametrize('target_id', ['"a\tb"', 'x' * 131073], ids=['quoted-tab', 'long-id'])
def test_quant_validator_accepts_lexical_ids_in_exact_header(tmp_path, target_id):
    path = tmp_path / 'R1_abundance.tsv'
    path.write_text(
        '\ufeff\nlength\ttarget_id\teff_length\test_counts\ttpm\n'
        '1000\t0001\t900\t4.5\t750000\n'
        '  \n'
        '1000\t1\t900\t1.5\t250000\n'
        '1000\tNA\t900\t0\t0\n'
        '1000\t"a\n\nb"\t900\t0\t0\n'
        '1000\t"a\nb"\t900\t0\t0\n'
        f'1000\t{target_id}\t900\t0\t0\n',
        encoding='utf-8',
    )
    (tmp_path / 'R1_run_info.json').write_text('{"p_pseudoaligned": 90}', encoding='utf-8')

    assert output_contracts.validate_quant_output_files('R1', str(tmp_path)) == (True, '')
    assert output_contracts.validate_nonempty_table(
        str(path), output_contracts.QUANT_ABUNDANCE_REQUIRED_COLUMNS, 'quant output for R1',
        numeric_nonnegative_columns=output_contracts.QUANT_ABUNDANCE_NUMERIC_COLUMNS, chunk_size=1,
    ) == ''


def test_quant_reader_accepts_partial_table_with_extra_columns(tmp_path):
    path = tmp_path / 'R1_abundance.tsv'
    path.write_text(
        '\ufeff\n"target_id"\tnote\test_counts\tnote\n0001\t"a\tb"\t4.5\tb\nNA\tc\t1.5\td\n',
        encoding='utf-8',
    )
    frame = output_contracts.read_quant_abundance(str(path), ['est_counts'], 'quant output for R1')
    assert frame.to_dict('list') == {'target_id': ['0001', 'NA'], 'est_counts': [4.5, 1.5]}


def test_quant_validator_ignores_unrequested_headers(tmp_path):
    path = tmp_path / 'R1_abundance.tsv'
    path.write_text(
        'target_id\tlength\teff_length\test_counts\ttpm\test_counts.1\tnote\tnote\n'
        '0001\t1000\t900\t4.5\t1000000\t7\ta\tb\n',
        encoding='utf-8',
    )
    (tmp_path / 'R1_run_info.json').write_text('{"p_pseudoaligned": 90}', encoding='utf-8')

    assert output_contracts.validate_quant_output_files('R1', str(tmp_path)) == (True, '')


def test_quant_validator_detects_cross_chunk_duplicate(tmp_path):
    run_id = "SRR001"
    target_ids = ["tx{}".format(index) for index in range(10_001)]
    target_ids[-1] = target_ids[0]
    pandas.DataFrame(
        {
            "target_id": target_ids,
            "length": [100] * len(target_ids),
            "eff_length": [90] * len(target_ids),
            "est_counts": [1] * len(target_ids),
            "tpm": [1] * len(target_ids),
        }
    ).to_csv(tmp_path / (run_id + "_abundance.tsv"), sep="\t", index=False)
    (tmp_path / (run_id + "_run_info.json")).write_text(
        json.dumps({"p_pseudoaligned": 50}),
        encoding="utf-8",
    )
    valid, error = output_contracts.validate_quant_output_files(run_id, str(tmp_path))

    assert not valid
    assert "duplicate target_id" in error


@pytest.mark.parametrize('last_id,valid', [('0001', False), ('001', True), ('NA', True)])
def test_duplicate_validation_remains_exact_after_spilling_to_disk(tmp_path, monkeypatch, last_id, valid):
    path = tmp_path / 'counts.tsv'
    path.write_text('target_id\tcount\n0001\t1\n2\t2\n3\t3\n' + last_id + '\t4\n', encoding='utf-8')
    trackers = []

    def small_tracker():
        tracker = TargetIdTracker(memory_limit=2)
        trackers.append(tracker)
        return tracker

    monkeypatch.setattr(output_contracts, 'TargetIdTracker', small_tracker)
    error = output_contracts.validate_nonempty_table(
        str(path), ['target_id', 'count'], 'counts', numeric_nonnegative_columns=['count'], chunk_size=1,
    )
    assert (error == '') is valid
    assert trackers[0]._scratch is not None
    assert not os.path.exists(trackers[0]._scratch.name)
    if not valid:
        assert 'duplicate target_id values: 0001' in error


@pytest.mark.parametrize('last_row,expected', [
    ('0001\t1\t1\t1\t1', 'table contains duplicate target_id values: 0001.'),
    ('NA\t1\t1\t1\t-1', 'table contains negative values in "tpm".'),
    ('NA\t1\t1\t1\t1\t1', 'Failed to scan table: table contains more fields than its header.'),
    ('NA\t1\t1\t1\t1', ''),
])
@pytest.mark.parametrize('required,numeric_columns', [
    (output_contracts.QUANT_ABUNDANCE_REQUIRED_COLUMNS, output_contracts.QUANT_ABUNDANCE_NUMERIC_COLUMNS),
    (['target_id'], None),
], ids=['quant', 'matrix'])
def test_spill_cleanup_error_preserves_table_diagnostic(
    tmp_path, monkeypatch, request, last_row, expected, required, numeric_columns,
):
    path = tmp_path / 'table.tsv'
    path.write_text('target_id\tlength\teff_length\test_counts\ttpm\n0001\t1\t1\t1\t1\n' + last_row + '\n')

    def validate():
        return output_contracts.validate_nonempty_table(
            str(path), required, 'table', numeric_nonnegative_columns=numeric_columns, chunk_size=1,
        )

    assert validate() == expected

    def fail_cleanup():
        raise PermissionError('injected removal error')

    class FailingCleanupTracker(TargetIdTracker):
        def _spill(self):
            super()._spill()
            request.addfinalizer(self._scratch.cleanup)
            monkeypatch.setattr(self._scratch, 'cleanup', fail_cleanup)

    tracker = FailingCleanupTracker(memory_limit=0)
    monkeypatch.setattr(output_contracts, 'TargetIdTracker', lambda: tracker)
    error = validate()
    assert error.startswith(expected or 'Failed to scan table:')
    assert 'injected removal error' in error
    assert tracker._scratch.name in error
    assert os.path.isfile(os.path.join(tracker._scratch.name, 'ids.sqlite3'))


def test_identifier_reader_preserves_na_ids_without_changing_numeric_na(tmp_path):
    path = tmp_path / 'counts.tsv'
    path.write_text('target_id\tR1\n0001\t1\nNA\tNA\n', encoding='utf-8')
    frame = read_identifier_tsv(path, index_col=0)
    assert frame.index.tolist() == ['0001', 'NA']
    assert pandas.isna(frame.loc['NA', 'R1'])


@pytest.mark.parametrize('name', ['run', 'run.1', 'NA'])
def test_identifier_reader_rejects_duplicate_requested_names(tmp_path, name):
    path = tmp_path / 'runs.tsv.gz'
    path.write_bytes(gzip.compress(f'key\t{name}\t"{name}"\n0001\tA\tB\n'.encode()))

    with pytest.raises(ValueError, match='duplicate') as exc:
        read_identifier_tsv(path, identifier_columns=(0, name), header=0)
    assert str(path) in str(exc.value) and name in str(exc.value)

    assert read_identifier_tsv(path)['key'].tolist() == ['0001']


def test_identifier_reader_accepts_literal_dotted_name_and_unrelated_duplicates(tmp_path):
    path = tmp_path / 'runs.tsv'
    path.write_text('run\trun.1\tnote\tnote\n0001\tNA\ta\tb\n0001\t0002\tc\td\n', encoding='utf-8')

    frame = read_identifier_tsv(path, identifier_columns=('run', 'run.1', 'optional'), low_memory=False)

    assert frame['run'].tolist() == ['0001', '0001']
    assert frame['run.1'].tolist() == ['NA', '0002']


@pytest.mark.parametrize('suffix', ['', '.bz2'])
def test_identifier_reader_uses_checked_file_if_path_is_replaced(tmp_path, monkeypatch, suffix):
    path = tmp_path / f'runs{suffix}'
    replacement = tmp_path / 'replacement'
    for target, data in [(path, b'run\tcount\n0001\t2\n'), (replacement, b'run\trun\nA\tB\n')]:
        target.write_bytes(bz2.compress(data) if suffix else data)

    read_csv = pandas.read_csv

    def replace_after_probe(*args, **kwargs):
        frame = read_csv(*args, **kwargs)
        if kwargs.get('nrows') is not None:
            replacement.replace(path)
        return frame

    monkeypatch.setattr(pandas, 'read_csv', replace_after_probe)
    frame = read_identifier_tsv(path, identifier_columns=('run',))

    assert not replacement.exists()
    assert frame['run'].tolist() == ['0001']


@pytest.mark.parametrize('first,second', [('0', '1'), ('left', 'right')])
@pytest.mark.parametrize('reader,options', [
    (read_identifier_tsv, {'index_col': 0}),
    (read_identifier_tsv, {'identifier_columns': ('run',), 'index_col': 'run', 'header': 0}),
    (read_identifier_tsv, {'identifier_columns': (1,)}),
    (read_annotation_tsv, {'low_memory': False}),
])
def test_tsv_readers_reject_implicit_index(tmp_path, reader, options, first, second):
    path = tmp_path / 'runs.tsv'
    path.write_text(f'run\tcount\n{first}\t0001\t2\n{second}\tNA\t3\n', encoding='utf-8')

    with pytest.raises(ValueError, match='more fields than its header') as exc:
        reader(path, **options)
    assert str(path) in str(exc.value)


def test_tsv_readers_accept_header_only_tables(tmp_path):
    path = tmp_path / 'empty.tsv'
    path.write_text('\trun\tcount\n', encoding='utf-8')

    for frame in (
        read_identifier_tsv(path),
        read_identifier_tsv(path, identifier_columns=('run',)),
        read_annotation_tsv(path),
    ):
        assert frame.empty
        assert frame.columns.tolist() == ['Unnamed: 0', 'run', 'count']


@pytest.mark.parametrize('column', ['count', ''])
def test_tsv_readers_preserve_explicit_index_and_leading_measurements(tmp_path, column):
    path = tmp_path / 'runs.tsv.gz'
    path.write_bytes(gzip.compress(f'{column}\trun\tnote\n1\t0001\t"one\ttwo"\nNA\tNA\t\n'.encode()))
    label = column or 'Unnamed: 0'

    counts = read_identifier_tsv(path, identifier_columns=('run',), index_col='run')
    assert counts.index.tolist() == ['0001', 'NA']
    assert pandas.api.types.is_numeric_dtype(counts[label])
    assert counts.loc['0001', label] == 1
    assert pandas.isna(counts.loc['NA', label])

    annotations = read_annotation_tsv(path, index_col='run')
    assert annotations.loc['0001', 'note'] == 'one\ttwo'
    assert annotations.loc['NA', label] == 'NA'
    assert pandas.isna(annotations.loc['NA', 'note'])


def test_count_matrix_preserves_positional_ids_and_rejects_implicit_index(tmp_path):
    path = tmp_path / 'counts.tsv'
    path.write_text('gene\tR1\n0001\t2\nNA\t3\n')
    frame = output_contracts.read_count_matrix(str(path), allow_positional_id=True)
    assert frame.index.tolist() == ['0001', 'NA']
    assert frame['R1'].tolist() == [2, 3]

    path.write_text('gene\tR1\n0\t0001\t2\n1\tNA\t3\n')
    with pytest.raises(ValueError, match='Count matrix.*more fields than its header'):
        output_contracts.read_count_matrix(str(path), allow_positional_id=True)


@pytest.mark.parametrize(
    'payload,error',
    [
        ('[]', 'must contain an object'),
        ('{', 'Failed to read'),
        ('{}', 'missing'),
        ('{"p_pseudoaligned":true}', 'invalid'),
        ('{"p_pseudoaligned":' + '9' * 500 + '}', 'invalid'),
        ('{"p_pseudoaligned": null}', 'invalid'),
        ('{"p_pseudoaligned": -1}', 'out-of-range'),
        ('{"p_pseudoaligned": NaN}', 'out-of-range'),
    ],
)
def test_run_info_reports_invalid_content(tmp_path, payload, error):
    path = tmp_path / 'run_info.json'
    path.write_text(payload)
    assert error in output_contracts.validate_quant_run_info_json(str(path))


def test_run_info_reports_unreadable_file(tmp_path, monkeypatch):
    def denied(*args, **kwargs):
        raise PermissionError('read denied')
    monkeypatch.setattr('builtins.open', denied)
    assert 'Failed to read quant run info JSON: read denied' == output_contracts.validate_quant_run_info_json(str(tmp_path / 'info.json'))


@pytest.mark.parametrize('chunk_size,rows', [
    (1, 't1\t1\nt2\t2\t3\n'),
    (2, 't1\t1\nt2\t2\t3\n'),
    # Consecutive surplus integers can look like a default RangeIndex.
    (2, 't1\t1\nt2\t2\n0\tt3\t3\n1\tt4\t4\n'),
])
def test_streamed_matrix_rejects_extra_field_after_preview(tmp_path, chunk_size, rows):
    path = tmp_path / 'counts.tsv'
    path.write_text('target_id\tR1\n' + rows)
    with pytest.raises(ValueError, match='field'):
        output_contracts.read_count_matrix(str(path))
    error = output_contracts.validate_nonempty_table(
        str(path), ['target_id'], 'count matrix', numeric_nonnegative_columns=None, chunk_size=chunk_size,
    )
    assert 'count matrix' in error and 'field' in error


def test_streamed_matrix_preserves_quoted_header_and_lexical_ids(tmp_path):
    path = tmp_path / 'counts.tsv'
    path.write_text(
        '\n"run\t""A""\nB"\ttarget_id\t0001\tNA\n'
        '1\t0001\t2\t3\n  \n1\t1\t2\t3\n1\tNA\t2\t3\n'
        '1\t"a\t""b""\n\nc"\t2\t3\n',
        encoding='utf-8-sig', newline='\r\n',
    )
    assert output_contracts.validate_nonempty_table(
        str(path), ['target_id'], 'counts', numeric_nonnegative_columns=None, chunk_size=1,
    ) == ''
