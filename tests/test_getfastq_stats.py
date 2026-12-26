import pandas

from amalgkit.getfastq_stats import read_getfastq_stats_row


def test_read_getfastq_stats_row_returns_last_matching_run(tmp_path):
    pandas.DataFrame([
        {'run': 'SRR001', 'num_written': 10},
        {'run': 'SRR002', 'num_written': 20},
        {'run': 'SRR001', 'num_written': 30},
    ]).to_csv(tmp_path / 'getfastq_stats.tsv', sep='\t', index=False)

    row = read_getfastq_stats_row(str(tmp_path), 'SRR001')

    assert int(row['num_written']) == 30


def test_read_getfastq_stats_row_returns_none_for_missing_run(tmp_path):
    pandas.DataFrame([
        {'run': 'SRR002', 'num_written': 20},
    ]).to_csv(tmp_path / 'getfastq_stats.tsv', sep='\t', index=False)

    assert read_getfastq_stats_row(str(tmp_path), 'SRR001') is None


def test_read_getfastq_stats_row_reports_unreadable_file(tmp_path):
    (tmp_path / 'getfastq_stats.tsv').write_bytes(b'\xff')
    warnings = []

    row = read_getfastq_stats_row(str(tmp_path), 'SRR001', warning_writer=warnings.append)

    assert row is None
    assert len(warnings) == 1
    assert 'Failed to read getfastq stats file' in warnings[0]


def test_read_getfastq_stats_row_warns_instead_of_matching_duplicate_run_header(tmp_path):
    path = tmp_path / 'getfastq_stats.tsv'
    path.write_text('run\tnum_written\trun\nSRR001\t10\tSRR002\n', encoding='utf-8')
    warnings = []

    row = read_getfastq_stats_row(str(tmp_path), 'SRR001', warning_writer=warnings.append)

    assert row is None
    assert len(warnings) == 1
    assert str(path) in warnings[0] and 'duplicate' in warnings[0] and 'run' in warnings[0]


def test_read_getfastq_stats_row_warns_instead_of_matching_shifted_run(tmp_path):
    path = tmp_path / 'getfastq_stats.tsv'
    path.write_text('run\tnum_written\n0\tSRR001\t10\n1\tSRR002\t20\n', encoding='utf-8')
    warnings = []

    row = read_getfastq_stats_row(str(tmp_path), 'SRR001', warning_writer=warnings.append)

    assert row is None
    assert len(warnings) == 1
    assert str(path) in warnings[0] and 'more fields than its header' in warnings[0]
