import os
import sys

from amalgkit.table_io import read_identifier_tsv


STATS_IDENTIFIER_COLUMNS = ('run', 'gsa_input_fingerprint', 'getfastq_sampling_input_sha256')


def read_getfastq_stats_row(output_dir, sra_id, warning_writer=None):
    stats_path = os.path.join(output_dir, 'getfastq_stats.tsv')
    if not os.path.isfile(stats_path):
        return None
    try:
        stats_df = read_identifier_tsv(stats_path, identifier_columns=STATS_IDENTIFIER_COLUMNS)
    except Exception as exc:
        if warning_writer is None:
            warning_writer = sys.stderr.write
        warning_writer('Failed to read getfastq stats file {}: {}\n'.format(stats_path, exc))
        return None
    return select_stats_run(stats_df, sra_id)


def select_stats_run(stats_df, sra_id):
    if 'run' not in stats_df.columns:
        return None
    matched = stats_df.loc[stats_df['run'].fillna('').astype(str).str.strip() == str(sra_id)]
    if matched.empty:
        return None
    return matched.iloc[-1]
