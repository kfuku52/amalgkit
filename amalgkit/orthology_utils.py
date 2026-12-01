import csv
import gzip
import os
import re

import numpy
import pandas
from amalgkit.table_io import read_annotation_tsv

from amalgkit.output_contracts import BUSCO_REQUIRED_COLUMNS
from amalgkit.output_utils import atomic_output_path
from amalgkit.parallel_utils import raise_task_failures
from amalgkit.parallel_utils import run_tasks_with_optional_threads as default_run_tasks_with_optional_threads


DEFAULT_SINGLE_COPY_THRESHOLD = 50.0


def validate_single_copy_threshold(single_copy_threshold):
    try:
        threshold = float(single_copy_threshold)
    except (TypeError, ValueError) as exc:
        raise ValueError('single_copy_threshold must be a number greater than 0 and at most 100.') from exc
    if (not numpy.isfinite(threshold)) or (threshold <= 0.0) or (threshold > 100.0):
        raise ValueError('single_copy_threshold must be a number greater than 0 and at most 100.')
    return threshold


def get_single_copy_orthogroup_mask(
    df_genecount,
    species,
    single_copy_threshold=DEFAULT_SINGLE_COPY_THRESHOLD,
):
    species = list(species)
    if len(species) == 0:
        raise ValueError('At least one species is required to select single-copy orthogroups.')
    missing_species = [sp for sp in species if sp not in df_genecount.columns]
    if len(missing_species) > 0:
        raise ValueError(
            'Species column(s) not found in gene-count table: {}'.format(', '.join(missing_species))
        )
    threshold = validate_single_copy_threshold(single_copy_threshold)
    species_counts = df_genecount.loc[:, species].apply(pandas.to_numeric, errors='coerce')
    percent_single_copy = species_counts.eq(1).sum(axis=1).div(float(len(species))).mul(100.0)
    return percent_single_copy.ge(threshold)


def orthogroup_gene_ids(cell):
    """Read comma-separated lexical IDs from an orthogroup species cell."""
    return [gene for field in cell.split(',') if (gene := field.strip()) and gene != '-']


def orthogroup2genecount(file_orthogroup, file_genecount, spp):
    df = read_annotation_tsv(file_orthogroup, header=0, low_memory=False)
    if 'busco_id' not in df.columns:
        raise ValueError('Column "busco_id" is required in orthogroup table: {}'.format(file_orthogroup))
    ids = df['busco_id'].fillna('').str.strip()
    if ids.eq('').any() or ids.duplicated().any():
        raise ValueError(f'Orthogroup table requires unique, nonempty busco_id values: {file_orthogroup}')
    missing_species = [sp for sp in spp if sp not in df.columns]
    if len(missing_species) > 0:
        raise ValueError(
            'Species column(s) not found in orthogroup table ({}): {}'.format(
                file_orthogroup,
                ', '.join(missing_species),
            )
        )
    values = df.loc[:, df.columns.isin(spp)].fillna('')
    counts = values.apply(lambda column: column.map(lambda cell: len(orthogroup_gene_ids(cell))))
    counts.insert(0, 'orthogroup_id', df['busco_id'])
    counts.to_csv(file_genecount, index=False, sep='\t')


def check_ortholog_parameter_compatibility(args):
    orthogroup_table = getattr(args, 'orthogroup_table', None)
    dir_busco = getattr(args, 'dir_busco', None)
    if isinstance(orthogroup_table, str):
        orthogroup_table = orthogroup_table.strip()
        if orthogroup_table == '':
            orthogroup_table = None
    if isinstance(dir_busco, str):
        dir_busco = dir_busco.strip()
        if dir_busco == '':
            dir_busco = None
    if (orthogroup_table is None) and (dir_busco is None):
        raise ValueError('One of --orthogroup_table and --dir_busco should be specified.')
    if (orthogroup_table is not None) and (dir_busco is not None):
        raise ValueError('Only one of --orthogroup_table and --dir_busco should be specified.')
    return orthogroup_table, dir_busco


BUSCO_TABLE_COLUMNS = list(BUSCO_REQUIRED_COLUMNS)
_BUSCO_HEADER_KEYS = {name.replace('_', ''): name for name in BUSCO_TABLE_COLUMNS}
BUSCO_TABLE_USE_COLUMNS = ['busco_id', 'sequence', 'orthodb_url', 'description']
BUSCO_SPECIES_SUFFIX_PATTERN = re.compile(r'\.tsv(?:\.gz)?$', re.IGNORECASE)
BUSCO_SPECIES_CLEANUP_PATTERN = re.compile(r'(_busco|_full_table.*)$', re.IGNORECASE)


def parse_busco_species_name(species_infile):
    species_colname = BUSCO_SPECIES_SUFFIX_PATTERN.sub('', species_infile)
    species_colname = BUSCO_SPECIES_CLEANUP_PATTERN.sub('', species_colname)
    return species_colname


def _busco_column_name(value):
    key = re.sub(r'[^a-z0-9]', '', str(value).lower())
    return _BUSCO_HEADER_KEYS.get(key, value)


def normalize_busco_columns(df):
    df = df.rename(columns=_busco_column_name)
    missing = [name for name in BUSCO_TABLE_COLUMNS if name not in df]
    if missing:
        raise ValueError('Missing required BUSCO columns: {}'.format(', '.join(missing)))
    return df


def read_busco_table(path, columns=None):
    compressed = os.fspath(path).lower().endswith('.gz')
    opener = gzip.open if compressed else open
    names = None
    header = None
    with opener(path, 'rt', encoding='utf-8') as handle:
        for line in handle:
            if not line.strip():
                continue
            comment = line.startswith('#')
            fields = next(csv.reader([line.lstrip('#').strip()], delimiter='\t'))
            labels = [_busco_column_name(field) for field in fields]
            if all(col in labels for col in BUSCO_TABLE_COLUMNS):
                names = labels
                header = None if comment else 0
                break
            if not comment:
                break
    if names is None and columns is not None:
        # Headerless BUSCO transcript tables can omit trailing fields for missing hits.
        names = BUSCO_TABLE_COLUMNS
    frame = pandas.read_table(
        path, header=header, names=names, comment='#', dtype=str,
        keep_default_na=False, low_memory=False, compression='gzip' if compressed else None,
    )
    if not isinstance(frame.index, pandas.RangeIndex):
        raise ValueError(f'BUSCO rows contain extra fields: {path}')
    if names is None and frame.shape[1] == len(BUSCO_TABLE_COLUMNS):
        frame.columns = BUSCO_TABLE_COLUMNS
    if frame.empty:
        raise ValueError('BUSCO table is empty: {}'.format(path))
    if columns is not None:
        return frame.loc[:, columns]
    return normalize_busco_columns(frame).loc[:, BUSCO_TABLE_COLUMNS]


def read_busco_species_table(path_to_table):
    tmp_table = read_busco_table(path_to_table, columns=[*BUSCO_TABLE_USE_COLUMNS, 'status'])
    busco_id_key = (
        tmp_table.loc[:, 'busco_id']
        .fillna('')
        .astype(str)
        .str.lower()
        .str.replace(r'[^a-z0-9]', '', regex=True)
    )
    tmp_table = tmp_table.loc[busco_id_key != 'buscoid', :].copy()
    if tmp_table.empty or any(tmp_table[col].fillna('').str.strip().eq('').any() for col in ('busco_id', 'status')):
        raise ValueError(f'BUSCO table requires data rows with an ID and status: {path_to_table}')
    tmp_table = tmp_table.loc[:, BUSCO_TABLE_USE_COLUMNS]
    tmp_table.loc[:, 'sequence'] = tmp_table.loc[:, 'sequence'].str.replace(r':[-\.0-9]*$', '', regex=True)
    for col in ['sequence', 'orthodb_url', 'description']:
        tmp_table[col] = tmp_table[col].fillna('').astype(str)
        tmp_table.loc[(tmp_table[col] == ''), col] = '-'
    return tmp_table


def parse_busco_species_table(dir_busco, species_infile):
    path_to_table = os.path.join(dir_busco, species_infile)
    if not os.path.isfile(path_to_table):
        raise OSError(f'Expected a regular BUSCO table: {path_to_table}')
    tmp_table = read_busco_species_table(path_to_table)
    meta_rows = tmp_table.loc[:, ['busco_id', 'orthodb_url', 'description']].drop_duplicates(
        subset=['busco_id'],
        keep='first',
        inplace=False,
    )
    grouped = tmp_table.loc[:, ['busco_id', 'sequence']].groupby('busco_id', sort=False)['sequence'].agg(','.join)
    species_colname = parse_busco_species_name(species_infile)
    return species_colname, meta_rows, grouped


def append_unique_busco_ids(busco_id_seen, busco_id_order, busco_ids):
    for busco_id in busco_ids:
        if busco_id in busco_id_seen:
            continue
        busco_id_seen.add(busco_id)
        busco_id_order.append(busco_id)


def update_busco_meta(busco_meta, busco_ids, urls, descriptions):
    for busco_id, orthodb_url, description in zip(busco_ids, urls, descriptions):
        if busco_id not in busco_meta:
            busco_meta[busco_id] = {
                'orthodb_url': orthodb_url,
                'description': description,
            }
            continue
        if (busco_meta[busco_id]['orthodb_url'] == '-') and (orthodb_url != '-'):
            busco_meta[busco_id]['orthodb_url'] = orthodb_url
        if (busco_meta[busco_id]['description'] == '-') and (description != '-'):
            busco_meta[busco_id]['description'] = description


def generate_multisp_busco_table(dir_busco, outfile, run_tasks_with_optional_threads=None):
    if run_tasks_with_optional_threads is None:
        run_tasks_with_optional_threads = default_run_tasks_with_optional_threads
    dir_busco = os.path.realpath(dir_busco)
    if not os.path.exists(dir_busco):
        raise FileNotFoundError('BUSCO directory not found: {}'.format(dir_busco))
    if not os.path.isdir(dir_busco):
        raise NotADirectoryError('BUSCO path exists but is not a directory: {}'.format(dir_busco))
    print('Generating multi-species BUSCO table.', flush=True)
    species_infiles = [
        f for f in os.listdir(path=dir_busco)
        if BUSCO_SPECIES_SUFFIX_PATTERN.search(f)
        and not os.path.isdir(os.path.join(dir_busco, f))
        and os.path.abspath(os.path.join(dir_busco, f)) != os.path.abspath(outfile)
    ]
    species_infiles = sorted(species_infiles)
    print('BUSCO full tables for {} species were detected at: {}'.format(len(species_infiles), dir_busco), flush=True)
    if len(species_infiles) == 0:
        raise FileNotFoundError('No BUSCO full table file (.tsv) was detected in: {}'.format(dir_busco))

    busco_id_seen = set()
    busco_id_order = []
    busco_meta = dict()
    species_series = dict()
    species_order = []

    max_workers = min(8, len(species_infiles))
    parsed_by_file, parse_failures = run_tasks_with_optional_threads(
        task_items=species_infiles,
        task_fn=lambda species_infile: parse_busco_species_table(dir_busco, species_infile),
        max_workers=max_workers,
    )
    if parse_failures:
        reasons = '; '.join(f'{filename}: {exc}' for filename, exc in parse_failures)
        raise_task_failures(parse_failures, f'Failed to parse BUSCO tables: {reasons}', error_type=ValueError)

    species_source_file = dict()
    for species_infile in species_infiles:
        species_colname, meta_rows, grouped = parsed_by_file[species_infile]
        existing_infile = species_source_file.get(species_colname)
        if (existing_infile is not None) and (existing_infile != species_infile):
            raise ValueError(
                'Duplicate species label was detected across BUSCO tables: {} ({} vs {}). '
                'Rename input BUSCO table files to avoid species label collision.'.format(
                    species_colname,
                    existing_infile,
                    species_infile,
                )
            )
        species_source_file[species_colname] = species_infile
        busco_ids = meta_rows['busco_id'].to_numpy()
        urls = meta_rows['orthodb_url'].to_numpy()
        descriptions = meta_rows['description'].to_numpy()
        append_unique_busco_ids(busco_id_seen, busco_id_order, busco_ids)
        update_busco_meta(busco_meta, busco_ids, urls, descriptions)
        species_order.append(species_colname)
        species_series[species_colname] = grouped

    merged_table = pandas.DataFrame({'busco_id': busco_id_order})
    merged_table['orthodb_url'] = merged_table['busco_id'].map(
        lambda bid: busco_meta.get(bid, {}).get('orthodb_url', '-')
    )
    merged_table['description'] = merged_table['busco_id'].map(
        lambda bid: busco_meta.get(bid, {}).get('description', '-')
    )
    for species_colname in species_order:
        merged_table[species_colname] = merged_table['busco_id'].map(species_series[species_colname])
    with atomic_output_path(outfile) as temporary:
        merged_table.to_csv(temporary, sep='\t', index=False)
