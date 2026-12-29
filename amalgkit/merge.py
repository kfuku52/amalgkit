import pandas
import numpy

from contextlib import contextmanager
import gzip
import io
import json
import os
import shutil
import tempfile
import warnings
from amalgkit import getfastq_sampling as sampling
from amalgkit.filter_utils import staged_output_dir
from amalgkit.getfastq_stats import STATS_IDENTIFIER_COLUMNS, select_stats_run
from amalgkit.table_io import read_identifier_tsv
from amalgkit.arg_utils import clone_namespace
from amalgkit.merge_plots import generate_merge_plots
from amalgkit.metadata_utils import load_metadata, metadata_species_token_map, write_updated_metadata
from amalgkit.output_contracts import read_quant_abundance, validate_quant_run_info, validate_quant_run_info_json as validate_quant_run_info_json
from amalgkit.parallel_utils import (
    is_auto_parallel_option,
    raise_task_failures,
    resolve_worker_allocation,
    run_tasks_with_optional_threads,
    validate_positive_int_option,
)
from amalgkit.runtime_utils import (
    normalize_species_token as normalize_species_token,
    resolve_species_token as resolve_species_token,
    safe_join_component,
    validate_safe_path_component,
    validate_run_id,
    validate_unique_species_tokens,
)

FASTP_STATS_COLUMNS = ['fastp_duplication_rate', 'fastp_insert_size_peak']
GETFASTQ_PERCENT_COLUMNS = [
    'percent_fastp_filtered',
    'percent_rrna_filtered',
    'percent_contam_filtered',
]
GETFASTQ_STAGE_COLUMNS = [
    'num_dumped',
    'num_rejected',
    'num_written',
    'num_fastp_in',
    'num_fastp_out',
    'num_rrna_in',
    'num_rrna_out',
    'bp_dumped',
    'bp_rejected',
    'bp_written',
    'bp_fastp_in',
    'bp_fastp_out',
    'bp_rrna_in',
    'bp_rrna_out',
    'bp_discarded',
    'sec_sra_download',
    'sec_fasterq_dump',
    'sec_fastp',
    'sec_rrna_filter',
    'sec_rrna_search',
    'sec_rrna_rewrite',
    'sec_contam_filter',
    'sec_ete_taxonomy',
]
GETFASTQ_MERGE_COLUMNS = FASTP_STATS_COLUMNS + GETFASTQ_PERCENT_COLUMNS + GETFASTQ_STAGE_COLUMNS + sampling.STATS_COLUMNS
MERGE_QUANT_READ_MAX_WORKERS = 4
MERGE_VALUE_COLUMNS = ('eff_length', 'est_counts', 'tpm')


def merge_species_output_token(scientific_name):
    return resolve_species_token(
        scientific_name,
        label='scientific_name-derived merge token',
    )


def validate_unique_merge_species_tokens(species_names, explicit_tokens=None):
    if explicit_tokens is None:
        explicit_tokens = [None] * len(species_names)
    try:
        return validate_unique_species_tokens(
            list(zip(species_names, explicit_tokens)),
            context='merge output',
        )
    except ValueError as exc:
        raise ValueError('Invalid merge token: {}'.format(exc)) from exc


def build_merge_species_token_map(metadata):
    try:
        return metadata_species_token_map(metadata.df, context='merge output')
    except ValueError as exc:
        raise ValueError('Invalid merge token: {}'.format(exc)) from exc


def validate_metadata_columns(metadata, required_columns, context):
    missing = [col for col in required_columns if col not in metadata.df.columns]
    if len(missing) > 0:
        raise ValueError(
            'Missing required metadata column(s) for {}: {}'.format(
                context,
                ', '.join(missing),
            )
        )


def collect_valid_run_ids(run_values):
    run_ids = []
    seen = set()
    for run_id in run_values:
        if pandas.isna(run_id):
            continue
        run_id = str(run_id).strip()
        if run_id == '':
            continue
        run_id = validate_run_id(run_id)
        if run_id in seen:
            continue
        seen.add(run_id)
        run_ids.append(run_id)
    return run_ids


def scan_quant_abundance_paths(quant_dir, target_runs=None):
    detected_paths = {}
    target_runs = None if target_runs is None else set(target_runs)
    if os.path.exists(quant_dir) and (not os.path.isdir(quant_dir)):
        raise NotADirectoryError('Quant path exists but is not a directory: {}'.format(quant_dir))
    try:
        with os.scandir(quant_dir) as quant_entries:
            for entry in quant_entries:
                if not entry.is_dir():
                    continue
                run_id = entry.name
                if (target_runs is not None) and (run_id not in target_runs):
                    continue
                abundance_path = os.path.join(entry.path, run_id + '_abundance.tsv')
                if os.path.isfile(abundance_path):
                    detected_paths[run_id] = abundance_path
    except FileNotFoundError:
        return {}
    return detected_paths

def _find_fastp_stats_candidates(getfastq_dir, run_ids):
    candidates = []
    for run_id in run_ids:
        run_id = validate_safe_path_component(run_id, label='run ID')
        run_dir = safe_join_component(getfastq_dir, run_id, label='run ID')
        getfastq_stats_path = os.path.join(run_dir, 'getfastq_stats.tsv')
        if os.path.isfile(getfastq_stats_path):
            candidates.append((run_id, getfastq_stats_path))
            continue
        fastp_stats_path = os.path.join(run_dir, 'fastp_stats.tsv')
        if os.path.isfile(fastp_stats_path):
            candidates.append((run_id, fastp_stats_path))
    return candidates

def _read_fastp_stats_file(sra_id, fastp_stats_path):
    try:
        df_fastp = read_identifier_tsv(fastp_stats_path, identifier_columns=STATS_IDENTIFIER_COLUMNS)
    except Exception as e:
        return sra_id, None, False, 'Failed to read fastp stats. Skipping {}: {}'.format(fastp_stats_path, e)
    if df_fastp.shape[0] == 0:
        return sra_id, dict(), False, None
    row = select_stats_run(df_fastp, sra_id) if 'run' in df_fastp else df_fastp.iloc[0]
    if row is None:
        return sra_id, None, False, 'getfastq stats Run identity mismatch: {}'.format(fastp_stats_path)
    values = {col: row[col] for col in GETFASTQ_MERGE_COLUMNS if col in row}
    if str(row.get('data_source', '')).lower() == 'gsa':
        if 'run' not in row:
            return sra_id, None, False, 'GSA getfastq stats lack a Run ID: {}'.format(fastp_stats_path)
        values['_gsa_input'] = {key: row[key] for key in
                               ('gsa_fastq_files', 'gsa_input_fingerprint', 'total_spots', 'total_bases', 'spot_length', 'read_count_status')
                               if key in row}
    return sra_id, values, True, None

def merge_fastp_stats_into_metadata(metadata, out_dir, max_workers='auto'):
    validate_metadata_columns(
        metadata=metadata,
        required_columns=['run'],
        context='merge fastp stats',
    )
    for col in GETFASTQ_MERGE_COLUMNS:
        if col not in metadata.df.columns:
            metadata.df[col] = pandas.Series(numpy.nan, index=metadata.df.index,
                                             dtype=object if col in sampling.STATS_COLUMNS else float)
    getfastq_dir = os.path.realpath(os.path.join(out_dir, 'getfastq'))
    if os.path.exists(getfastq_dir) and (not os.path.isdir(getfastq_dir)):
        raise NotADirectoryError('getfastq path exists but is not a directory: {}'.format(getfastq_dir))
    if not os.path.exists(getfastq_dir):
        print('getfastq directory not found. Skipping fastp stats import: {}'.format(getfastq_dir), flush=True)
        return metadata
    run_ids = collect_valid_run_ids(metadata.df.loc[:, 'run'].values)
    normalized_runs = metadata.df.loc[:, 'run'].fillna('').astype(str).str.strip()
    if len(run_ids) == 0:
        print('No valid run IDs were found in metadata. Skipping fastp stats import.', flush=True)
        return metadata
    candidates = _find_fastp_stats_candidates(getfastq_dir=getfastq_dir, run_ids=run_ids)
    num_detected = 0
    if is_auto_parallel_option(max_workers):
        worker_cap = 8
    else:
        worker_cap = validate_positive_int_option(max_workers, 'threads')
    max_workers = min(worker_cap, len(candidates))
    results_by_candidate, failures = run_tasks_with_optional_threads(
        task_items=candidates,
        task_fn=lambda task: _read_fastp_stats_file(task[0], task[1]),
        max_workers=max_workers,
    )
    for task, exc in failures:
        results_by_candidate[task] = (
            task[0],
            None,
            False,
            'Failed to read fastp stats. Skipping {}: {}'.format(task[1], exc),
        )
    results = [results_by_candidate[task] for task in candidates if task in results_by_candidate]

    for sra_id, values, detected, error in results:
        if error is not None:
            warnings.warn(error)
            continue
        if not detected:
            continue
        is_run = (normalized_runs == sra_id)
        if not bool(is_run.any()):
            warnings.warn('Run ID from fastp stats was not found in metadata. Skipping {}.'.format(sra_id))
            continue
        gsa_input = values.pop('_gsa_input', None)
        if gsa_input is None and str(metadata.df.loc[is_run].iloc[0].get('data_source', '')).lower() == 'gsa':
            raise ValueError('GSA getfastq stats are missing input provenance: {}'.format(sra_id))
        if gsa_input is not None:
            current = metadata.df.loc[is_run].iloc[0]
            if (str(current.get('data_source', '')).lower() != 'gsa'
                    or json.loads(str(current.get('gsa_fastq_files', 'null'))) != json.loads(str(gsa_input.get('gsa_fastq_files', 'null')))):
                raise ValueError('GSA getfastq stats do not match current input manifest: {}'.format(sra_id))
            fingerprint = str(gsa_input.get('gsa_input_fingerprint', ''))
            if (len(fingerprint) != 64 or any(char not in '0123456789abcdef' for char in fingerprint)
                    or gsa_input.get('read_count_status') != 'measured'):
                raise ValueError('Invalid measured GSA input provenance: {}'.format(sra_id))
            current_fingerprint = str(current.get('gsa_input_fingerprint', '')).strip()
            current_measured = current.get('read_count_status') == 'measured'
            if (current_fingerprint or current_measured) and current_fingerprint != fingerprint:
                raise ValueError('GSA getfastq stats do not match current input fingerprint: {}'.format(sra_id))
            counts = {}
            for col in ('total_spots', 'total_bases', 'spot_length'):
                try:
                    value = float(gsa_input.get(col))
                    previous = float(current.get(col)) if current_measured else None
                except (TypeError, ValueError) as exc:
                    raise ValueError('Invalid measured GSA input counts: {}'.format(sra_id)) from exc
                if (not numpy.isfinite(value) or value <= 0
                        or (col != 'spot_length' and not value.is_integer())):
                    raise ValueError('Invalid measured GSA input counts: {}'.format(sra_id))
                matches = (numpy.isclose(previous, value, rtol=1e-12, atol=0) if current_measured and col == 'spot_length'
                           else previous == value)
                if current_measured and not matches:
                    raise ValueError('GSA getfastq stats contradict current measured counts: {}'.format(sra_id))
                counts[col] = value
            if not numpy.isclose(counts['spot_length'], counts['total_bases'] / counts['total_spots'], rtol=1e-12, atol=0):
                raise ValueError('Inconsistent measured GSA spot length: {}'.format(sra_id))
            for col, value in counts.items():
                metadata.df[col] = pandas.to_numeric(metadata.df[col], errors='coerce')
                metadata.df.loc[is_run, col] = value
            if 'gsa_input_fingerprint' not in metadata.df:
                metadata.df['gsa_input_fingerprint'] = ''
            metadata.df.loc[is_run, 'gsa_input_fingerprint'] = fingerprint
            if 'read_count_status' not in metadata.df:
                metadata.df['read_count_status'] = ''
            metadata.df.loc[is_run, 'read_count_status'] = 'measured'
        for col, value in values.items():
            if isinstance(metadata.df[col].dtype, pandas.StringDtype) and pandas.notna(value):
                value = str(value)
            metadata.df.loc[is_run, col] = value
        num_detected += 1
    print('{:,} getfastq stats files were detected and merged into metadata.'.format(num_detected), flush=True)
    return metadata


def collect_species_runs(metadata, sp):
    species_series = metadata.df.loc[:, 'scientific_name'].fillna('').astype(str).str.strip()
    is_sp = (species_series == sp)
    exclusion_series = metadata.df.loc[:, 'exclusion'].fillna('').astype(str).str.strip().str.lower()
    is_target = is_sp & exclusion_series.eq('no')
    # Legacy/private metadata may have no populated selection column, as in quant.
    if 'is_sampled' in metadata.df.columns:
        sampled = metadata.df['is_sampled'].fillna('').astype(str).str.strip().str.lower()
        if sampled.ne('').any():
            invalid = sorted(set(sampled.loc[(sampled != '') & (~sampled.isin({'yes', 'no'}))]))
            if invalid:
                raise ValueError('Column "is_sampled" contains invalid flag(s): {}'.format(', '.join(invalid)))
            is_target &= sampled.eq('yes')
    sra_ids = collect_valid_run_ids(metadata.df.loc[is_target, 'run'].values)
    sampled_sra_ids = set(sra_ids)
    return sra_ids, sampled_sra_ids


def collect_species_quant_outputs(sra_ids, sampled_sra_ids, detected_paths, quant_dir):
    quant_out_paths = []
    detected_sra_ids = []
    for sra_id in sra_ids:
        quant_out_path = detected_paths.get(sra_id)
        if quant_out_path is None:
            if sra_id in sampled_sra_ids:
                print('quant outfile not found: {}'.format(os.path.join(quant_dir, sra_id, sra_id + '_abundance.tsv')))
            continue
        quant_out_paths.append(quant_out_path)
        detected_sra_ids.append(sra_id)
    return detected_sra_ids, quant_out_paths


def load_quant_tables_once(detected_sra_ids, quant_out_paths, value_columns, *, read_workers=MERGE_QUANT_READ_MAX_WORKERS):
    table_values = {col: [None] * len(quant_out_paths) for col in value_columns}
    if not quant_out_paths:
        return None, table_values

    def read_frame(file_idx, expected_target_ids=None):
        sra_id, path = detected_sra_ids[file_idx], quant_out_paths[file_idx]
        return read_quant_abundance(
            path,
            ['length', *value_columns],
            'quant output table for run {} ({})'.format(sra_id, path),
            expected_target_ids=expected_target_ids,
            target_id_mismatch=(
                'Mismatched target_id rows across quant files for one species. '
                'First run: {}, current run: {} ({})'.format(detected_sra_ids[0], sra_id, path)
            ),
        )

    first_frame = read_frame(0)
    target_ids = first_frame['target_id'].to_numpy(copy=False)
    for col in value_columns:
        table_values[col][0] = first_frame[col].to_numpy()
    del first_frame

    def read_one_quant_table(file_idx):
        quant_df = read_frame(file_idx, target_ids)
        # Retain a single ID vector, rather than one full copy for every run.
        return {col: quant_df[col].to_numpy() for col in value_columns}

    if len(quant_out_paths) <= 1:
        results_by_idx = {}
    else:
        max_workers = min(read_workers, MERGE_QUANT_READ_MAX_WORKERS, len(quant_out_paths) - 1)
        print(
            'Reading {:,} quant abundance files with {:,} parallel worker(s).'.format(
                len(quant_out_paths) - 1,
                max_workers,
            ),
            flush=True,
        )
        task_indices = list(range(1, len(quant_out_paths)))
        results_by_idx, failures = run_tasks_with_optional_threads(
            task_items=task_indices,
            task_fn=read_one_quant_table,
            max_workers=max_workers,
        )
        if failures:
            details = '; '.join([
                '{} ({}): {}'.format(detected_sra_ids[file_idx], quant_out_paths[file_idx], exc)
                for file_idx, exc in failures
            ])
            raise_task_failures(
                failures,
                'Failed to read one or more quant output tables. {}'.format(details),
                error_type=ValueError,
            )

    for file_idx, row_values in results_by_idx.items():
        for col in value_columns:
            table_values[col][file_idx] = row_values[col]
    return target_ids, table_values


def collect_quant_models(detected_sra_ids, quant_out_paths, allow_legacy_kallisto=False):
    rows = []
    for sra_id, quant_out_path in zip(detected_sra_ids, quant_out_paths):
        backend = 'kallisto'
        length_model = 'effective'
        run_info_path = os.path.join(os.path.dirname(quant_out_path), sra_id + '_run_info.json')
        if not os.path.isfile(run_info_path):
            if os.path.lexists(run_info_path):
                raise ValueError('Run {} has a quant run-info path that is not a file: {}'.format(
                    sra_id, run_info_path))
            if not allow_legacy_kallisto:
                raise ValueError('Run {} is missing quant run-info JSON: {}. '
                                 'Use --legacy_kallisto_run_info only for confirmed legacy kallisto output.'.format(
                                     sra_id, run_info_path))
            warnings.warn('Run {} has no run-info JSON; assuming legacy kallisto effective lengths.'.format(sra_id))
        else:
            try:
                with open(run_info_path, encoding='utf-8') as handle:
                    info = json.load(handle)
            except (OSError, ValueError) as exc:
                raise ValueError(f'Run {sra_id} ({run_info_path}): Failed to read quant run info JSON: {exc}') from exc
            error = validate_quant_run_info(info, expected_run=sra_id)
            if error:
                raise ValueError('Run {} ({}): {}'.format(sra_id, run_info_path, error))
            backend = str(info.get('quant_backend') or backend).strip().lower() or backend
            length_model = str(info.get('length_model') or length_model).strip().lower() or length_model
        if (backend, length_model) not in {('kallisto', 'effective'), ('oarfish', 'none')}:
            raise ValueError(
                'Unsupported quant backend/length_model for run {} ({}): {}/{}'.format(
                    sra_id, run_info_path, backend, length_model)
            )
        rows.append({'run': sra_id, 'backend': backend, 'length_model': length_model})
    return pandas.DataFrame(rows, columns=['run', 'backend', 'length_model'])


def write_species_quant_model(merge_species_dir, sp_filled, detected_sra_ids, quant_out_paths, allow_legacy_kallisto=False, model=None):
    if model is None:
        model = collect_quant_models(detected_sra_ids, quant_out_paths, allow_legacy_kallisto=allow_legacy_kallisto)
    outfile = os.path.join(merge_species_dir, sp_filled + '_quant_model.tsv')
    print('Writing output file:', outfile)
    model.to_csv(outfile, sep='\t', index=False)
    return outfile


def write_species_merged_quant_tables(merge_species_dir, sp_filled, detected_sra_ids, target_ids, table_values, value_columns, *, gzip_matrices=False):
    for run_id in detected_sra_ids:
        validate_run_id(run_id)
    for col in value_columns:
        merged_columns = {'target_id': target_ids}
        merged_columns.update({
            sra_id: table_values[col][file_idx]
            for file_idx, sra_id in enumerate(detected_sra_ids)
        })
        merged = pandas.DataFrame(merged_columns, copy=False)
        outfile_name = sp_filled + '_' + col + '.tsv'
        outfile = os.path.join(merge_species_dir, outfile_name)
        if gzip_matrices:
            outfile += '.gz'
            print('Writing output file:', outfile)
            with open(outfile, 'xb') as raw, gzip.GzipFile(
                    filename='', fileobj=raw, mode='wb', compresslevel=1, mtime=0) as stream:
                with io.TextIOWrapper(stream, encoding='utf-8', newline='') as target:
                    merged.to_csv(target, sep='\t', index=False)
        else:
            print('Writing output file:', outfile)
            merged.to_csv(outfile, sep='\t', index=False)


def merge_species_quant_tables(sp, metadata, quant_dir, merge_dir, run_abundance_paths=None, allow_legacy_kallisto=False,
                              *, read_workers=MERGE_QUANT_READ_MAX_WORKERS, species_token=None, gzip_matrices=False):
    print('processing: {}'.format(sp), flush=True)
    sp_filled = species_token
    if sp_filled is None:
        sp_filled = build_merge_species_token_map(metadata).get(str(sp).strip())
    if sp_filled is None:
        sp_filled = merge_species_output_token(sp)
    merge_species_dir = safe_join_component(
        merge_dir,
        sp_filled,
        label='scientific_name-derived merge token',
    )
    sra_ids, sampled_sra_ids = collect_species_runs(metadata, sp)
    sra_id_set = set(sra_ids)
    if len(sra_ids) == 0:
        warnings.warn('No SRA Run ID found. Skipping: {}'.format(sp))
        return 0
    if isinstance(run_abundance_paths, dict):
        detected_paths = run_abundance_paths
    else:
        detected_paths = scan_quant_abundance_paths(quant_dir=quant_dir, target_runs=sra_id_set)

    detected_sra_ids, quant_out_paths = collect_species_quant_outputs(
        sra_ids=sra_ids,
        sampled_sra_ids=sampled_sra_ids,
        detected_paths=detected_paths,
        quant_dir=quant_dir,
    )
    print('{:,} quant outfiles were detected.'.format(len(quant_out_paths)))
    if len(quant_out_paths) == 0:
        return 0
    os.makedirs(merge_species_dir, exist_ok=True)

    value_columns = list(MERGE_VALUE_COLUMNS)
    target_ids, table_values = load_quant_tables_once(
        detected_sra_ids=detected_sra_ids,
        quant_out_paths=quant_out_paths,
        value_columns=value_columns,
        read_workers=read_workers,
    )
    model = collect_quant_models(detected_sra_ids, quant_out_paths, allow_legacy_kallisto=allow_legacy_kallisto)
    write_species_merged_quant_tables(
        merge_species_dir=merge_species_dir,
        sp_filled=sp_filled,
        detected_sra_ids=detected_sra_ids,
        target_ids=target_ids,
        table_values=table_values,
        value_columns=value_columns,
        gzip_matrices=gzip_matrices,
    )
    write_species_quant_model(
        merge_species_dir=merge_species_dir,
        sp_filled=sp_filled,
        detected_sra_ids=detected_sra_ids,
        quant_out_paths=quant_out_paths,
        allow_legacy_kallisto=allow_legacy_kallisto,
        model=model,
    )
    return len(quant_out_paths)


def run_merge_species_jobs(metadata, quant_dir, merge_dir, run_abundance_paths, species_jobs, allow_legacy_kallisto=False,
                           *, total_budget=None, gzip_matrices=False):
    tokens = build_merge_species_token_map(metadata)
    if not tokens:
        raise ValueError('No valid scientific_name entries were found in metadata for merge.')
    max_workers = min(species_jobs, len(tokens))
    read_workers = MERGE_QUANT_READ_MAX_WORKERS if total_budget is None else max(1, total_budget // max_workers)

    def merge_one(sp):
        return merge_species_quant_tables(
            sp=sp, metadata=metadata, quant_dir=quant_dir, merge_dir=merge_dir,
            run_abundance_paths=run_abundance_paths, allow_legacy_kallisto=allow_legacy_kallisto,
            read_workers=read_workers, species_token=tokens[sp], gzip_matrices=gzip_matrices,
        )

    if max_workers == 1:
        if sum(merge_one(sp) for sp in tokens) == 0:
            raise FileNotFoundError('No quant abundance file was detected for any species.')
        return
    print('Running merge for {:,} species with {:,} parallel jobs.'.format(len(tokens), max_workers), flush=True)
    counts_by_species, failures = run_tasks_with_optional_threads(
        task_items=list(tokens), task_fn=merge_one, max_workers=max_workers,
    )
    if failures:
        details = '; '.join(['{}: {}'.format(sp, err) for sp, err in failures])
        raise_task_failures(
            failures,
            'merge failed for {}/{} species. {}'.format(len(failures), len(tokens), details),
        )
    if sum(counts_by_species.values()) == 0:
        raise FileNotFoundError('No quant abundance file was detected for any species.')


def generate_merge_plot_pdfs(merge_dir, path_metadata_merge):
    generate_merge_plots(
        merge_dir=os.path.realpath(merge_dir),
        metadata_path=os.path.realpath(path_metadata_merge),
        font_size=8,
    )


@contextmanager
def _private_export_directory(out_dir, prefix, cleanup):
    path = tempfile.mkdtemp(prefix=prefix, dir=out_dir)
    owned = os.lstat(path)
    try:
        yield path, owned
    except BaseException as exc:
        try:
            if os.path.samestat(owned, os.lstat(path)):
                cleanup(path)
        except FileNotFoundError:
            pass
        except OSError as cleanup_error:
            exc.add_note(f'Could not clean up {path}: {cleanup_error}')
        raise


@contextmanager
def _staged_gzip_export(out_dir):
    with _private_export_directory(out_dir, 'amalgkit_merge_stage_', shutil.rmtree) as (stage, owned):
        yield stage
        if not os.path.samestat(owned, os.lstat(stage)):
            raise ValueError(f'Staged merge directory was replaced: {stage}')
        # A fresh private parent keeps the rename exclusive without reserving
        # a shared name that could activate dangling links in the pipeline.
        with _private_export_directory(out_dir, 'merge_gzip_', os.rmdir) as (snapshot, _):
            tables = os.path.join(snapshot, 'tables')
            os.rename(stage, tables)
    print(f'Merge gzip snapshot: {tables}', flush=True)


def _gzip_merge_tables(stage_dir, species_tokens):
    """Copy only the fixed TSVs produced by this merge, before publication."""
    tables = [os.path.join(stage_dir, 'metadata.tsv')]
    for token in species_tokens:
        directory = safe_join_component(stage_dir, token)
        tables.extend(os.path.join(directory, f'{token}_{column}.tsv')
                      for column in (*MERGE_VALUE_COLUMNS, 'quant_model'))

    def require_table(path):
        if os.path.islink(path) or not os.path.isfile(path) or not os.path.getsize(path):
            raise FileNotFoundError(f'Missing or empty staged merge output: {path}')

    for table in tables:
        require_table(table)
        destination = safe_join_component(os.path.dirname(table), os.path.basename(table) + '.gz')
        with open(table, 'rb') as source, gzip.open(destination, 'xb') as compressed:
            shutil.copyfileobj(source, compressed)
    for table in tables:
        require_table(table)
        destination = table + '.gz'
        require_table(destination)
        # Read through EOF to verify both the contents and the gzip trailer.
        with open(table, 'rb') as source, gzip.open(destination, 'rb') as compressed:
            while True:
                chunk = source.read(1024 * 1024)
                if compressed.read(1024 * 1024) != chunk:
                    raise ValueError(f'Gzip copy does not match staged merge output: {destination}')
                if not chunk:
                    break


def merge_main(args):
    species_jobs, total_budget = resolve_worker_allocation(
        requested_workers=getattr(args, 'internal_jobs', 'auto'),
        requested_threads=getattr(args, 'threads', 'auto'),
        internal_cpu_budget=getattr(args, 'internal_cpu_budget', 'auto'),
        worker_option_name='internal_jobs',
        context='merge:',
    )
    out_dir = os.path.realpath(args.out_dir)
    if os.path.exists(out_dir) and (not os.path.isdir(out_dir)):
        raise NotADirectoryError('Output path exists but is not a directory: {}'.format(out_dir))
    quant_dir = os.path.realpath(os.path.join(out_dir, 'quant'))
    gzip_output = getattr(args, 'gzip', False)
    gzip_matrices = getattr(args, 'gzip_matrices', False)
    if gzip_output and gzip_matrices:
        raise ValueError('Choose either --gzip or --gzip-matrices.')
    if gzip_output:
        staging = _staged_gzip_export(out_dir)
    else:
        folder = 'merge_gzip_matrices' if gzip_matrices else 'merge'
        merge_dir = safe_join_component(out_dir, folder, label='merge output directory')
        if os.path.exists(merge_dir) and (not os.path.isdir(merge_dir)):
            raise NotADirectoryError('Merge path exists but is not a directory: {}'.format(merge_dir))
        staging = staged_output_dir(merge_dir, redo=True, prefix='amalgkit_merge_stage_')
    metadata = load_metadata(clone_namespace(args, _prefer_gsa_snapshot=True))
    validate_metadata_columns(
        metadata=metadata,
        required_columns=['run', 'scientific_name', 'exclusion'],
        context='merge',
    )
    run_abundance_paths = scan_quant_abundance_paths(
        quant_dir=quant_dir,
        target_runs=set(collect_valid_run_ids(metadata.df.loc[:, 'run'].values)),
    )
    print('Detected {:,} quant abundance files across all runs.'.format(len(run_abundance_paths)), flush=True)
    with staging as stage_dir:
        run_merge_species_jobs(
            metadata=metadata,
            quant_dir=quant_dir,
            merge_dir=stage_dir,
            run_abundance_paths=run_abundance_paths,
            species_jobs=species_jobs,
            total_budget=total_budget,
            gzip_matrices=gzip_matrices,
            allow_legacy_kallisto=getattr(args, 'legacy_kallisto_run_info', False),
        )
        if gzip_output:
            # Only species with quantified runs created directories.
            with os.scandir(stage_dir) as entries:
                species = [entry.name for entry in entries if entry.is_dir(follow_symlinks=False)]
        print('Getting mapping rate from quant output and write new metadata file into merge directory.', flush=True)
        metadata = merge_fastp_stats_into_metadata(metadata, out_dir, max_workers=total_budget)
        path_metadata_merge = (safe_join_component(stage_dir, 'metadata.tsv') if gzip_output
                               else os.path.join(stage_dir, 'metadata.tsv'))
        write_updated_metadata(metadata, path_metadata_merge, args, max_workers=total_budget)
        generate_merge_plot_pdfs(merge_dir=stage_dir, path_metadata_merge=path_metadata_merge)
        if gzip_output:
            _gzip_merge_tables(stage_dir, species)
