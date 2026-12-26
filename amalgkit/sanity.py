import json
import numpy as np
import os
import pandas
from amalgkit.table_io import read_identifier_tsv
import re
import shlex
import stat
import sys

from amalgkit.arg_utils import clone_namespace
from amalgkit.command_context import PrefetchedDirEntries, QuantRuntimeContext
from amalgkit.exceptions import AmalgkitExit
from amalgkit.fastq_utils import validate_fastq_structure
from amalgkit.getfastq_resume import GETFASTQ_COMPLETION_FILENAME
from amalgkit.merge_plots import _collect_est_count_summaries
from amalgkit.metadata_utils import (
    metadata_species_token_map,
    get_newest_intermediate_file_extension,
    get_sra_stat,
    load_metadata,
)
from amalgkit.output_utils import atomic_output_path, atomic_write_dataframe
from amalgkit.output_contracts import (
    BUSCO_REQUIRED_COLUMNS,
    validate_nonempty_table,
    QUANT_ABUNDANCE_REQUIRED_COLUMNS,
    QUANT_ABUNDANCE_NUMERIC_COLUMNS,
    validate_quant_run_info_json,
)
from amalgkit.parallel_utils import (
    is_auto_parallel_option,
    resolve_detected_cpu_count,
    run_tasks_with_optional_threads,
    validate_positive_int_option,
)
from amalgkit.prefix_utils import find_run_prefixed_entries
from amalgkit.quant import (
    AmbiguousQuantReferenceError,
    OARFISH_SEQ_TECHS,
    find_existing_quant_reference,
    metadata_with_quant_input_sra_stats_for_tasks,
    quant_index_species_tokens,
    resolve_oarfish_seq_tech,
    resolve_quant_backend,
)
from amalgkit.runtime_utils import (
    normalize_species_token,
    resolve_species_token,
    safe_join_component,
    validate_safe_path_component,
    validate_unique_species_tokens as validate_unique_species_tokens,
)

MERGE_ROOT_OUTPUT_FILENAMES = [
    'merge_mapping_rate.pdf',
    'merge_total_spots.pdf',
    'merge_total_bases.pdf',
    'merge_library_layout.pdf',
    'merge_mean_expression_boxplot.pdf',
    'merge_fastp_duplication_rate_histogram.pdf',
    'merge_fastp_insert_size_peak_histogram.pdf',
    'merge_exclusion.pdf',
]

_validate_nonempty_table = validate_nonempty_table

QUANT_INDEX_SUFFIXES = ('.idx', '.mmi', '.sfi')
QUANT_INDEX_READY_MARKER_SUFFIX = '.amalgkit.ready.json'

_SUMMARY_FILENAME = 'sanity_summary.tsv'
_ISSUES_FILENAME = 'sanity_issues.tsv'
_RUNTIME_LOG_FILENAME = 'sanity_runtime.log'
_REPORT_FILENAME = 'sanity_report.json'
_COMPARISON_FILENAME = 'sanity_comparison.tsv'
_MISSING_FILENAMES = {
    'getfastq': 'SRA_IDs_without_fastq.txt',
    'index': 'species_without_index.txt',
    'quant': 'SRA_IDs_without_quant.txt',
}
_RERUN_FILENAMES = {
    'getfastq': 'rerun_getfastq_run_ids.txt',
    'index': 'rerun_index_species.txt',
    'quant': 'rerun_quant_run_ids.txt',
    'merge': 'rerun_merge_species.txt',
    'busco': 'rerun_busco_species.txt',
    'finalize': 'rerun_finalize_species.txt',
}
SANITY_CHECK_NAMES = list(_RERUN_FILENAMES)


def list_duplicates(seq):
    seen = set()
    seen_add = seen.add
    # adds all elements it doesn't know yet to seen and all other to seen_twice
    seen_twice = set(x for x in seq if x in seen or seen_add(x))
    # turn the set into a list (as requested)
    return list(seen_twice)


def _scan_target_run_dirs(root_path, target_runs):
    run_files_map = {}
    non_dir_runs = set()
    try:
        with os.scandir(root_path) as entries:
            for entry in entries:
                run_id = entry.name
                if run_id not in target_runs:
                    continue
                if not entry.is_dir():
                    non_dir_runs.add(run_id)
                    continue
                try:
                    with os.scandir(entry.path) as run_entries:
                        run_files_map[run_id] = {
                            run_entry.name
                            for run_entry in run_entries
                            if run_entry.is_file()
                        }
                except (FileNotFoundError, NotADirectoryError):
                    pass
    except FileNotFoundError:
        pass
    return run_files_map, non_dir_runs

def _normalize_species_prefix(species, explicit_token=None):
    if str(species).strip() == '':
        return ''
    return resolve_species_token(
        species,
        explicit_token,
        label='sanity species_token',
    )


def _build_sanity_species_token_map(metadata, species_names=None):
    token_by_species = metadata_species_token_map(metadata.df, context='sanity output')
    if species_names is None:
        return token_by_species
    selected_tokens = {}
    for species_name in species_names:
        species = str(species_name).strip()
        if species == '':
            continue
        token = token_by_species.get(species)
        if token is None:
            token = _normalize_species_prefix(species)
        selected_tokens[species] = token
    return selected_tokens


def _should_log_per_item(args, num_items):
    if bool(getattr(args, 'quiet', False)):
        return False
    verbose_runs = int(getattr(args, 'verbose_runs', 20))
    if verbose_runs < 0:
        return True
    return num_items <= verbose_runs

def _print_log_mode(args, num_items, singular_label='run', plural_label=None):
    if _should_log_per_item(args, num_items):
        return
    verbose_runs = int(getattr(args, 'verbose_runs', 20))
    if plural_label is None:
        plural_label = singular_label + 's'
    print('Per-{} logs suppressed for {:,} {} (--verbose_runs={}, --quiet={}).'.format(
        singular_label,
        num_items,
        plural_label,
        verbose_runs,
        bool(getattr(args, 'quiet', False)),
    ))

def _write_unavailable_items(output_dir, filename, item_ids, label):
    if os.path.exists(output_dir) and (not os.path.isdir(output_dir)):
        raise NotADirectoryError('Sanity output path exists but is not a directory: {}'.format(output_dir))
    os.makedirs(output_dir, exist_ok=True)
    outpath = os.path.join(output_dir, filename)
    print("writing {} to: {}".format(label, outpath))
    with atomic_output_path(outpath, suffix=os.path.splitext(outpath)[1]) as tmp_path:
        with open(tmp_path, "w") as f:
            for item_id in item_ids:
                f.write(item_id + "\n")
    return outpath


def _normalize_sra_ids(sra_ids):
    normalized = []
    seen = set()
    num_dropped = 0
    for sra_id in list(sra_ids):
        if sra_id is None or pandas.isna(sra_id):
            num_dropped += 1
            continue
        normalized_id = str(sra_id).strip()
        if normalized_id == '':
            num_dropped += 1
            continue
        if normalized_id in seen:
            continue
        seen.add(normalized_id)
        normalized.append(normalized_id)
    return normalized, num_dropped

def _normalize_metadata_run_column(metadata):
    if 'run' not in metadata.df.columns:
        return
    metadata.df.loc[:, 'run'] = (
        metadata.df.loc[:, 'run']
        .fillna('')
        .astype(str)
        .str.strip()
    )

def _prepare_run_output_scan(args, root_path, sra_ids, found_msg, missing_msg):
    if not os.path.exists(root_path):
        print(missing_msg)
        return None, None, None
    if not os.path.isdir(root_path):
        print(missing_msg)
        print('Path exists but is not a directory: {}'.format(root_path))
        return None, None, None
    print(found_msg)
    target_runs = set(sra_ids)
    verbose_run_logs = _should_log_per_item(args, len(target_runs))
    _print_log_mode(args, len(target_runs), singular_label='run')
    run_files_map, non_dir_runs = _scan_target_run_dirs(root_path, target_runs)
    return verbose_run_logs, run_files_map, non_dir_runs

def _resolve_sanity_workers(args, num_tasks, verbose_run_logs):
    if num_tasks <= 1:
        return 1
    if verbose_run_logs:
        return 1
    requested = getattr(args, 'threads', 'auto')
    if is_auto_parallel_option(requested):
        worker_cap = min(8, resolve_detected_cpu_count())
    else:
        worker_cap = validate_positive_int_option(requested, 'threads')
    return max(1, min(worker_cap, num_tasks))

def _run_sanity_tasks(task_items, task_fn, max_workers):
    if (max_workers <= 1) or (len(task_items) <= 1):
        results = dict()
        failures = list()
        for task_item in task_items:
            try:
                results[task_item] = task_fn(task_item)
            except Exception as exc:
                failures.append((task_item, exc))
        return results, failures
    return run_tasks_with_optional_threads(
        task_items=task_items,
        task_fn=task_fn,
        max_workers=max_workers,
    )

def _build_getfastq_sra_stat_cache(sra_ids, metadata):
    cache = dict()
    for sra_id in sra_ids:
        try:
            cache[sra_id] = get_sra_stat(sra_id, metadata)
        except (AssertionError, KeyError, TypeError, ValueError):
            cache[sra_id] = None
    return cache


def _check_single_getfastq_run(
    args,
    sra_id,
    metadata,
    getfastq_path,
    run_files_map,
    non_dir_runs,
    verbose_run_logs,
    sra_stat_cache=None,
):
    sra_path = os.path.join(getfastq_path, sra_id)
    run_files = run_files_map.get(sra_id)
    if (run_files is None) or (sra_id in non_dir_runs):
        if verbose_run_logs:
            print('Could not find getfastq output for:', sra_id)
        return False

    if isinstance(sra_stat_cache, dict):
        sra_stat = sra_stat_cache.get(sra_id, None)
        if sra_stat is None:
            if verbose_run_logs:
                print('Skipping {} due to metadata inconsistency.'.format(sra_id))
            return False
    else:
        try:
            sra_stat = get_sra_stat(sra_id, metadata)
        except (AssertionError, KeyError, TypeError, ValueError) as exc:
            if verbose_run_logs:
                print('Skipping {} due to metadata inconsistency: {}'.format(sra_id, exc))
            return False
    try:
        ext = get_newest_intermediate_file_extension(sra_stat, sra_path, files=run_files)
    except FileNotFoundError:
        if verbose_run_logs:
            print("could not find any fastq files for ", sra_id, "Please make sure amalgkit getfastq ran properly")
        return False
    if ext == 'no_extension_found':
        if verbose_run_logs:
            print("could not find any fastq files for ", sra_id, "Please make sure amalgkit getfastq ran properly")
        return False

    if verbose_run_logs and (ext != '.safely_removed'):
        files = sorted([
            os.path.join(sra_path, f)
            for f in find_run_prefixed_entries(run_files, sra_id)
            if f.endswith(ext)
        ])
        print("Found:", files)
    return True


def parse_metadata(args, metadata):
    print("Checking essential entries from metadata file.")
    required_columns = ['scientific_name', 'run']
    missing_columns = [col for col in required_columns if col not in metadata.df.columns]
    if len(missing_columns) > 0:
        raise ValueError(
            'Missing required metadata column(s): {}'.format(', '.join(missing_columns))
        )
    species = metadata.df.loc[:, 'scientific_name'].fillna('').astype(str).str.strip()
    species = species.loc[species != '']
    uni_species = np.unique(species.to_numpy(dtype=str))
    if len(uni_species):
        print(len(uni_species), " species detected:")
        print(uni_species)
    else:
        txt = "{} species detected. Please check if --metadata ({}) has a 'scientific_name' column."
        raise ValueError(txt.format(len(uni_species), args.metadata))

    sra_ids = metadata.df.loc[:, 'run'].fillna('').astype(str).str.strip()
    is_missing_run = (sra_ids == '')
    if is_missing_run.any():
        raise ValueError(
            'Found {} metadata entr{} without Run ID in --metadata ({}).'.format(
                int(is_missing_run.sum()),
                'y' if int(is_missing_run.sum()) == 1 else 'ies',
                args.metadata,
            )
        )
    sra_ids = sra_ids.map(lambda value: validate_safe_path_component(value, label='run ID'))
    metadata.df.loc[:, 'run'] = sra_ids
    uni_sra_ids = np.unique(sra_ids.to_numpy(dtype=str))
    if len(sra_ids):
        print(len(uni_sra_ids), " SRA runs detected:")
        print(uni_sra_ids)
        # check for duplicate runs
        if len(sra_ids) > len(uni_sra_ids):
            dupes = list_duplicates(sra_ids.tolist())
            raise ValueError(
                "Duplicate SRA IDs detected, where IDs should be unique. Please check these entries: {}".format(dupes)
            )
    else:
        txt = "{} SRA runs detected. Please check if --metadata ({}) has a 'run' column."
        raise ValueError(txt.format(len(uni_sra_ids), args.metadata))
    return uni_species, sra_ids


def check_getfastq_outputs(args, sra_ids, metadata, output_dir):
    print("checking for getfastq outputs: ")
    _normalize_metadata_run_column(metadata)
    sra_ids, num_dropped = _normalize_sra_ids(sra_ids)
    if num_dropped > 0:
        print('Ignored {:,} metadata run entr{} with missing Run ID.'.format(
            num_dropped,
            'y' if num_dropped == 1 else 'ies',
        ))
    if len(sra_ids) == 0:
        raise ValueError('No valid Run IDs were found while checking getfastq outputs.')
    if args.getfastq_dir:
        getfastq_path = args.getfastq_dir
    else:
        getfastq_path = os.path.join(args.out_dir, "getfastq")
    data_available = []
    data_unavailable = []
    verbose_run_logs, run_files_map, non_dir_runs = _prepare_run_output_scan(
        args=args,
        root_path=getfastq_path,
        sra_ids=sra_ids,
        found_msg="amalgkit getfastq output folder detected. Checking presence of output files.",
        missing_msg="Could not find getfastq output folder {}. Have you run getfastq yet?".format(getfastq_path),
    )
    if verbose_run_logs is not None:
        if verbose_run_logs:
            for sra_id in sra_ids:
                print("\n")
                print("Looking for {}".format(sra_id))
                is_available = _check_single_getfastq_run(
                    args=args,
                    sra_id=sra_id,
                    metadata=metadata,
                    getfastq_path=getfastq_path,
                    run_files_map=run_files_map,
                    non_dir_runs=non_dir_runs,
                    verbose_run_logs=verbose_run_logs,
                )
                if is_available:
                    data_available.append(sra_id)
                else:
                    data_unavailable.append(sra_id)
        else:
            max_workers = _resolve_sanity_workers(args=args, num_tasks=len(sra_ids), verbose_run_logs=verbose_run_logs)
            sra_stat_cache = _build_getfastq_sra_stat_cache(sra_ids=sra_ids, metadata=metadata)
            if max_workers > 1:
                print(
                    'Checking getfastq outputs for {:,} runs with {:,} parallel worker(s).'.format(
                        len(sra_ids),
                        max_workers,
                    ),
                    flush=True,
                )
            results_by_sra, failures = _run_sanity_tasks(
                task_items=sra_ids,
                task_fn=lambda sra_id: _check_single_getfastq_run(
                    args=args,
                    sra_id=sra_id,
                    metadata=metadata,
                    getfastq_path=getfastq_path,
                    run_files_map=run_files_map,
                    non_dir_runs=non_dir_runs,
                    verbose_run_logs=False,
                    sra_stat_cache=sra_stat_cache,
                ),
                max_workers=max_workers,
            )
            for sra_id, _exc in failures:
                results_by_sra[sra_id] = False
            for sra_id in sra_ids:
                is_available = bool(results_by_sra.get(sra_id, False))
                if is_available:
                    data_available.append(sra_id)
                else:
                    data_unavailable.append(sra_id)

    else:
        data_unavailable = list(sra_ids)

    _write_unavailable_items(
        output_dir=output_dir,
        filename=_MISSING_FILENAMES['getfastq'],
        item_ids=data_unavailable,
        label="SRA IDs without getfastq output",
    )
    if data_unavailable:
        command = shlex.join(['amalgkit', 'rerun', '--out_dir', os.fspath(args.out_dir), '--check', 'getfastq'])
        print('To rerun the missing getfastq outputs:', command)
    else:
        txt = "The getfastq output files for all SRA IDs in --metadata ({}) were found."
        print(txt.format(args.metadata))

    return data_available, data_unavailable

def _validate_index_ready_marker(index_path):
    marker_path = index_path + QUANT_INDEX_READY_MARKER_SUFFIX
    if not os.path.lexists(marker_path):
        return ''
    if os.path.islink(marker_path) or not os.path.isfile(marker_path):
        return 'Index ready marker is not a regular file: {}'.format(marker_path)
    try:
        with open(marker_path, 'r', encoding='utf-8') as handle:
            payload = json.load(handle)
        stat_result = os.stat(index_path, follow_symlinks=False)
        expected_backend = {'.idx': 'kallisto', '.mmi': 'oarfish', '.sfi': 'spearfish'}[os.path.splitext(index_path)[1].lower()]
        if not isinstance(payload, dict):
            return 'Index ready marker must contain a JSON object.'
        if payload.get('backend') != expected_backend:
            return 'Index ready marker backend does not match the index suffix.'
        if int(payload.get('index_size', -1)) != int(stat_result.st_size):
            return 'Index ready marker size does not match the index file.'
        if int(payload.get('index_mtime_ns', -1)) != int(stat_result.st_mtime_ns):
            return 'Index ready marker timestamp does not match the index file.'
        if int(payload.get('schema_version', 1)) >= 2:
            reference_fingerprint = payload.get('reference_fingerprint')
            if (
                not isinstance(reference_fingerprint, dict)
                or not str(reference_fingerprint.get('sha256', '')).strip()
            ):
                return 'Index ready marker is missing its reference FASTA fingerprint.'
    except (OSError, TypeError, ValueError, OverflowError) as exc:
        return 'Failed to validate index ready marker: {}'.format(exc)
    return ''


def _check_single_quant_run(sra_id, quant_path, quant_run_files_map, non_dir_runs, verbose_run_logs):
    sra_path = os.path.join(quant_path, sra_id)
    quant_run_files = quant_run_files_map.get(sra_id)
    if (quant_run_files is None) or (sra_id in non_dir_runs):
        if verbose_run_logs:
            print("Could not find output folder ", sra_path, " for ", sra_id)
        return False

    if verbose_run_logs:
        print("Found output folder ", sra_path, " for ", sra_id)
        print("Checking for output files.")
    abundance_file = sra_id + "_abundance.tsv"
    run_info_file = sra_id + "_run_info.json"
    has_abundance = abundance_file in quant_run_files
    has_run_info = run_info_file in quant_run_files
    if has_abundance and has_run_info:
        if verbose_run_logs:
            print("All quant output files present for", sra_id, "!")
        return True

    if verbose_run_logs and (not has_abundance):
        print(os.path.join(sra_path, abundance_file), " is missing! Please check if quant ran correctly")
    if verbose_run_logs and (not has_run_info):
        print(os.path.join(sra_path, run_info_file), " is missing! Please check if quant ran correctly")
    return False


def _inspect_quant_references(args, species_tokens, *, metadata=None, runs=(), metadata_path=''):
    root = _resolve_sanity_check_path(args, 'index', 'index_dir')
    entries = _list_root_entries(root)
    context = QuantRuntimeContext(prefetched_index=PrefetchedDirEntries.from_entries(entries, root))
    targets = {species: set() for species in species_tokens}
    issues = []
    if metadata is None:
        # The public inventory helper can also be called without run metadata.
        for required in targets.values():
            required.update([('kallisto', None), ('spearfish', None)])
            required.update(('oarfish', tech) for tech in OARFISH_SEQ_TECHS if tech != 'auto')
    else:
        selected = set(runs)
        for run, species in metadata.df[['run', 'scientific_name']].itertuples(index=False, name=None):
            run, species = str(run).strip(), str(species).strip()
            if run not in selected or species not in targets:
                continue
            try:
                run_metadata = metadata_with_quant_input_sra_stats_for_tasks(args, metadata, [(run, species)])
                backend = resolve_quant_backend(args, run_metadata, run)
                tech = resolve_oarfish_seq_tech(args, run_metadata, run) if backend == 'oarfish' else None
                targets[species].add((backend, tech))
            except (ValueError, OSError, AssertionError) as exc:
                issues.append(_build_issue('index', 'error', 'invalid_metadata', 'species', species,
                                           metadata_path, str(exc), 'review_metadata'))

    def inspect(species):
        token = species_tokens[species]
        found = set()
        problems = []
        for backend, tech in sorted(targets[species]):
            label = ' '.join(filter(None, (backend, tech)))
            try:
                reference = find_existing_quant_reference(args, token, backend, tech, context, verbose=False)
                if reference is None:
                    if metadata is None:
                        continue
                    raise FileNotFoundError(f'No {label} reference for {token} in {root}.')
                found.add(reference)
            except (OSError, ValueError) as exc:
                issue_type = ('ambiguous_output' if isinstance(exc, AmbiguousQuantReferenceError) else
                              'missing_output' if isinstance(exc, FileNotFoundError) else 'invalid_content')
                action = 'review_or_cleanup' if issue_type == 'ambiguous_output' else 'rerun_index'
                problems.append(_build_issue('index', 'error', issue_type, 'species', species,
                                             root, f'{label}: {exc}', action))
        if metadata is None and not found and not problems:
            problems.append(_build_issue('index', 'error', 'missing_output', 'species', species, root,
                                         f'No quant index found for {token}.', 'rerun_index'))
        for path in sorted(found):
            marker_error = _validate_index_ready_marker(path) if path.lower().endswith(QUANT_INDEX_SUFFIXES) else ''
            if marker_error:
                problems.append(_build_issue('index', 'error', 'invalid_content', 'species', species,
                                             path + QUANT_INDEX_READY_MARKER_SUFFIX, marker_error, 'rerun_index'))
            if metadata_path and _is_stale_output(metadata_path, path):
                problems.append(_build_issue('index', 'warning', 'stale_output', 'species', species, path,
                                             'Reference is older than the metadata file.', 'review_or_rerun'))
        return problems

    verbose = _should_log_per_item(args, len(targets))
    _print_log_mode(args, len(targets), singular_label='species', plural_label='species')
    workers = _resolve_sanity_workers(args=args, num_tasks=len(targets), verbose_run_logs=verbose)
    results, failures = _run_sanity_tasks(list(targets), inspect, workers)
    for species, exc in failures:
        issues.append(_build_issue('index', 'error', 'invalid_content', 'species', species, root,
                                   f'Failed to check quant reference: {exc}', 'review_or_cleanup'))
    for species in targets:
        issues.extend(results.get(species, []))
    return issues


def check_quant_index(args, uni_species, output_dir, species_token_by_name=None):
    tokens = {species: (species_token_by_name or {}).get(species, species) for species in uni_species}
    issues = _inspect_quant_references(args, tokens)
    missing = set(_collect_error_targets(issues, 'species'))
    unavailable = [name for name in tokens if name in missing]
    _write_unavailable_items(output_dir, _MISSING_FILENAMES['index'], unavailable, 'species without index')
    return [name for name in tokens if name not in missing], unavailable


def check_quant_output(args, sra_ids, output_dir):
    print("checking for quant outputs: ")
    sra_ids, num_dropped = _normalize_sra_ids(sra_ids)
    if num_dropped > 0:
        print('Ignored {:,} metadata run entr{} with missing Run ID.'.format(
            num_dropped,
            'y' if num_dropped == 1 else 'ies',
        ))
    if len(sra_ids) == 0:
        raise ValueError('No valid Run IDs were found while checking quant outputs.')
    quant_path = getattr(args, 'quant_dir', None)
    if quant_path is None:
        quant_path = os.path.join(args.out_dir, "quant")
    data_available = []
    data_unavailable = []
    verbose_run_logs, quant_run_files_map, non_dir_runs = _prepare_run_output_scan(
        args=args,
        root_path=quant_path,
        sra_ids=sra_ids,
        found_msg="amalgkit quant output folder detected. Checking presence of output files.",
        missing_msg="Could not find quant output folder {}. Have you run quant yet?".format(quant_path),
    )
    if verbose_run_logs is not None:
        if verbose_run_logs:
            for sra_id in sra_ids:
                print("\n")
                print("Looking for {}".format(sra_id))
                is_available = _check_single_quant_run(
                    sra_id=sra_id,
                    quant_path=quant_path,
                    quant_run_files_map=quant_run_files_map,
                    non_dir_runs=non_dir_runs,
                    verbose_run_logs=verbose_run_logs,
                )
                if is_available:
                    data_available.append(sra_id)
                else:
                    data_unavailable.append(sra_id)
        else:
            max_workers = _resolve_sanity_workers(args=args, num_tasks=len(sra_ids), verbose_run_logs=verbose_run_logs)
            if max_workers > 1:
                print(
                    'Checking quant outputs for {:,} runs with {:,} parallel worker(s).'.format(
                        len(sra_ids),
                        max_workers,
                    ),
                    flush=True,
                )
            results_by_sra, failures = _run_sanity_tasks(
                task_items=sra_ids,
                task_fn=lambda sra_id: _check_single_quant_run(
                    sra_id=sra_id,
                    quant_path=quant_path,
                    quant_run_files_map=quant_run_files_map,
                    non_dir_runs=non_dir_runs,
                    verbose_run_logs=False,
                ),
                max_workers=max_workers,
            )
            for sra_id, _exc in failures:
                results_by_sra[sra_id] = False
            for sra_id in sra_ids:
                is_available = bool(results_by_sra.get(sra_id, False))
                if is_available:
                    data_available.append(sra_id)
                else:
                    data_unavailable.append(sra_id)
    else:
        data_unavailable = list(sra_ids)

    _write_unavailable_items(
        output_dir=output_dir,
        filename=_MISSING_FILENAMES['quant'],
        item_ids=data_unavailable,
        label="SRA IDs without quant output",
    )
    if not data_unavailable:
        print("Quant outputs found for all SRA IDs in --metadata ({})".format(args.metadata))

    return data_available, data_unavailable


def _resolve_sanity_check_path(args, subdir_name, attr_name):
    custom_path = getattr(args, attr_name, None)
    if custom_path:
        return os.path.realpath(custom_path)
    return os.path.join(os.path.realpath(args.out_dir), subdir_name)


def _resolve_metadata_path(args):
    if getattr(args, 'metadata', 'inferred') == 'inferred':
        return os.path.realpath(os.path.join(args.out_dir, 'metadata', 'metadata.tsv'))
    return os.path.realpath(args.metadata)


def _parse_csv_option(raw_value, *, split_whitespace=True):
    if raw_value in [None, '']:
        return []
    values = []
    seen = set()
    separator = r'[\s,]+' if split_whitespace else ','
    for item in re.split(separator, str(raw_value).strip()):
        normalized = item.strip()
        if normalized == '':
            continue
        if normalized in seen:
            continue
        seen.add(normalized)
        values.append(normalized)
    return values


def _unselected_output_names(frame, mask):
    """Recognize eligible outputs outside the CLI selection by name only."""
    species_columns = ['scientific_name', 'species_token']
    rows = frame.reindex(columns=['run', *species_columns], fill_value='').loc[mask]
    run_ids, _ = _normalize_sra_ids(rows['run'])
    species_dirs, index_stems = set(), set()
    pairs = rows[species_columns].fillna('').drop_duplicates()
    for scientific_name, explicit_name in pairs.itertuples(index=False, name=None):
        try:
            output_name = _normalize_species_prefix(scientific_name, explicit_name)
            if output_name:
                species_dirs.add(output_name)
                index_stems.add(normalize_species_token(output_name))
        except ValueError:
            # An invalid token outside the selection must not block this check.
            continue
    return {'run': run_ids, 'species': species_dirs, 'index': index_stems}


def _expected_output_names(metadata, kind, selected_names):
    unselected = getattr(metadata, '_sanity_unselected', {})
    return {*selected_names, *unselected.get(kind, ())}


def _filter_metadata_for_sanity(args, metadata):
    run_filters = _parse_csv_option(getattr(args, 'run', None))
    species_filters = _parse_csv_option(getattr(args, 'species', None), split_whitespace=False)
    frame = metadata.df
    eligible_mask = pandas.Series(True, index=frame.index)
    if 'exclusion' in frame.columns:
        exclusion = _normalize_metadata_text_series(frame['exclusion']).str.lower()
        if exclusion.ne('').any():
            eligible_mask &= exclusion.eq('no')
    if 'is_sampled' in frame.columns:
        sampled = _normalize_metadata_text_series(frame['is_sampled']).str.lower()
        if sampled.ne('').any():
            invalid = sorted(set(sampled.loc[(sampled != '') & (~sampled.isin({'yes', 'no'}))].tolist()))
            if invalid:
                raise ValueError('Column "is_sampled" contains invalid flag(s): {}'.format(', '.join(invalid)))
            eligible_mask &= sampled.eq('yes')
    selected_mask = eligible_mask.copy()
    if species_filters:
        if 'scientific_name' not in frame.columns:
            raise ValueError('Column "scientific_name" is required when --species is specified.')
        selected_mask &= _normalize_metadata_text_series(frame['scientific_name']).isin(species_filters)
    if run_filters:
        if 'run' not in frame.columns:
            raise ValueError('Column "run" is required when --run is specified.')
        selected_mask &= _normalize_metadata_text_series(frame['run']).isin(run_filters)
    if not selected_mask.any():
        raise ValueError('No metadata entries remained after applying --run/--species filters.')
    metadata._sanity_unselected = (
        _unselected_output_names(frame, eligible_mask & ~selected_mask) if run_filters or species_filters else {}
    )
    metadata.df = frame.loc[selected_mask, :].reset_index(drop=True)
    return run_filters, species_filters


def _build_issue(check_name, severity, issue_type, target_type, target_id='', path='', message='', suggested_action=''):
    return {
        'check': str(check_name),
        'severity': str(severity),
        'issue_type': str(issue_type),
        'target_type': str(target_type),
        'target_id': '' if target_id in [None, ''] else str(target_id),
        'path': '' if path in [None, ''] else os.path.realpath(path),
        'message': '' if message in [None, ''] else str(message),
        'suggested_action': '' if suggested_action in [None, ''] else str(suggested_action),
    }


def _write_manifest(output_dir, filename, target_ids, label):
    normalized_targets = []
    seen = set()
    for target_id in target_ids:
        normalized = str(target_id).strip()
        if normalized == '':
            continue
        if normalized in seen:
            continue
        seen.add(normalized)
        normalized_targets.append(normalized)
    return _write_unavailable_items(output_dir, filename, normalized_targets, label)


def _collect_error_targets(issues, target_type):
    return _collect_issue_targets(issues, target_type, severities=('error',))


def _collect_issue_targets(issues, target_types, severities=('error',)):
    if isinstance(target_types, str):
        target_type_values = {str(target_types).lower()}
    else:
        target_type_values = {
            str(target_type).lower()
            for target_type in list(target_types)
        }
    severity_values = {
        str(severity).lower()
        for severity in list(severities)
    }
    targets = []
    seen = set()
    for issue in issues:
        if str(issue.get('severity', '')).lower() not in severity_values:
            continue
        if str(issue.get('target_type', '')).lower() not in target_type_values:
            continue
        target_id = str(issue.get('target_id', '')).strip()
        if target_id == '':
            continue
        if target_id in seen:
            continue
        seen.add(target_id)
        targets.append(target_id)
    return targets


def _collect_rerun_manifest_targets(issues, item_target_type, include_global=False):
    targets = _collect_issue_targets(issues, item_target_type, severities=('error',))
    if include_global:
        targets.extend(_collect_issue_targets(issues, 'global', severities=('error', 'warning')))
    normalized_targets = []
    seen = set()
    for target_id in targets:
        normalized = str(target_id).strip()
        if (normalized == '') or (normalized in seen):
            continue
        seen.add(normalized)
        normalized_targets.append(normalized)
    return normalized_targets


def _safe_get_mtime(path):
    try:
        return os.path.getmtime(path)
    except (FileNotFoundError, OSError):
        return None


def _is_stale_output(metadata_path, output_path):
    metadata_mtime = _safe_get_mtime(metadata_path)
    output_mtime = _safe_get_mtime(output_path)
    if (metadata_mtime is None) or (output_mtime is None):
        return False
    return output_mtime < metadata_mtime


def _normalize_metadata_text_series(values):
    return values.fillna('').astype(str).str.strip()


def _merge_nonexcluded_mask(metadata_df):
    if 'exclusion' not in metadata_df.columns:
        return pandas.Series([False] * metadata_df.shape[0], index=metadata_df.index, dtype=bool)
    exclusion_series = _normalize_metadata_text_series(metadata_df.loc[:, 'exclusion']).str.lower()
    return exclusion_series.eq('no')


def _has_merge_nonexcluded_numeric_values(metadata_df, value_col):
    if ('scientific_name' not in metadata_df.columns) or (value_col not in metadata_df.columns):
        return False
    species_series = _normalize_metadata_text_series(metadata_df.loc[:, 'scientific_name'])
    numeric_values = pandas.to_numeric(metadata_df.loc[:, value_col], errors='coerce')
    mask = _merge_nonexcluded_mask(metadata_df)
    valid = mask & species_series.ne('') & np.isfinite(numeric_values.to_numpy(dtype=float))
    return bool(valid.any())


def _should_expect_merge_library_layout_pdf(metadata_df):
    required_columns = {'scientific_name', 'lib_layout'}
    if not required_columns.issubset(metadata_df.columns):
        return False
    mask = _merge_nonexcluded_mask(metadata_df)
    species_series = _normalize_metadata_text_series(metadata_df.loc[:, 'scientific_name'])
    layout_series = _normalize_metadata_text_series(metadata_df.loc[:, 'lib_layout'])
    valid = mask & species_series.ne('') & layout_series.ne('')
    return bool(valid.any())


def _should_expect_merge_mean_expression_pdf(root_path, metadata_df):
    summary_df = _collect_est_count_summaries(merge_dir=root_path)
    if summary_df.empty:
        return False
    if {'scientific_name', 'run'}.issubset(metadata_df.columns):
        metadata_cols = [column for column in ['scientific_name', 'run', 'exclusion'] if column in metadata_df.columns]
        metadata_subset = metadata_df.loc[:, metadata_cols].drop_duplicates()
        summary_df = summary_df.merge(
            metadata_subset,
            on=['scientific_name', 'run'],
            how='left',
            sort=False,
        )
    elif 'run' in metadata_df.columns:
        metadata_cols = [column for column in ['run', 'exclusion'] if column in metadata_df.columns]
        metadata_subset = metadata_df.loc[:, metadata_cols].drop_duplicates()
        summary_df = summary_df.merge(metadata_subset, on='run', how='left', sort=False)
    else:
        summary_df.loc[:, 'exclusion'] = pandas.NA
    if 'exclusion' in summary_df.columns:
        has_metadata_match = summary_df.loc[:, 'exclusion'].notna()
        if int(has_metadata_match.sum()) == 0:
            return False
        exclusion_norm = _normalize_metadata_text_series(summary_df.loc[:, 'exclusion']).str.lower()
        summary_df = summary_df.loc[has_metadata_match & exclusion_norm.eq('no'), :].copy()
    return not summary_df.empty


def _should_expect_merge_exclusion_pdf(metadata_df):
    required_columns = {'scientific_name', 'exclusion'}
    if not required_columns.issubset(metadata_df.columns):
        return False
    species_series = _normalize_metadata_text_series(metadata_df.loc[:, 'scientific_name'])
    exclusion_series = _normalize_metadata_text_series(metadata_df.loc[:, 'exclusion'])
    valid = species_series.ne('') & exclusion_series.ne('')
    return bool(valid.any())


def _expected_merge_root_output_filenames(root_path, metadata_out_path, species_dirs=None):
    metadata_df = read_identifier_tsv(metadata_out_path, identifier_columns=('run',), low_memory=False)
    expected = []
    if _has_merge_nonexcluded_numeric_values(metadata_df, 'mapping_rate'):
        expected.append('merge_mapping_rate.pdf')
    if _has_merge_nonexcluded_numeric_values(metadata_df, 'total_spots'):
        expected.append('merge_total_spots.pdf')
    if _has_merge_nonexcluded_numeric_values(metadata_df, 'total_bases'):
        expected.append('merge_total_bases.pdf')
    if _should_expect_merge_library_layout_pdf(metadata_df):
        expected.append('merge_library_layout.pdf')
    # The count summary walks its input recursively. Keep it inside the selected species.
    count_roots = [root_path] if species_dirs is None else (os.path.join(root_path, name) for name in species_dirs)
    if any(_should_expect_merge_mean_expression_pdf(path, metadata_df) for path in count_roots):
        expected.append('merge_mean_expression_boxplot.pdf')
    if _has_merge_nonexcluded_numeric_values(metadata_df, 'fastp_duplication_rate'):
        expected.append('merge_fastp_duplication_rate_histogram.pdf')
    if _has_merge_nonexcluded_numeric_values(metadata_df, 'fastp_insert_size_peak'):
        expected.append('merge_fastp_insert_size_peak_histogram.pdf')
    if _should_expect_merge_exclusion_pdf(metadata_df):
        expected.append('merge_exclusion.pdf')
    return expected


def _build_root_pdf_target_id(filename):
    if filename.lower().endswith('.pdf'):
        return filename[:-4]
    return filename


def _validate_missing_merge_root_outputs(root_path, metadata_out_path, species_dirs=None):
    issues = []
    for filename in _expected_merge_root_output_filenames(root_path, metadata_out_path, species_dirs):
        file_path = os.path.join(root_path, filename)
        if os.path.isfile(file_path):
            continue
        issues.append(_build_issue(
            check_name='merge',
            severity='error',
            issue_type='missing_output',
            target_type='global',
            target_id=_build_root_pdf_target_id(filename),
            path=file_path,
            message='Required merge root-level plot was not found.',
            suggested_action='rerun_merge',
        ))
    return issues


def _list_root_entries(root_path):
    if (not os.path.exists(root_path)) or (not os.path.isdir(root_path)):
        return []
    with os.scandir(root_path) as entries:
        return sorted([entry.name for entry in entries if not entry.name.startswith('.')])


def _validate_fastq_file(path):
    if not os.path.isfile(path):
        return 'FASTQ file not found: {}'.format(path)
    if os.path.getsize(path) <= 0:
        return 'FASTQ file is empty: {}'.format(path)
    try:
        record_count = validate_fastq_structure(path)
    except Exception as exc:
        return 'FASTQ stream validation failed for {}: {}'.format(path, exc)
    if record_count <= 0:
        return 'FASTQ file does not contain a complete record: {}'.format(path)
    return ''


def _validate_busco_table(path):
    try:
        df = pandas.read_table(
            path,
            sep='\t',
            header=None,
            comment='#',
            names=BUSCO_REQUIRED_COLUMNS,
            dtype=str,
            keep_default_na=False,
            low_memory=False,
            nrows=10,
        )
    except Exception as exc:
        return 'Failed to read BUSCO table: {}'.format(exc)
    if df.shape[0] == 0:
        return 'BUSCO table did not contain any data rows.'
    busco_ids = df.loc[:, 'busco_id'].fillna('').astype(str).str.lower().str.replace(r'[^a-z0-9]', '', regex=True)
    if busco_ids.eq('buscoid').all():
        return 'BUSCO table did not contain any data rows.'
    return ''


def _normalize_issue_key(issue):
    target_id = str(issue.get('target_id', '')).strip()
    if target_id != '':
        return target_id
    issue_type = str(issue.get('issue_type', 'issue')).strip()
    path = str(issue.get('path', '')).strip()
    if path != '':
        return '{}:{}'.format(issue_type, os.path.basename(path))
    return issue_type


def _build_sanity_summary_row(check_name, target_type, checked_items, issues, scanned_path, report_path='', rerun_manifest_path=''):
    checked_ids = [str(item).strip() for item in list(checked_items) if str(item).strip() != '']
    checked_id_set = set(checked_ids)
    error_checked_targets = {
        str(issue.get('target_id', '')).strip()
        for issue in issues
        if (str(issue.get('severity', '')).lower() == 'error')
        and (str(issue.get('target_id', '')).strip() in checked_id_set)
    }
    warning_targets = {
        _normalize_issue_key(issue)
        for issue in issues
        if str(issue.get('severity', '')).lower() == 'warning'
    }
    error_targets = {
        _normalize_issue_key(issue)
        for issue in issues
        if str(issue.get('severity', '')).lower() == 'error'
    }
    checked_count = len(checked_ids)
    has_global_error = any(
        (str(issue.get('severity', '')).lower() == 'error')
        and (str(issue.get('target_type', '')).lower() == 'global')
        for issue in issues
    )
    if has_global_error and (checked_count > 0):
        unavailable_count = checked_count
    else:
        unavailable_count = len(error_checked_targets)
    available_count = max(0, checked_count - unavailable_count)
    status = 'ok'
    if error_targets:
        status = 'error'
    elif warning_targets:
        status = 'warning'
    example_targets = sorted(list(error_targets | warning_targets))[0:5]
    return {
        'check': check_name,
        'target_type': target_type,
        'checked_count': int(checked_count),
        'available_count': int(available_count),
        'unavailable_count': int(unavailable_count),
        'warning_count': int(len(warning_targets)),
        'issue_count': int(len(issues)),
        'status': status,
        'scanned_path': os.path.realpath(scanned_path),
        'missing_report_path': '' if report_path == '' else os.path.realpath(report_path),
        'rerun_manifest_path': '' if rerun_manifest_path == '' else os.path.realpath(rerun_manifest_path),
        'example_targets': ', '.join(example_targets),
    }


SANITY_REPORT_SCHEMA_VERSION = 1


def _now_iso_for_runtime_log():
    """Wall-clock run time, used only for the separate non-reproducible runtime log."""
    import time
    return time.strftime('%Y-%m-%dT%H:%M:%S', time.localtime())


def _write_sanity_runtime_log(output_dir, started_at_iso):
    """Record the non-reproducible wall-clock run time outside the compared report."""
    runtime_log_path = os.path.join(output_dir, _RUNTIME_LOG_FILENAME)
    with atomic_output_path(runtime_log_path, suffix='.log') as temporary_path:
        with open(temporary_path, 'w', encoding='utf-8') as handle:
            handle.write('amalgkit sanity run started at {}\n'.format(started_at_iso))
    return runtime_log_path


def _write_sanity_summary(output_dir, summary_rows):
    summary_path = os.path.join(output_dir, _SUMMARY_FILENAME)
    summary_df = pandas.DataFrame(summary_rows, columns=[
        'check',
        'target_type',
        'checked_count',
        'available_count',
        'unavailable_count',
        'warning_count',
        'issue_count',
        'status',
        'scanned_path',
        'missing_report_path',
        'rerun_manifest_path',
        'example_targets',
    ])
    atomic_write_dataframe(summary_df, summary_path, sep='\t', index=False)
    return summary_path


def _write_sanity_issues(output_dir, issues):
    issues_path = os.path.join(output_dir, _ISSUES_FILENAME)
    issues_df = pandas.DataFrame(issues, columns=[
        'check',
        'severity',
        'issue_type',
        'target_type',
        'target_id',
        'path',
        'message',
        'suggested_action',
    ])
    atomic_write_dataframe(issues_df, issues_path, sep='\t', index=False)
    return issues_path


def _has_comparable_sanity_summary(payload):
    """Validate only the fields used for comparison, including in unversioned reports."""
    summary = payload.get('summary') if isinstance(payload, dict) else None
    if not isinstance(summary, list) or not summary:
        return False
    remaining_checks = set(SANITY_CHECK_NAMES)
    for row in summary:
        if not isinstance(row, dict) or row.get('status') not in ('ok', 'warning', 'error'):
            return False
        check = row.get('check')
        if not isinstance(check, str) or check.strip() not in remaining_checks:
            return False
        remaining_checks.remove(check.strip())
        for field in ('unavailable_count', 'warning_count'):
            count = row.get(field)
            # Both counts come from len(). JSON booleans are not counts.
            if type(count) is not int or not 0 <= count <= sys.maxsize:
                return False
    return True


def _load_previous_sanity_report(output_dir):
    report_path = os.path.join(output_dir, _REPORT_FILENAME)
    if not os.path.isfile(report_path):
        return None
    try:
        with open(report_path, 'r', encoding='utf-8') as handle:
            payload = json.load(handle)
    except (OSError, ValueError, RecursionError):
        payload = None
    if _has_comparable_sanity_summary(payload):
        return payload
    print(f'WARNING: Skipping comparison because the previous sanity report is unreadable or invalid: {report_path}',
          file=sys.stderr)
    return None


def _write_sanity_report_json(output_dir, payload):
    report_path = os.path.join(output_dir, _REPORT_FILENAME)
    with atomic_output_path(report_path, suffix='.json') as temporary_path:
        with open(temporary_path, 'w', encoding='utf-8') as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)
    return report_path


def _write_sanity_comparison(output_dir, previous_payload, summary_rows):
    if not isinstance(previous_payload, dict):
        return ''
    previous_by_check = {row['check'].strip(): row for row in previous_payload['summary']}
    current_by_check = {
        str(row.get('check', '')).strip(): row
        for row in summary_rows
        if str(row.get('check', '')).strip() != ''
    }
    comparison_rows = []
    for check_name in SANITY_CHECK_NAMES:
        if (check_name not in previous_by_check) and (check_name not in current_by_check):
            continue
        prev_row = previous_by_check.get(check_name, {})
        curr_row = current_by_check.get(check_name, {})
        prev_unavailable = prev_row.get('unavailable_count', 0)
        curr_unavailable = int(curr_row.get('unavailable_count', 0) or 0)
        prev_warnings = prev_row.get('warning_count', 0)
        curr_warnings = int(curr_row.get('warning_count', 0) or 0)
        comparison_rows.append({
            'check': check_name,
            'previous_status': str(prev_row.get('status', 'absent')),
            'current_status': str(curr_row.get('status', 'absent')),
            'previous_unavailable_count': prev_unavailable,
            'current_unavailable_count': curr_unavailable,
            'delta_unavailable_count': int(curr_unavailable - prev_unavailable),
            'previous_warning_count': prev_warnings,
            'current_warning_count': curr_warnings,
            'delta_warning_count': int(curr_warnings - prev_warnings),
        })
    if not comparison_rows:
        return ''
    comparison_path = os.path.join(output_dir, _COMPARISON_FILENAME)
    atomic_write_dataframe(
        pandas.DataFrame(comparison_rows),
        comparison_path,
        sep='\t',
        index=False,
    )
    return comparison_path


def _print_sanity_summary(summary_rows, summary_path):
    print("\nSanity summary:")
    if not summary_rows:
        print('No sanity checks were selected.')
    for row in summary_rows:
        print(
            '{}: {:,}/{:,} {} available (status={}; errors={:,}; warnings={:,}; issues={:,})'.format(
                row['check'],
                int(row['available_count']),
                int(row['checked_count']),
                row['target_type'],
                row['status'],
                int(row['unavailable_count']),
                int(row.get('warning_count', 0)),
                int(row.get('issue_count', 0)),
            )
        )
        print('scanned_path={}'.format(row['scanned_path']))
        if row['missing_report_path'] != '':
            print('missing_report_path={}'.format(row['missing_report_path']))
        if row.get('rerun_manifest_path', '') != '':
            print('rerun_manifest_path={}'.format(row['rerun_manifest_path']))
        if row.get('example_targets', '') != '':
            print('example_targets={}'.format(row['example_targets']))
    print('summary_path={}'.format(summary_path))


def _resolve_requested_sanity_checks(args):
    selected = [value.lower() for value in _parse_csv_option(getattr(args, 'check', None))]
    accepted = SANITY_CHECK_NAMES + ['all']
    for check_name in selected:
        if check_name not in accepted:
            raise ValueError(
                'Unknown sanity check "{}". Accepted values: {}.'.format(
                    check_name,
                    ', '.join(accepted),
                )
            )
    if 'all' in selected:
        return list(SANITY_CHECK_NAMES)
    if bool(getattr(args, 'all', False)):
        selected.extend(SANITY_CHECK_NAMES)
    for check_name in SANITY_CHECK_NAMES:
        if bool(getattr(args, check_name, False)):
            selected.append(check_name)
    if selected:
        return list(dict.fromkeys(selected))
    print('No specific sanity targets were selected. Running all checks (--all).')
    return list(SANITY_CHECK_NAMES)


def _resolve_strict_level(args):
    strict_level = str(getattr(args, 'strict_level', 'none')).strip().lower()
    if bool(getattr(args, 'strict', False)) and (strict_level == 'none'):
        return 'error'
    return strict_level


def _raise_if_sanity_issues(args, issues):
    strict_level = _resolve_strict_level(args)
    if strict_level == 'none':
        return
    if strict_level == 'error':
        should_fail = any(str(issue.get('severity', '')).lower() == 'error' for issue in issues)
    else:
        should_fail = len(issues) > 0
    if not should_fail:
        return
    severity_counts = {'error': 0, 'warning': 0}
    for issue in issues:
        severity = str(issue.get('severity', '')).lower()
        if severity in severity_counts:
            severity_counts[severity] += 1
    raise AmalgkitExit(
        'Sanity checks reported {:,} error(s) and {:,} warning(s) at strict_level={}.'.format(
            severity_counts['error'],
            severity_counts['warning'],
            strict_level,
        ),
        exit_code=1,
    )


def _validate_orphan_entries(check_name, root_path, expected_names, target_type):
    issues = []
    if (not os.path.exists(root_path)) or (not os.path.isdir(root_path)):
        return issues
    expected_set = set(expected_names)
    for entry_name in _list_root_entries(root_path):
        if entry_name in expected_set:
            continue
        issues.append(_build_issue(
            check_name=check_name,
            severity='warning',
            issue_type='orphan_output',
            target_type=target_type,
            target_id=entry_name,
            path=os.path.join(root_path, entry_name),
            message='Output exists under {} but is not expected from the filtered metadata.'.format(root_path),
            suggested_action='review_or_cleanup',
        ))
    return issues


def _validate_getfastq_content(metadata, sra_id, root_path, metadata_path, run_files_map):
    issues = []
    run_dir = safe_join_component(root_path, sra_id, label='run ID')
    run_files = run_files_map.get(sra_id, set())
    try:
        sra_stat = get_sra_stat(sra_id, metadata)
    except (AssertionError, KeyError, TypeError, ValueError) as exc:
        issues.append(_build_issue(
            check_name='getfastq',
            severity='error',
            issue_type='metadata_inconsistency',
            target_type='run',
            target_id=sra_id,
            path=run_dir,
            message='Metadata inconsistency while resolving getfastq files: {}'.format(exc),
            suggested_action='review_metadata',
        ))
        return issues
    try:
        ext = get_newest_intermediate_file_extension(sra_stat, run_dir, files=run_files)
    except Exception as exc:
        issues.append(_build_issue(
            check_name='getfastq',
            severity='error',
            issue_type='invalid_content',
            target_type='run',
            target_id=sra_id,
            path=run_dir,
            message='Failed to resolve getfastq intermediate extension: {}'.format(exc),
            suggested_action='rerun_getfastq',
        ))
        return issues
    if ext == '.safely_removed':
        safely_removed_files = [
            os.path.join(run_dir, name)
            for name in run_files
            if name.endswith('.safely_removed')
        ]
        if len(safely_removed_files) == 0:
            issues.append(_build_issue(
                check_name='getfastq',
                severity='error',
                issue_type='invalid_content',
                target_type='run',
                target_id=sra_id,
                path=run_dir,
                message='Run was marked as safely removed but no .safely_removed sentinel was found.',
                suggested_action='rerun_getfastq',
            ))
        return issues
    if str(sra_stat.get('layout', '')).lower() == 'paired':
        expected_paths = [
            os.path.join(run_dir, sra_id + '_1' + ext),
            os.path.join(run_dir, sra_id + '_2' + ext),
        ]
    else:
        expected_paths = [os.path.join(run_dir, sra_id + ext)]
    for expected_path in expected_paths:
        if not os.path.isfile(expected_path):
            issues.append(_build_issue(
                check_name='getfastq',
                severity='error',
                issue_type='missing_output',
                target_type='run',
                target_id=sra_id,
                path=expected_path,
                message='Expected FASTQ component was not found.',
                suggested_action='rerun_getfastq',
            ))
            continue
        validation_error = _validate_fastq_file(expected_path)
        if validation_error != '':
            issues.append(_build_issue(
                check_name='getfastq',
                severity='error',
                issue_type='invalid_content',
                target_type='run',
                target_id=sra_id,
                path=expected_path,
                message=validation_error,
                suggested_action='rerun_getfastq',
            ))
        if _is_stale_output(metadata_path, expected_path):
            issues.append(_build_issue(
                check_name='getfastq',
                severity='warning',
                issue_type='stale_output',
                target_type='run',
                target_id=sra_id,
                path=expected_path,
                message='FASTQ output is older than the metadata file.',
                suggested_action='review_or_rerun',
            ))
    return issues


def run_sanity_check_getfastq(args, metadata, uni_species, sra_ids, output_dir, metadata_path):
    _ = uni_species
    root_path = _resolve_sanity_check_path(args, 'getfastq', 'getfastq_dir')
    checked_runs = _normalize_sra_ids(sra_ids)[0]
    available, unavailable = check_getfastq_outputs(args, sra_ids, metadata, output_dir)
    issues = []
    for sra_id in unavailable:
        try:
            get_sra_stat(sra_id, metadata)
        except (AssertionError, KeyError, TypeError, ValueError) as exc:
            issues.append(_build_issue(
                check_name='getfastq',
                severity='error',
                issue_type='metadata_inconsistency',
                target_type='run',
                target_id=sra_id,
                path=safe_join_component(root_path, sra_id, label='run ID'),
                message='Metadata inconsistency while resolving getfastq files: {}'.format(exc),
                suggested_action='review_metadata',
            ))
        else:
            issues.append(_build_issue(
                check_name='getfastq',
                severity='error',
                issue_type='missing_output',
                target_type='run',
                target_id=sra_id,
                path=safe_join_component(root_path, sra_id, label='run ID'),
                message='getfastq output was not detected for this run.',
                suggested_action='rerun_getfastq',
            ))
    expected_entries = _expected_output_names(metadata, 'run', checked_runs)
    completion_path = os.path.join(root_path, GETFASTQ_COMPLETION_FILENAME)
    if os.path.isfile(completion_path) and not os.path.islink(completion_path):
        expected_entries.add(GETFASTQ_COMPLETION_FILENAME)
    issues.extend(_validate_orphan_entries('getfastq', root_path, expected_entries, 'run'))
    if os.path.isdir(root_path):
        run_files_map, _non_dir_runs = _scan_target_run_dirs(root_path, set(available))
        for sra_id in available:
            issues.extend(_validate_getfastq_content(metadata, sra_id, root_path, metadata_path, run_files_map))
    rerun_manifest_path = _write_manifest(
        output_dir,
        _RERUN_FILENAMES['getfastq'],
        _collect_error_targets(issues, 'run'),
        'getfastq rerun run IDs',
    )
    report_path = os.path.join(output_dir, _MISSING_FILENAMES['getfastq']) if unavailable else ''
    row = _build_sanity_summary_row('getfastq', 'runs', checked_runs, issues, root_path, report_path, rerun_manifest_path)
    return row, issues


def _validate_quant_content(sra_id, root_path, metadata_path):
    issues = []
    abundance_path = os.path.join(root_path, sra_id, sra_id + '_abundance.tsv')
    run_info_path = os.path.join(root_path, sra_id, sra_id + '_run_info.json')
    abundance_error = _validate_nonempty_table(
        abundance_path,
        required_columns=QUANT_ABUNDANCE_REQUIRED_COLUMNS,
        context='quant abundance table {}'.format(abundance_path),
        require_data_rows=True,
        numeric_nonnegative_columns=QUANT_ABUNDANCE_NUMERIC_COLUMNS,
    )
    if abundance_error != '':
        issues.append(_build_issue(
            check_name='quant',
            severity='error',
            issue_type='invalid_content',
            target_type='run',
            target_id=sra_id,
            path=abundance_path,
            message=abundance_error,
            suggested_action='rerun_quant',
        ))
    run_info_error = validate_quant_run_info_json(run_info_path, expected_run=sra_id)
    if run_info_error != '':
        issues.append(_build_issue(
            check_name='quant',
            severity='error',
            issue_type='invalid_content',
            target_type='run',
            target_id=sra_id,
            path=run_info_path,
            message=run_info_error,
            suggested_action='rerun_quant',
        ))
    for path in [abundance_path, run_info_path]:
        if os.path.exists(path) and _is_stale_output(metadata_path, path):
            issues.append(_build_issue(
                check_name='quant',
                severity='warning',
                issue_type='stale_output',
                target_type='run',
                target_id=sra_id,
                path=path,
                message='quant output is older than the metadata file.',
                suggested_action='review_or_rerun',
            ))
    return issues


def run_sanity_check_quant(args, metadata, uni_species, sra_ids, output_dir, metadata_path):
    _ = uni_species
    root_path = _resolve_sanity_check_path(args, 'quant', 'quant_dir')
    checked_runs = _normalize_sra_ids(sra_ids)[0]
    available, unavailable = check_quant_output(args, sra_ids, output_dir)
    issues = []
    for sra_id in unavailable:
        issues.append(_build_issue(
            check_name='quant',
            severity='error',
            issue_type='missing_output',
            target_type='run',
            target_id=sra_id,
            path=os.path.join(root_path, sra_id),
            message='quant output was not detected for this run.',
            suggested_action='rerun_quant',
        ))
    expected_entries = _expected_output_names(metadata, 'run', checked_runs)
    issues.extend(_validate_orphan_entries('quant', root_path, expected_entries, 'run'))
    if os.path.isdir(root_path):
        for sra_id in available:
            issues.extend(_validate_quant_content(sra_id, root_path, metadata_path))
    rerun_manifest_path = _write_manifest(
        output_dir,
        _RERUN_FILENAMES['quant'],
        _collect_error_targets(issues, 'run'),
        'quant rerun run IDs',
    )
    report_path = os.path.join(output_dir, _MISSING_FILENAMES['quant']) if unavailable else ''
    row = _build_sanity_summary_row('quant', 'runs', checked_runs, issues, root_path, report_path, rerun_manifest_path)
    return row, issues


def run_sanity_check_index(args, metadata, uni_species, sra_ids, output_dir, metadata_path):
    root_path = _resolve_sanity_check_path(args, 'index', 'index_dir')
    checked_species = [str(species).strip() for species in uni_species]
    token_map = quant_index_species_tokens(metadata)
    tokens = {species: token_map[species] for species in checked_species}
    reference_args = clone_namespace(args, quant_backend=getattr(args, 'quant_backend', 'auto'),
                                     fasta_dir=getattr(args, 'fasta_dir', 'inferred'))
    issues = _inspect_quant_references(reference_args, tokens, metadata=metadata, runs=sra_ids, metadata_path=metadata_path)
    unavailable = _collect_error_targets(issues, 'species')
    _write_unavailable_items(output_dir, _MISSING_FILENAMES['index'], unavailable, 'species without index')

    selected_stems = (normalize_species_token(output_name) for output_name in tokens.values())
    stems = _expected_output_names(metadata, 'index', selected_stems)
    for entry in _list_root_entries(root_path):
        path = os.path.join(root_path, entry)
        if os.path.isdir(path):
            continue
        stem, suffix = os.path.splitext(entry.removesuffix(QUANT_INDEX_READY_MARKER_SUFFIX))
        if suffix.lower() == '.mmi':
            stem = re.sub(r'\.(?:' + '|'.join(OARFISH_SEQ_TECHS[1:]) + r')$', '', stem, flags=re.IGNORECASE)
        if suffix.lower() in QUANT_INDEX_SUFFIXES:
            try:
                if normalize_species_token(stem) in stems:
                    continue
            except ValueError:
                pass  # An invalid stem is reported below as an orphan.
        issues.append(_build_issue('index', 'warning', 'orphan_output', 'file', entry, path,
                                   'Index file does not match any species from the filtered metadata.', 'review_or_cleanup'))
    rerun_manifest_path = _write_manifest(
        output_dir,
        _RERUN_FILENAMES['index'],
        _collect_error_targets(issues, 'species'),
        'index rerun species',
    )
    report_path = os.path.join(output_dir, _MISSING_FILENAMES['index']) if unavailable else ''
    row = _build_sanity_summary_row('index', 'species', checked_species, issues, root_path, report_path, rerun_manifest_path)
    return row, issues


def _validate_merge_species_tables(
    species,
    species_dir,
    metadata_path,
    species_token=None,
):
    issues = []
    species_tag = _normalize_species_prefix(species, species_token)
    for suffix in ['eff_length.tsv', 'est_counts.tsv', 'tpm.tsv']:
        table_path = os.path.join(species_dir, '{}_{}'.format(species_tag, suffix))
        if not os.path.isfile(table_path):
            issues.append(_build_issue(
                check_name='merge',
                severity='error',
                issue_type='missing_output',
                target_type='species',
                target_id=species,
                path=table_path,
                message='Required merged table is missing.',
                suggested_action='rerun_merge',
            ))
            continue
        table_error = _validate_nonempty_table(
            table_path,
            required_columns=['target_id'],
            context='merge table {}'.format(table_path),
            require_data_rows=True,
            require_non_target_columns=True,
            numeric_nonnegative_columns=None,
        )
        if table_error != '':
            issues.append(_build_issue(
                check_name='merge',
                severity='error',
                issue_type='invalid_content',
                target_type='species',
                target_id=species,
                path=table_path,
                message=table_error,
                suggested_action='rerun_merge',
            ))
        if _is_stale_output(metadata_path, table_path):
            issues.append(_build_issue(
                check_name='merge',
                severity='warning',
                issue_type='stale_output',
                target_type='species',
                target_id=species,
                path=table_path,
                message='merge table is older than the metadata file.',
                suggested_action='review_or_rerun',
            ))
    return issues


def run_sanity_check_merge(args, metadata, uni_species, sra_ids, output_dir, metadata_path):
    _ = sra_ids
    root_path = _resolve_sanity_check_path(args, 'merge', 'merge_dir')
    checked_species = [str(species).strip() for species in list(uni_species)]
    species_token_by_name = _build_sanity_species_token_map(metadata, checked_species)
    species_tokens = {
        token: species for species, token in species_token_by_name.items()
    }
    issues = []
    if (not os.path.exists(root_path)) or (not os.path.isdir(root_path)):
        for species in checked_species:
            issues.append(_build_issue(
                check_name='merge',
                severity='error',
                issue_type='missing_output',
                target_type='species',
                target_id=species,
                path=root_path,
                message='merge directory was not found.',
                suggested_action='rerun_merge',
            ))
    else:
        metadata_out_path = os.path.join(root_path, 'metadata.tsv')
        if not os.path.isfile(metadata_out_path):
            metadata_error = 'merge metadata.tsv was not found.'
        else:
            metadata_error = _validate_nonempty_table(
                metadata_out_path,
                required_columns=['run'],
                context='merge metadata {}'.format(metadata_out_path),
                require_data_rows=True,
            )
        if metadata_error != '':
            issues.append(_build_issue(
                check_name='merge',
                severity='error',
                issue_type='invalid_content' if os.path.isfile(metadata_out_path) else 'missing_output',
                target_type='global',
                target_id='merge',
                path=metadata_out_path,
                message=metadata_error,
                suggested_action='rerun_merge',
            ))
        else:
            selected_dirs = species_tokens if getattr(metadata, '_sanity_unselected', None) else None
            issues.extend(_validate_missing_merge_root_outputs(root_path, metadata_out_path, selected_dirs))
            if _is_stale_output(metadata_path, metadata_out_path):
                issues.append(_build_issue(
                    check_name='merge',
                    severity='warning',
                    issue_type='stale_output',
                    target_type='global',
                    target_id='merge',
                    path=metadata_out_path,
                    message='merge metadata.tsv is older than the input metadata file.',
                    suggested_action='review_or_rerun',
                ))
        for token, species in species_tokens.items():
            species_dir = os.path.join(root_path, token)
            if not os.path.isdir(species_dir):
                issues.append(_build_issue(
                    check_name='merge',
                    severity='error',
                    issue_type='missing_output',
                    target_type='species',
                    target_id=species,
                    path=species_dir,
                    message='merge species directory was not found.',
                    suggested_action='rerun_merge',
                ))
                continue
            issues.extend(_validate_merge_species_tables(
                species,
                species_dir,
                metadata_path,
                species_token=token,
            ))
        expected_entries = _expected_output_names(metadata, 'species', species_tokens)
        expected_entries.update(['metadata.tsv', *MERGE_ROOT_OUTPUT_FILENAMES])
        issues.extend(_validate_orphan_entries('merge', root_path, expected_entries, 'species'))
    rerun_manifest_path = _write_manifest(
        output_dir,
        _RERUN_FILENAMES['merge'],
        _collect_rerun_manifest_targets(issues, 'species', include_global=True),
        'merge rerun targets',
    )
    row = _build_sanity_summary_row('merge', 'species', checked_species, issues, root_path, '', rerun_manifest_path)
    return row, issues


def run_sanity_check_busco(args, metadata, uni_species, sra_ids, output_dir, metadata_path):
    _ = sra_ids
    root_path = _resolve_sanity_check_path(args, 'busco', 'busco_dir')
    checked_species = [str(species).strip() for species in list(uni_species)]
    species_token_by_name = _build_sanity_species_token_map(metadata, checked_species)
    species_tokens = {
        token: species for species, token in species_token_by_name.items()
    }
    issues = []
    if (not os.path.exists(root_path)) or (not os.path.isdir(root_path)):
        for species in checked_species:
            issues.append(_build_issue(
                check_name='busco',
                severity='error',
                issue_type='missing_output',
                target_type='species',
                target_id=species,
                path=root_path,
                message='busco directory was not found.',
                suggested_action='rerun_busco',
            ))
    else:
        completeness_pdf = os.path.join(root_path, 'busco_completeness.pdf')
        if not os.path.isfile(completeness_pdf):
            issues.append(_build_issue(
                check_name='busco',
                severity='warning',
                issue_type='missing_output',
                target_type='global',
                target_id='busco_completeness',
                path=completeness_pdf,
                message='busco_completeness.pdf was not found.',
                suggested_action='review_busco_plots',
            ))
        for token, species in species_tokens.items():
            table_path = os.path.join(root_path, '{}_busco.tsv'.format(token))
            if not os.path.isfile(table_path):
                issues.append(_build_issue(
                    check_name='busco',
                    severity='error',
                    issue_type='missing_output',
                    target_type='species',
                    target_id=species,
                    path=table_path,
                    message='Normalized BUSCO table was not found.',
                    suggested_action='rerun_busco',
                ))
            else:
                table_error = _validate_busco_table(table_path)
                if table_error != '':
                    issues.append(_build_issue(
                        check_name='busco',
                        severity='error',
                        issue_type='invalid_content',
                        target_type='species',
                        target_id=species,
                        path=table_path,
                        message=table_error,
                        suggested_action='rerun_busco',
                    ))
                if _is_stale_output(metadata_path, table_path):
                    issues.append(_build_issue(
                        check_name='busco',
                        severity='warning',
                        issue_type='stale_output',
                        target_type='species',
                        target_id=species,
                        path=table_path,
                        message='BUSCO table is older than the metadata file.',
                        suggested_action='review_or_rerun',
                    ))
            species_dir = os.path.join(root_path, token)
            if not os.path.isdir(species_dir):
                issues.append(_build_issue(
                    check_name='busco',
                    severity='warning',
                    issue_type='missing_output',
                    target_type='species',
                    target_id=species,
                    path=species_dir,
                    message='Raw BUSCO species directory was not found.',
                    suggested_action='review_busco_output',
                ))
        species_dirs = _expected_output_names(metadata, 'species', species_tokens)
        expected_entries = [*species_dirs, 'busco_completeness.pdf', *(f'{name}_busco.tsv' for name in species_dirs)]
        issues.extend(_validate_orphan_entries('busco', root_path, expected_entries, 'species'))
    rerun_manifest_path = _write_manifest(
        output_dir,
        _RERUN_FILENAMES['busco'],
        _collect_rerun_manifest_targets(issues, 'species', include_global=True),
        'busco rerun targets',
    )
    row = _build_sanity_summary_row('busco', 'species', checked_species, issues, root_path, '', rerun_manifest_path)
    return row, issues


def _validate_finalize_batch_contract(species_dir, species_tag):
    """Validate new diagnostic artifacts without rejecting historical outputs."""
    summary_path = os.path.join(species_dir, species_tag + '_batch_effect_summary.tsv')
    try:
        summary = read_identifier_tsv(summary_path)
        if 'schema_version' not in summary or summary.empty or int(summary.loc[0, 'schema_version']) < 2:
            return ''
        diagnostics_path = os.path.join(species_dir, species_tag + '_batch_effect_diagnostics.json')
        with open(diagnostics_path, encoding='utf-8') as handle:
            payload = json.load(handle)
        if not isinstance(payload, dict) or payload.get('schema_version') != 2:
            return 'Invalid batch diagnostic schema.'
        if payload.get('status') not in {'corrected', 'skipped', 'not_needed'}:
            return 'Invalid batch correction status.'
        if payload['status'] != summary.loc[0, 'status']:
            return 'Batch correction status differs between JSON and TSV.'
        if payload['status'] == 'skipped' and int(summary.loc[0, 'corrected_run_count']) != 0:
            return 'A skipped batch correction must not contain corrected runs.'
        design = payload.get('design', {})
        runs = design.get('design_run_ids', [])
        if runs:
            for suffix in ('design', 'factors', 'removal_basis'):
                path = os.path.join(species_dir, species_tag + '_batch_effect_' + suffix + '.tsv')
                matrix = read_identifier_tsv(path)
                if 'run' not in matrix or matrix['run'].tolist() != runs:
                    return 'Batch {} run order differs from the fitted design.'.format(suffix)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        return 'Invalid or missing batch correction diagnostics: {}'.format(exc)
    return ''


def _validate_finalize_species_outputs(
    species,
    species_dir,
    metadata_path,
    species_token=None,
):
    issues = []
    species_tag = _normalize_species_prefix(species, species_token)
    expected_files = {
        '{}_metadata.tsv'.format(species_tag): ['run'],
        '{}_expression.tsv'.format(species_tag): ['target_id'],
        '{}_batch_effect_summary.tsv'.format(species_tag): ['scientific_name'],
        '{}_curation_final_summary.tsv'.format(species_tag): ['scientific_name'],
    }
    for filename, required_columns in expected_files.items():
        file_path = os.path.join(species_dir, filename)
        if not os.path.isfile(file_path):
            issues.append(_build_issue(
                check_name='finalize',
                severity='error',
                issue_type='missing_output',
                target_type='species',
                target_id=species,
                path=file_path,
                message='Required finalize output was not found.',
                suggested_action='rerun_finalize',
            ))
            continue
        file_error = _validate_nonempty_table(
            file_path,
            required_columns=required_columns,
            context='finalize output {}'.format(file_path),
            require_data_rows=True,
            require_non_target_columns=filename.endswith('_expression.tsv'),
        )
        if file_error != '':
            issues.append(_build_issue(
                check_name='finalize',
                severity='error',
                issue_type='invalid_content',
                target_type='species',
                target_id=species,
                path=file_path,
                message=file_error,
                suggested_action='rerun_finalize',
            ))
        if _is_stale_output(metadata_path, file_path):
            issues.append(_build_issue(
                check_name='finalize',
                severity='warning',
                issue_type='stale_output',
                target_type='species',
                target_id=species,
                path=file_path,
                message='finalize output is older than the metadata file.',
                suggested_action='review_or_rerun',
            ))
    if os.path.isfile(os.path.join(species_dir, species_tag + '_batch_effect_summary.tsv')):
        contract_error = _validate_finalize_batch_contract(species_dir, species_tag)
        if contract_error:
            issues.append(_build_issue(
                check_name='finalize', severity='error', issue_type='invalid_batch_diagnostics',
                target_type='species', target_id=species, path=species_dir,
                message=contract_error, suggested_action='rerun_finalize',
            ))
    return issues


def run_sanity_check_finalize(args, metadata, uni_species, sra_ids, output_dir, metadata_path):
    _ = sra_ids
    root_path = _resolve_sanity_check_path(args, 'finalize', 'finalize_dir')
    checked_species = [str(species).strip() for species in list(uni_species)]
    species_token_by_name = _build_sanity_species_token_map(metadata, checked_species)
    species_tokens = {
        token: species for species, token in species_token_by_name.items()
    }
    issues = []
    if (not os.path.exists(root_path)) or (not os.path.isdir(root_path)):
        for species in checked_species:
            issues.append(_build_issue(
                check_name='finalize',
                severity='error',
                issue_type='missing_output',
                target_type='species',
                target_id=species,
                path=root_path,
                message='finalize directory was not found.',
                suggested_action='rerun_finalize',
            ))
    else:
        metadata_out_path = os.path.join(root_path, 'metadata.tsv')
        if not os.path.isfile(metadata_out_path):
            metadata_error = 'finalize metadata.tsv was not found.'
        else:
            metadata_error = _validate_nonempty_table(
                metadata_out_path,
                required_columns=['run'],
                context='finalize metadata {}'.format(metadata_out_path),
                require_data_rows=True,
            )
        if metadata_error != '':
            issues.append(_build_issue(
                check_name='finalize',
                severity='error',
                issue_type='invalid_content' if os.path.isfile(metadata_out_path) else 'missing_output',
                target_type='global',
                target_id='finalize',
                path=metadata_out_path,
                message=metadata_error,
                suggested_action='rerun_finalize',
            ))
        elif _is_stale_output(metadata_path, metadata_out_path):
            issues.append(_build_issue(
                check_name='finalize',
                severity='warning',
                issue_type='stale_output',
                target_type='global',
                target_id='finalize',
                path=metadata_out_path,
                message='finalize metadata.tsv is older than the input metadata file.',
                suggested_action='review_or_rerun',
            ))
        exclusion_pdf = os.path.join(root_path, 'finalize_exclusion.pdf')
        if not os.path.isfile(exclusion_pdf):
            issues.append(_build_issue(
                check_name='finalize',
                severity='warning',
                issue_type='missing_output',
                target_type='global',
                target_id='finalize_exclusion',
                path=exclusion_pdf,
                message='finalize_exclusion.pdf was not found.',
                suggested_action='review_finalize_plots',
            ))
        for token, species in species_tokens.items():
            species_dir = os.path.join(root_path, token)
            if not os.path.isdir(species_dir):
                issues.append(_build_issue(
                    check_name='finalize',
                    severity='error',
                    issue_type='missing_output',
                    target_type='species',
                    target_id=species,
                    path=species_dir,
                    message='finalize species directory was not found.',
                    suggested_action='rerun_finalize',
                ))
                continue
            issues.extend(_validate_finalize_species_outputs(
                species,
                species_dir,
                metadata_path,
                species_token=token,
            ))
        expected_entries = _expected_output_names(metadata, 'species', species_tokens)
        expected_entries.update(['metadata.tsv', 'finalize_exclusion.pdf'])
        issues.extend(_validate_orphan_entries('finalize', root_path, expected_entries, 'species'))
    rerun_manifest_path = _write_manifest(
        output_dir,
        _RERUN_FILENAMES['finalize'],
        _collect_rerun_manifest_targets(issues, 'species', include_global=True),
        'finalize rerun targets',
    )
    row = _build_sanity_summary_row('finalize', 'species', checked_species, issues, root_path, '', rerun_manifest_path)
    return row, issues


def _preflight_sanity_outputs(output_dir, metadata_path, requested_checks):
    """Check existing destinations before any runner can replace a file."""
    try:
        metadata_stat = os.stat(metadata_path)
    except FileNotFoundError:
        metadata_stat = None

    def check_destination(filename):
        path = os.path.join(output_dir, filename)
        try:
            current = os.lstat(path)
        except FileNotFoundError:
            return
        if stat.S_ISLNK(current.st_mode):
            raise ValueError(f'Refusing symbolic-link sanity output path: {path}')
        if not stat.S_ISREG(current.st_mode):
            raise IsADirectoryError(f'Sanity output path is not a regular file: {path}')
        if metadata_stat is not None and os.path.samestat(current, metadata_stat):
            raise ValueError(f'Sanity output conflicts with metadata: {path}')

    for filename in (_SUMMARY_FILENAME, _ISSUES_FILENAME, _RUNTIME_LOG_FILENAME):
        check_destination(filename)
    for name in requested_checks:
        if name in _MISSING_FILENAMES:
            check_destination(_MISSING_FILENAMES[name])
        check_destination(_RERUN_FILENAMES[name])

    # The report is also an input. Never follow an output link to decide whether to compare.
    check_destination(_REPORT_FILENAME)
    previous_payload = _load_previous_sanity_report(output_dir)
    if previous_payload is not None:
        check_destination(_COMPARISON_FILENAME)
    return previous_payload


def sanity_main(args):
    absolute_out_dir = os.path.abspath(args.out_dir)
    if os.path.lexists(absolute_out_dir) and os.path.islink(absolute_out_dir):
        raise ValueError(
            'Refusing symbolic-link sanity output root: {}'.format(absolute_out_dir)
        )
    out_dir = os.path.realpath(absolute_out_dir)
    if os.path.exists(out_dir) and (not os.path.isdir(out_dir)):
        raise NotADirectoryError('Output path exists but is not a directory: {}'.format(out_dir))
    metadata = load_metadata(args)
    output_dir = os.path.join(out_dir, 'sanity')
    if os.path.lexists(output_dir) and os.path.islink(output_dir):
        raise ValueError(
            'Refusing symbolic-link sanity output directory: {}'.format(output_dir)
        )
    if os.path.exists(output_dir) and (not os.path.isdir(output_dir)):
        raise NotADirectoryError('Sanity output path exists but is not a directory: {}'.format(output_dir))
    metadata_path = _resolve_metadata_path(args)
    run_filters, species_filters = _filter_metadata_for_sanity(args, metadata)
    uni_species, sra_ids = parse_metadata(args, metadata)
    _build_sanity_species_token_map(metadata, uni_species)
    requested_checks = _resolve_requested_sanity_checks(args)
    previous_payload = _preflight_sanity_outputs(output_dir, metadata_path, requested_checks)
    os.makedirs(output_dir, exist_ok=True)
    runner_by_check = {
        'getfastq': run_sanity_check_getfastq,
        'index': run_sanity_check_index,
        'quant': run_sanity_check_quant,
        'merge': run_sanity_check_merge,
        'busco': run_sanity_check_busco,
        'finalize': run_sanity_check_finalize,
    }
    summary_rows = []
    issues = []
    for check_name in requested_checks:
        row, check_issues = runner_by_check[check_name](
            args=args,
            metadata=metadata,
            uni_species=uni_species,
            sra_ids=sra_ids,
            output_dir=output_dir,
            metadata_path=metadata_path,
        )
        summary_rows.append(row)
        issues.extend(check_issues)
    summary_path = _write_sanity_summary(output_dir, summary_rows)
    issues_path = _write_sanity_issues(output_dir, issues)
    comparison_path = _write_sanity_comparison(output_dir, previous_payload, summary_rows)
    report_payload = {
        'schema_version': SANITY_REPORT_SCHEMA_VERSION,
        'metadata_path': metadata_path,
        'out_dir': out_dir,
        'run_filters': run_filters,
        'species_filters': species_filters,
        'requested_checks': requested_checks,
        'summary': summary_rows,
        'issues': issues,
        'summary_path': summary_path,
        'issues_path': issues_path,
        'comparison_path': comparison_path,
    }
    runtime_log_path = _write_sanity_runtime_log(output_dir, _now_iso_for_runtime_log())
    report_payload['runtime_log_path'] = runtime_log_path
    report_path = _write_sanity_report_json(output_dir, report_payload)
    _print_sanity_summary(summary_rows, summary_path)
    print('issues_path={}'.format(issues_path))
    if comparison_path != '':
        print('comparison_path={}'.format(comparison_path))
    print('report_path={}'.format(report_path))
    _raise_if_sanity_issues(args, issues)
