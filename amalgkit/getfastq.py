from Bio import Entrez
from contextlib import ExitStack, contextmanager
from defusedxml.ElementTree import fromstring as parse_untrusted_xml_string
import errno
import hashlib
import itertools
import json
import math
import mmap
import numpy
import gzip
import pandas
import random
import shlex

from amalgkit.arg_utils import clone_namespace
from amalgkit.command_context import GetfastqRuntimeContext
from amalgkit.download_utils import (
    DOWNLOAD_LOCK_POLL_SECONDS,
    acquire_exclusive_lock,
    calculate_file_md5,
    download_url_to_regular_file,
    get_ncbi_taxonomy,
    maybe_acquire_download_semaphore,
    resolve_download_dir,
    resolve_download_lock_dir,
    resolve_download_lock_path,
    resolve_optional_download_concurrency_limit,
    read_published_md5,
    resolve_resource_lock_path,
)
from amalgkit.exceptions import AmalgkitExit
from amalgkit.gsa import fetch_gsa_metadata, is_gsa_accession
from amalgkit.gsa_snapshot import publish_gsa_snapshot, capture_gsa_accession_source
from amalgkit.gsa_fastq import has_gsa_rows, all_gsa_rows
from amalgkit.gsa_fastq import is_gsa_row, prepare_gsa_metadata, extract_run as extract_gsa_run, open_validated_spots as open_gsa_spots
from amalgkit.fastq_download_integrity import (
    FastqDownloadIntegrityError,
    validate_download as validate_original_fastq_download,
    validate_integrity_metadata,
)
from amalgkit.fastq_utils import (
    count_fastq_records_and_bases as shared_count_fastq_records_and_bases,
    count_fastq_records as shared_count_fastq_records,
    is_gzip_fastq_path,
    is_private_file_value,
    map_seqkit_stats_rows,
    parse_seqkit_stats_row_records_and_bases as _parse_seqkit_stats_row_records_and_bases,
    validate_fastq_structure as shared_validate_fastq_structure,
)
from amalgkit.getfastq_stats import read_getfastq_stats_row
from amalgkit import getfastq_sampling as sampling
from amalgkit.getfastq_resume import (
    GETFASTQ_RUN_STATE_FILENAME as GETFASTQ_RUN_STATE_FILENAME,
    GETFASTQ_COMPLETION_FILENAME as GETFASTQ_COMPLETION_FILENAME,
    GETFASTQ_RESUME_SCHEMA_VERSION as GETFASTQ_RESUME_SCHEMA_VERSION,
    GETFASTQ_PHASE_FIRST_ROUND as GETFASTQ_PHASE_FIRST_ROUND,
    GETFASTQ_PHASE_SECOND_ROUND_IN_PROGRESS as GETFASTQ_PHASE_SECOND_ROUND_IN_PROGRESS,
    GETFASTQ_PHASE_COMPLETE as GETFASTQ_PHASE_COMPLETE,
    _normalize_getfastq_resume_value as _normalize_getfastq_resume_value,
    build_getfastq_run_fingerprint as build_getfastq_run_fingerprint,
    get_getfastq_run_state_path as get_getfastq_run_state_path,
    _atomic_write_json as _atomic_write_json,
    read_getfastq_run_state as read_getfastq_run_state,
    _get_getfastq_output_candidates as _get_getfastq_output_candidates,
    _sha256_regular_file,
    _snapshot_getfastq_outputs as _snapshot_getfastq_outputs,
)
from amalgkit.getfastq_file_state import (
    RunFileState as _BaseRunFileState,
    list_run_dir_files,
)
from amalgkit.getfastq_probes import (
    detect_fasterq_spot_range_support,
    ensure_supported_fasterq_dump_version,
    parse_fasterq_dump_version as parse_fasterq_dump_version,
    parse_fasterq_dump_written_reads,
    parse_fasterq_dump_written_spots,
)
from amalgkit.metadata_utils import (
    Metadata,
    detect_layout_from_file,
    get_metadata_row_index_by_run,
    get_newest_intermediate_file_extension,
    get_sra_stat,
    load_metadata,
    strtobool,
)
from amalgkit.parallel_utils import (
    is_auto_parallel_option,
    raise_task_failures,
    resolve_thread_worker_allocation,
    resolve_worker_allocation,
    run_tasks_with_optional_threads,
    validate_positive_int_option,
)
from amalgkit.output_utils import atomic_output_path, atomic_write_dataframe
from amalgkit.prefix_utils import find_run_prefixed_entries
from amalgkit.runtime_utils import (
    get_getfastq_run_dir,
    safe_join_component,
    safe_join_existing_input_component,
    validate_safe_path_component,
    validate_unique_run_ids,
)
from amalgkit.sra_sources import (
    DDBJ_SRA_LINK_COLUMN,
    ENA_SRA_LINK_COLUMN,
    assert_allowed_download_url,
    build_allowed_host_opener,
    fetch_ena_run_file_report,
    is_allowed_download_url,
    normalize_sra_download_url,
    public_aws_sra_url,
    read_bounded_response,
)
from amalgkit.sra import fetch_sra_xml as shared_fetch_sra_xml
from amalgkit.subprocess_utils import (
    DEPENDENCY_PROBE_TIMEOUT_SECONDS,
    format_command,
    probe_dependency_command,
    redact_url_for_logging,
    resolve_timeout_seconds,
    run_checked_command,
    run_logged_command,
)

import os
import re
import shutil
import ssl
import stat
import subprocess
import sys
import tempfile
import time
import http.client
import urllib.parse
import urllib.request

IDENTICAL_PAIRED_RATIO_THRESHOLD = 0.99
IDENTICAL_PAIRED_CHECKED_READS = 2000
IDENTICAL_PAIRED_SAMPLE_WINDOWS = 16
ID_LIST_METADATA_MAX_WORKERS = 4
ID_LIST_VERBOSE_LIMIT = 20
RRNA_REFERENCE_SPECS = [
    {
        'label': 'SILVA SSU',
        'url': 'https://ftp.arb-silva.de/release_138.2/Exports/SILVA_138.2_SSURef_NR99_tax_silva.fasta.gz',
        'gz_filename': 'silva_ssu.fasta.gz',
        'fasta_filename': 'silva_ssu.fasta',
    },
    {
        'label': 'SILVA LSU',
        'url': 'https://ftp.arb-silva.de/release_138.2/Exports/SILVA_138.2_LSURef_tax_silva.fasta.gz',
        'gz_filename': 'silva_lsu.fasta.gz',
        'fasta_filename': 'silva_lsu.fasta',
    },
]
RRNA_FILTER_DEFAULT_CHUNK_SPOTS = 5_000_000
RRNA_FILTER_DEFAULT_MEMORY_LIMIT = '32G'
CONTAM_FILTER_SUPPORTED_RANKS = ['superkingdom', 'kingdom', 'phylum', 'class', 'order', 'family', 'genus', 'species']
CONTAM_FILTER_RANK_ALIASES = {'domain': 'superkingdom'}
CONTAM_FILTER_DEFAULT_DB_NAME = 'UniRef90'
CONTAM_FILTER_DEFAULT_CHUNK_SPOTS = 5_000_000
FILTER_ORDER_SUPPORTED_FILTERS = ['fastp', 'rrna', 'contam']
TRACE_RUN_XML_URL_TEMPLATE = 'https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/run_new?acc={}'
GETFASTQ_DURATION_COLUMNS = [
    'sec_sra_download',
    'sec_fasterq_dump',
    'sec_fastp',
    'sec_rrna_filter',
    'sec_rrna_search',
    'sec_rrna_rewrite',
    'sec_contam_filter',
    'sec_ete_taxonomy',
]
GETFASTQ_STATS_COLUMNS = [
    'num_dumped',
    'num_rejected',
    'num_written',
    'num_fastp_in',
    'num_fastp_out',
    'num_rrna_in',
    'num_rrna_out',
    'num_contam_in',
    'num_contam_out',
    'bp_dumped',
    'bp_rejected',
    'bp_written',
    'bp_fastp_in',
    'bp_fastp_out',
    'bp_rrna_in',
    'bp_rrna_out',
    'bp_contam_in',
    'bp_contam_out',
    'bp_discarded',
    'sec_sra_download',
    'sec_fasterq_dump',
    'sec_fastp',
    'sec_rrna_filter',
    'sec_rrna_search',
    'sec_rrna_rewrite',
    'sec_contam_filter',
    'sec_ete_taxonomy',
    'fastp_duplication_rate',
    'fastp_insert_size_peak',
    'percent_fastp_filtered',
    'percent_rrna_filtered',
    'percent_contam_filtered',
]
GETFASTQ_RESUME_STATS_COLUMNS = [
    'bp_amalgkit',
    'spot_length_amalgkit',
    'bp_still_available',
    'bp_specified_for_extraction',
    'bp_until_target_size',
    'rate_obtained',
    'layout_amalgkit',
    'spot_start_1st',
    'spot_end_1st',
    'spot_start_2nd',
    'spot_end_2nd',
    'time_start_1st',
    'time_end_1st',
    'time_start_2nd',
    'time_end_2nd',
]
SRA_DOWNLOAD_SOURCE_PRIORITY = (
    'AWS',
    'GCP',
    'NCBI',
    'ENA',
    'DDBJ',
)
SRA_DOWNLOAD_WAIT_TIMEOUT_SECONDS = 86400
SRA_DOWNLOAD_TRANSFER_TIMEOUT_SECONDS = 21600
# Default wall-clock timeout for external sequence tools invoked by getfastq
# (fasterq-dump, seqkit, fastp, mmseqs). Extraction/filtering can run for
# hours on large SRA runs, so this is generous; a genuinely hung process
# (NFS stall, dead lock) must still be surfaced instead of blocking forever.
GETFASTQ_TOOL_TIMEOUT_SECONDS = 48 * 3600


def resolve_getfastq_tool_timeout_seconds(args, default_seconds=GETFASTQ_TOOL_TIMEOUT_SECONDS):
    return resolve_timeout_seconds(
        args=args,
        attribute_name='tool_timeout_seconds',
        default_seconds=default_seconds,
    )


def resolve_getfastq_dependency_probe_timeout_seconds(args, default_seconds=DEPENDENCY_PROBE_TIMEOUT_SECONDS):
    return resolve_timeout_seconds(
        args=args,
        attribute_name='dependency_probe_timeout_seconds',
        default_seconds=default_seconds,
    )
SRA_DOWNLOAD_IO_CHUNK_SIZE = 1024 * 1024
RECOVERABLE_DOWNLOAD_EXCEPTIONS = (
    urllib.error.URLError,
    TimeoutError,
    ConnectionError,
    ssl.SSLError,
    http.client.HTTPException,
)


class ArchiveUnavailable(Exception):
    """A source conclusively lacks an accessible full-quality SRA archive."""


SRA_DOWNLOAD_LINK_COLUMNS = (
    'AWS_Link',
    'GCP_Link',
    'NCBI_Link',
    ENA_SRA_LINK_COLUMN,
    DDBJ_SRA_LINK_COLUMN,
)

def get_or_detect_intermediate_extension(sra_stat, work_dir, files=None, file_state=None):
    cached_ext = sra_stat.get('current_ext', None)
    if cached_ext is not None:
        return cached_ext
    if isinstance(file_state, RunFileState):
        files = file_state.files
    detected_ext = get_newest_intermediate_file_extension(sra_stat, work_dir=work_dir, files=files)
    sra_stat['current_ext'] = detected_ext
    return detected_ext

def set_current_intermediate_extension(sra_stat, ext):
    sra_stat['current_ext'] = ext


def _coerce_nonnegative_float(value):
    try:
        numeric = float(value)
    except (TypeError, ValueError):
        return 0.0
    if not numpy.isfinite(numeric):
        return 0.0
    return max(0.0, numeric)


def accumulate_stage_duration(metadata, sra_stat, column_name, elapsed_seconds):
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    if column_name not in metadata.df.columns:
        metadata.df.loc[:, column_name] = 0.0
    current_value = _coerce_nonnegative_float(metadata.df.at[ind_sra, column_name])
    metadata.df.at[ind_sra, column_name] = current_value + _coerce_nonnegative_float(elapsed_seconds)
    return metadata


def sum_metadata_numeric_column(df, column_name):
    if column_name not in df.columns:
        return 0.0
    values = pandas.to_numeric(df.loc[:, column_name], errors='coerce').fillna(0.0)
    return float(values.sum())


def get_metadata_numeric_column_values(df, column_name):
    if column_name not in df.columns:
        return numpy.zeros(df.shape[0], dtype=float)
    series = pandas.to_numeric(df.loc[:, column_name], errors='coerce').fillna(0.0)
    return series.to_numpy(dtype=float)


def format_duration_seconds(seconds):
    seconds = _coerce_nonnegative_float(seconds)
    if seconds >= 3600.0:
        return '{:,.1f} sec ({:,.2f} h)'.format(seconds, seconds / 3600.0)
    if seconds >= 60.0:
        return '{:,.1f} sec ({:,.2f} min)'.format(seconds, seconds / 60.0)
    return '{:,.1f} sec'.format(seconds)


def print_stage_duration(stage_label, elapsed_seconds, sra_id=None):
    if sra_id is None:
        target_label = stage_label
    else:
        target_label = '{} ({})'.format(stage_label, sra_id)
    print(
        'Time elapsed for {}: {}'.format(target_label, format_duration_seconds(elapsed_seconds)),
        flush=True,
    )


def accumulate_and_print_stage_duration(metadata, sra_stat, column_name, elapsed_seconds, stage_label):
    metadata = accumulate_stage_duration(
        metadata=metadata,
        sra_stat=sra_stat,
        column_name=column_name,
        elapsed_seconds=elapsed_seconds,
    )
    print_stage_duration(stage_label=stage_label, elapsed_seconds=elapsed_seconds, sra_id=sra_stat.get('sra_id'))
    return metadata

def append_file_binary(src_path, dst_path, chunk_size=8 * 1024 * 1024):
    if chunk_size is None:
        chunk_size = 8 * 1024 * 1024
    try:
        chunk_size = int(chunk_size)
    except (TypeError, ValueError):
        chunk_size = 8 * 1024 * 1024
    chunk_size = max(1, chunk_size)

    with open(src_path, 'rb') as src_handle, open(dst_path, 'ab') as dst_handle:
        src_fd = src_handle.fileno()
        dst_fd = dst_handle.fileno()
        offset = 0
        if hasattr(os, 'sendfile'):
            try:
                src_size = os.fstat(src_fd).st_size
                while offset < src_size:
                    sent = os.sendfile(dst_fd, src_fd, offset, src_size - offset)
                    if sent is None:
                        break
                    sent = int(sent)
                    if sent <= 0:
                        break
                    offset += sent
                if offset >= src_size:
                    return
            except OSError:
                pass
        if offset > 0:
            src_handle.seek(offset)
        shutil.copyfileobj(src_handle, dst_handle, length=chunk_size)

class RunFileState(_BaseRunFileState):
    """Compatibility facade using the historical monkeypatchable file lister."""

    def __init__(self, work_dir, files=None):
        super().__init__(work_dir=work_dir, files=files, file_lister=list_run_dir_files)

def _resolve_run_file_state(work_dir, files=None, file_state=None):
    if isinstance(file_state, RunFileState):
        return file_state
    return RunFileState(work_dir=work_dir, files=files)

def getfastq_search_term(ncbi_id, additional_search_term=None):
    # https://www.ncbi.nlm.nih.gov/books/NBK49540/
    if additional_search_term is None:
        search_term = ncbi_id
    else:
        search_term = ncbi_id + ' AND ' + additional_search_term
    return search_term

def _read_sra_id_list(path_id_list):
    with open(path_id_list) as fin:
        return [
            line.strip()
            for line in fin
            if (line.strip() != '') and (not line.lstrip().startswith('#'))
        ]

def _fetch_single_sra_metadata_frame(args, sra_id, log_details=True):
    if is_gsa_accession(sra_id):
        if getattr(args, 'entrez_additional_search_term', ''):
            raise ValueError('--entrez_additional_search_term cannot be applied to GSA accessions.')
        metadata_dict_tmp = fetch_gsa_metadata(sra_id, args=args)
    else:
        search_term = getfastq_search_term(sra_id, args.entrez_additional_search_term)
        if log_details:
            print('Entrez search term:', search_term)
        xml_root = _call_getfastq_getxml(search_term, args=args, verbose=log_details)
        metadata_dict_tmp = Metadata.from_xml(xml_root)
    if metadata_dict_tmp.df.shape[0] == 0:
        if log_details:
            print('No associated SRA. Skipping {}'.format(sra_id))
        return None
    if log_details:
        print('Filtering SRA entry with --layout:', args.layout)
    layout = get_layout(args, metadata_dict_tmp)
    layout_series = metadata_dict_tmp.df['lib_layout'].fillna('').astype(str).str.strip().str.lower()
    metadata_dict_tmp.df = metadata_dict_tmp.df.loc[(layout_series == layout), :]
    if args.sci_name is not None:
        if log_details:
            print('Filtering SRA entry with --sci_name:', args.sci_name)
        sci_series = metadata_dict_tmp.df['scientific_name'].fillna('').astype(str).str.strip()
        metadata_dict_tmp.df = metadata_dict_tmp.df.loc[(sci_series == str(args.sci_name).strip()), :]
    return metadata_dict_tmp.df

def _fetch_id_list_metadata_frames(args, sra_id_list):
    if len(sra_id_list) == 0:
        return []
    unique_sra_ids = list(dict.fromkeys(sra_id_list))
    requested_workers = getattr(args, 'internal_jobs', 'auto')
    requested_threads = getattr(args, 'threads', 'auto')
    internal_cpu_budget = getattr(args, 'internal_cpu_budget', 'auto')
    effective_workers, _ = resolve_worker_allocation(
        requested_workers=requested_workers,
        requested_threads=requested_threads,
        internal_cpu_budget=internal_cpu_budget,
        worker_option_name='internal_jobs',
        context='getfastq metadata fetch:',
    )
    max_workers = min(ID_LIST_METADATA_MAX_WORKERS, effective_workers, len(unique_sra_ids))
    log_details = len(unique_sra_ids) <= ID_LIST_VERBOSE_LIMIT
    if max_workers > 1:
        print(
            'Fetching SRA metadata for {:,} unique IDs ({:,} requested) with {:,} worker(s) (cap {}).'.format(
                len(unique_sra_ids),
                len(sra_id_list),
                max_workers,
                ID_LIST_METADATA_MAX_WORKERS,
            ),
            flush=True,
        )
    if not log_details:
        print(
            'Per-ID metadata retrieval logs suppressed for {:,} IDs (limit {}).'.format(
                len(unique_sra_ids),
                ID_LIST_VERBOSE_LIMIT,
            ),
            flush=True,
        )
    frames_by_sra, failures = run_tasks_with_optional_threads(
        task_items=unique_sra_ids,
        task_fn=lambda sra_id: _fetch_single_sra_metadata_frame(args, sra_id, log_details=log_details),
        max_workers=max_workers,
    )
    for sra_id, exc in failures:
        print('Failed to retrieve metadata for {}. Skipping. {}'.format(sra_id, exc), flush=True)
    metadata_frames = []
    for sra_id in sra_id_list:
        metadata_frame = frames_by_sra.get(sra_id)
        if metadata_frame is None:
            continue
        metadata_frames.append(metadata_frame)
    return metadata_frames

def getfastq_getxml(search_term, retmax=1000, verbose=True, args=None):
    return shared_fetch_sra_xml(
        search_term=search_term,
        retmax=retmax,
        verbose=verbose,
        timestamp_logs=False,
        progress_label='processing SRA records',
        args=args,
    )


def _call_getfastq_getxml(search_term, args, verbose=True):
    call_variants = [
        {'search_term': search_term, 'verbose': verbose, 'args': args},
        {'search_term': search_term, 'args': args},
        {'search_term': search_term, 'verbose': verbose},
        {'search_term': search_term},
    ]
    last_type_error = None
    for kwargs in call_variants:
        try:
            return getfastq_getxml(**kwargs)
        except TypeError as exc:
            if 'unexpected keyword argument' not in str(exc):
                raise
            last_type_error = exc
            continue
    if last_type_error is not None:
        raise last_type_error
    raise RuntimeError('Failed to call getfastq_getxml().')


def get_range(sra_stat, offset, total_sra_bp, max_bp):
    if (total_sra_bp <= max_bp):
        start = 1
        end = sra_stat['total_spot']
    else:
        total_spots = int(sra_stat['total_spot'])
        requested_spots = max(1, int(sra_stat['num_read_per_sra']))
        offset = max(1, int(offset))
        if total_spots > (requested_spots + offset):
            start = offset
            end = start + requested_spots - 1
        elif total_spots > requested_spots:
            start = total_spots - requested_spots + 1
            end = total_spots
        else:
            start = 1
            end = total_spots
    return start, end

def detect_concat_input_files(output_files, run_ids, inext):
    expected_names = set()
    for run_id in run_ids:
        expected_names.add(run_id + inext)
        expected_names.add(run_id + '_1' + inext)
        expected_names.add(run_id + '_2' + inext)
    return sorted([
        f for f in output_files
        if f in expected_names
    ])


def get_concat_output_basename(args, infile, paired=False):
    if args.id is not None:
        id_prefix = str(args.id)
        if paired:
            return id_prefix + re.sub('.*(_[1-2])', r'\g<1>', infile)
        # Avoid duplicated prefixes when --id is the same run identifier.
        if infile.startswith(id_prefix + '.') or infile.startswith(id_prefix + '_'):
            return infile
        return id_prefix + infile
    if args.id_list is not None:
        if paired:
            return os.path.basename(args.id_list) + re.sub('.*(_[1-2])', r'\g<1>', infile)
        return os.path.basename(args.id_list) + infile
    return infile


def _validate_rename_source_and_destination(infile_path, outfile_path):
    if not os.path.exists(infile_path):
        raise FileNotFoundError('Concatenation input file not found for rename shortcut: {}'.format(infile_path))
    if not os.path.isfile(infile_path):
        raise IsADirectoryError('Concatenation input path exists but is not a file: {}'.format(infile_path))
    if os.path.exists(outfile_path) and (not os.path.isfile(outfile_path)):
        raise IsADirectoryError('Concatenation output path exists but is not a file: {}'.format(outfile_path))


def _has_single_complete_pair(infiles, inext):
    suffix1 = '_1' + inext
    suffix2 = '_2' + inext
    pair1 = [infile for infile in infiles if infile.endswith(suffix1)]
    pair2 = [infile for infile in infiles if infile.endswith(suffix2)]
    if (len(pair1) != 1) or (len(pair2) != 1):
        return False
    run1 = pair1[0][:-len(suffix1)]
    run2 = pair2[0][:-len(suffix2)]
    return run1 == run2


def maybe_rename_without_concat(layout, infiles, inext, args, output_dir, run_ids):
    num_inext_files = len(infiles)
    is_single_run = len(run_ids) == 1
    if (layout == 'single') and is_single_run and (num_inext_files == 1):
        print('Only 1', inext, 'file was detected. No concatenation will happen.', flush=True)
        infile = infiles[0]
        outfile = get_concat_output_basename(args=args, infile=infile, paired=False)
        infile_path = os.path.join(output_dir, infile)
        outfile_path = os.path.join(output_dir, outfile)
        _validate_rename_source_and_destination(infile_path=infile_path, outfile_path=outfile_path)
        if infile != outfile:
            print('Replacing ID in the output file name:', infile, outfile)
            os.replace(infile_path, outfile_path)
        return True
    if (layout == 'paired') and is_single_run and (num_inext_files == 2) and _has_single_complete_pair(infiles, inext):
        print('Only 1 pair of', inext, 'files were detected. No concatenation will happen.', flush=True)
        for infile in infiles:
            outfile = get_concat_output_basename(args=args, infile=infile, paired=True)
            infile_path = os.path.join(output_dir, infile)
            outfile_path = os.path.join(output_dir, outfile)
            _validate_rename_source_and_destination(infile_path=infile_path, outfile_path=outfile_path)
            if infile != outfile:
                print('Replacing ID in the output file name:', infile, outfile)
                os.replace(infile_path, outfile_path)
        return True
    return False


def resolve_concat_subexts(layout):
    if layout == 'single':
        return ['']
    if layout == 'paired':
        return ['_1', '_2']
    return []


def build_concat_output_path(args, output_dir, subext, outext):
    if args.id is not None:
        return os.path.join(output_dir, args.id + subext + outext)
    return os.path.join(output_dir, os.path.basename(args.id_list) + subext + outext)


def concatenate_files_with_system_cat(
    infile_paths,
    outfile_path,
    timeout_seconds=GETFASTQ_TOOL_TIMEOUT_SECONDS,
):
    cat_exe = shutil.which('cat')
    if cat_exe is None:
        return False
    try:
        with open(outfile_path, 'wb') as out_handle:
            def cat_runner(command, stdout=None, stderr=None, timeout=None):
                _ = stdout
                run_kwargs = {
                    'stdout': out_handle,
                    'stderr': stderr,
                }
                if timeout is not None:
                    run_kwargs['timeout'] = timeout
                return subprocess.run(  # noqa: S603 - command is an argv list headed by resolved system cat
                    command,
                    **run_kwargs,
                )

            cat_out, _stdout_txt, _stderr_txt = run_logged_command(
                command=[cat_exe] + infile_paths,
                runner=cat_runner,
                print_command=False,
                print_output=False,
                not_found_label='cat',
                timeout_seconds=timeout_seconds,
            )
    except Exception:
        if os.path.isfile(outfile_path):
            os.remove(outfile_path)
        raise
    if cat_out.returncode == 0:
        return True
    if os.path.exists(outfile_path):
        os.remove(outfile_path)
    sys.stderr.write('System concat with cat failed for {}. Falling back to Python concat.\n'.format(outfile_path))
    return False


def concat_fastq_files_for_subext(
    run_ids,
    subext,
    inext,
    output_dir,
    outfile_path,
    timeout_seconds=GETFASTQ_TOOL_TIMEOUT_SECONDS,
):
    infiles = [run_id + subext + inext for run_id in run_ids]
    infile_paths = []
    # Check aliases against the same normalized destination that atomic_output_path replaces.
    outfile_path = os.path.abspath(outfile_path)
    output_exists = os.path.exists(outfile_path)
    if output_exists and not os.path.isfile(outfile_path):
        raise IsADirectoryError('Concatenation output path exists but is not a file: {}'.format(outfile_path))
    for infile in infiles:
        infile_path = os.path.join(output_dir, infile)
        if not os.path.exists(infile_path):
            raise FileNotFoundError('Dumped fastq not found: ' + infile_path)
        if not os.path.isfile(infile_path):
            raise IsADirectoryError('Concatenation input path exists but is not a file: {}'.format(infile_path))
        if output_exists and len(infiles) > 1 and os.path.samefile(outfile_path, infile_path):
            raise ValueError('Concatenation output path refers to an input file: {}'.format(infile_path))
        print('Concatenated file:', infile_path, flush=True)
        infile_paths.append(infile_path)
    with atomic_output_path(outfile_path) as tmp_path:
        if not concatenate_files_with_system_cat(
            infile_paths,
            tmp_path,
            timeout_seconds=timeout_seconds,
        ):
            for infile_path in infile_paths:
                append_file_binary(infile_path, tmp_path)
    print('')


def cleanup_concat_tmp_files(args, metadata, g, output_dir, run_ids, output_files):
    if not args.remove_tmp:
        return
    for sra_id in run_ids:
        sra_stat = get_sra_stat(sra_id, metadata, g['num_bp_per_sra'])
        ext = get_newest_intermediate_file_extension(sra_stat, work_dir=output_dir, files=output_files)
        remove_intermediate_files(sra_stat, ext=ext, work_dir=output_dir)


def concat_fastq(args, metadata, output_dir, g):
    layout = get_layout(args, metadata)
    inext = '.amalgkit.fastq.gz'
    run_ids = collect_valid_run_ids(metadata.df.loc[:, 'run'].tolist(), unique=True)
    if len(run_ids) == 0:
        raise ValueError('No valid Run IDs were found for concatenation.')
    output_files = list_run_dir_files(output_dir)
    infiles = detect_concat_input_files(output_files=output_files, run_ids=run_ids, inext=inext)
    if maybe_rename_without_concat(
        layout=layout,
        infiles=infiles,
        inext=inext,
        args=args,
        output_dir=output_dir,
        run_ids=run_ids,
    ):
        return None
    print('Concatenating files with the extension:', inext)
    outext = '.amalgkit.fastq.gz'
    subexts = resolve_concat_subexts(layout)
    try:
        requested_workers = int(getattr(args, 'threads', 1))
    except (TypeError, ValueError):
        requested_workers = 1
    requested_workers = max(1, requested_workers)
    worker_count = min(len(subexts), requested_workers)
    timeout_seconds = resolve_getfastq_tool_timeout_seconds(args)
    if worker_count <= 1:
        for subext in subexts:
            outfile_path = build_concat_output_path(args=args, output_dir=output_dir, subext=subext, outext=outext)
            concat_fastq_files_for_subext(
                run_ids=run_ids,
                subext=subext,
                inext=inext,
                output_dir=output_dir,
                outfile_path=outfile_path,
                timeout_seconds=timeout_seconds,
            )
    else:
        print(
            'Concatenating {:,} read groups with {:,} parallel worker(s).'.format(
                len(subexts),
                worker_count,
            ),
            flush=True,
        )
        def concat_single_subext(subext):
            outfile_path = build_concat_output_path(args=args, output_dir=output_dir, subext=subext, outext=outext)
            concat_fastq_files_for_subext(
                run_ids=run_ids,
                subext=subext,
                inext=inext,
                output_dir=output_dir,
                outfile_path=outfile_path,
                timeout_seconds=timeout_seconds,
            )
            return subext
        _, failures = run_tasks_with_optional_threads(
            task_items=subexts,
            task_fn=concat_single_subext,
            max_workers=worker_count,
        )
        if failures:
            details = '; '.join(['{}: {}'.format(subext, exc) for subext, exc in failures])
            raise_task_failures(failures, 'Concatenation failed for {}/{} read group(s). {}'.format(
                len(failures),
                len(subexts),
                details,
            ))
    cleanup_concat_tmp_files(
        args=args,
        metadata=metadata,
        g=g,
        output_dir=output_dir,
        run_ids=run_ids,
        output_files=output_files,
    )
    return None

def remove_sra_files(metadata, amalgkit_out_dir):
    def is_sra_artifact_name(entry_name, sra_id):
        sra_base = sra_id + '.sra'
        return (entry_name == sra_base) or entry_name.startswith(sra_base + '.')

    print('Starting SRA file removal.', flush=True)
    getfastq_root = os.path.abspath(
        os.path.join(os.path.realpath(amalgkit_out_dir), 'getfastq')
    )
    if os.path.lexists(getfastq_root) and os.path.islink(getfastq_root):
        raise NotADirectoryError(
            'getfastq path exists but is not a regular directory: {}'.format(
                getfastq_root
            )
        )
    if os.path.exists(getfastq_root) and (not os.path.isdir(getfastq_root)):
        raise NotADirectoryError(
            'getfastq path exists but is not a directory: {}'.format(getfastq_root)
        )
    run_dirs = []
    for sra_id in collect_valid_run_ids(metadata.df['run'].tolist(), unique=True):
        validate_safe_path_component(sra_id, label='Run ID')
        run_dirs.append((
            sra_id,
            # Cleanup below selects only exact lexical artifact names. Keep
            # that per-run scan instead of inventorying the entire run root.
            safe_join_component(getfastq_root, sra_id, label='Run ID', check_alias=False),
        ))
    for sra_id, sra_dir in run_dirs:
        sra_pattern = os.path.join(sra_dir, sra_id + '.sra*')
        path_downloaded_sras = []
        try:
            with os.scandir(sra_dir) as entries:
                for entry in entries:
                    if not is_sra_artifact_name(entry.name, sra_id):
                        continue
                    if entry.is_symlink():
                        raise ValueError(
                            'Refusing symbolic-link SRA artifact: {}'.format(entry.path)
                        )
                    if not entry.is_file(follow_symlinks=False):
                        continue
                    path_downloaded_sras.append(entry.path)
        except (FileNotFoundError, NotADirectoryError):
            path_downloaded_sras = []
        if len(path_downloaded_sras) > 0:
            for path_downloaded_sra in sorted(path_downloaded_sras):
                print('Deleting SRA file: {}'.format(path_downloaded_sra))
                os.remove(path_downloaded_sra)
        else:
            print('SRA file not found. Pattern searched: {}'.format(sra_pattern))
    print('')

def get_layout(args, metadata):
    layout_arg = str(args.layout).strip().lower()
    if layout_arg == 'auto':
        if 'lib_layout' not in metadata.df.columns:
            raise ValueError('Column "lib_layout" is required in metadata when --layout auto.')
        normalized_layouts = (
            metadata.df['lib_layout']
            .fillna('')
            .astype(str)
            .str.strip()
            .str.lower()
        )
        layouts = sorted(set([layout for layout in normalized_layouts.tolist() if layout in ['single', 'paired']]))
        if len(layouts) == 0:
            raise ValueError('No valid lib_layout value was found in metadata. Expected "single" or "paired".')
        if len(layouts) != 1:
            print('Detected multiple layouts in the metadata:', layouts)
        layout = 'paired' if 'paired' in layouts else 'single'
    else:
        if layout_arg not in ['single', 'paired']:
            raise ValueError('--layout must be one of: auto, single, paired.')
        layout = layout_arg
    return layout

def remove_old_intermediate_files(sra_id, work_dir, files=None):
    if files is None:
        files = list_run_dir_files(work_dir)
    files = [
        f for f in find_run_prefixed_entries(files, sra_id)
        if (not f.endswith('.sra')) and (os.path.isfile(os.path.join(work_dir, f)))
    ]
    for f in files:
        f_path = os.path.join(work_dir, f)
        print('Deleting old intermediate file:', f_path)
        os.remove(f_path)


def remove_intermediate_files(sra_stat, ext, work_dir):
    file_paths = list()
    if sra_stat['layout'] == 'single':
        file_paths.append(os.path.join(work_dir, sra_stat['sra_id'] + ext))
    elif sra_stat['layout'] == 'paired':
        for i in [1, 2]:
            file_paths.append(os.path.join(work_dir, sra_stat['sra_id'] + '_' + str(i) + ext))
    for file_path in file_paths:
        if os.path.exists(file_path):
            if not os.path.isfile(file_path):
                raise IsADirectoryError('Intermediate path exists but is not a file: {}'.format(file_path))
            print('Deleting intermediate file:', file_path)
            os.remove(file_path)
        else:
            print('Tried to delete but file not found:', file_path)


def build_trace_run_xml_url(sra_id):
    return TRACE_RUN_XML_URL_TEMPLATE.format(urllib.parse.quote(str(sra_id).strip()))


def fetch_trace_run_xml_root(sra_id, timeout=30):
    trace_url = build_trace_run_xml_url(sra_id)
    with urllib.request.urlopen(  # noqa: S310 - URL comes from a fixed HTTPS NCBI template
        trace_url,
        timeout=timeout,
    ) as response:
        return parse_untrusted_xml_string(read_bounded_response(response, timeout=float(timeout)))


def _normalize_public_original_fastq_source_name(raw_name):
    source_name = str(raw_name or '').strip()
    if source_name == '':
        return 'TRACE'
    return source_name


def _append_public_original_fastq_source(source_list, seen_sources, source_name, url):
    source_name = _normalize_public_original_fastq_source_name(source_name)
    url = str(url or '').strip()
    if url == '':
        return
    try:
        scheme = urllib.parse.urlparse(url).scheme.lower()
    except (TypeError, ValueError, UnicodeError):
        return
    if scheme not in ('http', 'https', 'ftp'):
        return
    source_key = (source_name, url)
    if source_key in seen_sources:
        return
    source_list.append({'source_name': source_name, 'url': url})
    seen_sources.add(source_key)


def resolve_public_original_fastq_sources_from_xml_root(xml_root):
    if xml_root is None:
        return []
    public_original_fastqs = []
    for sra_file in xml_root.findall('.//SRAFile'):
        semantic_name = str(sra_file.get('semantic_name', '')).strip().lower()
        supertype = str(sra_file.get('supertype', '')).strip().lower()
        if (semantic_name != 'fastq') or (supertype != 'original'):
            continue
        filename = str(sra_file.get('filename', '')).strip()
        sources = []
        seen_sources = set()
        for alternative in sra_file.findall('./Alternatives'):
            _append_public_original_fastq_source(
                source_list=sources,
                seen_sources=seen_sources,
                source_name=alternative.get('org', 'TRACE'),
                url=alternative.get('url', ''),
            )
        _append_public_original_fastq_source(
            source_list=sources,
            seen_sources=seen_sources,
            source_name='TRACE',
            url=sra_file.get('url', ''),
        )
        if len(sources) == 0:
            continue
        public_original_fastqs.append({
            'filename': filename,
            'sources': sources,
        })
    return public_original_fastqs


def fetch_public_original_fastq_sources(sra_id):
    xml_root = fetch_trace_run_xml_root(sra_id=sra_id)
    return resolve_public_original_fastq_sources_from_xml_root(xml_root)


def _detect_public_original_fastq_read_index(filename):
    filename = os.path.basename(str(filename or '')).lower()
    if re.search(r'(^|[._-])(read1|r1|forward|fwd|1)([._-]|$)', filename):
        return 1
    if re.search(r'(^|[._-])(read2|r2|reverse|rev|2)([._-]|$)', filename):
        return 2
    return None


def assign_public_original_fastq_suffixes(public_original_fastqs, sra_id):
    if len(public_original_fastqs) == 0:
        return []
    if len(public_original_fastqs) == 1:
        return [(public_original_fastqs[0], '')]
    if len(public_original_fastqs) > 3:
        raise RuntimeError(
            'Expected at most 3 public original FASTQ files for {} but found {}.'.format(
                sra_id,
                len(public_original_fastqs),
            )
        )
    read1_entries = []
    read2_entries = []
    unknown_entries = []
    for fastq_entry in public_original_fastqs:
        read_index = _detect_public_original_fastq_read_index(fastq_entry.get('filename', ''))
        if read_index == 1:
            read1_entries.append(fastq_entry)
        elif read_index == 2:
            read2_entries.append(fastq_entry)
        else:
            unknown_entries.append(fastq_entry)
    if (len(read1_entries) == 1) and (len(read2_entries) == 1) and (len(unknown_entries) <= 1):
        assigned = [
            (read1_entries[0], '_1'),
            (read2_entries[0], '_2'),
        ]
        if len(unknown_entries) == 1:
            assigned.insert(0, (unknown_entries[0], ''))
        return assigned
    if len(public_original_fastqs) != 2:
        raise RuntimeError(
            'Could not identify paired public original FASTQ files for {}.'.format(sra_id)
        )
    ordered_entries = sorted(
        public_original_fastqs,
        key=lambda entry: str(entry.get('filename', '')).lower(),
    )
    return [
        (ordered_entries[0], '_1'),
        (ordered_entries[1], '_2'),
    ]


def remove_raw_fastq_artifacts(sra_stat):
    work_dir = sra_stat['getfastq_sra_dir']
    sra_id = sra_stat['sra_id']
    for suffix in ['', '_1', '_2']:
        for ext in ['.fastq', '.fastq.gz']:
            path_fastq = os.path.join(work_dir, sra_id + suffix + ext)
            if not os.path.exists(path_fastq):
                continue
            if not os.path.isfile(path_fastq):
                raise IsADirectoryError('FASTQ artifact exists but is not a file: {}'.format(path_fastq))
            print('Removing failed fasterq-dump artifact: {}'.format(path_fastq), flush=True)
            os.remove(path_fastq)

def normalize_url_for_urllib(source_name, source_url, gcp_project=''):
    source_url = str(source_url).strip()
    parsed = urllib.parse.urlparse(source_url)
    scheme = parsed.scheme.lower()
    if (source_name == 'GCP') and (scheme == 'gs'):
        bucket = parsed.netloc
        object_path = parsed.path.lstrip('/')
        if (bucket == '') or (object_path == ''):
            return source_url
        normalized = 'https://storage.googleapis.com/{}/{}'.format(bucket, object_path)
        project = str(gcp_project).strip()
        if project != '':
            query_pairs = urllib.parse.parse_qsl(parsed.query, keep_blank_values=True)
            if not any((k == 'userProject') for k, _ in query_pairs):
                query_pairs.append(('userProject', project))
            query = urllib.parse.urlencode(query_pairs)
            if query != '':
                normalized = normalized + '?' + query
        return normalized
    return source_url

def _get_metadata_text_cell(metadata, row_index, column_name):
    if column_name not in metadata.df.columns:
        return ''
    value = metadata.df.at[row_index, column_name]
    if pandas.isna(value):
        return ''
    return str(value).strip()


def _ensure_metadata_text_column(metadata, column_name):
    if column_name not in metadata.df.columns:
        metadata.df[column_name] = pandas.Series([''] * metadata.df.shape[0], index=metadata.df.index, dtype=object)
        return metadata
    metadata.df[column_name] = metadata.df[column_name].where(metadata.df[column_name].notna(), '').astype(object)
    return metadata


def _set_metadata_text_cell(metadata, row_index, column_name, value):
    _ensure_metadata_text_column(metadata, column_name)
    metadata.df.at[row_index, column_name] = str(value or '').strip()


def normalize_sra_download_link_columns(metadata):
    for column_name in SRA_DOWNLOAD_LINK_COLUMNS:
        _ensure_metadata_text_column(metadata, column_name)
    return metadata


def _resolve_cached_sra_download_source_url(metadata, row_index, source_name, sra_id, experiment_accession='', force_refresh=False):
    source_name = str(source_name or '').strip().upper()
    column_name = None
    if source_name == 'ENA':
        column_name = ENA_SRA_LINK_COLUMN
    elif source_name == 'DDBJ':
        column_name = DDBJ_SRA_LINK_COLUMN
    if column_name is None:
        return ''
    cached_url = ''
    if not force_refresh:
        cached_url = _get_metadata_text_cell(metadata, row_index, column_name)
    resolved_url = normalize_sra_download_url(
        source_name=source_name,
        source_url=cached_url,
        run_accession=sra_id,
        experiment_accession=experiment_accession,
    )
    if resolved_url != '':
        _set_metadata_text_cell(metadata, row_index, column_name, resolved_url)
    return resolved_url


def _build_ena_original_fastq_entries(fastq_urls, integrity=None):
    entries = {}
    for url in fastq_urls:
        try:
            filename = os.path.basename(urllib.parse.urlparse(url).path)
        except ValueError:
            continue
        if not filename:
            continue
        identity = (integrity or {}).get(url, {})
        source = {'source_name': 'ENA', 'url': url}
        entry = entries.get(filename)
        if entry is None:
            entries[filename] = {'filename': filename, 'sources': [source], **identity}
            continue
        if source in entry['sources']:
            continue
        if not (
            identity.get('expected_md5') and identity.get('expected_bytes')
            and all(entry.get(key) == identity[key] for key in ('expected_md5', 'expected_bytes'))
        ):
            raise ValueError('Ambiguous ENA FASTQ file identity for {}.'.format(filename))
        entry['sources'].append(source)
    return list(entries.values())


def _resolve_ena_file_report(sra_stat, args, force_refresh=False):
    cache_key = '_ena_file_report'
    if (not force_refresh) and isinstance(sra_stat.get(cache_key), dict):
        return sra_stat[cache_key]
    timeout = getattr(args, 'ena_filereport_timeout_seconds', 30)
    try:
        timeout = float(timeout)
    except (TypeError, ValueError):
        timeout = 30.0
    if timeout <= 0:
        timeout = 30.0
    try:
        report = fetch_ena_run_file_report(
            run_accession=sra_stat['sra_id'],
            timeout=timeout,
        )
    except Exception as exc:
        sys.stderr.write(
            'ENA filereport lookup failed for {}: {}\n'.format(sra_stat['sra_id'], exc)
        )
        return None
    sra_stat[cache_key] = report
    return report


def resolve_ena_sra_and_original_fastqs(sra_stat, args, force_refresh=False):
    report = _resolve_ena_file_report(sra_stat, args, force_refresh=force_refresh)
    if not isinstance(report, dict):
        return ''
    fastqs = _build_ena_original_fastq_entries(report.get('fastq_urls', []), report.get('fastq_integrity'))
    if fastqs:
        sra_stat['ena_public_original_fastqs'] = fastqs
    else:
        sra_stat.pop('ena_public_original_fastqs', None)
    urls = report.get('sra_urls', [])
    return normalize_sra_download_url('ENA', urls[0], run_accession=sra_stat['sra_id']) if urls else ''


def resolve_sra_download_sources(metadata, sra_stat, args, force_refresh_dynamic=False):
    normalize_sra_download_link_columns(metadata)
    sra_sources = dict()
    sra_id = sra_stat['sra_id']
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_id))
    if bool(getattr(args, 'aws', False)):
        aws_link = normalize_sra_download_url(
            'AWS', _get_metadata_text_cell(metadata, ind_sra, 'AWS_Link'), run_accession=sra_id,
        )
        if aws_link:
            sra_sources['AWS'] = aws_link
    if bool(getattr(args, 'gcp', False)):
        gcp_link = _get_metadata_text_cell(metadata, ind_sra, 'GCP_Link')
        if gcp_link == '':
            sys.stderr.write('GCP_Link is empty and will be skipped.\n')
        else:
            sra_sources['GCP'] = gcp_link
    if bool(getattr(args, 'ncbi', False)):
        ncbi_link = _get_metadata_text_cell(metadata, ind_sra, 'NCBI_Link')
        if ncbi_link == '':
            sys.stderr.write('NCBI_Link is empty and will be skipped.\n')
        else:
            sra_sources['NCBI'] = ncbi_link
    experiment_accession = _get_metadata_text_cell(metadata, ind_sra, 'experiment')
    if bool(getattr(args, 'ena', False)):
        ena_link = resolve_ena_sra_and_original_fastqs(sra_stat, args, force_refresh_dynamic)
        _set_metadata_text_cell(metadata, ind_sra, ENA_SRA_LINK_COLUMN, ena_link)
        if ena_link:
            sra_sources['ENA'] = ena_link
    if bool(getattr(args, 'ddbj', False)):
        ddbj_link = _resolve_cached_sra_download_source_url(
            metadata=metadata,
            row_index=ind_sra,
            source_name='DDBJ',
            sra_id=sra_id,
            experiment_accession=experiment_accession,
            force_refresh=force_refresh_dynamic,
        )
        if ddbj_link == '':
            sys.stderr.write('{} is empty and will be skipped.\n'.format(DDBJ_SRA_LINK_COLUMN))
        else:
            sra_sources['DDBJ'] = ddbj_link
    return sra_sources


def build_sra_source_candidates(sra_sources):
    source_candidates = []
    seen_source_names = set()
    for prioritized_source_name in SRA_DOWNLOAD_SOURCE_PRIORITY:
        if prioritized_source_name not in sra_sources:
            continue
        source_candidates.append({
            'source_name': prioritized_source_name,
            'url': str(sra_sources[prioritized_source_name]),
        })
        seen_source_names.add(prioritized_source_name)
    for source_name, source_url_original in sra_sources.items():
        if source_name in seen_source_names:
            continue
        source_candidates.append({
            'source_name': source_name,
            'url': str(source_url_original),
        })
    return source_candidates

def normalize_sra_download_method(args):
    method_raw = str(getattr(args, 'sra_download_method', 'auto')).strip().lower()
    if method_raw in ['auto', 'urllib', 'curl']:
        return method_raw
    sys.stderr.write('Unknown --sra_download_method "{}". Falling back to "auto".\n'.format(method_raw))
    return 'auto'


def resolve_positive_timeout_seconds(args, attr_name, default_seconds):
    raw_value = getattr(args, attr_name, default_seconds)
    try:
        timeout_seconds = float(raw_value)
    except (TypeError, ValueError):
        timeout_seconds = float(default_seconds)
    if (not numpy.isfinite(timeout_seconds)) or (timeout_seconds <= 0):
        timeout_seconds = float(default_seconds)
    return timeout_seconds


def resolve_download_semaphore_spec(source_name):
    normalized = str(source_name).strip().upper()
    semaphore_specs = {
        'NCBI': ('ncbi_download_max_concurrency', 'ncbi_download', 'NCBI download'),
        'AWS': ('aws_download_max_concurrency', 'aws_download', 'AWS download'),
        'GCP': ('gcp_download_max_concurrency', 'gcp_download', 'GCP download'),
        'ENA': ('ena_download_max_concurrency', 'ena_download', 'ENA download'),
        'DDBJ': ('ddbj_download_max_concurrency', 'ddbj_download', 'DDBJ download'),
        'GSA': ('gsa_download_max_concurrency', 'gsa_download', 'GSA download'),
    }
    return semaphore_specs.get(normalized)


@contextmanager
def maybe_acquire_source_download_slot(args, sra_source_name, wait=True):
    semaphore_spec = resolve_download_semaphore_spec(sra_source_name)
    if semaphore_spec is None:
        yield False, None
        return
    limit_attr, semaphore_name, lock_label = semaphore_spec
    max_concurrency = resolve_optional_download_concurrency_limit(args, limit_attr)
    if max_concurrency is None:
        yield False, None
        return
    with maybe_acquire_download_semaphore(
        args=args,
        limit_attr=limit_attr,
        semaphore_name=semaphore_name,
        lock_label=lock_label,
        wait=wait,
    ) as slot_path:
        yield True, slot_path


@contextmanager
def _secure_download_temp_path(output_path, suffix):
    """Yield a payload path inside an unpredictable mode-0700 directory."""
    output_path = os.path.abspath(os.fspath(output_path))
    parent_dir = os.path.dirname(output_path)
    if parent_dir == '':
        parent_dir = '.'
    os.makedirs(parent_dir, exist_ok=True)
    basename = os.path.basename(output_path)
    temp_dir = tempfile.mkdtemp(prefix=basename + suffix + '.', dir=parent_dir)
    os.chmod(temp_dir, 0o700)
    try:
        yield os.path.join(temp_dir, 'payload')
    finally:
        shutil.rmtree(temp_dir, ignore_errors=True)


def _assert_private_resume_directory(path):
    """Create or validate a user-private directory for restartable payloads."""
    try:
        os.mkdir(path, 0o700)
    except FileExistsError:
        pass
    st = os.lstat(path)
    if not stat.S_ISDIR(st.st_mode):
        raise NotADirectoryError('FASTQ resume path is not a directory: {}'.format(path))
    # Shared HPC parents may pass their setgid bit to private subdirectories.
    if st.st_uid != os.geteuid() or (stat.S_IMODE(st.st_mode) & ~stat.S_ISGID) != 0o700:
        raise PermissionError('FASTQ resume directory ownership or mode is unsafe: {}'.format(path))


@contextmanager
def _public_fastq_resume_directory(work_dir, args):
    """Lock one stable private directory that survives interrupted downloads."""
    resume_parent = work_dir
    resume_root = getattr(args, 'public_fastq_resume_dir', None)
    if resume_root is not None:
        if not str(resume_root).strip():
            raise ValueError('--public_fastq_resume_dir requires a nonempty path.')
        resume_root = os.path.abspath(os.path.expanduser(resume_root))
        os.makedirs(os.path.dirname(resume_root), exist_ok=True)
        _assert_private_resume_directory(resume_root)
        work_dir_digest = hashlib.sha256(os.fsencode(os.path.realpath(work_dir))).hexdigest()
        resume_parent = os.path.join(resume_root, work_dir_digest)
        _assert_private_resume_directory(resume_parent)
    resume_dir = os.path.join(resume_parent, '.amalgkit-original-fastq-resume')
    lock_path = resume_dir + '.lock'
    timeout_seconds = resolve_positive_timeout_seconds(
        args=args,
        attr_name='sra_download_wait_timeout_seconds',
        default_seconds=SRA_DOWNLOAD_WAIT_TIMEOUT_SECONDS,
    )
    with acquire_exclusive_lock(
        lock_path,
        lock_label='original FASTQ resume',
        timeout_seconds=timeout_seconds,
    ):
        _assert_private_resume_directory(resume_dir)
        yield resume_dir


def _parse_curl_response_metadata(stdout_txt):
    status_code = None
    redirect_url = ''
    for line in str(stdout_txt or '').splitlines():
        if line.startswith('AMALGKIT_CURL_STATUS:'):
            status_code = int(line.split(':', 1)[1])
        elif line.startswith('AMALGKIT_CURL_REDIRECT:'):
            redirect_url = line.split(':', 1)[1]
    # Injected test runners written before response metadata was introduced do
    # not emit curl's write-out markers; a real curl invocation always does.
    if status_code is None and str(stdout_txt or '') == '':
        status_code = 200
    return status_code, redirect_url


def _read_curl_resume_headers(header_path):
    """Return the final HTTP byte range and strong ETag reported by curl."""
    try:
        with open(header_path, 'rb') as handle:
            raw = handle.read(1024 * 1024 + 1)
    except FileNotFoundError:
        return None, None
    if len(raw) > 1024 * 1024:
        raise RuntimeError('curl response headers exceeded the 1 MiB safety limit.')
    headers = re.split(rb'(?im)^HTTP/[^\n]*\n', raw.rstrip())[-1]
    match = re.search(rb'(?im)^content-range:[ \t]*bytes[ \t]+([0-9]+)-([0-9]+)/([0-9]+|\*)[ \t]*\r?$', headers)
    content_range = None
    if match:
        start, end, total = match.groups()
        content_range = int(start), int(end), None if total == b'*' else int(total)
    etag = re.search(rb'(?im)^etag:[ \t]*("[!#-~]*")[ \t]*\r?$', headers)
    return content_range, etag[1].decode('ascii') if etag else None


def _assert_regular_owned_resume_payload(path):
    if not os.path.lexists(path):
        return 0
    st = os.stat(path, follow_symlinks=False)
    if (
        not stat.S_ISREG(st.st_mode)
        or st.st_uid != os.geteuid()
        or st.st_nlink != 1
    ):
        raise OSError('FASTQ resume payload is not a private regular file: {}'.format(path))
    return st.st_size


def _download_failure_detail(detail):
    """Keep diagnostics short and redact URL credentials before truncating."""
    return ' '.join(redact_url_for_logging(detail).split())[-1000:]


def _report_curl_failure(out, status_code, stderr_txt, source, artifact):
    sys.stderr.write(
        'curl failed {} download from {} (exit={}, HTTP={}): {}\n'.format(
            str(artifact).lower(), source, out.returncode,
            status_code if status_code else 'unavailable',
            _download_failure_detail(stderr_txt) or 'no error detail reported',
        )
    )


def _download_curl_ranges(curl, url, path, header_path, total, args, deadline, etag):
    """Complete an interrupted transfer using bounded, independently checked ranges."""
    chunk_size = 16 * 1024**2
    with _secure_download_temp_path(path, '.curlrange') as chunk_path:
        while (start := _assert_regular_owned_resume_payload(path)) < total:
            end = min(start + chunk_size, total) - 1
            length = end - start + 1
            for attempt in range(4):
                remaining = deadline - time.monotonic()
                if remaining <= 0:
                    return False
                for temporary in (header_path, chunk_path):
                    if os.path.lexists(temporary):
                        os.remove(temporary)
                timeout = min(120, remaining)
                tool_timeout = resolve_getfastq_tool_timeout_seconds(args)
                if tool_timeout is not None:
                    timeout = min(tool_timeout, timeout)
                command = [
                    curl, '--fail', '--silent', '--show-error', '--connect-timeout', '20',
                    '--max-time', str(max(1, math.ceil(timeout))), '--proto', '=https',
                    '--range', f'{start}-{end}', '--max-filesize', str(length),
                    '--dump-header', header_path, '--write-out', 'AMALGKIT_CURL_STATUS:%{http_code}\n',
                    '-o', chunk_path,
                ]
                if etag is not None:
                    command.extend(['--header', f'If-Range: {etag}'])
                command.append(url)
                try:
                    result, stdout, _ = run_logged_command(
                        command=command, runner=subprocess.run, timeout_seconds=timeout,
                        print_command=True, print_output=False,
                    )
                except TimeoutError:
                    status = None
                else:
                    status, _ = _parse_curl_response_metadata(stdout)
                    content_range, observed_etag = _read_curl_resume_headers(header_path)
                    if (status == 206 and content_range == (start, end, total)
                            and (etag is None or etag == observed_etag)):
                        received = _assert_regular_owned_resume_payload(chunk_path)
                        # A dropped connection can still yield a contiguous prefix.
                        # Keep it private until the whole file passes integrity checks.
                        # Ignore tiny fragments so retries cannot crawl byte by byte.
                        partial = (result.returncode in (18, 28, 56, 92)
                                   and 256 * 1024 <= received < length)
                        if (result.returncode == 0 and received == length) or partial:
                            etag = observed_etag
                            if partial:
                                chunk_size = min(chunk_size, max(1024**2, received))
                            break
                if status not in (None, 0, 206, 408, 429, 500, 502, 503, 504):
                    return False
                if attempt < 3:
                    delay = 2 ** attempt
                    if deadline - time.monotonic() <= delay:
                        return False
                    time.sleep(delay)
            else:
                # A repeatedly truncated response can still succeed with a
                # shorter validated range. Keep the last written offset.
                if length <= 1024**2:
                    return False
                chunk_size = max(1024**2, length // 2)
                continue
            with open(chunk_path, 'rb') as chunk, open(path, 'ab') as output:
                shutil.copyfileobj(chunk, output, length=1024**2)
    return _assert_regular_owned_resume_payload(path) == total


def _download_with_curl_resumable(
    source_url,
    output_path,
    args,
    sra_source_name,
    artifact_label,
):
    """Resume a stable partial only after validating the HTTP byte range."""
    assert_allowed_download_url(source_url)
    curl_exe = shutil.which('curl')
    if curl_exe is None:
        return False
    transfer_timeout = resolve_positive_timeout_seconds(
        args=args,
        attr_name='sra_download_transfer_timeout_seconds',
        default_seconds=SRA_DOWNLOAD_TRANSFER_TIMEOUT_SECONDS,
    )
    current_url = source_url
    transfer_started_at = time.monotonic()
    restarted_from_zero = False
    retries = 0
    redirect_count = 0
    range_total = None
    range_etag = None

    def retry_transfer():
        nonlocal retries
        remaining = transfer_timeout - (time.monotonic() - transfer_started_at)
        delay = 2 ** retries
        if retries >= 3 or remaining <= delay:
            sys.stderr.write('curl automatic retries exhausted or transfer deadline reached; retaining partial input.\n')
            return False
        retries += 1
        sys.stderr.write('Retrying original FASTQ transfer from the retained offset (retry {}/3).\n'.format(retries))
        time.sleep(delay)
        return True

    with _secure_download_temp_path(output_path, '.curlheaders') as header_path:
        while True:
            remaining_timeout = transfer_timeout - (time.monotonic() - transfer_started_at)
            if remaining_timeout <= 0:
                sys.stderr.write('curl download exceeded its total transfer deadline.\n')
                return False
            starting_size = _assert_regular_owned_resume_payload(output_path)
            if os.path.lexists(header_path):
                os.remove(header_path)
            command = [
                curl_exe,
                '--fail',
                '--silent', '--show-error',
                '--connect-timeout', '20',
                '--max-time', str(max(1, math.ceil(remaining_timeout))),
                '--proto', '=https',
                '--dump-header', header_path,
                '--write-out',
                'AMALGKIT_CURL_STATUS:%{http_code}\nAMALGKIT_CURL_REDIRECT:%{redirect_url}\n',
            ]
            if starting_size:
                command.extend(['--continue-at', '-'])
                if range_etag is not None:
                    command.extend(['--header', f'If-Range: {range_etag}'])
            command.extend(['-o', output_path, current_url])
            tool_timeout = resolve_getfastq_tool_timeout_seconds(args)
            if tool_timeout is None:
                tool_timeout = remaining_timeout
            else:
                tool_timeout = min(tool_timeout, remaining_timeout)
            out, stdout_txt, stderr_txt = run_logged_command(
                command=command,
                runner=subprocess.run,
                timeout_seconds=tool_timeout,
                print_command=True,
                print_output=False,
                stdout_label='curl stdout:',
                stderr_label='curl stderr:',
            )
            status_code, redirect_url = _parse_curl_response_metadata(stdout_txt)
            content_range, etag = _read_curl_resume_headers(header_path)
            if status_code == 206 and starting_size and range_etag is not None and etag != range_etag:
                with open(output_path, 'r+b') as handle:
                    handle.truncate(starting_size)
                sys.stderr.write('Server changed the ETag of the resumed FASTQ.\n')
                return False
            if etag is not None and status_code in (200, 206) and range_etag is None:
                range_etag = etag
            if out.returncode != 0:
                _report_curl_failure(out, status_code, stderr_txt, sra_source_name, artifact_label)
                if out.returncode == 33 and starting_size and status_code == 200 and not restarted_from_zero:
                    os.remove(output_path)
                    restarted_from_zero = True
                    range_total = None
                    range_etag = None
                    sys.stderr.write(
                        'Server ignored the requested HTTP byte range; restarting the transfer once.\n'
                    )
                    continue
                size = _assert_regular_owned_resume_payload(output_path)
                if size < starting_size:
                    if os.path.lexists(output_path):
                        os.remove(output_path)
                    sys.stderr.write('curl shortened the retained input; discarded invalid partial file.\n')
                    return False
                valid_partial = (
                    (status_code == 200 and starting_size == 0)
                    or (status_code == 206 and content_range is not None
                        and content_range[0] == starting_size
                        and content_range[1] >= content_range[0]
                        and content_range[2] is not None
                        and content_range[1] < content_range[2]
                        and starting_size <= size <= content_range[1] + 1)
                )
                if size != starting_size and not valid_partial:
                    with open(output_path, 'r+b') as handle:
                        handle.truncate(starting_size)
                    sys.stderr.write('Discarded unverified response bytes; keeping the previous resume offset.\n')
                    return False
                if valid_partial and status_code == 206:
                    observed_total = content_range[2]
                    if range_total is not None and range_total != observed_total:
                        with open(output_path, 'r+b') as handle:
                            handle.truncate(starting_size)
                        sys.stderr.write('Server changed the total size of the resumed FASTQ.\n')
                        return False
                    range_total = observed_total
                transient = out.returncode in (5, 6, 7, 18, 28, 35, 52, 55, 56, 92) or (
                    out.returncode == 22 and status_code in (408, 429, 500, 502, 503, 504)
                )
                if transient:
                    if retry_transfer():
                        continue
                    provider = sra_source_name.upper()
                    if provider in {'ENA', 'GSA'} and range_total is not None and 0 < size < range_total:
                        sys.stderr.write(f'Continuing {provider} transfer with bounded HTTP byte ranges.\n')
                        return _download_curl_ranges(
                            curl_exe, current_url, output_path, header_path, range_total,
                            args, transfer_started_at + transfer_timeout, range_etag,
                        )
                return False
            if status_code is None:
                raise RuntimeError('curl did not report an HTTP response status.')
            if 300 <= status_code < 400:
                current_size = _assert_regular_owned_resume_payload(output_path)
                if current_size != starting_size:
                    with open(output_path, 'r+b') as handle:
                        handle.truncate(starting_size)
                if redirect_url == '' or redirect_count >= 10:
                    sys.stderr.write('curl redirect limit or redirect metadata failure.\n')
                    return False
                next_url = urllib.parse.urljoin(current_url, redirect_url)
                if not is_allowed_download_url(next_url):
                    sys.stderr.write(
                        'curl refused a redirect to a non-allowed endpoint before connecting.\n'
                    )
                    return False
                current_url = next_url
                range_total = None
                range_etag = None
                redirect_count += 1
                continue
            if not 200 <= status_code < 300:
                sys.stderr.write('curl returned unexpected HTTP status {}.\n'.format(status_code))
                return False
            if starting_size:
                valid_resume = (
                    status_code == 206
                    and content_range is not None
                    and content_range[0] == starting_size
                )
                if not valid_resume:
                    if restarted_from_zero:
                        sys.stderr.write('Server returned an invalid HTTP byte range twice.\n')
                        return False
                    os.remove(output_path)
                    restarted_from_zero = True
                    range_total = None
                    range_etag = None
                    sys.stderr.write(
                        'Server ignored or changed the requested HTTP byte range; restarting the transfer once.\n'
                    )
                    continue
            elif status_code == 206 and (
                content_range is None or content_range[0] != 0
            ):
                os.remove(output_path)
                sys.stderr.write('Server returned an invalid initial HTTP byte range.\n')
                return False
            if status_code == 206:
                range_start, range_end, range_total = content_range
                size = _assert_regular_owned_resume_payload(output_path)
                if (range_end < range_start or range_total is None or range_end >= range_total
                        or size != range_end + 1):
                    os.remove(output_path)
                    sys.stderr.write('curl returned inconsistent HTTP byte range metadata.\n')
                    return False
                if size != range_total:
                    sys.stderr.write('curl response does not complete the declared HTTP byte range; retaining partial input.\n')
                    if retry_transfer():
                        continue
                    return False
            if _assert_regular_owned_resume_payload(output_path) <= 0:
                sys.stderr.write(
                    'curl produced an empty {} from {}.\n'.format(
                        str(artifact_label).lower(), sra_source_name
                    )
                )
                return False
            action = 'resumed' if starting_size else 'downloaded'
            print('{} was {} with curl from {}'.format(artifact_label, action, sra_source_name), flush=True)
            return True
    return False


def download_with_curl(
    source_url,
    output_path,
    args,
    sra_source_name,
    artifact_label='file',
    resume_existing=False,
    classify_unavailable=False,
):
    assert_allowed_download_url(source_url)
    if resume_existing:
        return _download_with_curl_resumable(
            source_url=source_url,
            output_path=output_path,
            args=args,
            sra_source_name=sra_source_name,
            artifact_label=artifact_label,
        )
    curl_exe = shutil.which('curl')
    if curl_exe is None:
        return False
    transfer_timeout = resolve_positive_timeout_seconds(
        args=args,
        attr_name='sra_download_transfer_timeout_seconds',
        default_seconds=SRA_DOWNLOAD_TRANSFER_TIMEOUT_SECONDS,
    )
    current_url = source_url
    transfer_started_at = time.monotonic()
    with _secure_download_temp_path(output_path, '.curltmp') as tmp_path:
        for redirect_count in range(11):
            remaining_timeout = transfer_timeout - (time.monotonic() - transfer_started_at)
            if remaining_timeout <= 0:
                sys.stderr.write('curl download exceeded its total transfer deadline.\n')
                return False
            if os.path.lexists(tmp_path):
                if os.path.islink(tmp_path) or not os.path.isfile(tmp_path):
                    raise OSError('curl output path is not a regular file in its private directory.')
                os.remove(tmp_path)
            command = [
                curl_exe,
                '--fail',
                '--retry', '3',
                '--retry-delay', '2',
                '--connect-timeout', '20',
                '--max-time', str(max(1, math.ceil(remaining_timeout))),
                '--proto', '=https',
                '--write-out',
                'AMALGKIT_CURL_STATUS:%{http_code}\\nAMALGKIT_CURL_REDIRECT:%{redirect_url}\\n',
                '-o', tmp_path,
                current_url,
            ]
            tool_timeout = resolve_getfastq_tool_timeout_seconds(args)
            if tool_timeout is None:
                tool_timeout = remaining_timeout
            else:
                tool_timeout = min(tool_timeout, remaining_timeout)
            out, stdout_txt, stderr_txt = run_logged_command(
                command=command,
                runner=subprocess.run,
                timeout_seconds=tool_timeout,
                print_command=True,
                print_output=False,
                stdout_label='curl stdout:',
                stderr_label='curl stderr:',
            )
            if out.returncode != 0:
                status_code, _ = _parse_curl_response_metadata(stdout_txt)
                _report_curl_failure(out, status_code, stderr_txt, sra_source_name, artifact_label)
                if classify_unavailable and out.returncode == 22 and status_code in (404, 410):
                    raise ArchiveUnavailable('HTTP {}'.format(status_code))
                return False
            status_code, redirect_url = _parse_curl_response_metadata(stdout_txt)
            if status_code is None:
                raise RuntimeError('curl did not report an HTTP response status.')
            if 300 <= status_code < 400:
                if redirect_url == '' or redirect_count >= 10:
                    sys.stderr.write('curl redirect limit or redirect metadata failure.\n')
                    return False
                next_url = urllib.parse.urljoin(current_url, redirect_url)
                if not is_allowed_download_url(next_url):
                    sys.stderr.write(
                        'curl refused a redirect to a non-allowed endpoint before connecting.\n'
                    )
                    return False
                current_url = next_url
                continue
            if not 200 <= status_code < 300:
                sys.stderr.write('curl returned unexpected HTTP status {}.\n'.format(status_code))
                return False
            if not os.path.lexists(tmp_path):
                sys.stderr.write('curl download did not create output file for {}.\n'.format(sra_source_name))
                return False
            st = os.stat(tmp_path, follow_symlinks=False)
            if not stat.S_ISREG(st.st_mode):
                raise OSError('curl output path is not a regular file in its private directory.')
            if st.st_size <= 0:
                sys.stderr.write(
                    'curl produced an empty {} from {}.\n'.format(
                        str(artifact_label).lower(),
                        sra_source_name,
                    )
                )
                return False
            os.replace(tmp_path, output_path)
            break
        else:
            return False
    print('{} was downloaded with curl from {}'.format(artifact_label, sra_source_name), flush=True)
    return True


def download_with_urllib(source_url, output_path, timeout_seconds, urlopen_fn=None):
    assert_allowed_download_url(source_url)
    if urlopen_fn is None:
        urlopen_fn = build_allowed_host_opener().open
    timeout_seconds = float(timeout_seconds)
    started_at = time.monotonic()
    per_operation_timeout = max(1.0, min(timeout_seconds, 60.0))
    with urlopen_fn(  # noqa: S310 - caller validates the URL scheme and host first
        source_url,
        timeout=per_operation_timeout,
    ) as response:
        headers = getattr(response, 'headers', {})
        length_header = headers.get('Content-Length')
        expected_length = None
        if length_header is not None:
            if not re.fullmatch(r'[0-9]+', str(length_header).strip()):
                raise ValueError('Invalid HTTP Content-Length')
            expected_length = int(length_header)
        status = getattr(response, 'status', None)
        if status == 206:
            match = re.fullmatch(r'bytes 0-([0-9]+)/([0-9]+)', str(headers.get('Content-Range', '')).strip())
            if match is None or int(match[1]) + 1 != int(match[2]):
                raise ValueError('HTTP response is only a partial input')
            if expected_length is not None and expected_length != int(match[2]):
                raise ValueError('HTTP Content-Length contradicts Content-Range')
            expected_length = int(match[2])
        flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL
        if hasattr(os, 'O_NOFOLLOW'):
            flags |= os.O_NOFOLLOW
        fd = os.open(output_path, flags, 0o666)
        stat_result = os.fstat(fd)
        if not stat.S_ISREG(stat_result.st_mode):
            os.close(fd)
            raise OSError('Download output path is not a regular file: {}'.format(output_path))
        with os.fdopen(fd, 'wb') as fout:
            received = 0
            while True:
                if (time.monotonic() - started_at) >= timeout_seconds:
                    raise TimeoutError(
                        'urllib download exceeded {:.0f} sec: {}'.format(
                            timeout_seconds,
                            redact_url_for_logging(source_url),
                        )
                    )
                chunk = response.read(SRA_DOWNLOAD_IO_CHUNK_SIZE)
                if not chunk:
                    break
                fout.write(chunk)
                received += len(chunk)
            if expected_length is not None and received != expected_length:
                raise OSError('Incomplete HTTP input: expected {} bytes, received {}'.format(expected_length, received))


def _download_file_from_source_without_semaphore(
    sra_id,
    sra_source_name,
    source_url_original,
    output_path,
    args,
    artifact_label,
    resume_existing=False,
    classify_unavailable=False,
):
    try:
        source_url = normalize_url_for_urllib(
            source_name=sra_source_name,
            source_url=source_url_original,
            gcp_project=getattr(args, 'gcp_project', ''),
        )
    except (TypeError, ValueError, UnicodeError) as exc:
        sys.stderr.write(
            'Skipping malformed {} download URL from {}: {}\n'.format(
                str(artifact_label).lower(),
                sra_source_name,
                exc,
            )
        )
        return False
    print("Trying to fetch {} for {} from {}: {}".format(artifact_label, sra_id, sra_source_name, redact_url_for_logging(source_url_original)))
    if source_url != source_url_original:
        print("Converted {} URL for urllib: {}".format(sra_source_name, redact_url_for_logging(source_url)))
    if source_url == 'nan':
        sys.stderr.write("Skipping. No URL for {}.\n".format(sra_source_name))
        return False
    try:
        parsed_source_url = urllib.parse.urlparse(source_url)
    except (TypeError, ValueError, UnicodeError) as exc:
        sys.stderr.write(
            'Skipping malformed {} download URL from {}: {}\n'.format(
                str(artifact_label).lower(),
                sra_source_name,
                exc,
            )
        )
        return False
    scheme = parsed_source_url.scheme.lower()
    if scheme not in ('http', 'https', 'ftp'):
        msg = 'Skipping {} download source due to unsupported URL scheme for urllib: {}\n'
        sys.stderr.write(msg.format(sra_source_name, scheme if scheme else '(none)'))
        return False
    if parsed_source_url.netloc == '':
        sys.stderr.write(
            'Skipping {} download source because the URL has no host: {}\n'.format(
                sra_source_name,
                redact_url_for_logging(source_url),
            )
        )
        return False
    method = normalize_sra_download_method(args)
    if method in ['auto', 'curl']:
        if download_with_curl(
            source_url=source_url,
            output_path=output_path,
            args=args,
            sra_source_name=sra_source_name,
            artifact_label=artifact_label,
            resume_existing=resume_existing,
            **({'classify_unavailable': True} if classify_unavailable else {}),
        ):
            return True
        if resume_existing and shutil.which('curl') is not None and _assert_regular_owned_resume_payload(output_path) > 0:
            sys.stderr.write('Retaining partial FASTQ after curl retries; rerun to resume instead of downloading from zero with urllib.\n')
            return False
        if method == 'curl':
            sys.stderr.write('Falling back to urllib.request after curl failure.\n')
    try:
        with _secure_download_temp_path(output_path, '.urllibtmp') as tmp_path:
            transfer_timeout = resolve_positive_timeout_seconds(
                args=args,
                attr_name='sra_download_transfer_timeout_seconds',
                default_seconds=SRA_DOWNLOAD_TRANSFER_TIMEOUT_SECONDS,
            )
            download_with_urllib(
                source_url=source_url,
                output_path=tmp_path,
                timeout_seconds=transfer_timeout,
            )
            if os.path.exists(tmp_path):
                if os.path.islink(tmp_path) or not os.path.isfile(tmp_path):
                    raise OSError('Temporary urllib output is not a regular file.')
                if os.path.getsize(tmp_path) <= 0:
                    sys.stderr.write(
                        "urllib.request produced an empty {} from {}.\n".format(
                            str(artifact_label).lower(),
                            sra_source_name,
                        )
                    )
                    return False
                os.replace(tmp_path, output_path)
                print(
                    '{} was downloaded with urllib.request from {}'.format(
                        artifact_label,
                        sra_source_name,
                    ),
                    flush=True,
                )
                return True
    except urllib.error.HTTPError as e:
        with e:
            reason = 'HTTP {}'.format(e.code) if e.code in (404, 410) else None
            if (sra_source_name == 'GCP') and (e.code == 400) and not str(getattr(args, 'gcp_project', '')).strip():
                try:
                    requester_pays = b'UserProjectMissing' in e.read(8192)
                except (OSError, http.client.HTTPException):
                    requester_pays = False
                if requester_pays:
                    reason = 'GCP requester-pays requires --gcp_project'
                    sys.stderr.write(reason + '. Continuing with other download sources.\n')
            sys.stderr.write("urllib.request failed {} download from {} ({}): {}\n".format(
                str(artifact_label).lower(), sra_source_name, type(e).__name__, _download_failure_detail(e)))
            if classify_unavailable and reason is not None:
                raise ArchiveUnavailable(reason) from e
    except RECOVERABLE_DOWNLOAD_EXCEPTIONS as e:
        sys.stderr.write("urllib.request failed {} download from {} ({}): {}\n".format(
            str(artifact_label).lower(), sra_source_name, type(e).__name__, _download_failure_detail(e)))
    return False


def download_file_from_source(sra_id, sra_source_name, source_url_original, output_path, args, artifact_label):
    return download_file_from_candidate_sources(
        sra_id=sra_id,
        source_candidates=[{
            'source_name': sra_source_name,
            'url': source_url_original,
        }],
        output_path=output_path,
        args=args,
        artifact_label=artifact_label,
    )


def download_file_from_candidate_sources(
    sra_id,
    source_candidates,
    output_path,
    args,
    artifact_label,
    resume_existing=False,
    same_file=False,
    validate_download=None,
    unavailable_sources=None,
):
    pending_sources = [
        source for source in source_candidates
        if unavailable_sources is None or (source['source_name'], source['url']) not in unavailable_sources
    ]
    integrity_error = None
    # Without a common verified identity, retain each partial with its own
    # source. In particular, another host must never append to that partial.
    source_partials = {}
    if resume_existing and not same_file and len(pending_sources) > 1:
        for source in pending_sources:
            url = source['url']
            key = hashlib.sha256(url.encode()).hexdigest()[:24]
            source_partials[url] = os.fspath(output_path) + '.source-' + key
    wait_reported_for = None
    wait_started_at = time.monotonic()
    wait_timeout = resolve_positive_timeout_seconds(
        args=args,
        attr_name='sra_download_wait_timeout_seconds',
        default_seconds=SRA_DOWNLOAD_WAIT_TIMEOUT_SECONDS,
    )
    while len(pending_sources) > 0:
        deferred_sources = []
        for source in pending_sources:
            source_name = source['source_name']
            source_url = source['url']
            with maybe_acquire_source_download_slot(
                args=args,
                sra_source_name=source_name,
                wait=False,
            ) as (is_limited, slot_path):
                if is_limited and (slot_path is None):
                    deferred_sources.append(source)
                    continue
                try:
                    source_path = source_partials.get(source_url, output_path)
                    download_kwargs = dict(
                        sra_id=sra_id,
                        sra_source_name=source_name,
                        source_url_original=source_url,
                        output_path=source_path,
                        args=args,
                        artifact_label=artifact_label,
                    )
                    if resume_existing:
                        download_kwargs['resume_existing'] = True
                    if unavailable_sources is not None:
                        download_kwargs['classify_unavailable'] = True
                    is_downloaded = _download_file_from_source_without_semaphore(
                        **download_kwargs
                    )
                except ArchiveUnavailable as exc:
                    if unavailable_sources is None:
                        raise
                    unavailable_sources[(source_name, source_url)] = str(exc)
                    continue
                except (TypeError, ValueError, UnicodeError) as exc:
                    sys.stderr.write(
                        'Skipping malformed {} source {} for {}: {}\n'.format(
                            str(artifact_label).lower(),
                            source_name,
                            sra_id,
                            exc,
                        )
                    )
                    is_downloaded = False
            if is_downloaded:
                if validate_download is not None:
                    try:
                        validate_download(source_path)
                    except FastqDownloadIntegrityError as exc:
                        integrity_error = exc
                        os.unlink(source_path)
                        sys.stderr.write('Integrity check failed for {} from {}: {}\n'.format(
                            sra_id, source_name, exc,
                        ))
                        continue
                if source_partials:
                    os.replace(source_path, output_path)
                    for partial in source_partials.values():
                        if os.path.lexists(partial):
                            os.unlink(partial)
                return True
        if len(deferred_sources) == 0:
            if integrity_error is not None:
                raise integrity_error
            return False
        deferred_source_names = tuple(source['source_name'] for source in deferred_sources)
        if deferred_source_names != wait_reported_for:
            print(
                'All remaining {} sources for {} are at concurrency limit. Waiting for the first available slot among: {}.'.format(
                    str(artifact_label).lower(),
                    sra_id,
                    ', '.join(deferred_source_names),
                ),
                flush=True,
            )
            wait_reported_for = deferred_source_names
        if (time.monotonic() - wait_started_at) >= wait_timeout:
            sys.stderr.write(
                'Timed out after {:.0f} sec waiting for an available {} download slot for {}.\n'.format(
                    wait_timeout,
                    str(artifact_label).lower(),
                    sra_id,
                )
            )
            return False
        time.sleep(DOWNLOAD_LOCK_POLL_SECONDS)
        pending_sources = deferred_sources
    return False


def download_sra_from_source(sra_id, sra_source_name, source_url_original, path_downloaded_sra, args):
    return download_file_from_source(
        sra_id=sra_id,
        sra_source_name=sra_source_name,
        source_url_original=source_url_original,
        output_path=path_downloaded_sra,
        args=args,
        artifact_label='SRA file',
    )


def download_verified_original_fastq(sra_id, entry, output_path, args):
    validate_integrity_metadata(entry)
    expected_size = entry.get('expected_bytes')
    expected_md5 = entry.get('expected_md5')
    same_file = expected_size is not None and expected_md5 is not None
    if same_file:
        # Bind even single-source partials to the promised content. A later
        # invocation can then use a different mirror of that exact file.
        transfer_path = f'{output_path}.expected-{expected_md5}-{expected_size}'
    elif len(entry['sources']) == 1:
        source_key = hashlib.sha256(entry['sources'][0]['url'].encode()).hexdigest()[:24]
        transfer_path = f'{output_path}.source-{source_key}'
    else:
        transfer_path = output_path
    if os.path.lexists(output_path):
        current_size = _assert_regular_owned_resume_payload(output_path)
        if expected_size is not None and current_size == expected_size:
            try:
                validate_original_fastq_download(output_path, entry)
                print(
                    'Validated complete original FASTQ resume payload for {}.'.format(sra_id),
                    flush=True,
                )
                return
            except FastqDownloadIntegrityError:
                os.remove(output_path)
        elif expected_size is None or current_size > expected_size:
            os.remove(output_path)

    def validate(path):
        validate_original_fastq_download(path, entry)

    if same_file and os.path.lexists(transfer_path):
        if _assert_regular_owned_resume_payload(transfer_path) == expected_size:
            try:
                validate(transfer_path)
            except FastqDownloadIntegrityError:
                os.unlink(transfer_path)
            else:
                os.replace(transfer_path, output_path)
                print('Validated complete original FASTQ transfer payload for {}.'.format(sra_id), flush=True)
                return

    check_mirrors = len(entry['sources']) > 1
    for attempt in range(2):
        try:
            if not download_file_from_candidate_sources(
                sra_id=sra_id, source_candidates=entry['sources'], output_path=transfer_path,
                args=args, artifact_label='Original FASTQ file', resume_existing=True,
                same_file=same_file, validate_download=validate if check_mirrors else None,
            ):
                raise FileNotFoundError('Original FASTQ download failed for {}.'.format(sra_id))
            if not check_mirrors:
                validate(transfer_path)
            if transfer_path != output_path:
                os.replace(transfer_path, output_path)
            return
        except FastqDownloadIntegrityError:
            if os.path.lexists(transfer_path):
                os.unlink(transfer_path)
            if attempt:
                raise
            sys.stderr.write('Original FASTQ integrity failed for {}; retrying the transfer once.\n'.format(sra_id))


def _publish_verified_original_fastq(resume_path, output_path):
    try:
        os.replace(resume_path, output_path)
    except OSError as exc:
        if exc.errno != errno.EXDEV:
            raise
        # Keep the verified scratch copy until all mates have been published.
        with atomic_output_path(output_path) as temporary_path:
            shutil.copyfile(resume_path, temporary_path)


def original_fastq_identity(assigned_fastqs):
    files = []
    for entry, suffix in assigned_fastqs:
        checksum = entry.get('expected_md5')
        size = entry.get('expected_bytes')
        locations = [] if checksum and size else sorted({source['url'] for source in entry['sources']})
        files.append((suffix, size, checksum, locations))
    return hashlib.sha256(json.dumps(files, separators=(',', ':')).encode()).hexdigest()


def download_public_original_fastq_files(
    sra_stat,
    args,
    start,
    end,
    public_original_fastqs=None,
    source_description='Trace XML',
):
    sra_id = sra_stat['sra_id']
    work_dir = sra_stat['getfastq_sra_dir']
    print('Attempting public original FASTQ fallback for {}.'.format(sra_id), flush=True)
    if public_original_fastqs is None:
        try:
            public_original_fastqs = fetch_public_original_fastq_sources(sra_id=sra_id)
        except Exception as exc:
            sys.stderr.write('Failed to retrieve Trace XML for {}: {}\n'.format(sra_id, exc))
            return None
    if len(public_original_fastqs) == 0:
        sys.stderr.write(
            'No public original FASTQ files were listed in {} for {}.\n'.format(
                source_description,
                sra_id,
            )
        )
        return None
    try:
        assigned_fastqs = assign_public_original_fastq_suffixes(
            public_original_fastqs=public_original_fastqs,
            sra_id=sra_id,
        )
    except Exception as exc:
        sys.stderr.write('Failed to assign public original FASTQ files for {}: {}\n'.format(sra_id, exc))
        return None
    identity = original_fastq_identity(assigned_fastqs)
    if sra_stat.get('original_fastq_identity', identity) != identity:
        sys.stderr.write('Original FASTQ identity changed since the first extraction for {}.\n'.format(sra_id))
        return None
    start, end = normalize_requested_spot_range(start=start, end=end)
    created_paths = []
    try:
        with _public_fastq_resume_directory(work_dir=work_dir, args=args) as resume_dir:
            remove_raw_fastq_artifacts(sra_stat=sra_stat)
            staged_fastqs = []
            for fastq_entry, suffix in assigned_fastqs:
                output_filename = sra_id + suffix + '.fastq.gz'
                output_path = os.path.join(work_dir, output_filename)
                if os.path.exists(output_path):
                    if not os.path.isfile(output_path):
                        raise IsADirectoryError(
                            'Fallback FASTQ path exists but is not a file: {}'.format(output_path)
                        )
                    os.remove(output_path)
                resume_path = os.path.join(resume_dir, output_filename)
                download_verified_original_fastq(sra_id, fastq_entry, resume_path, args)
                staged_fastqs.append((resume_path, output_path))
            try:
                full_range = is_full_requested_spot_range(sra_stat=sra_stat, start=start, end=end)
                for resume_path, output_path in staged_fastqs:
                    created_paths.append(output_path)
                    if full_range:
                        _publish_verified_original_fastq(resume_path, output_path)
                    else:
                        run_seqkit_range_command(
                            input_path=resume_path,
                            output_path=output_path,
                            start=start,
                            end=end,
                            args=args,
                            command_label='Original FASTQ spot-range trim with seqkit',
                        )
                shutil.rmtree(resume_dir)
            except Exception:
                for output_path in created_paths:
                    if os.path.isfile(output_path):
                        os.remove(output_path)
                raise
        print(
            'Public original FASTQ fallback succeeded for {} with {:,} file(s).'.format(
                sra_id,
                len(created_paths),
            ),
            flush=True,
        )
        sra_stat['original_fastq_identity'] = identity
        return RunFileState(work_dir=work_dir)
    except Exception as exc:
        sys.stderr.write('Public original FASTQ fallback failed for {}: {}\n'.format(sra_id, exc))
        return None


def read_format_fallback_allowed(args, sra_stat):
    return getattr(args, 'allow_read_format_fallback', False) is True and not sra_stat.get('read_format_locked')


def verified_ena_fastq_entries(sra_stat):
    run = sra_stat['sra_id']
    layout = sra_stat.get('layout')
    if layout not in ('single', 'paired') or sra_stat.get('_ena_file_report', {}).get('layout') != layout:
        return None
    entries = sra_stat.get('ena_public_original_fastqs', [])
    expected = {run + '.fastq.gz'}
    names = {entry['filename'] for entry in entries}
    if layout == 'paired':
        expected = {run + '_1.fastq.gz', run + '_2.fastq.gz'}
        names.discard(run + '.fastq.gz')  # Paired exports can include unpaired reads.
    if names != expected or not all(entry.get('expected_md5') and entry.get('expected_bytes') for entry in entries):
        return None
    return entries


def full_quality_sra_candidates(sources):
    candidates = build_sra_source_candidates(sources)
    kept = []
    for candidate in candidates:
        try:
            path = urllib.parse.urlsplit(candidate['url']).path.lower()
        except ValueError:
            continue
        if re.search(r'/(?:sralite|litesra)/|[.](?:sralite|lite|noqual)(?:[.]\d+)?$', path):
            continue
        kept.append(candidate)
    return kept


def _discover_public_sra_archive(sra_id, args):
    # Missing links are common in older exports. Do not let a speculative
    # URL displace verified ENA reads unless the object actually exists.
    url = public_aws_sra_url(sra_id)
    if not url or not sra_id.isascii():
        return []
    assert_allowed_download_url(url)
    request = urllib.request.Request(url, method='HEAD')  # noqa: S310 - fixed AWS HTTPS host, checked above
    timeout = min(15, resolve_positive_timeout_seconds(args, 'sra_download_transfer_timeout_seconds', 15))
    with maybe_acquire_source_download_slot(args, 'AWS'):
        try:
            with build_allowed_host_opener().open(request, timeout=timeout) as response:
                if response.status == 200 and int(response.headers.get('Content-Length', '0')) > 0:
                    print(f'Confirmed public AWS SRA archive for {sra_id} with missing AWS_Link.', flush=True)
                    return [{'source_name': 'AWS', 'url': url}]
        except urllib.error.HTTPError as error:
            error.close()
        except (OSError, ValueError, http.client.HTTPException) as error:
            sys.stderr.write(f'AWS archive lookup failed for {sra_id} ({type(error).__name__}).\n')
    return []


def download_sra(metadata, sra_stat, args, work_dir, overwrite=False):
    selected = sra_stat.get('public_read_format') or getattr(args, 'read_source_format', 'auto')
    if selected == 'fastq' and not overwrite:
        sra_stat['public_read_format'] = 'fastq'
        return 'original-fastq'
    path_downloaded_sra = os.path.join(work_dir, sra_stat['sra_id'] + '.sra')
    if os.path.exists(path_downloaded_sra):
        if not os.path.isfile(path_downloaded_sra):
            raise IsADirectoryError('SRA path exists but is not a file: {}'.format(path_downloaded_sra))
        if os.path.getsize(path_downloaded_sra) <= 0:
            sys.stderr.write(
                'Removing empty cached SRA artifact before download: {}\n'.format(path_downloaded_sra)
            )
            os.remove(path_downloaded_sra)
        else:
            print('Previously-downloaded sra file was detected at: {}'.format(path_downloaded_sra))
            if (overwrite):
                print('Removing', path_downloaded_sra)
                print('New sra file will be downloaded.')
                os.remove(path_downloaded_sra)
            else:
                sra_stat['public_read_format'] = 'sra'
                return None
    else:
        print('Previously-downloaded sra file was not detected. New sra file will be downloaded.')

    if any(
        bool(getattr(args, attr_name, False))
        for attr_name in ['aws', 'ncbi', 'gcp', 'ena', 'ddbj']
    ):
        auto_mode = getattr(args, 'allow_read_format_fallback', False) == 'auto'
        safe_fallback = (
            auto_mode and selected == 'auto' and not overwrite and not sra_stat.get('read_format_locked')
        )
        unavailable_sources = {}
        classified = {'unavailable_sources': unavailable_sources} if safe_fallback else {}
        sra_id = sra_stat['sra_id']
        sra_sources = resolve_sra_download_sources(
            metadata=metadata,
            sra_stat=sra_stat,
            args=args,
            force_refresh_dynamic=False,
        )
        source_candidates = full_quality_sra_candidates(sra_sources)
        if safe_fallback and not source_candidates and getattr(args, 'aws', False) and 'AWS' not in sra_sources:
            source_candidates = _discover_public_sra_archive(sra_id, args)
        if not source_candidates:
            print('No full-quality SRA URL is available from the enabled sources.')
        checked_sources = source_candidates
        sra_stat['attempted_sra_archive'] = bool(source_candidates) or selected == 'sra' or overwrite
        is_sra_download_completed = download_file_from_candidate_sources(
            sra_id=sra_id,
            source_candidates=source_candidates,
            output_path=path_downloaded_sra,
            args=args,
            artifact_label='SRA file',
            **classified,
        )
        if not is_sra_download_completed:
            has_dynamic_sources = (
                bool(getattr(args, 'ddbj', False))
                or (
                    bool(getattr(args, 'ena', False))
                    and (len(sra_stat.get('ena_public_original_fastqs', [])) == 0)
                )
            )
            if has_dynamic_sources:
                refreshed_sources = resolve_sra_download_sources(
                    metadata=metadata,
                    sra_stat=sra_stat,
                    args=args,
                    force_refresh_dynamic=True,
                )
                refreshed_candidates = full_quality_sra_candidates(refreshed_sources)
                if refreshed_candidates and refreshed_candidates != source_candidates:
                    checked_sources = source_candidates + refreshed_candidates
                    sra_stat['attempted_sra_archive'] |= bool(refreshed_candidates)
                    print(
                        'Refreshing accession-derived SRA URLs for {} after initial source exhaustion.'.format(sra_id),
                        flush=True,
                    )
                    is_sra_download_completed = download_file_from_candidate_sources(
                        sra_id=sra_id,
                        source_candidates=refreshed_candidates,
                        output_path=path_downloaded_sra,
                        args=args,
                        artifact_label='SRA file',
                        **classified,
                    )
        if is_sra_download_completed:
            if not os.path.exists(path_downloaded_sra):
                raise FileNotFoundError('SRA file download failed: ' + sra_stat['sra_id'])
            sra_stat['public_read_format'] = 'sra'
            return
        if (
            safe_fallback
            and all((source['source_name'], source['url']) in unavailable_sources for source in checked_sources)
            and verified_ena_fastq_entries(sra_stat)
        ):
            reasons = sorted({'{}: {}'.format(name, reason) for (name, _), reason in unavailable_sources.items()})
            reason = '; '.join(reasons) if reasons else 'no advertised full-quality SRA archive'
            sra_stat['public_read_fallback'] = {'source': 'ENA', 'reason': reason}
            sra_stat['public_read_format'] = 'fastq'
            print('Selecting verified ENA FASTQ for {}: {}.'.format(sra_id, reason), flush=True)
            return 'original-fastq'
        if not overwrite and (
            (not auto_mode and selected == 'auto' and not sra_stat.get('read_format_locked')
             and not sra_stat['attempted_sra_archive']
             and sra_stat.get('ena_public_original_fastqs'))
            or read_format_fallback_allowed(args, sra_stat)
        ):
            sra_stat['public_read_format'] = 'fastq'
            print('Selecting original FASTQ for {}.'.format(sra_id), flush=True)
            return 'original-fastq'
    raise FileNotFoundError(
        'SRA file download failed for {}. Expected PATH: {}. Configured download sources were exhausted.'.format(
            sra_stat['sra_id'], path_downloaded_sra,
        )
    )


def download_selected_original_fastqs(sra_stat, args, start, end):
    if not sra_stat.get('ena_public_original_fastqs') and getattr(args, 'ena', False):
        resolve_ena_sra_and_original_fastqs(sra_stat, args)
    listed = sra_stat.get('ena_public_original_fastqs') or None
    if sra_stat.get('public_read_fallback'):
        listed = verified_ena_fastq_entries(sra_stat)
        if not listed:
            raise ValueError('Verified ENA FASTQ metadata is unavailable for {}.'.format(sra_stat['sra_id']))
    state = download_public_original_fastq_files(
        sra_stat=sra_stat, args=args, start=start, end=end, public_original_fastqs=listed,
        source_description='ENA filereport' if listed else 'Trace XML',
    )
    if state is not None:
        sra_stat['public_read_format'] = 'fastq'
    return state


def retry_original_fastq_as_sra(metadata, sra_stat, args):
    if not read_format_fallback_allowed(args, sra_stat) or sra_stat.get('attempted_sra_archive'):
        raise FileNotFoundError('Original FASTQ download failed for {}.'.format(sra_stat['sra_id']))
    sra_stat['public_read_format'] = 'sra'
    print('Switching {} from original FASTQ to SRA.'.format(sra_stat['sra_id']), flush=True)
    download_sra(metadata, sra_stat, clone_namespace(args, allow_read_format_fallback=False),
                 sra_stat['getfastq_sra_dir'])


def prefetch_run_directory(args, run):
    return safe_join_component(args.prefetch_dir, run, label='Prefetched run', check_alias=False)


def prefetched_file_identity(path):
    info = os.stat(path, follow_symlinks=False)
    if not stat.S_ISREG(info.st_mode) or info.st_size <= 0:
        raise ValueError('Expected a nonempty prefetched file: {}'.format(path))
    return [info.st_size, info.st_mtime_ns, info.st_ctime_ns]


def prefetched_fastq_names(run):
    return {run + suffix + '.fastq.gz' for suffix in ('', '_1', '_2')}


def read_prefetched_run(args, run, *, sra_stat=None):
    directory = prefetch_run_directory(args, run)
    receipt = os.path.join(directory, 'prefetched.json')
    try:
        prefetched_file_identity(receipt)
        with open(receipt) as handle:
            record = json.load(handle)
        if not isinstance(record, dict) or record.get('schema') != 1:
            raise ValueError('Unsupported prefetch receipt')
        files = record.get('files')
        single = {run + '.fastq.gz'}
        pair = prefetched_fastq_names(run) - single
        if not isinstance(files, dict) or set(files) not in ({run + '.sra'}, single, pair, single | pair):
            raise ValueError('Unexpected prefetched read layout')
        paths = [os.path.join(directory, name) for name in sorted(files)]
        if any(prefetched_file_identity(item) != files[os.path.basename(item)] for item in paths):
            raise ValueError('Prefetched read identity changed')
        if sra_stat is not None and isinstance(record.get('public_read_fallback'), dict):
            sra_stat['public_read_fallback'] = record['public_read_fallback']
            sra_stat['original_fastq_identity'] = record.get('original_fastq_identity')
        return paths, files
    except (OSError, ValueError) as exc:
        raise ValueError(
            'Prefetched reads missing or invalid for {}. Run getfastq --read_stage prefetch again.'.format(run)
        ) from exc


def check_prefetched_read_format(args, paths, run):
    requested = getattr(args, 'read_source_format', 'auto')
    actual = 'sra' if paths[0].endswith('.sra') else 'fastq'
    if requested not in ('auto', actual) and getattr(args, 'allow_read_format_fallback', False) is not True:
        raise ValueError(
            'Prefetched reads for {} are {}; {} was requested. Prefetch again with --redo yes or use another cache.'
            .format(run, actual, requested)
        )


def prefetch_public_run(args, run_metadata, run):
    sra_stat = get_sra_stat(run, run_metadata)
    directory = prefetch_run_directory(args, run)
    with acquire_exclusive_lock(resolve_getfastq_run_lock_path(args, run), lock_label='prefetch ' + run):
        try:
            paths, _ = read_prefetched_run(args, run)
        except ValueError:
            pass
        else:
            if not args.redo:
                check_prefetched_read_format(args, paths, run)
                print('Reusing prefetched reads for {}.'.format(run), flush=True)
                return
        _assert_private_resume_directory(directory)
        receipt = os.path.join(directory, 'prefetched.json')
        archive = os.path.join(directory, run + '.sra')
        if args.redo or os.path.lexists(receipt):
            for name in [run + '.sra', *sorted(prefetched_fastq_names(run)), 'prefetched.json']:
                item = os.path.join(directory, name)
                if os.path.lexists(item):
                    os.unlink(item)
        elif os.path.lexists(archive):
            prefetched_file_identity(archive)
        sra_stat['getfastq_sra_dir'] = directory
        source = download_sra(run_metadata, sra_stat, args, work_dir=directory)
        names = [run + '.sra']
        if source == 'original-fastq':
            state = download_selected_original_fastqs(sra_stat, args, 1, sra_stat['total_spot'])
            if state is None:
                retry_original_fastq_as_sra(run_metadata, sra_stat, args)
            else:
                names = state.files & prefetched_fastq_names(run)
        record = {'schema': 1, 'files': {
            name: prefetched_file_identity(os.path.join(directory, name)) for name in names
        }}
        if 'public_read_fallback' in sra_stat:
            record['public_read_fallback'] = sra_stat['public_read_fallback']
            record['original_fastq_identity'] = sra_stat['original_fastq_identity']
        with atomic_output_path(receipt) as temporary:
            with open(temporary, 'w') as handle:
                json.dump(record, handle, sort_keys=True)
        read_prefetched_run(args, run)
        print('Prefetched reads for {}.'.format(run), flush=True)


def public_archive_runs(metadata):
    return [
        (index, row['run']) for index, row in metadata.df.iterrows()
        if not is_gsa_row(row) and not is_private_file_value(row.get('private_file', ''))
    ]


def prefetch_getfastq_inputs(args, metadata, jobs):
    runs = public_archive_runs(metadata)
    if not runs:
        return
    _, failures = run_tasks_with_optional_threads(
        task_items=runs,
        task_fn=lambda item: prefetch_public_run(
            args, Metadata.from_DataFrame(metadata.df.loc[[item[0]]].copy()), item[1],
        ),
        max_workers=min(jobs, len(runs)),
        stop_scheduling_on_failure=False,
    )
    if failures:
        details = '; '.join('{}: {}'.format(item[1], error) for item, error in failures)
        raise_task_failures(failures, 'Read prefetch failed: {}'.format(details))


def stage_prefetched_fastqs(paths, sra_stat, args, start, end):
    remove_raw_fastq_artifacts(sra_stat=sra_stat)
    for source in paths:
        dest = os.path.join(sra_stat['getfastq_sra_dir'], os.path.basename(source))
        if is_full_requested_spot_range(sra_stat, start, end):
            with atomic_output_path(dest) as temporary:
                shutil.copyfile(source, temporary)
        else:
            run_seqkit_range_command(source, dest, start, end, args, 'Prefetched FASTQ spot-range trim with seqkit')
    return RunFileState(work_dir=sra_stat['getfastq_sra_dir'])


def check_getfastq_dependency(args):
    obsolete_pfd = getattr(args, 'obsolete_pfd', getattr(args, 'pfd', None))
    obsolete_pfd_exe = getattr(args, 'obsolete_pfd_exe', getattr(args, 'pfd_exe', None))
    obsolete_fastq_dump_exe = getattr(args, 'obsolete_fastq_dump_exe', getattr(args, 'fastq_dump_exe', None))
    if obsolete_pfd is not None:
        sys.stderr.write('--pfd is obsolete and ignored. fasterq-dump is always used for extraction.\n')
    if obsolete_pfd_exe:
        sys.stderr.write('--pfd_exe is obsolete and ignored.\n')
    if obsolete_fastq_dump_exe:
        sys.stderr.write('--fastq_dump_exe is obsolete and ignored.\n')

    probe_timeout_seconds = resolve_getfastq_dependency_probe_timeout_seconds(args)

    def probe_command(command, label):
        out, _stdout_txt, _stderr_txt = probe_dependency_command(
            command=command,
            label=label,
            runner=subprocess.run,
            timeout_seconds=probe_timeout_seconds,
        )
        return out

    if getattr(args, '_requires_sra_toolkit', True):
        fasterq_dump_exe = getattr(args, 'fasterq_dump_exe', 'fasterq-dump')
        fasterq_version = probe_command([fasterq_dump_exe, '--version'], 'fasterq-dump')
        ensure_supported_fasterq_dump_version(
            version_stdout_txt=fasterq_version.stdout.decode('utf8', errors='replace'),
            version_stderr_txt=fasterq_version.stderr.decode('utf8', errors='replace'),
            executable_name=fasterq_dump_exe,
        )
        fasterq_help = probe_command([fasterq_dump_exe, '-h'], 'fasterq-dump')
        help_stdout_txt = fasterq_help.stdout.decode('utf8', errors='replace')
        help_stderr_txt = fasterq_help.stderr.decode('utf8', errors='replace')
        setattr(
            args,
            '_fasterq_supports_spot_range',
            detect_fasterq_spot_range_support(help_stdout_txt=help_stdout_txt, help_stderr_txt=help_stderr_txt),
        )
    seqkit_exe = resolve_seqkit_exe(args)
    probe_command([seqkit_exe, '--help'], 'seqkit')
    if bool(getattr(args, 'fastp', False)):
        fastp_exe = getattr(args, 'fastp_exe', 'fastp')
        probe_command([fastp_exe, '--help'], 'fastp')
    if is_rrna_filter_enabled(args):
        ensure_shared_download_dir_exists(resolve_shared_download_dir(args))
        mmseqs_exe = resolve_mmseqs_exe(args)
        probe_command([mmseqs_exe, '--help'], 'mmseqs')
        started_at = time.perf_counter()
        ensure_mmseqs_rrna_reference_db_exists(args)
        print_stage_duration('ensuring MMseqs rRNA DB', time.perf_counter() - started_at)
    if is_contam_filter_enabled(args):
        mmseqs_exe = resolve_mmseqs_exe(args)
        probe_command([mmseqs_exe, '--help'], 'mmseqs')
        started_at = time.perf_counter()
        ensure_mmseqs_contam_taxonomy_db_exists(args)
        print_stage_duration('ensuring MMseqs contaminant DB', time.perf_counter() - started_at)
    return None

def remove_sra_path(path_downloaded_sra):
    if not os.path.lexists(path_downloaded_sra):
        return
    print('Removing cached SRA object before retry: {}'.format(path_downloaded_sra))
    if os.path.isdir(path_downloaded_sra) and (not os.path.islink(path_downloaded_sra)):
        shutil.rmtree(path_downloaded_sra)
    else:
        os.remove(path_downloaded_sra)

def should_print_getfastq_command_output(args):
    dump_print = getattr(args, 'dump_print', None)
    if dump_print is not None:
        return dump_print
    legacy_dump_print = getattr(args, 'pfd_print', None)
    if legacy_dump_print is not None:
        return legacy_dump_print
    return True

def resolve_seqkit_exe(args):
    seqkit_exe = getattr(args, 'seqkit_exe', 'seqkit')
    if seqkit_exe is None:
        return 'seqkit'
    seqkit_exe = str(seqkit_exe).strip()
    if seqkit_exe == '':
        return 'seqkit'
    return seqkit_exe

def resolve_seqkit_threads(args):
    try:
        seqkit_threads = int(getattr(args, 'threads', 1))
    except (TypeError, ValueError):
        seqkit_threads = 1
    return max(1, seqkit_threads)

def normalize_seqkit_threads(seqkit_threads):
    try:
        normalized_threads = int(seqkit_threads)
    except (TypeError, ValueError):
        normalized_threads = 1
    return max(1, normalized_threads)

def run_seqkit_seq_command(input_paths, output_path, args, command_label, seqkit_threads=None):
    if len(input_paths) == 0:
        raise ValueError('No input FASTQ path was provided for {}.'.format(command_label))
    seqkit_exe = resolve_seqkit_exe(args)
    if seqkit_threads is None:
        seqkit_threads = resolve_seqkit_threads(args)
    seqkit_threads = normalize_seqkit_threads(seqkit_threads)
    command = [seqkit_exe, 'seq', '-j', str(seqkit_threads), '-w', '0', '-o', output_path] + list(input_paths)
    out, _stdout_txt, _stderr_txt = run_checked_command(
        command=command,
        runner=subprocess.run,
        timeout_seconds=resolve_getfastq_tool_timeout_seconds(args),
        print_command=True,
        print_output=should_print_getfastq_command_output(args),
        stdout_label='{} stdout:'.format(command_label),
        stderr_label='{} stderr:'.format(command_label),
        failure_message='{} failed.'.format(command_label),
    )
    return out

def run_seqkit_range_command(input_path, output_path, start, end, args, command_label, seqkit_threads=None):
    if not os.path.exists(input_path):
        raise FileNotFoundError('FASTQ input not found: {}'.format(input_path))
    if not os.path.isfile(input_path):
        raise IsADirectoryError('FASTQ input path exists but is not a file: {}'.format(input_path))
    if os.path.exists(output_path) and (not os.path.isfile(output_path)):
        raise IsADirectoryError('FASTQ output path exists but is not a file: {}'.format(output_path))
    if os.path.exists(output_path):
        os.remove(output_path)
    seqkit_exe = resolve_seqkit_exe(args)
    if seqkit_threads is None:
        seqkit_threads = resolve_seqkit_threads(args)
    seqkit_threads = normalize_seqkit_threads(seqkit_threads)
    command = [
        seqkit_exe, 'range',
        '-j', str(seqkit_threads),
        '-r', '{}:{}'.format(int(start), int(end)),
        '-w', '0',
        '-o', output_path,
        input_path,
    ]
    out, _stdout_txt, _stderr_txt = run_checked_command(
        command=command,
        runner=subprocess.run,
        timeout_seconds=resolve_getfastq_tool_timeout_seconds(args),
        print_command=True,
        print_output=should_print_getfastq_command_output(args),
        stdout_label='{} stdout:'.format(command_label),
        stderr_label='{} stderr:'.format(command_label),
        failure_message='{} failed.'.format(command_label),
    )
    return out

def run_seqkit_replace_command(input_path, output_path, suffix, args, command_label, seqkit_threads=None):
    if not os.path.exists(input_path):
        raise FileNotFoundError('FASTQ input not found: {}'.format(input_path))
    if not os.path.isfile(input_path):
        raise IsADirectoryError('FASTQ input path exists but is not a file: {}'.format(input_path))
    if os.path.exists(output_path) and (not os.path.isfile(output_path)):
        raise IsADirectoryError('FASTQ output path exists but is not a file: {}'.format(output_path))
    if os.path.exists(output_path):
        os.remove(output_path)
    seqkit_exe = resolve_seqkit_exe(args)
    if seqkit_threads is None:
        seqkit_threads = resolve_seqkit_threads(args)
    seqkit_threads = normalize_seqkit_threads(seqkit_threads)
    # Match either the expected suffix or a read ID without a mate suffix.
    # Leave an opposite suffix visible to the paired FASTQ validator.
    unsuffixed = r'[12]|\S*(?:[^\s12]|[^/\s][12])'
    pattern = rf'^(?:(\S+){re.escape(str(suffix))}|({unsuffixed}))(?:\s.*)?$'
    command = [
        seqkit_exe, 'replace',
        '-j', str(seqkit_threads),
        '-w', '0',
        '-p', pattern,
        '-r', '$1$2' + str(suffix),
        '-o', output_path,
        input_path,
    ]
    out, _stdout_txt, _stderr_txt = run_checked_command(
        command=command,
        runner=subprocess.run,
        timeout_seconds=resolve_getfastq_tool_timeout_seconds(args),
        print_command=True,
        print_output=should_print_getfastq_command_output(args),
        stdout_label='{} stdout:'.format(command_label),
        stderr_label='{} stderr:'.format(command_label),
        failure_message='{} failed.'.format(command_label),
    )
    return out


def rewrite_fastq_headers_python(input_path, output_path, suffix):
    if not os.path.exists(input_path):
        raise FileNotFoundError('FASTQ input not found: {}'.format(input_path))
    if not os.path.isfile(input_path):
        raise IsADirectoryError('FASTQ input path exists but is not a file: {}'.format(input_path))
    if os.path.exists(output_path) and (not os.path.isfile(output_path)):
        raise IsADirectoryError('FASTQ output path exists but is not a file: {}'.format(output_path))
    tmp_path = output_path + '.pyrewritetmp.{}'.format(time.time_ns())
    if os.path.exists(output_path):
        os.remove(output_path)
    input_open = gzip.open if str(input_path).endswith('.gz') else open
    suffix_bytes = str(suffix).encode('utf-8')
    try:
        with input_open(input_path, 'rb') as fin, gzip.open(tmp_path, 'wb') as fout:
            while True:
                line1 = fin.readline()
                if line1 == b'':
                    break
                line2 = fin.readline()
                line3 = fin.readline()
                line4 = fin.readline()
                if (line2 == b'') or (line3 == b'') or (line4 == b''):
                    raise ValueError('Malformed FASTQ (record truncated): {}'.format(input_path))
                if not line1.startswith(b'@'):
                    raise ValueError('Malformed FASTQ header: {}'.format(input_path))
                if not line3.startswith(b'+'):
                    raise ValueError('Malformed FASTQ separator: {}'.format(input_path))
                read_name = line1[1:].strip().split()[0]
                if not read_name.endswith((b'/1', b'/2')):
                    read_name += suffix_bytes
                fout.write(b'@' + read_name + b'\n')
                fout.write(line2)
                fout.write(line3)
                fout.write(line4)
    except Exception:
        if os.path.exists(tmp_path):
            os.remove(tmp_path)
        raise
    os.replace(tmp_path, output_path)


def scan_fastq_records_and_bases_with_seqkit_batch(path_fastq_paths, args, seqkit_threads=None):
    if path_fastq_paths is None:
        return {}
    deduplicated_paths = []
    seen = set()
    for path_fastq in path_fastq_paths:
        if path_fastq is None:
            continue
        abs_path = os.path.abspath(path_fastq)
        if abs_path in seen:
            continue
        seen.add(abs_path)
        deduplicated_paths.append(path_fastq)
    if len(deduplicated_paths) == 0:
        return {}
    seqkit_exe = resolve_seqkit_exe(args)
    if seqkit_threads is None:
        seqkit_threads = resolve_seqkit_threads(args)
    seqkit_threads = normalize_seqkit_threads(seqkit_threads)
    command = [
        seqkit_exe, 'stats',
        '-T',
        '-a',
        '-j', str(seqkit_threads),
    ] + list(deduplicated_paths)
    out, stdout_txt, stderr_txt = run_checked_command(
        command=command,
        runner=subprocess.run,
        timeout_seconds=resolve_getfastq_tool_timeout_seconds(args),
        print_command=True,
        print_output=should_print_getfastq_command_output(args),
        stdout_label='FASTQ stats scan with seqkit stdout:',
        stderr_label='FASTQ stats scan with seqkit stderr:',
        failure_message=lambda result, _stdout, stderr, _command_txt: (
            'FASTQ stats scan with seqkit failed (exit code {}): {}'.format(result.returncode, stderr)
        ),
    )
    return map_seqkit_stats_rows(
        stdout_txt=stdout_txt,
        requested_paths=deduplicated_paths,
        row_parser=_parse_seqkit_stats_row_records_and_bases,
        missing_message='seqkit stats output did not include all requested FASTQ files: {}',
    )

def compress_fastq_with_seqkit(
    path_fastq,
    path_fastq_gz,
    args,
    command_label='FASTQ compression with seqkit',
    seqkit_threads=None,
):
    if not os.path.exists(path_fastq):
        raise FileNotFoundError('FASTQ input not found: {}'.format(path_fastq))
    if not os.path.isfile(path_fastq):
        raise IsADirectoryError('FASTQ input path exists but is not a file: {}'.format(path_fastq))
    if os.path.exists(path_fastq_gz) and (not os.path.isfile(path_fastq_gz)):
        raise IsADirectoryError('FASTQ output path exists but is not a file: {}'.format(path_fastq_gz))
    if os.path.exists(path_fastq_gz):
        os.remove(path_fastq_gz)
    run_seqkit_seq_command(
        input_paths=[path_fastq],
        output_path=path_fastq_gz,
        args=args,
        command_label=command_label,
        seqkit_threads=seqkit_threads,
    )
    os.remove(path_fastq)

def count_fastq_records(path_fastq):
    return shared_count_fastq_records(path_fastq, warning_writer=sys.stderr.write)

def count_fastq_records_and_bases(path_fastq):
    return shared_count_fastq_records_and_bases(path_fastq, warning_writer=sys.stderr.write)

def summarize_layout_fastq_records_and_bases(layout, single_path=None, pair1_path=None, pair2_path=None, args=None):
    num_single, bp_single = (0, 0)
    num_pair1, bp_pair1 = (0, 0)
    num_pair2, bp_pair2 = (0, 0)
    if args is not None:
        try:
            paths = [single_path, pair1_path, pair2_path]
            stats_by_path = scan_fastq_records_and_bases_with_seqkit_batch(
                path_fastq_paths=paths,
                args=args,
            )
            if single_path is not None:
                num_single, bp_single = stats_by_path.get(os.path.abspath(single_path), (0, 0))
            if pair1_path is not None:
                num_pair1, bp_pair1 = stats_by_path.get(os.path.abspath(pair1_path), (0, 0))
            if pair2_path is not None:
                num_pair2, bp_pair2 = stats_by_path.get(os.path.abspath(pair2_path), (0, 0))
        except Exception as exc:
            sys.stderr.write('seqkit stats scan failed. Falling back to Python FASTQ parser. {}\n'.format(exc))
            if single_path is not None:
                num_single, bp_single = count_fastq_records_and_bases(single_path)
            if pair1_path is not None:
                num_pair1, bp_pair1 = count_fastq_records_and_bases(pair1_path)
            if pair2_path is not None:
                num_pair2, bp_pair2 = count_fastq_records_and_bases(pair2_path)
    else:
        if single_path is not None:
            num_single, bp_single = count_fastq_records_and_bases(single_path)
        if pair1_path is not None:
            num_pair1, bp_pair1 = count_fastq_records_and_bases(pair1_path)
        if pair2_path is not None:
            num_pair2, bp_pair2 = count_fastq_records_and_bases(pair2_path)
    if layout == 'paired':
        num_spots = max(num_pair1, num_pair2)
        bp_total = bp_pair1 + bp_pair2
    else:
        num_spots = num_single
        bp_total = bp_single
    return num_spots, bp_total

def convert_record_count_to_spot_count(record_count, layout):
    normalized_count = max(0, int(record_count))
    if layout == 'paired':
        # fastp reports read counts for each mate separately; downstream spot counts should represent pairs.
        return int((normalized_count + 1) // 2)
    return normalized_count

def is_rrna_filter_enabled(args):
    raw = getattr(args, 'rrna_filter', False)
    if isinstance(raw, str):
        return bool(strtobool(raw))
    return bool(raw)

def resolve_rrna_filter_jobs(args):
    raw_value = getattr(args, 'rrna_filter_jobs', 1)
    if is_auto_parallel_option(raw_value):
        return 1
    try:
        jobs = int(raw_value)
    except (TypeError, ValueError) as exc:
        raise ValueError('--rrna_filter_jobs must be 1, 2, or "auto".') from exc
    if jobs not in (1, 2):
        raise ValueError('--rrna_filter_jobs must be 1, 2, or "auto".')
    return jobs

def is_contam_filter_enabled(args):
    raw = getattr(args, 'contam_filter', False)
    if isinstance(raw, str):
        return bool(strtobool(raw))
    return bool(raw)

def resolve_contam_filter_rank(args):
    raw_rank = getattr(args, 'contam_filter_rank', 'superkingdom')
    if raw_rank is None:
        rank = 'superkingdom'
    else:
        rank = str(raw_rank).strip().lower()
    rank = CONTAM_FILTER_RANK_ALIASES.get(rank, rank)
    if rank not in CONTAM_FILTER_SUPPORTED_RANKS:
        raise ValueError(
            '--contam_filter_rank must be one of: {}. Alias accepted: domain -> superkingdom.'.format(
                ', '.join(CONTAM_FILTER_SUPPORTED_RANKS)
            )
        )
    return rank

def get_contam_filter_metadata_rank_columns(rank_name):
    canonical_rank = CONTAM_FILTER_RANK_ALIASES.get(rank_name, rank_name)
    if canonical_rank == 'superkingdom':
        return ['taxid_superkingdom', 'taxid_domain']
    return ['taxid_' + canonical_rank]

def resolve_filter_order(args):
    raw_order = getattr(args, 'filter_order', 'fastp,rrna,contam')
    if raw_order is None:
        return list(FILTER_ORDER_SUPPORTED_FILTERS)
    order = str(raw_order).strip().lower()
    if order == '':
        return list(FILTER_ORDER_SUPPORTED_FILTERS)
    order_tokens = [token for token in re.split(r'[\s,>]+', order) if token != '']
    if len(order_tokens) == 0:
        return list(FILTER_ORDER_SUPPORTED_FILTERS)
    duplicated_tokens = [token for token in order_tokens if order_tokens.count(token) > 1]
    if len(duplicated_tokens) > 0:
        duplicated_tokens = list(dict.fromkeys(duplicated_tokens))
        raise ValueError(
            '--filter_order contains duplicate filter name(s): {}.'.format(', '.join(duplicated_tokens))
        )
    invalid_tokens = [token for token in order_tokens if token not in FILTER_ORDER_SUPPORTED_FILTERS]
    if len(invalid_tokens) > 0:
        raise ValueError(
            '--filter_order supports only: {}.'.format(', '.join(FILTER_ORDER_SUPPORTED_FILTERS))
        )
    return order_tokens

def get_filter_execution_order(args):
    fastp_enabled = bool(getattr(args, 'fastp', False))
    rrna_enabled = is_rrna_filter_enabled(args)
    contam_enabled = is_contam_filter_enabled(args)
    enabled_filters = []
    if fastp_enabled:
        enabled_filters.append('fastp')
    if rrna_enabled:
        enabled_filters.append('rrna')
    if contam_enabled:
        enabled_filters.append('contam')
    if len(enabled_filters) == 0:
        return []
    requested_order = resolve_filter_order(args)
    requested_set = set(requested_order)
    enabled_set = set(enabled_filters)
    if requested_set == set(FILTER_ORDER_SUPPORTED_FILTERS):
        return [filter_name for filter_name in requested_order if filter_name in enabled_set]
    if requested_set == enabled_set:
        return list(requested_order)
    missing_enabled = [filter_name for filter_name in enabled_filters if filter_name not in requested_set]
    extra_disabled = [filter_name for filter_name in requested_order if filter_name not in enabled_set]
    message = '--filter_order must list either all filters ({}) or exactly the enabled filters ({}).'.format(
        ', '.join(FILTER_ORDER_SUPPORTED_FILTERS),
        ', '.join(enabled_filters),
    )
    if len(missing_enabled) > 0:
        message += ' Missing enabled filter(s): {}.'.format(', '.join(missing_enabled))
    if len(extra_disabled) > 0:
        message += ' Listed but disabled: {}.'.format(', '.join(extra_disabled))
    raise ValueError(message)

def resolve_bp_amalgkit_source_column(args):
    filter_order = get_filter_execution_order(args)
    if len(filter_order) == 0:
        return 'bp_written'
    last_filter = filter_order[-1]
    if last_filter == 'fastp':
        return 'bp_fastp_out'
    if last_filter == 'rrna':
        return 'bp_rrna_out'
    if last_filter == 'contam':
        return 'bp_contam_out'
    raise ValueError('Unknown filter name in execution order: {}'.format(last_filter))

def resolve_shared_download_dir(args):
    return resolve_download_dir(args)

def ensure_shared_download_dir_exists(download_dir):
    if os.path.exists(download_dir) and (not os.path.isdir(download_dir)):
        raise NotADirectoryError('Download path exists but is not a directory: {}'.format(download_dir))
    os.makedirs(download_dir, exist_ok=True)
    return download_dir

def resolve_silva_download_dir(args):
    return os.path.join(resolve_shared_download_dir(args), 'silva')

def resolve_silva_lock_path(args):
    return resolve_download_lock_path(
        args=args,
        lock_name='silva_refs',
        resolve_download_dir_fn=resolve_shared_download_dir,
    )

def resolve_silva_ready_path(args):
    return os.path.join(resolve_silva_download_dir(args), 'silva.ready')

def write_ready_marker(path):
    parent = os.path.dirname(path)
    if parent != '':
        os.makedirs(parent, exist_ok=True)
    with open(path, 'wt') as fout:
        fout.write('ready\n')

def resolve_mmseqs_exe(args):
    raw = getattr(args, 'mmseqs_exe', 'mmseqs')
    if raw is None:
        return 'mmseqs'
    exe = str(raw).strip()
    if exe == '':
        return 'mmseqs'
    return exe


def resolve_mmseqs_dbtype_cache(runtime_context=None):
    if runtime_context is None:
        return None
    cache = getattr(runtime_context, 'mmseqs_dbtype_cache', None)
    if not isinstance(cache, dict):
        raise TypeError('runtime_context.mmseqs_dbtype_cache must be a dict.')
    return cache


def ensure_getfastq_runtime_context(runtime_context=None):
    if runtime_context is None:
        return GetfastqRuntimeContext()
    if not isinstance(runtime_context, GetfastqRuntimeContext):
        raise TypeError('runtime_context must be a GetfastqRuntimeContext instance.')
    return runtime_context


def resolve_mmseqs_dbtype(args, target_db, runtime_context=None):
    if target_db is None:
        return ''
    target_db = str(target_db).strip()
    if target_db == '':
        return ''
    cache = resolve_mmseqs_dbtype_cache(runtime_context=runtime_context)
    if (cache is not None) and (target_db in cache):
        return cache[target_db]
    mmseqs_exe = resolve_mmseqs_exe(args)
    out, stdout_txt, stderr_txt = run_checked_command(
        command=[mmseqs_exe, 'dbtype', target_db],
        runner=subprocess.run,
        timeout_seconds=resolve_getfastq_tool_timeout_seconds(args),
        print_command=False,
        print_output=False,
        failure_message=lambda result, _stdout, stderr, _command_txt: (
            'mmseqs dbtype failed (exit code {}) for DB {}: {}'.format(
                result.returncode,
                target_db,
                stderr,
            )
        ),
    )
    _ = out
    dbtype_txt = stdout_txt.strip().lower()
    if cache is not None:
        cache[target_db] = dbtype_txt
    return dbtype_txt


def resolve_mmseqs_easy_taxonomy_search_type(args, target_db, runtime_context=None):
    dbtype_txt = resolve_mmseqs_dbtype(args=args, target_db=target_db, runtime_context=runtime_context)
    if 'nucleotide' in dbtype_txt:
        return '3'
    return None

def resolve_contam_filter_db_name(args):
    raw = getattr(args, 'contam_filter_db_name', CONTAM_FILTER_DEFAULT_DB_NAME)
    if raw is None:
        return CONTAM_FILTER_DEFAULT_DB_NAME
    db_name = str(raw).strip()
    if db_name == '':
        return CONTAM_FILTER_DEFAULT_DB_NAME
    return db_name

def resolve_contam_filter_db_path(args):
    raw = getattr(args, 'contam_filter_db', 'inferred')
    if raw is None:
        raw = 'inferred'
    normalized = str(raw).strip()
    if normalized.lower() in ['', 'inferred']:
        db_name = resolve_contam_filter_db_name(args).replace('/', '_')
        return os.path.join(resolve_shared_download_dir(args), 'mmseqs2', '{}_DB'.format(db_name))
    return os.path.realpath(normalized)

def ensure_contam_filter_db_parent_dir_exists(db_path):
    parent = os.path.dirname(db_path)
    if parent == '':
        parent = '.'
    if os.path.exists(parent) and (not os.path.isdir(parent)):
        raise NotADirectoryError('MMseqs taxonomy DB parent path exists but is not a directory: {}'.format(parent))
    os.makedirs(parent, exist_ok=True)
    return parent

def resolve_mmseqs_db_ready_path(db_path):
    return db_path + '.ready'

def resolve_mmseqs_db_lock_path(db_path, args=None):
    if args is not None:
        lock_name = 'mmseqs_db_{}'.format(os.path.basename(os.path.realpath(db_path)))
        return resolve_download_lock_path(
            args=args,
            lock_name=lock_name,
            resolve_download_dir_fn=resolve_shared_download_dir,
        )
    return resolve_resource_lock_path(
        resource_path=db_path,
        trim_suffixes=['_DB'],
        lowercase=True,
    )

def ensure_mmseqs_contam_taxonomy_db_exists(args):
    db_path = resolve_contam_filter_db_path(args)
    dbtype_path = db_path + '.dbtype'
    ready_path = resolve_mmseqs_db_ready_path(db_path)
    if os.path.exists(db_path) and (not os.path.isfile(db_path)):
        raise IsADirectoryError('MMseqs taxonomy DB path exists but is not a file: {}'.format(db_path))
    if os.path.exists(dbtype_path) and (not os.path.isfile(dbtype_path)):
        raise IsADirectoryError('MMseqs taxonomy DB path exists but is not a file: {}'.format(dbtype_path))
    if os.path.exists(db_path) and os.path.exists(dbtype_path) and os.path.exists(ready_path):
        return db_path
    lock_path = resolve_mmseqs_db_lock_path(db_path, args=args)
    with acquire_exclusive_lock(lock_path=lock_path, lock_label='MMseqs taxonomy DB download'):
        if os.path.exists(db_path) and (not os.path.isfile(db_path)):
            raise IsADirectoryError('MMseqs taxonomy DB path exists but is not a file: {}'.format(db_path))
        if os.path.exists(dbtype_path) and (not os.path.isfile(dbtype_path)):
            raise IsADirectoryError('MMseqs taxonomy DB path exists but is not a file: {}'.format(dbtype_path))
        if os.path.exists(db_path) and os.path.exists(dbtype_path) and os.path.exists(ready_path):
            return db_path
        db_dir = ensure_contam_filter_db_parent_dir_exists(db_path=db_path)
        if os.path.exists(db_path) and os.path.exists(dbtype_path) and (not os.path.exists(ready_path)):
            remove_mmseqs_db_artifacts(db_prefix=db_path)
        mmseqs_exe = resolve_mmseqs_exe(args)
        db_name = resolve_contam_filter_db_name(args)
        db_cmd = [
            mmseqs_exe,
            'databases',
            db_name,
            db_path,
            db_dir,
            '--threads',
            str(max(1, int(getattr(args, 'threads', 1)))),
        ]
        run_checked_command(
            command=db_cmd,
            runner=subprocess.run,
        timeout_seconds=resolve_getfastq_tool_timeout_seconds(args),
            print_command=True,
            command_prefix='Downloading MMseqs taxonomy DB with command',
            print_output=should_print_getfastq_command_output(args),
            stdout_label='mmseqs databases stdout:',
            stderr_label='mmseqs databases stderr:',
            failure_message=lambda result, _stdout, stderr, command_txt: (
                'mmseqs databases failed (exit code {}). Command: {}\n{}'.format(
                    result.returncode,
                    command_txt,
                    stderr,
                )
            ),
        )
        if not os.path.exists(db_path):
            raise FileNotFoundError('MMseqs taxonomy DB was not generated: {}'.format(db_path))
        if not os.path.isfile(db_path):
            raise IsADirectoryError('MMseqs taxonomy DB path exists but is not a file: {}'.format(db_path))
        if not os.path.exists(dbtype_path):
            raise FileNotFoundError('MMseqs taxonomy DB was not generated: {}'.format(dbtype_path))
        if not os.path.isfile(dbtype_path):
            raise IsADirectoryError('MMseqs taxonomy DB path exists but is not a file: {}'.format(dbtype_path))
        write_ready_marker(ready_path)
    return db_path

def download_rrna_reference_gz(
    url,
    gz_path,
    label,
    urlretrieve_fn=None,
    checksum_urlopen_fn=None,
    download_timeout_seconds=SRA_DOWNLOAD_TRANSFER_TIMEOUT_SECONDS,
    download_urlopen_fn=None,
):
    use_published_checksum = urlretrieve_fn is None
    if checksum_urlopen_fn is None and use_published_checksum:
        checksum_urlopen_fn = urllib.request.urlopen
    if urllib.parse.urlparse(url).scheme.lower() != 'https':
        raise ValueError('rRNA reference URL must use HTTPS: {}'.format(url))
    tmp_path = gz_path + '.tmp.{}'.format(time.time_ns())
    if os.path.lexists(tmp_path):
        if os.path.isdir(tmp_path) and not os.path.islink(tmp_path):
            raise IsADirectoryError('Temporary rRNA reference download path is a directory: {}'.format(tmp_path))
        os.remove(tmp_path)
    print('Downloading {} reference: {}'.format(label, url), flush=True)
    try:
        if urlretrieve_fn is None:
            download_url_to_regular_file(
                url=url,
                output_path=tmp_path,
                timeout_seconds=download_timeout_seconds,
                urlopen_fn=download_urlopen_fn,
            )
        else:
            urlretrieve_fn(url, tmp_path)
        if os.path.islink(tmp_path) or not os.path.isfile(tmp_path):
            raise OSError('Downloaded rRNA reference is not a regular file: {}'.format(tmp_path))
        if os.path.getsize(tmp_path) <= 0:
            raise ValueError('Downloaded {} reference is empty.'.format(label))
        if checksum_urlopen_fn is not None:
            expected_md5 = read_published_md5(
                checksum_url=url + '.md5',
                expected_filename=os.path.basename(url),
                urlopen_fn=checksum_urlopen_fn,
            )
            actual_md5 = calculate_file_md5(tmp_path)
            if actual_md5 != expected_md5:
                raise ValueError(
                    '{} reference checksum mismatch: expected {}, got {}'.format(
                        label,
                        expected_md5,
                        actual_md5,
                    )
                )
        os.replace(tmp_path, gz_path)
    except BaseException:
        if os.path.lexists(tmp_path) and (os.path.isfile(tmp_path) or os.path.islink(tmp_path)):
            os.remove(tmp_path)
        raise

def expand_rrna_reference_gz(gz_path, fasta_path):
    tmp_path = fasta_path + '.tmp.{}'.format(time.time_ns())
    if os.path.exists(tmp_path):
        if os.path.isdir(tmp_path):
            raise IsADirectoryError('Temporary rRNA reference expansion path is a directory: {}'.format(tmp_path))
        os.remove(tmp_path)
    with gzip.open(gz_path, 'rb') as fin, open(tmp_path, 'wb') as fout:
        shutil.copyfileobj(fin, fout)
    os.replace(tmp_path, fasta_path)

def ensure_rrna_reference_files_exist(args):
    silva_dir = ensure_shared_download_dir_exists(resolve_silva_download_dir(args))
    ready_path = resolve_silva_ready_path(args)
    expected_refs = [
        os.path.join(silva_dir, ref_spec['fasta_filename'])
        for ref_spec in RRNA_REFERENCE_SPECS
    ]
    if all(os.path.isfile(ref_path) for ref_path in expected_refs) and os.path.exists(ready_path):
        return expected_refs
    lock_path = resolve_silva_lock_path(args)
    with acquire_exclusive_lock(lock_path=lock_path, lock_label='rRNA reference download'):
        refs = []
        for ref_spec in RRNA_REFERENCE_SPECS:
            fasta_path = os.path.join(silva_dir, ref_spec['fasta_filename'])
            gz_path = os.path.join(silva_dir, ref_spec['gz_filename'])
            if os.path.exists(fasta_path):
                if not os.path.isfile(fasta_path):
                    raise IsADirectoryError('rRNA reference path exists but is not a file: {}'.format(fasta_path))
                refs.append(fasta_path)
                continue
            if os.path.exists(gz_path) and (not os.path.isfile(gz_path)):
                raise IsADirectoryError('rRNA compressed reference path is not a file: {}'.format(gz_path))
            if not os.path.exists(gz_path):
                download_rrna_reference_gz(
                    url=ref_spec['url'],
                    gz_path=gz_path,
                    label=ref_spec['label'],
                    download_timeout_seconds=resolve_positive_timeout_seconds(
                        args=args,
                        attr_name='sra_download_transfer_timeout_seconds',
                        default_seconds=SRA_DOWNLOAD_TRANSFER_TIMEOUT_SECONDS,
                    ),
                )
            print('Expanding rRNA reference: {}'.format(gz_path), flush=True)
            expand_rrna_reference_gz(gz_path=gz_path, fasta_path=fasta_path)
            refs.append(fasta_path)
        write_ready_marker(ready_path)
        return refs

def resolve_mmseqs_rrna_reference_db_path(args):
    download_dir = resolve_shared_download_dir(args)
    return os.path.join(download_dir, 'mmseqs2', 'SILVA_DB')

def resolve_mmseqs_rrna_index_prefix(db_path):
    return db_path + '.idx'

def resolve_mmseqs_rrna_index_ready_path(db_path):
    return resolve_mmseqs_rrna_index_prefix(db_path) + '.ready'

def resolve_mmseqs_rrna_index_lock_path(db_path, args=None):
    if args is not None:
        return resolve_download_lock_path(
            args=args,
            lock_name='mmseqs_index_{}'.format(
                os.path.basename(resolve_mmseqs_rrna_index_prefix(db_path))
            ),
            resolve_download_dir_fn=resolve_shared_download_dir,
        )
    return resolve_resource_lock_path(
        resource_path=resolve_mmseqs_rrna_index_prefix(db_path),
        lowercase=True,
    )

def resolve_rrna_filter_memory_limit(args):
    raw_value = getattr(args, 'rrna_filter_memory_limit', RRNA_FILTER_DEFAULT_MEMORY_LIMIT)
    if is_auto_parallel_option(raw_value):
        return None
    memory_limit = str(raw_value).strip()
    if re.fullmatch(r'[1-9][0-9]*(?:B|[KMGT])?', memory_limit) is None:
        raise ValueError(
            '--rrna_filter_memory_limit must be "auto" or a positive MMseqs size '
            'with an uppercase B, K, M, G, or T unit, such as 32G.'
        )
    return memory_limit

def resolve_rrna_filter_chunk_spots(args):
    raw_value = getattr(args, 'rrna_filter_chunk_spots', RRNA_FILTER_DEFAULT_CHUNK_SPOTS)
    try:
        chunk_spots = int(raw_value)
    except (TypeError, ValueError) as exc:
        raise ValueError('--rrna_filter_chunk_spots must be an integer > 0.') from exc
    if chunk_spots <= 0:
        raise ValueError('--rrna_filter_chunk_spots must be an integer > 0.')
    return chunk_spots


def resolve_contam_filter_chunk_spots(args):
    raw_value = getattr(args, 'contam_filter_chunk_spots', CONTAM_FILTER_DEFAULT_CHUNK_SPOTS)
    try:
        chunk_spots = int(raw_value)
    except (TypeError, ValueError) as exc:
        raise ValueError('--contam_filter_chunk_spots must be an integer > 0.') from exc
    if chunk_spots <= 0:
        raise ValueError('--contam_filter_chunk_spots must be an integer > 0.')
    return chunk_spots

def resolve_rrna_filter_index_signature(args):
    max_seqs = getattr(args, 'rrna_filter_max_seqs', 'auto')
    memory_limit = resolve_rrna_filter_memory_limit(args)
    if is_auto_parallel_option(max_seqs):
        max_seqs = 'auto'
    else:
        max_seqs = str(int(max_seqs))
    if memory_limit is None:
        memory_limit = 'auto'
    return 'search_type=3\nkmer_score=0\nmax_seqs={}\nsplit_memory_limit={}\n'.format(
        max_seqs,
        memory_limit,
    )

def write_mmseqs_rrna_index_ready_marker(args, db_path):
    ready_path = resolve_mmseqs_rrna_index_ready_path(db_path)
    tmp_path = ready_path + '.tmp.{}'.format(time.time_ns())
    os.makedirs(os.path.dirname(ready_path), exist_ok=True)
    try:
        with open(tmp_path, 'wt') as fout:
            fout.write(resolve_rrna_filter_index_signature(args))
        os.replace(tmp_path, ready_path)
    except BaseException:
        if os.path.lexists(tmp_path):
            os.remove(tmp_path)
        raise

def mmseqs_rrna_index_artifacts_exist(db_path):
    index_prefix = resolve_mmseqs_rrna_index_prefix(db_path)
    dbtype_path = index_prefix + '.dbtype'
    if (not os.path.isfile(dbtype_path)) or (os.path.getsize(dbtype_path) == 0):
        return False
    parent_dir = os.path.dirname(index_prefix)
    base_name = os.path.basename(index_prefix)
    if not os.path.isdir(parent_dir):
        return False
    has_data = False
    has_offsets = False
    with os.scandir(parent_dir) as entries:
        for entry in entries:
            if (not entry.is_file()) or entry.stat().st_size == 0:
                continue
            if (entry.name == base_name) or re.fullmatch(re.escape(base_name) + r'\.[0-9]+', entry.name):
                has_data = True
            if (entry.name == base_name + '.index') or re.fullmatch(
                re.escape(base_name) + r'\.index\.[0-9]+',
                entry.name,
            ):
                has_offsets = True
    return has_data and has_offsets

def mmseqs_rrna_index_is_ready(args, db_path):
    if not mmseqs_rrna_index_artifacts_exist(db_path):
        return False
    ready_path = resolve_mmseqs_rrna_index_ready_path(db_path)
    if not os.path.isfile(ready_path):
        return False
    try:
        with open(ready_path, 'rt') as fin:
            marker = fin.read()
    except OSError:
        return False
    return marker == resolve_rrna_filter_index_signature(args)

def remove_mmseqs_rrna_index_artifacts(db_path):
    remove_mmseqs_db_artifacts(resolve_mmseqs_rrna_index_prefix(db_path))

def ensure_mmseqs_rrna_search_index_exists(args, db_path):
    if not os.path.isfile(db_path):
        raise FileNotFoundError('MMseqs rRNA DB was not found before index creation: {}'.format(db_path))
    if not os.path.isfile(db_path + '.dbtype'):
        raise FileNotFoundError('MMseqs rRNA DB type was not found before index creation: {}'.format(db_path + '.dbtype'))
    if mmseqs_rrna_index_is_ready(args=args, db_path=db_path):
        return db_path

    lock_path = resolve_mmseqs_rrna_index_lock_path(db_path, args=args)
    with acquire_exclusive_lock(lock_path=lock_path, lock_label='MMseqs rRNA search index build'):
        if mmseqs_rrna_index_is_ready(args=args, db_path=db_path):
            return db_path

        remove_mmseqs_rrna_index_artifacts(db_path)
        mmseqs_exe = resolve_mmseqs_exe(args)
        parent_dir = os.path.dirname(db_path)
        tmp_dir = os.path.join(parent_dir, '.{}.createindex.tmp'.format(os.path.basename(db_path)))
        ensure_empty_workdir(tmp_dir)
        command = [
            mmseqs_exe,
            'createindex',
            db_path,
            tmp_dir,
            '--search-type',
            '3',
            '--threads',
            str(max(1, int(getattr(args, 'threads', 1)))),
        ]
        # MMseqs2 createindex uses the correct nucleotide k-mer threshold of 0
        # unless -s is supplied. Passing the search sensitivity here makes it
        # try to derive a protein-style threshold for the nucleotide k-mer
        # size (15), which current MMseqs2 rejects. Search sensitivity still
        # belongs on the subsequent easy-search command.
        command = append_mmseqs_positive_int_option(
            command=command,
            option_name='--max-seqs',
            raw_value=getattr(args, 'rrna_filter_max_seqs', 'auto'),
        )
        memory_limit = resolve_rrna_filter_memory_limit(args)
        if memory_limit is not None:
            command.extend(['--split-memory-limit', memory_limit])
        try:
            run_checked_command(
                command=command,
                runner=subprocess.run,
        timeout_seconds=resolve_getfastq_tool_timeout_seconds(args),
                print_command=True,
                command_prefix='Building MMseqs rRNA search index with command',
                print_output=should_print_getfastq_command_output(args),
                stdout_label='mmseqs createindex stdout:',
                stderr_label='mmseqs createindex stderr:',
                failure_message=lambda result, _stdout, stderr, command_txt: (
                    'mmseqs createindex failed (exit code {}). Command: {}\n{}'.format(
                        result.returncode,
                        command_txt,
                        stderr,
                    )
                ),
            )
            if not mmseqs_rrna_index_artifacts_exist(db_path):
                raise FileNotFoundError(
                    'MMseqs rRNA search index was not generated for DB: {}'.format(db_path)
                )
            write_mmseqs_rrna_index_ready_marker(args=args, db_path=db_path)
        except BaseException:
            remove_mmseqs_rrna_index_artifacts(db_path)
            raise
        finally:
            if os.path.isdir(tmp_dir):
                shutil.rmtree(tmp_dir)
    return db_path

def write_mmseqs_rrna_reference_fasta(rrna_refs, fasta_path):
    tmp_path = fasta_path + '.tmp.{}'.format(time.time_ns())
    if os.path.exists(tmp_path):
        if os.path.isdir(tmp_path):
            raise IsADirectoryError('Temporary MMseqs rRNA FASTA path is a directory: {}'.format(tmp_path))
        os.remove(tmp_path)
    with open(tmp_path, 'wb') as fout:
        for idx, ref_path in enumerate(rrna_refs):
            with open(ref_path, 'rb') as fin:
                shutil.copyfileobj(fin, fout)
            if idx < (len(rrna_refs) - 1):
                fout.write(b'\n')
    os.replace(tmp_path, fasta_path)
    return fasta_path

def remove_mmseqs_db_artifacts(db_prefix):
    db_prefix = os.path.realpath(db_prefix)
    parent_dir = os.path.dirname(db_prefix)
    base_name = os.path.basename(db_prefix)
    if not os.path.isdir(parent_dir):
        return
    with os.scandir(parent_dir) as entries:
        for entry in entries:
            if (entry.name != base_name) and (not entry.name.startswith(base_name + '.')):
                continue
            path = entry.path
            if entry.is_dir():
                shutil.rmtree(path)
            else:
                os.remove(path)

def ensure_mmseqs_rrna_reference_db_exists(args):
    db_path = resolve_mmseqs_rrna_reference_db_path(args)
    db_parent = os.path.dirname(db_path)
    if os.path.exists(db_parent) and (not os.path.isdir(db_parent)):
        raise NotADirectoryError(
            'MMseqs rRNA DB parent path exists but is not a directory: {}'.format(
                db_parent
            )
        )
    os.makedirs(db_parent, exist_ok=True)
    dbtype_path = db_path + '.dbtype'
    ready_path = resolve_mmseqs_db_ready_path(db_path)
    if os.path.exists(db_path) and (not os.path.isfile(db_path)):
        raise IsADirectoryError('MMseqs rRNA DB path exists but is not a file: {}'.format(db_path))
    if os.path.exists(dbtype_path) and (not os.path.isfile(dbtype_path)):
        raise IsADirectoryError('MMseqs rRNA DB path exists but is not a file: {}'.format(dbtype_path))
    if os.path.exists(db_path) and os.path.exists(dbtype_path) and os.path.exists(ready_path):
        return ensure_mmseqs_rrna_search_index_exists(args=args, db_path=db_path)
    lock_path = resolve_mmseqs_db_lock_path(db_path, args=args)
    with acquire_exclusive_lock(lock_path=lock_path, lock_label='MMseqs rRNA DB build'):
        if os.path.exists(db_path) and (not os.path.isfile(db_path)):
            raise IsADirectoryError('MMseqs rRNA DB path exists but is not a file: {}'.format(db_path))
        if os.path.exists(dbtype_path) and (not os.path.isfile(dbtype_path)):
            raise IsADirectoryError('MMseqs rRNA DB path exists but is not a file: {}'.format(dbtype_path))
        if os.path.exists(db_path) and os.path.exists(dbtype_path) and os.path.exists(ready_path):
            return ensure_mmseqs_rrna_search_index_exists(args=args, db_path=db_path)
        if os.path.exists(db_path) and os.path.exists(dbtype_path) and (not os.path.exists(ready_path)):
            remove_mmseqs_db_artifacts(db_prefix=db_path)
        rrna_refs = ensure_rrna_reference_files_exist(args)
        combined_fasta = os.path.join(resolve_silva_download_dir(args), 'silva_refs.fasta')
        write_mmseqs_rrna_reference_fasta(rrna_refs=rrna_refs, fasta_path=combined_fasta)
        remove_mmseqs_db_artifacts(db_prefix=db_path)
        mmseqs_exe = resolve_mmseqs_exe(args)
        command = [mmseqs_exe, 'createdb', combined_fasta, db_path]
        run_checked_command(
            command=command,
            runner=subprocess.run,
        timeout_seconds=resolve_getfastq_tool_timeout_seconds(args),
            print_command=True,
            command_prefix='Building MMseqs rRNA DB with command',
            print_output=should_print_getfastq_command_output(args),
            stdout_label='mmseqs createdb stdout:',
            stderr_label='mmseqs createdb stderr:',
            failure_message=lambda result, _stdout, stderr, command_txt: (
                'mmseqs createdb failed (exit code {}). Command: {}\n{}'.format(
                    result.returncode,
                    command_txt,
                    stderr,
                )
            ),
        )
        if not os.path.exists(db_path):
            raise FileNotFoundError('MMseqs rRNA DB was not generated: {}'.format(db_path))
        if not os.path.isfile(db_path):
            raise IsADirectoryError('MMseqs rRNA DB path exists but is not a file: {}'.format(db_path))
        if not os.path.exists(dbtype_path):
            raise FileNotFoundError('MMseqs rRNA DB was not generated: {}'.format(dbtype_path))
        if not os.path.isfile(dbtype_path):
            raise IsADirectoryError('MMseqs rRNA DB path exists but is not a file: {}'.format(dbtype_path))
        write_ready_marker(ready_path)
    return ensure_mmseqs_rrna_search_index_exists(args=args, db_path=db_path)

def estimate_num_written_spots_from_fastq(sra_stat, files=None, file_state=None):
    work_dir = sra_stat['getfastq_sra_dir']
    sra_id = sra_stat['sra_id']
    run_file_state = _resolve_run_file_state(work_dir=work_dir, files=files, file_state=file_state)
    def detect_fastq_path(prefix):
        for ext in ['.fastq.gz', '.fastq']:
            filename = prefix + ext
            if run_file_state.has(filename):
                return run_file_state.path(filename)
        return None
    single_path = detect_fastq_path(sra_id)
    pair1_path = detect_fastq_path(sra_id + '_1')
    pair2_path = detect_fastq_path(sra_id + '_2')
    num_single = count_fastq_records(single_path) if single_path is not None else 0
    num_pair1 = count_fastq_records(pair1_path) if pair1_path is not None else 0
    num_pair2 = count_fastq_records(pair2_path) if pair2_path is not None else 0
    return max(num_pair1, num_pair2) + num_single

def trim_fastq_by_spot_range(path_fastq, start, end, args=None, compress_to_gz=False):
    if not os.path.exists(path_fastq):
        return 0
    start = max(1, int(start))
    end = max(0, int(end))
    if compress_to_gz:
        if args is None:
            raise ValueError('args is required when compress_to_gz=True.')
        path_fastq_gz = path_fastq + '.gz'
        run_seqkit_range_command(
            input_path=path_fastq,
            output_path=path_fastq_gz,
            start=start,
            end=end,
            args=args,
            command_label='FASTQ spot-range trim/compress with seqkit',
        )
        kept = count_fastq_records(path_fastq_gz)
        os.remove(path_fastq)
        return kept
    tmp_path = path_fastq + '.trimtmp'
    kept = 0
    spot_index = 0
    with open(path_fastq, 'rb') as fin, open(tmp_path, 'wb') as fout:
        while True:
            line1 = fin.readline()
            if line1 == b'':
                break
            line2 = fin.readline()
            line3 = fin.readline()
            line4 = fin.readline()
            if (line2 == b'') or (line3 == b'') or (line4 == b''):
                raise ValueError('Malformed FASTQ (record truncated): {}'.format(path_fastq))
            spot_index += 1
            if spot_index < start:
                continue
            if spot_index > end:
                break
            fout.writelines((line1, line2, line3, line4))
            kept += 1
    os.replace(tmp_path, path_fastq)
    return kept

def trim_fasterq_output_files(
    sra_stat,
    start,
    end,
    files=None,
    file_state=None,
    args=None,
    compress_to_gz=False,
    return_file_state=False,
):
    work_dir = sra_stat['getfastq_sra_dir']
    sra_id = sra_stat['sra_id']
    run_file_state = _resolve_run_file_state(work_dir=work_dir, files=files, file_state=file_state)
    kept_counts = {'': 0, '_1': 0, '_2': 0}
    for suffix in ['', '_1', '_2']:
        filename = sra_id + suffix + '.fastq'
        if not run_file_state.has(filename):
            continue
        path_fastq = run_file_state.path(filename)
        kept_counts[suffix] = trim_fastq_by_spot_range(
            path_fastq=path_fastq,
            start=start,
            end=end,
            args=args,
            compress_to_gz=compress_to_gz,
        )
        if compress_to_gz:
            run_file_state.discard(filename)
            run_file_state.add(filename + '.gz')
    if return_file_state:
        return kept_counts, run_file_state
    return kept_counts

def calculate_written_spots_from_trim_counts(trimmed_counts):
    if not isinstance(trimmed_counts, dict):
        return None
    try:
        num_single = int(trimmed_counts.get('', 0))
        num_pair1 = int(trimmed_counts.get('_1', 0))
        num_pair2 = int(trimmed_counts.get('_2', 0))
    except (TypeError, ValueError):
        return None
    return max(num_pair1, num_pair2) + num_single

def resolve_fasterq_spot_range_support(args):
    raw = getattr(args, '_fasterq_supports_spot_range', None)
    if raw is None:
        return True
    if isinstance(raw, str):
        try:
            return bool(strtobool(raw))
        except Exception:
            return True
    return bool(raw)

def infer_written_spots_from_written_reads(sra_stat, written_reads, run_file_state):
    try:
        written_reads = int(written_reads)
    except (TypeError, ValueError):
        return None
    if written_reads < 0:
        return None
    layout = str(sra_stat.get('layout', '')).strip().lower()
    if layout == 'single':
        return written_reads
    if layout != 'paired':
        return None
    # split-3 paired output can include singleton reads in <run>.fastq, which prevents exact inference.
    singleton_name = sra_stat['sra_id'] + '.fastq'
    if run_file_state.has(singleton_name):
        return None
    if (written_reads % 2) != 0:
        return None
    return int(written_reads / 2)

def is_full_requested_spot_range(sra_stat, start, end):
    total_spot = sra_stat.get('total_spot', None)
    if total_spot is None:
        return False
    return (int(start) <= 1) and (int(end) >= int(total_spot))

def compress_fasterq_output_files(sra_stat, args, files=None, file_state=None, return_file_state=False):
    work_dir = sra_stat['getfastq_sra_dir']
    sra_id = sra_stat['sra_id']
    run_file_state = _resolve_run_file_state(work_dir=work_dir, files=files, file_state=file_state)
    fastq_paths = list()
    fastq_filenames = list()
    for suffix in ['', '_1', '_2']:
        filename = sra_id + suffix + '.fastq'
        if run_file_state.has(filename):
            fastq_paths.append(run_file_state.path(filename))
            fastq_filenames.append(filename)
    if len(fastq_paths) == 0:
        if return_file_state:
            return run_file_state
        return run_file_state.to_set()
    total_seqkit_threads = resolve_seqkit_threads(args)
    worker_count = min(len(fastq_paths), total_seqkit_threads)
    worker_count = max(1, worker_count)
    threads_per_worker = max(1, int(total_seqkit_threads / worker_count))
    if worker_count <= 1:
        for path_fastq in fastq_paths:
            print('Compressing with seqkit: {} -> {}'.format(path_fastq, path_fastq + '.gz'))
            compress_fastq_with_seqkit(
                path_fastq=path_fastq,
                path_fastq_gz=path_fastq + '.gz',
                args=args,
                command_label='FASTQ compression with seqkit',
                seqkit_threads=threads_per_worker,
            )
    else:
        print(
            'Compressing {:,} FASTQ files with seqkit using {:,} parallel worker(s), {:,} thread(s) each.'.format(
                len(fastq_paths),
                worker_count,
                threads_per_worker,
            ),
            flush=True,
        )
        task_indices = list(range(len(fastq_paths)))
        def run_single_compression(task_idx):
            path_fastq = fastq_paths[task_idx]
            print('Compressing with seqkit: {} -> {}'.format(path_fastq, path_fastq + '.gz'))
            compress_fastq_with_seqkit(
                path_fastq=path_fastq,
                path_fastq_gz=path_fastq + '.gz',
                args=args,
                command_label='FASTQ compression with seqkit',
                seqkit_threads=threads_per_worker,
            )
            return path_fastq
        _, failures = run_tasks_with_optional_threads(
            task_items=task_indices,
            task_fn=run_single_compression,
            max_workers=worker_count,
        )
        if failures:
            details = '; '.join(['{}: {}'.format(fastq_paths[idx], exc) for idx, exc in failures])
            raise_task_failures(failures, 'FASTQ compression with seqkit failed for {}/{} file(s). {}'.format(
                len(failures),
                len(fastq_paths),
                details,
            ))
    for filename in fastq_filenames:
        run_file_state.discard(filename)
        run_file_state.add(filename + '.gz')
    if return_file_state:
        return run_file_state
    return run_file_state.to_set()

def normalize_requested_spot_range(start, end):
    start = max(1, int(start))
    end = int(end)
    return start, end


def build_fasterq_dump_command(args, sra_stat, path_downloaded_sra, size_check, start=None, end=None):
    fasterq_dump_exe = getattr(args, 'fasterq_dump_exe', 'fasterq-dump')
    command = [
        fasterq_dump_exe,
        '--split-3',
        '--skip-technical',
        '--min-read-len', str(args.min_read_length),
        '--size-check', str(size_check),
        '-e', str(max(1, args.threads)),
        '-O', sra_stat['getfastq_sra_dir'],
        '-t', sra_stat['getfastq_sra_dir'],
    ]
    disk_limit = getattr(args, 'fasterq_disk_limit', None)
    disk_limit_tmp = getattr(args, 'fasterq_disk_limit_tmp', None)
    if disk_limit:
        command.extend(['--disk-limit', str(disk_limit)])
    if disk_limit_tmp:
        command.extend(['--disk-limit-tmp', str(disk_limit_tmp)])
    if (start is not None) and (end is not None) and (not is_full_requested_spot_range(sra_stat, start, end)):
        normalized_start, normalized_end = normalize_requested_spot_range(start=start, end=end)
        command.extend(['-N', str(normalized_start), '-X', str(normalized_end)])
    command.append(path_downloaded_sra)
    return command


def execute_fasterq_dump_command(fasterq_dump_command, args, prefix='Command'):
    fqd_out, stdout_txt, stderr_txt = run_logged_command(
        command=fasterq_dump_command,
        runner=subprocess.run,
        timeout_seconds=resolve_getfastq_tool_timeout_seconds(args),
        print_command=True,
        command_prefix=prefix,
        print_output=should_print_getfastq_command_output(args),
        stdout_label='fasterq-dump stdout:',
        stderr_label='fasterq-dump stderr:',
    )
    return fqd_out, stdout_txt, stderr_txt


def emit_fasterq_dump_failure_details(fasterq_dump_command, result, stdout_txt, stderr_txt, prefix):
    command_txt = format_command(fasterq_dump_command)
    sys.stderr.write('{} failed with exit code {}: {}\n'.format(prefix, result.returncode, command_txt))
    if stdout_txt.strip() != '':
        sys.stderr.write('fasterq-dump stdout:\n')
        sys.stderr.write(stdout_txt if stdout_txt.endswith('\n') else stdout_txt + '\n')
    if stderr_txt.strip() != '':
        sys.stderr.write('fasterq-dump stderr:\n')
        sys.stderr.write(stderr_txt if stderr_txt.endswith('\n') else stderr_txt + '\n')


def _validate_successful_fasterq_attempt(fqd_out, sra_stat, attempt_label):
    if fqd_out.returncode != 0:
        return False
    try:
        ensure_fasterq_output_files_exist(sra_stat=sra_stat)
    except (FileNotFoundError, ValueError) as exc:
        sys.stderr.write(
            '{} did not produce usable FASTQ output: {}\n'.format(
                attempt_label,
                exc,
            )
        )
        return False
    return True


def run_fasterq_dump_with_retry(fasterq_dump_command, path_downloaded_sra, metadata, sra_stat, args):
    remove_raw_fastq_artifacts(sra_stat=sra_stat)
    fqd_out, stdout_txt, stderr_txt = execute_fasterq_dump_command(fasterq_dump_command, args, prefix='Command')
    if _validate_successful_fasterq_attempt(
        fqd_out=fqd_out,
        sra_stat=sra_stat,
        attempt_label='Command',
    ):
        return fqd_out
    if fqd_out.returncode != 0:
        emit_fasterq_dump_failure_details(
            fasterq_dump_command=fasterq_dump_command,
            result=fqd_out,
            stdout_txt=stdout_txt,
            stderr_txt=stderr_txt,
            prefix='Command',
        )

    if getattr(args, 'read_stage', 'all') == 'process' or sra_stat.get('read_format_locked'):
        raise RuntimeError(
            'fasterq-dump failed for the bound SRA input {}; inspect the error before restarting the run.'.format(
                sra_stat['sra_id'],
            )
        )
    sys.stderr.write("fasterq-dump did not finish safely. Removing the cached SRA file and retrying once.\n")
    remove_raw_fastq_artifacts(sra_stat=sra_stat)
    remove_sra_path(path_downloaded_sra)
    redownload_started_at = time.perf_counter()
    download_sra(metadata=metadata, sra_stat=sra_stat, args=args, work_dir=sra_stat['getfastq_sra_dir'], overwrite=True)
    accumulate_and_print_stage_duration(
        metadata=metadata,
        sra_stat=sra_stat,
        column_name='sec_sra_download',
        elapsed_seconds=(time.perf_counter() - redownload_started_at),
        stage_label='SRA re-download',
    )
    if not os.path.exists(path_downloaded_sra):
        raise RuntimeError('SRA file is unavailable after re-download; original FASTQ fallback is required.')
    fqd_out, stdout_txt, stderr_txt = execute_fasterq_dump_command(fasterq_dump_command, args, prefix='Retry command')
    if _validate_successful_fasterq_attempt(
        fqd_out=fqd_out,
        sra_stat=sra_stat,
        attempt_label='Retry command',
    ):
        return fqd_out
    if fqd_out.returncode != 0:
        emit_fasterq_dump_failure_details(
            fasterq_dump_command=fasterq_dump_command,
            result=fqd_out,
            stdout_txt=stdout_txt,
            stderr_txt=stderr_txt,
            prefix='Retry command',
        )
    remove_raw_fastq_artifacts(sra_stat=sra_stat)
    sys.stderr.write("fasterq-dump did not finish safely after re-download.\n")
    raise RuntimeError('fasterq-dump did not finish safely after re-download.')


def ensure_fasterq_output_files_exist(sra_stat):
    sra_id = sra_stat['sra_id']
    work_dir = sra_stat['getfastq_sra_dir']
    candidate_paths = [
        os.path.join(work_dir, sra_id + '.fastq'),
        os.path.join(work_dir, sra_id + '_1.fastq'),
        os.path.join(work_dir, sra_id + '_2.fastq'),
    ]
    detected = []
    for path in candidate_paths:
        if not os.path.exists(path):
            continue
        if not os.path.isfile(path):
            raise IsADirectoryError('fasterq-dump output path exists but is not a file: {}'.format(path))
        if os.path.getsize(path) <= 0:
            raise ValueError('fasterq-dump output file is empty: {}'.format(path))
        detected.append(path)
    if len(detected) == 0:
        raise FileNotFoundError(
            'fasterq-dump did not generate FASTQ files for {} under {}'.format(sra_id, work_dir)
        )
    return detected


def resolve_written_spots_from_fasterq_output(
    sra_stat,
    start,
    end,
    fqd_out,
    run_file_state,
    args=None,
    compress_trimmed_to_gz=False,
):
    stdout_txt = fqd_out.stdout.decode('utf8', errors='replace')
    stderr_txt = fqd_out.stderr.decode('utf8', errors='replace')
    written_spots = parse_fasterq_dump_written_spots(
        stdout_txt=stdout_txt,
        stderr_txt=stderr_txt,
    )
    if written_spots is not None:
        print('Using fasterq-dump reported spot count: {:,}'.format(written_spots))
        return written_spots, run_file_state
    written_reads = parse_fasterq_dump_written_reads(
        stdout_txt=stdout_txt,
        stderr_txt=stderr_txt,
    )
    if written_reads is not None:
        written_spots = infer_written_spots_from_written_reads(
            sra_stat=sra_stat,
            written_reads=written_reads,
            run_file_state=run_file_state,
        )
        if written_spots is not None:
            txt = 'Using fasterq-dump reported read count to infer spot count: {:,} (reads written: {:,})'
            print(txt.format(written_spots, written_reads))
            return written_spots, run_file_state
        txt = 'fasterq-dump reported reads written ({:,}), but exact spot inference was not possible. '
        txt += 'Falling back to FASTQ record counting.'
        print(txt.format(written_reads))
    else:
        print('fasterq-dump did not report written spots. Falling back to FASTQ record counting.')
    return written_spots, run_file_state


def calculate_requested_spots(start, end):
    normalized_start, normalized_end = normalize_requested_spot_range(start=start, end=end)
    return max(0, (normalized_end - normalized_start + 1))


def format_byte_estimate(num_bytes):
    value = float(max(0, num_bytes))
    for unit in ['B', 'KiB', 'MiB', 'GiB', 'TiB', 'PiB']:
        if (value < 1024.0) or (unit == 'PiB'):
            return '{:.1f} {}'.format(value, unit)
        value /= 1024.0


def estimate_fasterq_full_dump_disk_bytes(sra_stat):
    try:
        total_spots = int(sra_stat.get('total_spot', 0))
        spot_length = int(sra_stat.get('spot_length', 0))
    except (TypeError, ValueError):
        return None
    if (total_spots <= 0) or (spot_length <= 0):
        return None
    # Sequence and quality alone require roughly 2x the biological bases.
    # Keep additional headroom for headers and fasterq-dump's temporary files.
    return int(total_spots * spot_length * 6)


def guard_fasterq_full_dump_disk_space(sra_stat, size_check='on', reason=None):
    estimated_bytes = estimate_fasterq_full_dump_disk_bytes(sra_stat)
    if estimated_bytes is None:
        if normalize_fasterq_size_check(size_check) == 'off':
            raise RuntimeError(
                'Cannot safely run full-run fasterq-dump fallback for {}: disk usage '
                'could not be estimated and fasterq-dump size checking is disabled.'.format(
                    sra_stat['sra_id']
                )
            )
        print(
            'WARNING: Full-run fasterq-dump disk usage could not be estimated from metadata.',
            flush=True,
        )
        return None
    work_dir = sra_stat['getfastq_sra_dir']
    free_bytes = int(shutil.disk_usage(work_dir).free)
    print(
        (reason or 'WARNING: This fasterq-dump lacks spot-range support, so the complete run must be expanded before trimming.')
        + ' Estimated full-run disk requirement: {}; available: {}.'.format(
            format_byte_estimate(estimated_bytes),
            format_byte_estimate(free_bytes),
        ),
        flush=True,
    )
    if free_bytes < estimated_bytes:
        raise OSError(
            'Insufficient disk space for safe full-run fasterq-dump fallback for {}: '
            'estimated {}, available {}. Use a range-capable extractor, an ENA original FASTQ source, '
            'or increase free space.'.format(
                sra_stat['sra_id'],
                format_byte_estimate(estimated_bytes),
                format_byte_estimate(free_bytes),
            )
        )
    return estimated_bytes


def should_compress_fasterq_output_before_filters(args):
    # Keep fasterq-dump output seekable until distributed paired-read sampling
    # has completed. sequence_extraction compresses it immediately afterwards
    # when no ordinary filters are enabled.
    if bool(getattr(args, 'treat_identical_paired_as_single', False)):
        return False
    if sampling.random_sampling(args):
        return False
    filter_order = get_filter_execution_order(args)
    return len(filter_order) == 0


def update_extraction_counts(metadata, ind_sra, written_spots, dumped_spots, spot_length):
    written_spots = max(0, int(written_spots))
    dumped_spots = max(0, int(dumped_spots))
    if written_spots > dumped_spots:
        dumped_spots = written_spots
    rejected_spots = dumped_spots - written_spots
    metadata.df.at[ind_sra, 'num_dumped'] += dumped_spots
    metadata.df.at[ind_sra, 'num_rejected'] += rejected_spots
    metadata.df.at[ind_sra, 'num_written'] += written_spots
    metadata.df.at[ind_sra, 'bp_dumped'] += dumped_spots * spot_length
    metadata.df.at[ind_sra, 'bp_rejected'] += rejected_spots * spot_length
    metadata.df.at[ind_sra, 'bp_written'] += written_spots * spot_length


def run_fasterq_dump(sra_stat, args, metadata, start, end, return_files=False, return_file_state=False):
    started_at = time.perf_counter()
    path_downloaded_sra = os.path.join(sra_stat['getfastq_sra_dir'], sra_stat['sra_id'] + '.sra')
    start, end = normalize_requested_spot_range(start=start, end=end)
    requested_spots = calculate_requested_spots(start=start, end=end)
    if requested_spots <= 0:
        raise ValueError('Requested SRA spot range is empty: start={}, end={}'.format(start, end))
    prefetched_fastqs = []
    processing_prefetch = getattr(args, 'read_stage', 'all') == 'process'
    if processing_prefetch:
        run = sra_stat['sra_id']
        prefetched, identities = read_prefetched_run(args, run, sra_stat=sra_stat)
        check_prefetched_read_format(args, prefetched, run)
        expected = getattr(args, '_prefetched_inputs', {}).get(run)
        if expected is not None and identities != expected:
            raise ValueError('Prefetched reads changed during processing for {}; rerun the process stage.'.format(run))
        if prefetched[0].endswith('.sra'):
            path_downloaded_sra = prefetched[0]
        else:
            prefetched_fastqs = prefetched
    format_selected = sra_stat.get('public_read_format')
    use_original_fastqs = not processing_prefetch and (
        format_selected == 'fastq'
        or (format_selected is None and not os.path.isfile(path_downloaded_sra)
            and sra_stat.get('ena_public_original_fastqs'))
    )
    is_partial_range = not is_full_requested_spot_range(sra_stat=sra_stat, start=start, end=end)
    supports_spot_range = resolve_fasterq_spot_range_support(args)
    trim_after_dump = bool(is_partial_range and (not supports_spot_range))
    raw_size_check = getattr(args, 'fasterq_size_check', True)
    size_check = normalize_fasterq_size_check(raw_size_check)
    command_start = start
    command_end = end
    if trim_after_dump:
        command_start = None
        command_end = None
        txt = 'fasterq-dump spot-range flags (-N/-X) are not supported by this version. '
        txt += 'Dumping full run and trimming FASTQ to requested range.'
        print(txt, flush=True)
    fasterq_dump_command = build_fasterq_dump_command(
        args=args,
        sra_stat=sra_stat,
        path_downloaded_sra=path_downloaded_sra,
        size_check=size_check,
        start=command_start,
        end=command_end,
    )
    print('Total sampled bases:', "{:,}".format(sra_stat['spot_length'] * requested_spots), 'bp')
    run_file_state = None
    if prefetched_fastqs:
        run_file_state = stage_prefetched_fastqs(prefetched_fastqs, sra_stat, args, start, end)
    elif use_original_fastqs:
        run_file_state = download_selected_original_fastqs(sra_stat, args, start, end)
        if run_file_state is None:
            retry_original_fastq_as_sra(metadata, sra_stat, args)
    if run_file_state is None:
        if trim_after_dump:
            guard_fasterq_full_dump_disk_space(sra_stat=sra_stat, size_check=size_check)
        try:
            fqd_out = run_fasterq_dump_with_retry(
                fasterq_dump_command=fasterq_dump_command,
                path_downloaded_sra=path_downloaded_sra,
                metadata=metadata,
                sra_stat=sra_stat,
                args=args,
            )
        except (FileNotFoundError, RuntimeError):
            if processing_prefetch or use_original_fastqs or not read_format_fallback_allowed(args, sra_stat):
                raise
            run_file_state = download_selected_original_fastqs(sra_stat, args, start, end)
            if run_file_state is None:
                raise
        else:
            sra_stat['public_read_format'] = 'sra'
    else:
        sra_stat['public_read_format'] = 'fastq'
    used_original_fastq_fallback = run_file_state is not None
    if used_original_fastq_fallback:
        set_current_intermediate_extension(sra_stat, '.fastq.gz')
        written_spots = None
    else:
        ensure_fasterq_output_files_exist(sra_stat=sra_stat)
        run_file_state = RunFileState(work_dir=sra_stat['getfastq_sra_dir'])
        if trim_after_dump:
            trimmed_counts, run_file_state = trim_fasterq_output_files(
                sra_stat=sra_stat,
                start=start,
                end=end,
                file_state=run_file_state,
                args=args,
                compress_to_gz=False,
                return_file_state=True,
            )
            written_spots = calculate_written_spots_from_trim_counts(trimmed_counts)
            if written_spots is not None:
                print('Using trimmed FASTQ spot count after fallback extraction: {:,}'.format(written_spots))
        else:
            written_spots, run_file_state = resolve_written_spots_from_fasterq_output(
                sra_stat=sra_stat,
                start=start,
                end=end,
                fqd_out=fqd_out,
                run_file_state=run_file_state,
            )
        should_compress = should_compress_fasterq_output_before_filters(args)
        if should_compress:
            updated_file_state = compress_fasterq_output_files(
                sra_stat=sra_stat,
                args=args,
                file_state=run_file_state,
                return_file_state=True,
            )
            if isinstance(updated_file_state, RunFileState):
                run_file_state = updated_file_state
            else:
                run_file_state = RunFileState(work_dir=sra_stat['getfastq_sra_dir'])
            set_current_intermediate_extension(sra_stat, '.fastq.gz')
        else:
            print('Skipping seqkit compression after fasterq-dump until sampling or filtering completes.')
            set_current_intermediate_extension(sra_stat, '.fastq')
    if written_spots is None:
        written_spots = estimate_num_written_spots_from_fastq(sra_stat, file_state=run_file_state)
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    update_extraction_counts(
        metadata=metadata,
        ind_sra=ind_sra,
        written_spots=written_spots,
        dumped_spots=requested_spots,
        spot_length=sra_stat['spot_length'],
    )
    sra_stat = detect_layout_from_file(sra_stat, files=run_file_state.files)
    updated_file_state = remove_unpaired_files(sra_stat, file_state=run_file_state, return_file_state=True)
    if isinstance(updated_file_state, RunFileState):
        run_file_state = updated_file_state
    metadata.df.at[ind_sra,'layout_amalgkit'] = sra_stat['layout']
    metadata = accumulate_and_print_stage_duration(
        metadata=metadata,
        sra_stat=sra_stat,
        column_name='sec_fasterq_dump',
        elapsed_seconds=(time.perf_counter() - started_at),
        stage_label='fasterq-dump',
    )
    if return_file_state:
        return metadata, sra_stat, run_file_state
    if return_files:
        return metadata, sra_stat, run_file_state.to_set()
    return metadata,sra_stat

def normalize_fasterq_size_check(raw_size_check):
    if isinstance(raw_size_check, str):
        normalized_size_check = raw_size_check.strip().lower()
        if normalized_size_check in {'on', 'off', 'only'}:
            return normalized_size_check
        if normalized_size_check in {'yes', 'y', 'true', '1'}:
            return 'on'
        if normalized_size_check in {'no', 'n', 'false', '0'}:
            return 'off'
        return 'on'
    return 'on' if bool(raw_size_check) else 'off'

def remove_unpaired_files(sra_stat, files=None, file_state=None, return_file_state=False):
    run_file_state = _resolve_run_file_state(
        work_dir=sra_stat['getfastq_sra_dir'],
        files=files,
        file_state=file_state,
    )
    if (sra_stat['layout']=='paired'):
        # Order is important in this list. More downstream should come first.
        extensions = ['.amalgkit.fastq.gz', '.rename.fastq.gz', '.contam-filtered.fastq.gz', '.rrna-filtered.fastq.gz', '.fastp.fastq.gz', '.fastq.gz', '.fastq']
        for ext in extensions:
            single_filename = sra_stat['sra_id'] + ext
            if run_file_state.has(single_filename):
                single_fastq_file = run_file_state.path(single_filename)
                print('Removing 3rd fastq file: {}'.format(single_fastq_file), flush=True)
                os.remove(single_fastq_file)
                run_file_state.discard(single_filename)
    if return_file_state:
        return run_file_state
    return run_file_state.to_set()

def _mmap_fastq_line(mapped_file, start):
    if start >= len(mapped_file):
        return None, len(mapped_file)
    end = mapped_file.find(b'\n', start)
    if end < 0:
        return bytes(mapped_file[start:]), len(mapped_file)
    return bytes(mapped_file[start:end + 1]), end + 1


def _sample_mmap_fastq_window(mapped_file, start_offset, max_records):
    if len(mapped_file) == 0:
        return []
    position = max(0, min(int(start_offset), len(mapped_file) - 1))
    if position > 0:
        newline = mapped_file.find(b'\n', position)
        if newline < 0:
            return []
        position = newline + 1
    records = []
    candidate_limit = max(100, int(max_records) * 20)
    candidates_checked = 0
    while (position < len(mapped_file)) and (len(records) < max_records):
        candidates_checked += 1
        if candidates_checked > candidate_limit:
            break
        line1, next_position = _mmap_fastq_line(mapped_file, position)
        line2, after_line2 = _mmap_fastq_line(mapped_file, next_position)
        line3, after_line3 = _mmap_fastq_line(mapped_file, after_line2)
        line4, after_line4 = _mmap_fastq_line(mapped_file, after_line3)
        if any(line is None for line in (line1, line2, line3, line4)):
            break
        if line1.startswith(b'@') and line3.startswith(b'+'):
            read_id = parse_fastq_header_read_id(line1)
            read_core = normalize_paired_read_core(read_id)
            if read_core != '':
                records.append((read_core, line2.rstrip(b'\r\n')))
            position = after_line4
            continue
        position = next_position
    return records


def _distributed_mmap_paired_sample(read1_path, read2_path, sample_size):
    sampled_pairs = []
    sampled_cores = set()
    windows_used = 0
    with open(read1_path, 'rb') as read1, open(read2_path, 'rb') as read2:
        if (os.path.getsize(read1_path) == 0) or (os.path.getsize(read2_path) == 0):
            return sampled_pairs, windows_used
        with mmap.mmap(read1.fileno(), 0, access=mmap.ACCESS_READ) as mapped1, mmap.mmap(
            read2.fileno(), 0, access=mmap.ACCESS_READ
        ) as mapped2:
            window_count = min(IDENTICAL_PAIRED_SAMPLE_WINDOWS, max(1, int(sample_size)))
            per_window = max(1, int(numpy.ceil(float(sample_size) / float(window_count))))
            candidate_records = max(per_window + 32, per_window * 8)
            for window_index in range(window_count):
                if window_count == 1:
                    fraction = 0.0
                else:
                    fraction = 0.98 * window_index / (window_count - 1)
                records1 = _sample_mmap_fastq_window(
                    mapped_file=mapped1,
                    start_offset=int(len(mapped1) * fraction),
                    max_records=candidate_records,
                )
                records2 = _sample_mmap_fastq_window(
                    mapped_file=mapped2,
                    start_offset=int(len(mapped2) * fraction),
                    max_records=candidate_records,
                )
                sequences2 = dict(records2)
                added_in_window = 0
                for read_core, seq1 in records1:
                    if read_core in sampled_cores or read_core not in sequences2:
                        continue
                    sampled_pairs.append((seq1, sequences2[read_core]))
                    sampled_cores.add(read_core)
                    added_in_window += 1
                    if (len(sampled_pairs) >= sample_size) or (added_in_window >= per_window):
                        break
                if added_in_window > 0:
                    windows_used += 1
                if len(sampled_pairs) >= sample_size:
                    break

            # Small inputs cause windows to overlap. Fill any remaining sample
            # slots from the beginning while retaining the distributed records
            # already selected above.
            if len(sampled_pairs) < sample_size:
                fill_limit = max(sample_size * 4, sample_size + 128)
                records1 = _sample_mmap_fastq_window(mapped1, 0, fill_limit)
                records2 = dict(_sample_mmap_fastq_window(mapped2, 0, fill_limit))
                for read_core, seq1 in records1:
                    if read_core in sampled_cores or read_core not in records2:
                        continue
                    sampled_pairs.append((seq1, records2[read_core]))
                    sampled_cores.add(read_core)
                    if len(sampled_pairs) >= sample_size:
                        break
    return sampled_pairs, windows_used


def _read_fastq_text_block(handle, input_path):
    block = [handle.readline() for _ in range(4)]
    if block[0] == '':
        return None
    if any(line == '' for line in block[1:]):
        raise ValueError('Malformed paired FASTQ (truncated record): {}'.format(input_path))
    if not block[0].startswith('@'):
        raise ValueError('Malformed paired FASTQ (header does not start with @): {}'.format(input_path))
    if not block[2].startswith('+'):
        raise ValueError('Malformed paired FASTQ (separator does not start with +): {}'.format(input_path))
    return block


def _distributed_streaming_paired_sample(read1_path, read2_path, sample_size):
    # Ordinary gzip streams have no general-purpose random-access index.
    # Reservoir sampling still gives a deterministic, file-wide sample with
    # bounded memory; fasterq-dump output is deliberately kept uncompressed so
    # the mmap path above handles the common case without a full scan.
    reservoir = []
    random_generator = random.Random(0)  # noqa: S311 - deterministic sampling, not cryptography
    open_read1 = gzip.open if str(read1_path).endswith('.gz') else open
    open_read2 = gzip.open if str(read2_path).endswith('.gz') else open
    num_records = 0
    with open_read1(read1_path, 'rt') as read1, open_read2(read2_path, 'rt') as read2:
        while True:
            block1 = _read_fastq_text_block(read1, read1_path)
            block2 = _read_fastq_text_block(read2, read2_path)
            if (block1 is None) and (block2 is None):
                break
            if (block1 is None) or (block2 is None):
                raise ValueError('Paired FASTQ files contain different numbers of records.')
            core1 = normalize_paired_read_core(parse_fastq_header_read_id(block1[0]))
            core2 = normalize_paired_read_core(parse_fastq_header_read_id(block2[0]))
            if (core1 == '') or (core1 != core2):
                raise ValueError(
                    'Paired FASTQ mate IDs are out of sync during identity sampling: {} != {}'.format(
                        parse_fastq_header_read_id(block1[0]),
                        parse_fastq_header_read_id(block2[0]),
                    )
                )
            pair = (block1[1].strip().encode('utf-8'), block2[1].strip().encode('utf-8'))
            if num_records < sample_size:
                reservoir.append(pair)
            else:
                replacement_index = random_generator.randrange(num_records + 1)
                if replacement_index < sample_size:
                    reservoir[replacement_index] = pair
            num_records += 1
    return reservoir


def get_identical_paired_ratio(read1_path, read2_path, num_checked_reads=IDENTICAL_PAIRED_CHECKED_READS):
    sample_size = int(num_checked_reads)
    if sample_size <= 0:
        raise ValueError('num_checked_reads must be > 0.')
    is_seekable_plain_fastq = (
        not str(read1_path).endswith('.gz')
        and not str(read2_path).endswith('.gz')
    )
    if is_seekable_plain_fastq:
        sampled_pairs, windows_used = _distributed_mmap_paired_sample(
            read1_path=read1_path,
            read2_path=read2_path,
            sample_size=sample_size,
        )
        print(
            'Distributed paired-read identity sample: {:,} pair(s) from {:,} window(s).'.format(
                len(sampled_pairs),
                windows_used,
            ),
            flush=True,
        )
    else:
        sampled_pairs = _distributed_streaming_paired_sample(
            read1_path=read1_path,
            read2_path=read2_path,
            sample_size=sample_size,
        )
        print(
            'Distributed paired-read identity sample: {:,} pair(s) via deterministic reservoir sampling.'.format(
                len(sampled_pairs)
            ),
            flush=True,
        )
    num_checked = len(sampled_pairs)
    num_identical = sum(seq1 == seq2 for seq1, seq2 in sampled_pairs)
    read_length = len(sampled_pairs[0][0]) if sampled_pairs else 0
    identical_ratio = num_identical / num_checked if num_checked else 0
    return identical_ratio, num_checked, read_length


def finalize_maybe_treat_paired_result(metadata, sra_stat, run_file_state, return_files=False, return_file_state=False):
    if return_file_state:
        return metadata, sra_stat, run_file_state
    if return_files:
        return metadata, sra_stat, run_file_state.to_set()
    return metadata, sra_stat


def resolve_paired_read_paths_for_identical_check(sra_stat, work_dir, run_file_state):
    if sra_stat['layout'] != 'paired':
        return None
    inext = get_or_detect_intermediate_extension(sra_stat, work_dir=work_dir, file_state=run_file_state)
    if inext == 'no_extension_found':
        return None
    read1_name = sra_stat['sra_id'] + '_1' + inext
    read2_name = sra_stat['sra_id'] + '_2' + inext
    if (not run_file_state.has(read1_name)) or (not run_file_state.has(read2_name)):
        return None
    return {
        'inext': inext,
        'read1_name': read1_name,
        'read2_name': read2_name,
        'read1_path': run_file_state.path(read1_name),
        'read2_path': run_file_state.path(read2_name),
    }


def convert_paired_files_to_single(sra_stat, metadata, run_file_state, read_info, identical_ratio, num_checked, read_length):
    txt = 'Read1 and Read2 are nearly identical ({:.2%} of {:,} sampled pairs): {}. '
    txt += 'Treating as single-end reads and removing redundant read2 file.\n'
    sys.stderr.write(txt.format(identical_ratio, num_checked, sra_stat['sra_id']))
    inext = read_info['inext']
    read1_name = read_info['read1_name']
    read2_name = read_info['read2_name']
    read1_path = read_info['read1_path']
    read2_path = read_info['read2_path']
    single_name = sra_stat['sra_id'] + inext
    single_path = run_file_state.path(single_name)
    if run_file_state.has(single_name):
        os.remove(single_path)
        run_file_state.discard(single_name)
    os.rename(read1_path, single_path)
    os.remove(read2_path)
    run_file_state.discard(read1_name)
    run_file_state.discard(read2_name)
    run_file_state.add(single_name)
    sra_stat['layout'] = 'single'
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    if 'layout_amalgkit' in metadata.df.columns:
        metadata.df.at[ind_sra, 'layout_amalgkit'] = 'single'
    if (read_length > 0) and ('spot_length' in metadata.df.columns):
        sra_stat['spot_length'] = read_length
        metadata.df.at[ind_sra, 'spot_length'] = read_length
        if 'spot_length_amalgkit' in metadata.df.columns:
            metadata.df.at[ind_sra, 'spot_length_amalgkit'] = read_length
    set_current_intermediate_extension(sra_stat, inext)


def maybe_treat_paired_as_single(
    sra_stat,
    metadata,
    work_dir,
    threshold=IDENTICAL_PAIRED_RATIO_THRESHOLD,
    num_checked_reads=IDENTICAL_PAIRED_CHECKED_READS,
    allow_conversion=False,
    files=None,
    file_state=None,
    return_files=False,
    return_file_state=False,
):
    run_file_state = _resolve_run_file_state(work_dir=work_dir, files=files, file_state=file_state)
    if not allow_conversion:
        return finalize_maybe_treat_paired_result(
            metadata=metadata,
            sra_stat=sra_stat,
            run_file_state=run_file_state,
            return_files=return_files,
            return_file_state=return_file_state,
        )
    read_info = resolve_paired_read_paths_for_identical_check(
        sra_stat=sra_stat,
        work_dir=work_dir,
        run_file_state=run_file_state,
    )
    if read_info is None:
        return finalize_maybe_treat_paired_result(
            metadata=metadata,
            sra_stat=sra_stat,
            run_file_state=run_file_state,
            return_files=return_files,
            return_file_state=return_file_state,
        )
    identical_ratio, num_checked, read_length = get_identical_paired_ratio(
        read1_path=read_info['read1_path'],
        read2_path=read_info['read2_path'],
        num_checked_reads=num_checked_reads,
    )
    if (num_checked > 0) and (identical_ratio >= threshold):
        convert_paired_files_to_single(
            sra_stat=sra_stat,
            metadata=metadata,
            run_file_state=run_file_state,
            read_info=read_info,
            identical_ratio=identical_ratio,
            num_checked=num_checked,
            read_length=read_length,
        )
    return finalize_maybe_treat_paired_result(
        metadata=metadata,
        sra_stat=sra_stat,
        run_file_state=run_file_state,
        return_files=return_files,
        return_file_state=return_file_state,
    )

def parse_fastp_metrics(stderr_txt):
    duplication_rate = numpy.nan
    insert_size_peak = numpy.nan
    for line in stderr_txt.split('\n'):
        if line.startswith('Duplication rate:'):
            matched = re.search(r'Duplication rate:\s*([0-9.]+)%', line)
            if matched:
                duplication_rate = float(matched.group(1))
        if line.startswith('Insert size peak'):
            matched = re.search(r'Insert size peak.*:\s*([0-9.]+)', line)
            if matched:
                insert_size_peak = float(matched.group(1))
    return duplication_rate, insert_size_peak

def parse_fastp_summary_counts(stderr_txt):
    lines = stderr_txt.split('\n')
    num_in = []
    num_out = []
    bp_in = []
    bp_out = []

    def _parse_total_line(lines, idx, expected_prefix, section_name):
        if idx >= len(lines):
            raise RuntimeError('Unexpected fastp stderr format: missing "{}" in {} section.'.format(expected_prefix, section_name))
        raw = lines[idx].strip()
        if not raw.startswith(expected_prefix):
            raise RuntimeError('Unexpected fastp stderr format: expected "{}" in {} section, got "{}".'.format(
                expected_prefix, section_name, raw
            ))
        value_txt = raw.replace(expected_prefix, '').replace(',', '').strip()
        try:
            return int(value_txt)
        except ValueError as e:
            raise RuntimeError('Unexpected fastp stderr format: non-integer value "{}" for {}.'.format(value_txt, expected_prefix)) from e

    for i, line in enumerate(lines):
        if ' before filtering:' in line:
            num_in.append(_parse_total_line(lines, i + 1, 'total reads:', 'before filtering'))
            bp_in.append(_parse_total_line(lines, i + 2, 'total bases:', 'before filtering'))
        if (' after filtering:' in line) or (' aftering filtering:' in line):
            num_out.append(_parse_total_line(lines, i + 1, 'total reads:', 'after filtering'))
            bp_out.append(_parse_total_line(lines, i + 2, 'total bases:', 'after filtering'))

    return num_in, num_out, bp_in, bp_out

def update_fastp_metrics(metadata, ind_sra, current_num_in, duplication_rate, insert_size_peak):
    previous_num_in = metadata.df.at[ind_sra, 'num_fastp_in']
    total_num_in = previous_num_in + current_num_in
    metric_pairs = [
        ('fastp_duplication_rate', duplication_rate),
        ('fastp_insert_size_peak', insert_size_peak),
    ]
    for metric_key, current_value in metric_pairs:
        if numpy.isnan(current_value):
            continue
        previous_value = metadata.df.at[ind_sra, metric_key]
        if (current_num_in <= 0) or numpy.isnan(previous_value) or (previous_num_in <= 0):
            metadata.df.at[ind_sra, metric_key] = current_value
        else:
            weighted_mean = ((previous_value * previous_num_in) + (current_value * current_num_in)) / total_num_in
            metadata.df.at[ind_sra, metric_key] = weighted_mean

def calculate_filtered_percent(input_bp, output_bp):
    input_bp = _coerce_nonnegative_float(input_bp)
    output_bp = _coerce_nonnegative_float(output_bp)
    if input_bp <= 0.0:
        return numpy.nan
    filtered_bp = max(0.0, input_bp - output_bp)
    return (filtered_bp / input_bp) * 100.0


def write_fastp_stats(sra_stat, metadata, output_dir):
    write_getfastq_stats(sra_stat=sra_stat, metadata=metadata, output_dir=output_dir)


def write_getfastq_stats(sra_stat, metadata, output_dir):
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    row = {'run': sra_stat['sra_id']}
    for col in GETFASTQ_STATS_COLUMNS + GETFASTQ_RESUME_STATS_COLUMNS + sampling.STATS_COLUMNS:
        if col in metadata.df.columns:
            row[col] = metadata.df.at[ind_sra, col]
        else:
            row[col] = numpy.nan
    if is_gsa_row(metadata.df.loc[ind_sra]):
        for col in ('data_source', 'gsa_fastq_files', 'gsa_input_fingerprint', 'total_spots', 'total_bases', 'spot_length', 'read_count_status'):
            row[col] = metadata.df.at[ind_sra, col]
        row['gsa_input_seconds'] = metadata.df.loc[ind_sra].get('gsa_input_seconds', numpy.nan)
        # Identical-mate conversion may change operational spot_length. Input
        # provenance describes the original FASTQ, including both input mates.
        row['spot_length'] = float(row['total_bases']) / float(row['total_spots'])
    row['percent_fastp_filtered'] = calculate_filtered_percent(row.get('bp_fastp_in'), row.get('bp_fastp_out'))
    row['percent_rrna_filtered'] = calculate_filtered_percent(row.get('bp_rrna_in'), row.get('bp_rrna_out'))
    row['percent_contam_filtered'] = calculate_filtered_percent(row.get('bp_contam_in'), row.get('bp_contam_out'))
    out_df = pandas.DataFrame([row])
    out_path = os.path.join(output_dir, 'getfastq_stats.tsv')
    atomic_write_dataframe(out_df, out_path, sep='\t', index=False)


def _detect_zero_output_stage_from_stats(output_dir, sra_id):
    row = read_getfastq_stats_row(output_dir, sra_id)
    if row is None:
        return None
    if (_coerce_nonnegative_float(row.get('bp_contam_in')) > 0) and (_coerce_nonnegative_float(row.get('bp_contam_out')) <= 0):
        return 'contam'
    if (_coerce_nonnegative_float(row.get('bp_rrna_in')) > 0) and (_coerce_nonnegative_float(row.get('bp_rrna_out')) <= 0):
        return 'rrna'
    if (_coerce_nonnegative_float(row.get('bp_fastp_in')) > 0) and (_coerce_nonnegative_float(row.get('bp_fastp_out')) <= 0):
        return 'fastp'
    if (_coerce_nonnegative_float(row.get('bp_written')) <= 0) and (_coerce_nonnegative_float(row.get('num_written')) <= 0):
        return 'fasterq'
    return None


def _remove_generated_output_files(output_dir, output_names, stage_label):
    for output_name in output_names:
        output_path = os.path.join(output_dir, output_name)
        if not os.path.exists(output_path):
            continue
        if not os.path.isfile(output_path):
            raise IsADirectoryError('{} output path exists but is not a file: {}'.format(stage_label, output_path))
        print('{} produced zero retained reads. Removing output file: {}'.format(stage_label, output_path))
        os.remove(output_path)


def resolve_fastp_threads(num_threads):
    if num_threads > 16:
        print('Too many threads for fastp (--threads {}). Only 16 threads will be used.'.format(num_threads))
        return 16
    return num_threads


def parse_fastp_option_args(fastp_option):
    if not fastp_option:
        return []
    try:
        parsed = shlex.split(fastp_option)
    except ValueError as e:
        raise ValueError('Invalid --fastp_option string: {}'.format(fastp_option)) from e
    reserved = {
        '--thread', '-w',
        '--length_required', '-l',
        '--in1', '-i', '--in2', '-I',
        '--out1', '-o', '--out2', '-O',
    }
    reserved_short = {
        token for token in reserved if token.startswith('-') and not token.startswith('--')
    }
    for token in parsed:
        option_token = token.split('=', 1)[0]
        is_attached_short_option = any(
            token.startswith(short_option) and token != short_option
            for short_option in reserved_short
        )
        if option_token in reserved or is_attached_short_option:
            raise ValueError(
                '--fastp_option must not override amalgkit-managed option "{}".'.format(
                    option_token
                )
            )
    return parsed


def build_fastp_io_arguments(sra_stat, output_dir, inext, outext):
    input_names = []
    output_names = []
    io_args = []
    if sra_stat['layout'] == 'single':
        infile = os.path.join(output_dir, sra_stat['sra_id'])
        input_names = [sra_stat['sra_id'] + inext]
        output_names = [sra_stat['sra_id'] + outext]
        io_args = ['--in1', infile + inext, '--out1', infile + outext]
    elif sra_stat['layout'] == 'paired':
        infile1 = os.path.join(output_dir, sra_stat['sra_id'] + '_1')
        infile2 = os.path.join(output_dir, sra_stat['sra_id'] + '_2')
        input_names = [sra_stat['sra_id'] + '_1' + inext, sra_stat['sra_id'] + '_2' + inext]
        output_names = [sra_stat['sra_id'] + '_1' + outext, sra_stat['sra_id'] + '_2' + outext]
        io_args = [
            '--in1', infile1 + inext, '--out1', infile1 + outext,
            '--in2', infile2 + inext, '--out2', infile2 + outext,
        ]
    return io_args, input_names, output_names


def finalize_run_fastp_return(metadata, run_file_state, return_files=False, return_file_state=False):
    if return_file_state:
        return metadata, run_file_state
    if return_files:
        if run_file_state is None:
            return metadata, None
        return metadata, run_file_state.to_set()
    return metadata


def execute_fastp_command(fp_command, fastp_print=False, timeout_seconds=GETFASTQ_TOOL_TIMEOUT_SECONDS):
    fp_out, _stdout_txt, _stderr_txt = run_checked_command(
        command=fp_command,
        runner=subprocess.run,
        timeout_seconds=timeout_seconds,
        print_command=True,
        print_output=fastp_print,
        stdout_label='fastp stdout:',
        stderr_label='fastp stderr:',
        failure_message=lambda result, _stdout, stderr, command_txt: (
            'fastp did not finish safely (exit code {}). Command: {}\n{}'.format(
                result.returncode,
                command_txt,
                stderr,
            )
        ),
    )
    return fp_out


def ensure_fastp_output_files(output_dir, output_names):
    for output_name in output_names:
        output_path = os.path.join(output_dir, output_name)
        if not os.path.exists(output_path):
            raise FileNotFoundError('fastp output file was not generated: {}'.format(output_path))
        if not os.path.isfile(output_path):
            raise IsADirectoryError('fastp output path exists but is not a file: {}'.format(output_path))


def update_metadata_after_fastp(metadata, sra_stat, fp_stderr):
    num_in, num_out, bp_in, bp_out = parse_fastp_summary_counts(fp_stderr)
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    current_num_in = sum(num_in)
    duplication_rate, insert_size_peak = parse_fastp_metrics(fp_stderr)
    update_fastp_metrics(metadata, ind_sra, current_num_in, duplication_rate, insert_size_peak)
    metadata.df.at[ind_sra, 'num_fastp_in'] += sum(num_in)
    metadata.df.at[ind_sra, 'num_fastp_out'] += sum(num_out)
    metadata.df.at[ind_sra, 'bp_fastp_in'] += sum(bp_in)
    metadata.df.at[ind_sra, 'bp_fastp_out'] += sum(bp_out)
    return metadata


def run_fastp(
    sra_stat,
    args,
    output_dir,
    metadata,
    files=None,
    file_state=None,
    return_files=False,
    return_file_state=False,
):
    started_at = time.perf_counter()
    run_file_state = None
    if (files is not None) or isinstance(file_state, RunFileState):
        run_file_state = _resolve_run_file_state(work_dir=output_dir, files=files, file_state=file_state)
    inext = get_or_detect_intermediate_extension(sra_stat, work_dir=output_dir, file_state=run_file_state)
    outext = '.fastp.fastq.gz'
    fastp_thread = resolve_fastp_threads(args.threads)
    fastp_exe = getattr(args, 'fastp_exe', 'fastp')
    fastp_option_args = parse_fastp_option_args(args.fastp_option)
    fp_command = [fastp_exe, '--thread', str(fastp_thread), '--length_required', str(args.min_read_length)] + fastp_option_args
    io_args, input_names, output_names = build_fastp_io_arguments(
        sra_stat=sra_stat,
        output_dir=output_dir,
        inext=inext,
        outext=outext,
    )
    fp_command = fp_command + io_args
    fp_command = [fc for fc in fp_command if fc != '']
    fp_out = execute_fastp_command(
        fp_command,
        fastp_print=args.fastp_print,
        timeout_seconds=resolve_getfastq_tool_timeout_seconds(args),
    )
    ensure_fastp_output_files(output_dir=output_dir, output_names=output_names)
    if run_file_state is not None:
        for output_name in output_names:
            run_file_state.add(output_name)
    if args.remove_tmp:
        remove_intermediate_files(sra_stat, ext=inext, work_dir=output_dir)
        if run_file_state is not None:
            for input_name in input_names:
                run_file_state.discard(input_name)
    fp_stderr = fp_out.stderr.decode('utf8', errors='replace')
    num_in, num_out, bp_in, bp_out = parse_fastp_summary_counts(fp_stderr)
    metadata = update_metadata_after_fastp(metadata, sra_stat, fp_stderr)
    total_num_out = sum(num_out)
    total_bp_out = sum(bp_out)
    if (total_num_out <= 0) and (total_bp_out <= 0):
        _remove_generated_output_files(output_dir, output_names, 'fastp')
        if run_file_state is not None:
            for output_name in output_names:
                run_file_state.discard(output_name)
    metadata = accumulate_and_print_stage_duration(
        metadata=metadata,
        sra_stat=sra_stat,
        column_name='sec_fastp',
        elapsed_seconds=(time.perf_counter() - started_at),
        stage_label='fastp',
    )
    if (total_num_out > 0) or (total_bp_out > 0):
        set_current_intermediate_extension(sra_stat, outext)
    return finalize_run_fastp_return(
        metadata=metadata,
        run_file_state=run_file_state,
        return_files=return_files,
        return_file_state=return_file_state,
    )


def _stage_counts_indicate_no_reads(stage_counts):
    if stage_counts is None:
        return False
    return (
        _coerce_nonnegative_float(stage_counts.get('num_spots')) <= 0
        and _coerce_nonnegative_float(stage_counts.get('bp_total')) <= 0
    )


def _stop_after_zero_output_stage(metadata, sra_stat, stage_name):
    print('No reads remained after {} filtering. Writing getfastq stats and stopping: {}'.format(stage_name, sra_stat['sra_id']))
    write_getfastq_stats(sra_stat=sra_stat, metadata=metadata, output_dir=sra_stat['getfastq_sra_dir'])
    return metadata

def parse_known_fastq_counts(known_counts):
    if known_counts is None:
        return None
    if isinstance(known_counts, dict):
        num_value = known_counts.get('num_spots', known_counts.get('num_records', None))
        bp_value = known_counts.get('bp_total', known_counts.get('num_bases', known_counts.get('bp', None)))
    elif isinstance(known_counts, (tuple, list)) and (len(known_counts) >= 2):
        num_value = known_counts[0]
        bp_value = known_counts[1]
    else:
        raise ValueError('known_input_counts must be a dict or a 2-item tuple/list.')
    if (num_value is None) or (bp_value is None):
        raise ValueError('known_input_counts must include read-count and base-count values.')
    try:
        num_spots = max(0, int(num_value))
        bp_total = max(0, int(bp_value))
    except (TypeError, ValueError) as exc:
        raise ValueError('known_input_counts values must be integer-like.') from exc
    return num_spots, bp_total

def update_metadata_after_rrna_filter(
    metadata,
    sra_stat,
    input_paths,
    output_paths,
    args=None,
    known_input_counts=None,
    known_output_counts=None,
):
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    layout = sra_stat['layout']
    parsed_known_counts = None
    if known_input_counts is not None:
        try:
            parsed_known_counts = parse_known_fastq_counts(known_input_counts)
        except Exception as exc:
            sys.stderr.write(
                'Invalid known_input_counts for rRNA metadata update. Falling back to FASTQ scan. {}\n'.format(exc)
            )
    if parsed_known_counts is not None:
        num_in, bp_in = parsed_known_counts
    else:
        num_in, bp_in = summarize_layout_fastq_records_and_bases(
            layout=layout,
            single_path=input_paths.get(''),
            pair1_path=input_paths.get('_1'),
            pair2_path=input_paths.get('_2'),
            args=args,
        )
    parsed_known_output = None
    if known_output_counts is not None:
        try:
            parsed_known_output = parse_known_fastq_counts(known_output_counts)
        except Exception as exc:
            sys.stderr.write(
                'Invalid known_output_counts for rRNA metadata update. Falling back to FASTQ scan. {}\n'.format(exc)
            )
    if parsed_known_output is not None:
        num_out, bp_out = parsed_known_output
    else:
        num_out, bp_out = summarize_layout_fastq_records_and_bases(
            layout=layout,
            single_path=output_paths.get(''),
            pair1_path=output_paths.get('_1'),
            pair2_path=output_paths.get('_2'),
            args=args,
        )
    metadata.df.at[ind_sra, 'num_rrna_in'] += num_in
    metadata.df.at[ind_sra, 'num_rrna_out'] += num_out
    metadata.df.at[ind_sra, 'bp_rrna_in'] += bp_in
    metadata.df.at[ind_sra, 'bp_rrna_out'] += bp_out
    return metadata

def parse_fastq_header_read_id(header_line):
    if isinstance(header_line, bytes):
        header_txt = header_line.decode('utf8', errors='replace')
    else:
        header_txt = str(header_line)
    header_txt = header_txt.strip()
    if header_txt.startswith('@'):
        header_txt = header_txt[1:]
    if header_txt == '':
        return ''
    return header_txt.split()[0]

def normalize_paired_read_core(read_id):
    read_id = str(read_id).strip()
    if read_id == '':
        return ''
    # Slash mate suffixes are explicit in SRA Toolkit's split FASTQ headers.
    # Dot/underscore/dash suffixes are ambiguous and may be part of a genuine
    # spot or instrument ID (for example, ENA's ``SRR000001.2``).
    for suffix in ['/1', '/2']:
        if read_id.endswith(suffix):
            return read_id[:-len(suffix)]
    return read_id


def parse_paired_fastq_header(header_line):
    if isinstance(header_line, bytes):
        header_txt = header_line.decode('utf8', errors='replace')
    else:
        header_txt = str(header_line)
    header_txt = header_txt.strip()
    if header_txt.startswith('@'):
        header_txt = header_txt[1:]
    fields = header_txt.split()
    if len(fields) == 0:
        return '', None
    read_id = fields[0]
    mate_index = None
    if read_id.endswith('/1'):
        mate_index = 1
    elif read_id.endswith('/2'):
        mate_index = 2
    elif len(fields) > 1:
        # SRA Toolkit preserves a numeric spot name before length=..., in
        # both mate files. A bare 1/2 in that documented header is not a
        # mate indicator; slash suffixes and CASAVA fields remain explicit.
        sra_spot_name = (
            re.fullmatch(r'[SED]RR[0-9]+\.[0-9]+', read_id) is not None
            and fields[1].isdigit()
            and any(re.fullmatch(r'length=[0-9]+', field) for field in fields[2:])
        )
        mate_match = None if sra_spot_name else re.match(r'^([12])(?::|$)', fields[1])
        if mate_match is not None:
            mate_index = int(mate_match.group(1))
    return normalize_paired_read_core(read_id), mate_index


def resolve_taxid_at_rank(taxid, rank_name, ncbi, rank_cache):
    try:
        taxid_int = int(taxid)
    except (TypeError, ValueError):
        return None
    if taxid_int <= 0:
        return None
    if taxid_int in rank_cache:
        return rank_cache[taxid_int]
    resolved_taxid = None
    try:
        lineage = ncbi.get_lineage(taxid_int)
        rank_dict = ncbi.get_rank(lineage)
        for lineage_taxid, lineage_rank in rank_dict.items():
            if lineage_rank == rank_name:
                resolved_taxid = int(lineage_taxid)
                break
    except Exception:
        resolved_taxid = None
    rank_cache[taxid_int] = resolved_taxid
    return resolved_taxid

def parse_mmseqs_lca_mismatched_cores(lca_tsv_path, target_rank, target_rank_taxid, ncbi, rank_cache):
    mismatched_cores = set()
    if not os.path.exists(lca_tsv_path):
        raise FileNotFoundError('MMseqs taxonomy output was not generated: {}'.format(lca_tsv_path))
    if not os.path.isfile(lca_tsv_path):
        raise IsADirectoryError('MMseqs taxonomy output path exists but is not a file: {}'.format(lca_tsv_path))
    with open(lca_tsv_path, 'rt', encoding='utf-8', errors='replace') as fin:
        for line in fin:
            line = line.rstrip('\n')
            if line == '':
                continue
            fields = line.split('\t')
            if len(fields) < 2:
                continue
            read_id = parse_fastq_header_read_id(fields[0])
            if read_id == '':
                continue
            try:
                assigned_taxid = int(str(fields[1]).strip())
            except (TypeError, ValueError):
                continue
            if assigned_taxid <= 0:
                # Keep unclassified reads.
                continue
            assigned_rank_taxid = resolve_taxid_at_rank(
                taxid=assigned_taxid,
                rank_name=target_rank,
                ncbi=ncbi,
                rank_cache=rank_cache,
            )
            if assigned_rank_taxid is None:
                continue
            if assigned_rank_taxid != target_rank_taxid:
                mismatched_cores.add(normalize_paired_read_core(read_id))
    return mismatched_cores

def ensure_empty_workdir(path_dir):
    if os.path.exists(path_dir):
        if os.path.isdir(path_dir):
            shutil.rmtree(path_dir)
        else:
            os.remove(path_dir)
    os.makedirs(path_dir, exist_ok=True)
    return path_dir

def build_mmseqs_query_input(query_root, query_tag, input_path_by_suffix):
    ordered_input_paths = [input_path_by_suffix[suffix] for suffix in sorted(input_path_by_suffix.keys())]
    if len(ordered_input_paths) <= 1:
        return ordered_input_paths[0]
    compressed_flags = {str(path).endswith('.gz') for path in ordered_input_paths}
    if len(compressed_flags) != 1:
        raise ValueError('MMseqs query inputs must be consistently compressed or uncompressed.')
    ext = '.fastq.gz' if compressed_flags.pop() else '.fastq'
    combined_path = os.path.join(query_root, query_tag + '_combined' + ext)
    if os.path.exists(combined_path):
        if not os.path.isfile(combined_path):
            raise IsADirectoryError('MMseqs combined query path exists but is not a file: {}'.format(combined_path))
        os.remove(combined_path)
    for input_path in ordered_input_paths:
        append_file_binary(input_path, combined_path)
    return combined_path


def append_mmseqs_sensitivity_option(command, raw_value):
    if is_auto_parallel_option(raw_value):
        return command
    sensitivity = float(raw_value)
    if sensitivity <= 0.0:
        raise ValueError('MMseqs sensitivity must be > 0.')
    command.extend(['-s', '{:g}'.format(sensitivity)])
    return command


def append_mmseqs_positive_int_option(command, option_name, raw_value):
    if is_auto_parallel_option(raw_value):
        return command
    int_value = int(raw_value)
    if int_value <= 0:
        raise ValueError('MMseqs option {} must be > 0.'.format(option_name))
    command.extend([option_name, str(int_value)])
    return command


def append_mmseqs_memory_limit_option(command, raw_value):
    if is_auto_parallel_option(raw_value):
        return command
    memory_limit = str(raw_value).strip()
    if re.fullmatch(r'[1-9][0-9]*(?:[BKMGT])?', memory_limit) is None:
        raise ValueError(
            'MMseqs --split-memory-limit must be a positive integer byte count with an optional '
            'uppercase B, K, M, G, or T unit '
            '(for example, 32G).'
        )
    command.extend(['--split-memory-limit', memory_limit])
    return command

def run_mmseqs_easy_taxonomy_single_fastq(args, input_path, target_db, result_prefix, tmp_dir, runtime_context=None):
    mmseqs_exe = resolve_mmseqs_exe(args)
    command = [
        mmseqs_exe,
        'easy-taxonomy',
        input_path,
        target_db,
        result_prefix,
        tmp_dir,
        '--threads',
        str(max(1, int(getattr(args, 'threads', 1)))),
        '--orf-filter',
        '0',
    ]
    command = append_mmseqs_sensitivity_option(
        command=command,
        raw_value=getattr(args, 'contam_filter_sensitivity', 'auto'),
    )
    command = append_mmseqs_positive_int_option(
        command=command,
        option_name='--max-seqs',
        raw_value=getattr(args, 'contam_filter_max_seqs', 'auto'),
    )
    search_type = resolve_mmseqs_easy_taxonomy_search_type(
        args=args,
        target_db=target_db,
        runtime_context=runtime_context,
    )
    if search_type is not None:
        command.extend(['--search-type', str(search_type)])
    command.extend(['--report-mode', '2'])
    run_checked_command(
        command=command,
        runner=subprocess.run,
        timeout_seconds=resolve_getfastq_tool_timeout_seconds(args),
        print_command=True,
        print_output=should_print_getfastq_command_output(args),
        stdout_label='mmseqs easy-taxonomy stdout:',
        stderr_label='mmseqs easy-taxonomy stderr:',
        failure_message=lambda result, _stdout, stderr, command_txt: (
            'mmseqs easy-taxonomy failed (exit code {}). Command: {}\n{}'.format(
                result.returncode,
                command_txt,
                stderr,
            )
        ),
    )
    return result_prefix + '_lca.tsv'

def run_mmseqs_easy_search_single_fastq(args, input_path, target_db, result_tsv, tmp_dir):
    ensure_mmseqs_rrna_search_index_exists(args=args, db_path=target_db)
    mmseqs_exe = resolve_mmseqs_exe(args)
    command = [
        mmseqs_exe,
        'easy-search',
        input_path,
        target_db,
        result_tsv,
        tmp_dir,
        '--threads',
        str(max(1, int(getattr(args, 'threads', 1)))),
        '--search-type',
        '3',
        '--format-output',
        'query',
    ]
    command = append_mmseqs_sensitivity_option(
        command=command,
        raw_value=getattr(args, 'rrna_filter_sensitivity', 'auto'),
    )
    command = append_mmseqs_positive_int_option(
        command=command,
        option_name='--max-seqs',
        raw_value=getattr(args, 'rrna_filter_max_seqs', 'auto'),
    )
    command.extend(['--max-accept', '1', '--db-load-mode', '2'])
    memory_limit = resolve_rrna_filter_memory_limit(args)
    if memory_limit is not None:
        command.extend(['--split-memory-limit', memory_limit])
    _result, stdout_txt, stderr_txt = run_checked_command(
        command=command,
        runner=subprocess.run,
        timeout_seconds=resolve_getfastq_tool_timeout_seconds(args),
        print_command=True,
        print_output=should_print_getfastq_command_output(args),
        stdout_label='mmseqs easy-search stdout:',
        stderr_label='mmseqs easy-search stderr:',
        failure_message=lambda result, _stdout, stderr, command_txt: (
            'mmseqs easy-search failed (exit code {}). Command: {}\n{}'.format(
                result.returncode,
                command_txt,
                stderr,
            )
        ),
    )
    diagnostic_output = '{}\n{}'.format(stdout_txt, stderr_txt)
    if re.search(r'(?im)^error:.*\b(?:died|killed)\b', diagnostic_output):
        raise RuntimeError('mmseqs easy-search reported a fatal child-process failure.\n{}'.format(diagnostic_output.strip()))
    if not os.path.exists(result_tsv):
        raise FileNotFoundError('MMseqs rRNA search output was not generated: {}'.format(result_tsv))
    if not os.path.isfile(result_tsv):
        raise IsADirectoryError('MMseqs rRNA search output path is not a file: {}'.format(result_tsv))
    return result_tsv

def parse_mmseqs_search_matched_cores(result_tsv_path):
    matched_cores = set()
    if not os.path.exists(result_tsv_path):
        raise FileNotFoundError('MMseqs rRNA search output was not generated: {}'.format(result_tsv_path))
    if not os.path.isfile(result_tsv_path):
        raise IsADirectoryError('MMseqs search output path exists but is not a file: {}'.format(result_tsv_path))
    with open(result_tsv_path, 'rt', encoding='utf-8', errors='replace') as fin:
        for line in fin:
            line = line.rstrip('\n')
            if line == '':
                continue
            query_id = line.split('\t', 1)[0]
            read_id = parse_fastq_header_read_id(query_id)
            if read_id == '':
                continue
            matched_cores.add(normalize_paired_read_core(read_id))
    return matched_cores

def read_fastq_record(fin, input_path):
    line1 = fin.readline()
    if line1 == b'':
        return None
    line2 = fin.readline()
    line3 = fin.readline()
    line4 = fin.readline()
    if (line2 == b'') or (line3 == b'') or (line4 == b''):
        raise ValueError('Malformed FASTQ (record truncated): {}'.format(input_path))
    if not line1.startswith(b'@'):
        raise ValueError('Malformed FASTQ (header does not start with @): {}'.format(input_path))
    if not line3.startswith(b'+'):
        raise ValueError('Malformed FASTQ (separator does not start with +): {}'.format(input_path))
    return line1, line2, line3, line4

def write_fastq_record(fout, record):
    for line in record:
        fout.write(line)

def write_mmseqs_rrna_query_chunk(input_handles, input_path_by_suffix, chunk_root, chunk_index, chunk_spots):
    os.makedirs(chunk_root, exist_ok=True)
    query_path = os.path.join(chunk_root, 'query_{:06d}.fastq.gz'.format(chunk_index))
    single_end = len(input_handles) == 1
    # Limit scratch growth when retaining both the combined query and replay files.
    compresslevel = 3 if single_end else 6
    chunk_input_path_by_suffix = {
        suffix: query_path if single_end else os.path.join(
            chunk_root, 'input_{:06d}{}.fastq.gz'.format(chunk_index, suffix)
        )
        for suffix in input_handles
    }
    num_spots = 0
    with ExitStack() as stack:
        query_out = stack.enter_context(gzip.open(query_path, 'wb', compresslevel=compresslevel))
        # For single-end data, the search query also serves as the replay file.
        chunk_outputs = {} if single_end else {
            suffix: stack.enter_context(gzip.open(path, 'wb', compresslevel=compresslevel))
            for suffix, path in chunk_input_path_by_suffix.items()
        }
        while num_spots < chunk_spots:
            records = {
                suffix: read_fastq_record(input_handles[suffix], input_path_by_suffix[suffix])
                for suffix in input_handles
            }
            eof_suffixes = [suffix for suffix, record in records.items() if record is None]
            if len(eof_suffixes) == len(records):
                break
            if len(eof_suffixes) > 0:
                raise ValueError(
                    'Paired FASTQ files contain different numbers of records: {}'.format(
                        ', '.join(input_path_by_suffix.values())
                    )
                )
            if len(records) == 2:
                parsed_headers = {
                    suffix: parse_paired_fastq_header(record[0])
                    for suffix, record in records.items()
                }
                read_cores = {
                    suffix: parsed[0]
                    for suffix, parsed in parsed_headers.items()
                }
                wrong_mates = [
                    suffix
                    for suffix, (_core, mate) in parsed_headers.items()
                    if (mate is not None) and (mate != int(suffix[-1]))
                ]
                if (
                    any(core == '' for core in read_cores.values())
                    or (len(set(read_cores.values())) != 1)
                    or wrong_mates
                ):
                    raise ValueError(
                        'Paired FASTQ records are out of sync near spot {:,}: {}'.format(
                            num_spots + 1,
                            ', '.join(
                                '{}={}'.format(
                                    suffix,
                                    parse_fastq_header_read_id(records[suffix][0]),
                                )
                                for suffix in sorted(records)
                            ),
                        )
                    )
            for suffix, record in records.items():
                record_bytes = b''.join(record)
                if not single_end:
                    chunk_outputs[suffix].write(record_bytes)
                query_out.write(record_bytes)
            num_spots += 1
    if num_spots == 0:
        for path in {query_path, *chunk_input_path_by_suffix.values()}:
            if os.path.exists(path):
                os.remove(path)
    return num_spots, query_path, chunk_input_path_by_suffix

def filter_fastq_stream_by_core_set(fin, fout, input_path, remove_cores):
    num_in = 0
    num_out = 0
    bp_in = 0
    bp_out = 0
    while True:
        record = read_fastq_record(fin, input_path)
        if record is None:
            break
        num_in += 1
        seq_len = len(record[1].rstrip(b'\r\n'))
        bp_in += seq_len
        read_id = parse_fastq_header_read_id(record[0])
        read_core = normalize_paired_read_core(read_id)
        if read_core in remove_cores:
            continue
        write_fastq_record(fout, record)
        num_out += 1
        bp_out += seq_len
    return num_in, num_out, bp_in, bp_out

def _open_fastq_binary(path):
    return gzip.open(path, 'rb') if str(path).endswith('.gz') else open(path, 'rb')


def _read_fastq_record(handle, input_path):
    return read_fastq_record(handle, input_path)


def iter_synchronized_mmseqs_query_chunks(
    input_path_by_suffix,
    query_root,
    query_tag,
    chunk_spots,
):
    chunk_spots = int(chunk_spots)
    if chunk_spots <= 0:
        raise ValueError('--rrna_filter_chunk_spots must be > 0.')
    ordered_suffixes = sorted(input_path_by_suffix.keys())
    if len(ordered_suffixes) == 0:
        return
    handles = {
        suffix: _open_fastq_binary(input_path_by_suffix[suffix])
        for suffix in ordered_suffixes
    }
    try:
        chunk_index = 0
        reached_eof = False
        while not reached_eof:
            chunk_index += 1
            chunk_path = os.path.join(
                query_root,
                '{}_chunk_{:06d}.fastq.gz'.format(query_tag, chunk_index),
            )
            spots_written = 0
            with gzip.open(chunk_path, 'wb') as fout:
                while spots_written < chunk_spots:
                    records = {
                        suffix: _read_fastq_record(
                            handles[suffix],
                            input_path_by_suffix[suffix],
                        )
                        for suffix in ordered_suffixes
                    }
                    eof_suffixes = [
                        suffix
                        for suffix, record in records.items()
                        if record is None
                    ]
                    if len(eof_suffixes) == len(ordered_suffixes):
                        reached_eof = True
                        break
                    if len(eof_suffixes) != 0:
                        raise ValueError(
                            'Paired FASTQ files have different record counts: {}'.format(
                                ', '.join(input_path_by_suffix[suffix] for suffix in ordered_suffixes)
                            )
                        )
                    if len(ordered_suffixes) > 1:
                        parsed_headers = {
                            suffix: parse_paired_fastq_header(records[suffix][0])
                            for suffix in ordered_suffixes
                        }
                        read_cores = {
                            suffix: parsed[0]
                            for suffix, parsed in parsed_headers.items()
                        }
                        wrong_mates = [
                            suffix
                            for suffix, (_core, mate) in parsed_headers.items()
                            if (mate is not None) and (mate != int(suffix[-1]))
                        ]
                        if (
                            any(core == '' for core in read_cores.values())
                            or (len(set(read_cores.values())) != 1)
                            or wrong_mates
                        ):
                            raise ValueError(
                                'Paired FASTQ mate IDs are out of sync: {}'.format(
                                    ', '.join(
                                        '{}={}'.format(
                                            suffix,
                                            parse_fastq_header_read_id(
                                                records[suffix][0]
                                            ),
                                        )
                                        for suffix in ordered_suffixes
                                    )
                                )
                            )
                    for suffix in ordered_suffixes:
                        for line in records[suffix]:
                            fout.write(line)
                    spots_written += 1
            if spots_written == 0:
                os.remove(chunk_path)
                break
            yield chunk_path
    finally:
        for handle in handles.values():
            handle.close()

def filter_fastq_by_core_set(input_path, output_path, remove_cores):
    if not os.path.exists(input_path):
        raise FileNotFoundError('Contaminant-filter input FASTQ not found: {}'.format(input_path))
    if not os.path.isfile(input_path):
        raise IsADirectoryError('Contaminant-filter input path exists but is not a file: {}'.format(input_path))
    if os.path.exists(output_path):
        if not os.path.isfile(output_path):
            raise IsADirectoryError('Contaminant-filter output path exists but is not a file: {}'.format(output_path))
        os.remove(output_path)

    input_open = gzip.open if str(input_path).endswith('.gz') else open
    with input_open(input_path, 'rb') as fin, gzip.open(output_path, 'wb') as fout:
        return filter_fastq_stream_by_core_set(
            fin=fin,
            fout=fout,
            input_path=input_path,
            remove_cores=remove_cores,
        )

def run_mmseqs_rrna_filter(
    sra_stat,
    args,
    output_dir,
    metadata,
    files=None,
    file_state=None,
    known_input_counts=None,
    return_files=False,
    return_file_state=False,
):
    if not is_rrna_filter_enabled(args):
        run_file_state = _resolve_run_file_state(work_dir=output_dir, files=files, file_state=file_state)
        return finalize_run_fastp_return(
            metadata=metadata,
            run_file_state=run_file_state,
            return_files=return_files,
            return_file_state=return_file_state,
        )
    started_at = time.perf_counter()
    run_file_state = _resolve_run_file_state(work_dir=output_dir, files=files, file_state=file_state)
    inext = get_or_detect_intermediate_extension(sra_stat, work_dir=output_dir, file_state=run_file_state)
    sra_id = sra_stat['sra_id']
    layout = sra_stat['layout']
    if layout == 'single':
        input_names = [sra_id + inext]
        output_name_by_suffix = {'': sra_id + '.rrna-filtered.fastq.gz'}
    elif layout == 'paired':
        input_names = [sra_id + '_1' + inext, sra_id + '_2' + inext]
        output_name_by_suffix = {
            '_1': sra_id + '_1.rrna-filtered.fastq.gz',
            '_2': sra_id + '_2.rrna-filtered.fastq.gz',
        }
    else:
        raise ValueError('Unsupported library layout for MMseqs rRNA filtering: {}'.format(layout))

    input_path_by_suffix = {}
    if layout == 'single':
        input_name = input_names[0]
        if not run_file_state.has(input_name):
            raise FileNotFoundError('MMseqs rRNA-filter input file not found: {}'.format(run_file_state.path(input_name)))
        input_path_by_suffix[''] = run_file_state.path(input_name)
    else:
        for suffix in ['_1', '_2']:
            input_name = sra_id + suffix + inext
            if not run_file_state.has(input_name):
                raise FileNotFoundError('MMseqs rRNA-filter input file not found: {}'.format(run_file_state.path(input_name)))
            input_path_by_suffix[suffix] = run_file_state.path(input_name)

    target_db = ensure_mmseqs_rrna_reference_db_exists(args)
    mmseqs_root = tempfile.mkdtemp(prefix='mmseqs_rrna_work.', dir=output_dir)
    chunk_spots = resolve_rrna_filter_chunk_spots(args)
    output_path_by_suffix = {
        suffix: os.path.join(output_dir, output_name_by_suffix[suffix])
        for suffix in input_path_by_suffix
    }
    output_tmp_path_by_suffix = {
        suffix: path + '.tmp.{}'.format(time.time_ns())
        for suffix, path in output_path_by_suffix.items()
    }
    counts_by_suffix = {
        suffix: [0, 0, 0, 0]
        for suffix in input_path_by_suffix
    }
    search_elapsed = 0.0
    rewrite_elapsed = 0.0
    chunk_index = 0
    try:
        for output_path in output_path_by_suffix.values():
            if os.path.exists(output_path) and (not os.path.isfile(output_path)):
                raise IsADirectoryError('rRNA-filter output path exists but is not a file: {}'.format(output_path))
        with maybe_acquire_download_semaphore(
            args=args,
            limit_attr='rrna_filter_jobs',
            semaphore_name='rrna_filter',
            lock_label='MMseqs rRNA search',
            resolve_download_dir_fn=resolve_shared_download_dir,
        ):
            with ExitStack() as stack:
                input_handles = {
                    suffix: stack.enter_context(
                        (gzip.open if str(path).endswith('.gz') else open)(path, 'rb')
                    )
                    for suffix, path in input_path_by_suffix.items()
                }
                output_handles = {
                    suffix: stack.enter_context(gzip.open(path, 'wb'))
                    for suffix, path in output_tmp_path_by_suffix.items()
                }
                while True:
                    chunk_index += 1
                    chunk_root = os.path.join(
                        mmseqs_root,
                        sra_id,
                        'chunk_{:06d}'.format(chunk_index),
                    )
                    ensure_empty_workdir(chunk_root)
                    try:
                        (
                            num_chunk_spots,
                            query_input_path,
                            chunk_input_path_by_suffix,
                        ) = write_mmseqs_rrna_query_chunk(
                            input_handles=input_handles,
                            input_path_by_suffix=input_path_by_suffix,
                            chunk_root=chunk_root,
                            chunk_index=chunk_index,
                            chunk_spots=chunk_spots,
                        )
                        if num_chunk_spots == 0:
                            break
                        print(
                            'Running MMseqs rRNA search for {} chunk {:,} ({:,} spots).'.format(
                                sra_id,
                                chunk_index,
                                num_chunk_spots,
                            ),
                            flush=True,
                        )
                        result_tsv = os.path.join(chunk_root, 'result.tsv')
                        tmp_dir = os.path.join(chunk_root, 'tmp')
                        os.makedirs(tmp_dir, exist_ok=True)
                        search_started_at = time.perf_counter()
                        result_path = run_mmseqs_easy_search_single_fastq(
                            args=args,
                            input_path=query_input_path,
                            target_db=target_db,
                            result_tsv=result_tsv,
                            tmp_dir=tmp_dir,
                        )
                        remove_cores = parse_mmseqs_search_matched_cores(
                            result_tsv_path=result_path
                        )
                        search_elapsed += time.perf_counter() - search_started_at

                        rewrite_started_at = time.perf_counter()
                        for suffix, chunk_input_path in chunk_input_path_by_suffix.items():
                            with gzip.open(chunk_input_path, 'rb') as fin:
                                chunk_counts = filter_fastq_stream_by_core_set(
                                    fin=fin,
                                    fout=output_handles[suffix],
                                    input_path=chunk_input_path,
                                    remove_cores=remove_cores,
                                )
                            for idx, count in enumerate(chunk_counts):
                                counts_by_suffix[suffix][idx] += count
                        rewrite_elapsed += time.perf_counter() - rewrite_started_at
                    finally:
                        if os.path.isdir(chunk_root):
                            shutil.rmtree(chunk_root)
        for suffix, tmp_path in output_tmp_path_by_suffix.items():
            os.replace(tmp_path, output_path_by_suffix[suffix])
            run_file_state.add(output_name_by_suffix[suffix])
    except BaseException:
        for tmp_path in output_tmp_path_by_suffix.values():
            if os.path.lexists(tmp_path):
                os.remove(tmp_path)
        raise
    finally:
        if os.path.isdir(mmseqs_root):
            shutil.rmtree(mmseqs_root)
    metadata = accumulate_and_print_stage_duration(
        metadata=metadata,
        sra_stat=sra_stat,
        column_name='sec_rrna_search',
        elapsed_seconds=search_elapsed,
        stage_label='MMseqs rRNA search',
    )
    metadata = accumulate_and_print_stage_duration(
        metadata=metadata,
        sra_stat=sra_stat,
        column_name='sec_rrna_rewrite',
        elapsed_seconds=rewrite_elapsed,
        stage_label='rRNA FASTQ rewrite',
    )

    if layout == 'single':
        num_in, num_out, bp_in, bp_out = counts_by_suffix['']
        estimated_input_counts = {'num_spots': int(num_in), 'bp_total': int(bp_in)}
        known_output_counts = {'num_spots': int(num_out), 'bp_total': int(bp_out)}
    else:
        r1_in, r1_out, r1_bp_in, r1_bp_out = counts_by_suffix['_1']
        r2_in, r2_out, r2_bp_in, r2_bp_out = counts_by_suffix['_2']
        estimated_input_counts = {
            'num_spots': int(max(r1_in, r2_in)),
            'bp_total': int(r1_bp_in + r2_bp_in),
        }
        known_output_counts = {
            'num_spots': int(max(r1_out, r2_out)),
            'bp_total': int(r1_bp_out + r2_bp_out),
        }
    effective_input_counts = known_input_counts
    if effective_input_counts is None:
        effective_input_counts = estimated_input_counts
    metadata = update_metadata_after_rrna_filter(
        metadata=metadata,
        sra_stat=sra_stat,
        input_paths=input_path_by_suffix,
        output_paths=output_path_by_suffix,
        args=args,
        known_input_counts=effective_input_counts,
        known_output_counts=known_output_counts,
    )
    metadata = accumulate_and_print_stage_duration(
        metadata=metadata,
        sra_stat=sra_stat,
        column_name='sec_rrna_filter',
        elapsed_seconds=(time.perf_counter() - started_at),
        stage_label='MMseqs rRNA filter',
    )
    if bool(getattr(args, 'remove_tmp', False)):
        remove_intermediate_files(sra_stat, ext=inext, work_dir=output_dir)
        for input_name in input_names:
            run_file_state.discard(input_name)
    set_current_intermediate_extension(sra_stat, '.rrna-filtered.fastq.gz')
    return finalize_run_fastp_return(
        metadata=metadata,
        run_file_state=run_file_state,
        return_files=return_files,
        return_file_state=return_file_state,
    )

def run_rrna_filter(
    sra_stat,
    args,
    output_dir,
    metadata,
    files=None,
    file_state=None,
    known_input_counts=None,
    return_files=False,
    return_file_state=False,
):
    return run_mmseqs_rrna_filter(
        sra_stat=sra_stat,
        args=args,
        output_dir=output_dir,
        metadata=metadata,
        files=files,
        file_state=file_state,
        known_input_counts=known_input_counts,
        return_files=return_files,
        return_file_state=return_file_state,
    )

def resolve_run_target_rank_taxid(metadata, sra_stat, rank_name):
    rank_cols = get_contam_filter_metadata_rank_columns(rank_name)
    present_rank_cols = [col for col in rank_cols if col in metadata.df.columns]
    expected_cols = ', '.join(rank_cols)
    if len(present_rank_cols) == 0:
        raise ValueError(
            'One of the columns "{}" is required in metadata for contaminant filtering.'.format(expected_cols)
        )
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    raw_taxid = pandas.NA
    selected_rank_col = present_rank_cols[0]
    for rank_col in present_rank_cols:
        candidate_taxid = metadata.df.at[ind_sra, rank_col]
        if not pandas.isna(candidate_taxid):
            raw_taxid = candidate_taxid
            selected_rank_col = rank_col
            break
    if pandas.isna(raw_taxid):
        raise ValueError(
            'Missing metadata {} for run {}. Disable --contam_filter or use metadata with taxid lineage.'.format(
                expected_cols,
                sra_stat['sra_id'],
            )
        )
    try:
        target_rank_taxid = int(raw_taxid)
    except (TypeError, ValueError) as exc:
        raise ValueError('Invalid {} value for run {}: {}'.format(selected_rank_col, sra_stat['sra_id'], raw_taxid)) from exc
    if target_rank_taxid <= 0:
        raise ValueError(
            'Invalid metadata {} value for run {}: {}'.format(selected_rank_col, sra_stat['sra_id'], raw_taxid)
        )
    return ind_sra, target_rank_taxid

def run_mmseqs_contam_filter(
    sra_stat,
    args,
    output_dir,
    metadata,
    runtime_context=None,
    files=None,
    file_state=None,
    known_input_counts=None,
    return_files=False,
    return_file_state=False,
):
    _ = known_input_counts  # Kept for signature compatibility with other filters.
    if not is_contam_filter_enabled(args):
        run_file_state = _resolve_run_file_state(work_dir=output_dir, files=files, file_state=file_state)
        return finalize_run_fastp_return(
            metadata=metadata,
            run_file_state=run_file_state,
            return_files=return_files,
            return_file_state=return_file_state,
        )
    started_at = time.perf_counter()
    run_file_state = _resolve_run_file_state(work_dir=output_dir, files=files, file_state=file_state)
    inext = get_or_detect_intermediate_extension(sra_stat, work_dir=output_dir, file_state=run_file_state)
    sra_id = sra_stat['sra_id']
    layout = sra_stat['layout']
    rank_name = resolve_contam_filter_rank(args)
    ind_sra, target_rank_taxid = resolve_run_target_rank_taxid(
        metadata=metadata,
        sra_stat=sra_stat,
        rank_name=rank_name,
    )
    target_db = ensure_mmseqs_contam_taxonomy_db_exists(args)
    if layout == 'single':
        input_names = [sra_id + inext]
        output_name_by_suffix = {'': sra_id + '.contam-filtered.fastq.gz'}
    elif layout == 'paired':
        input_names = [sra_id + '_1' + inext, sra_id + '_2' + inext]
        output_name_by_suffix = {
            '_1': sra_id + '_1.contam-filtered.fastq.gz',
            '_2': sra_id + '_2.contam-filtered.fastq.gz',
        }
    else:
        raise ValueError('Unsupported library layout for contaminant filtering: {}'.format(layout))

    input_path_by_suffix = {}
    if layout == 'single':
        input_name = input_names[0]
        if not run_file_state.has(input_name):
            raise FileNotFoundError('Contaminant-filter input file not found: {}'.format(run_file_state.path(input_name)))
        input_path_by_suffix[''] = run_file_state.path(input_name)
    else:
        for suffix in ['_1', '_2']:
            input_name = sra_id + suffix + inext
            if not run_file_state.has(input_name):
                raise FileNotFoundError('Contaminant-filter input file not found: {}'.format(run_file_state.path(input_name)))
            input_path_by_suffix[suffix] = run_file_state.path(input_name)

    mmseqs_root = tempfile.mkdtemp(prefix='mmseqs_contam_work.', dir=output_dir)
    chunk_spots = resolve_contam_filter_chunk_spots(args)
    taxonomy_started_at = time.perf_counter()
    ncbi = get_ncbi_taxonomy(args=args)
    metadata = accumulate_and_print_stage_duration(
        metadata=metadata,
        sra_stat=sra_stat,
        column_name='sec_ete_taxonomy',
        elapsed_seconds=(time.perf_counter() - taxonomy_started_at),
        stage_label='NCBI taxonomy initialization',
    )
    rank_cache = {}
    output_path_by_suffix = {
        suffix: os.path.join(output_dir, output_name_by_suffix[suffix])
        for suffix in input_path_by_suffix
    }
    output_tmp_path_by_suffix = {
        suffix: path + '.tmp.{}'.format(time.time_ns())
        for suffix, path in output_path_by_suffix.items()
    }
    counts_by_suffix = {
        suffix: [0, 0, 0, 0]
        for suffix in input_path_by_suffix
    }
    chunk_index = 0
    try:
        for output_path in output_path_by_suffix.values():
            if os.path.exists(output_path) and (not os.path.isfile(output_path)):
                raise IsADirectoryError(
                    'Contaminant-filter output path exists but is not a file: {}'.format(output_path)
                )
        with ExitStack() as stack:
            input_handles = {
                suffix: stack.enter_context(
                    (gzip.open if str(path).endswith('.gz') else open)(path, 'rb')
                )
                for suffix, path in input_path_by_suffix.items()
            }
            output_handles = {
                suffix: stack.enter_context(gzip.open(path, 'wb'))
                for suffix, path in output_tmp_path_by_suffix.items()
            }
            while True:
                chunk_index += 1
                chunk_root = os.path.join(
                    mmseqs_root,
                    sra_id,
                    'chunk_{:06d}'.format(chunk_index),
                )
                ensure_empty_workdir(chunk_root)
                try:
                    (
                        num_chunk_spots,
                        query_input_path,
                        chunk_input_path_by_suffix,
                    ) = write_mmseqs_rrna_query_chunk(
                        input_handles=input_handles,
                        input_path_by_suffix=input_path_by_suffix,
                        chunk_root=chunk_root,
                        chunk_index=chunk_index,
                        chunk_spots=chunk_spots,
                    )
                    if num_chunk_spots == 0:
                        break
                    print(
                        'Running MMseqs contaminant taxonomy for {} chunk {:,} ({:,} spots).'.format(
                            sra_id,
                            chunk_index,
                            num_chunk_spots,
                        ),
                        flush=True,
                    )
                    result_prefix = os.path.join(chunk_root, 'result')
                    tmp_dir = os.path.join(chunk_root, 'tmp')
                    os.makedirs(tmp_dir, exist_ok=True)
                    lca_tsv = run_mmseqs_easy_taxonomy_single_fastq(
                        args=args,
                        input_path=query_input_path,
                        target_db=target_db,
                        result_prefix=result_prefix,
                        tmp_dir=tmp_dir,
                        runtime_context=runtime_context,
                    )
                    remove_cores = parse_mmseqs_lca_mismatched_cores(
                        lca_tsv_path=lca_tsv,
                        target_rank=rank_name,
                        target_rank_taxid=target_rank_taxid,
                        ncbi=ncbi,
                        rank_cache=rank_cache,
                    )
                    for suffix, chunk_input_path in chunk_input_path_by_suffix.items():
                        with gzip.open(chunk_input_path, 'rb') as fin:
                            chunk_counts = filter_fastq_stream_by_core_set(
                                fin=fin,
                                fout=output_handles[suffix],
                                input_path=chunk_input_path,
                                remove_cores=remove_cores,
                            )
                        for idx, count in enumerate(chunk_counts):
                            counts_by_suffix[suffix][idx] += count
                finally:
                    if os.path.isdir(chunk_root):
                        shutil.rmtree(chunk_root)
        for suffix, tmp_path in output_tmp_path_by_suffix.items():
            os.replace(tmp_path, output_path_by_suffix[suffix])
            run_file_state.add(output_name_by_suffix[suffix])
    except BaseException:
        for tmp_path in output_tmp_path_by_suffix.values():
            if os.path.lexists(tmp_path):
                os.remove(tmp_path)
        raise
    finally:
        if os.path.isdir(mmseqs_root):
            shutil.rmtree(mmseqs_root)

    if layout == 'single':
        num_in, num_out, bp_in, bp_out = counts_by_suffix['']
    else:
        r1_in, r1_out, r1_bp_in, r1_bp_out = counts_by_suffix['_1']
        r2_in, r2_out, r2_bp_in, r2_bp_out = counts_by_suffix['_2']
        num_in = max(r1_in, r2_in)
        num_out = max(r1_out, r2_out)
        bp_in = r1_bp_in + r2_bp_in
        bp_out = r1_bp_out + r2_bp_out
    metadata.df.at[ind_sra, 'num_contam_in'] += int(num_in)
    metadata.df.at[ind_sra, 'num_contam_out'] += int(num_out)
    metadata.df.at[ind_sra, 'bp_contam_in'] += int(bp_in)
    metadata.df.at[ind_sra, 'bp_contam_out'] += int(bp_out)
    metadata = accumulate_and_print_stage_duration(
        metadata=metadata,
        sra_stat=sra_stat,
        column_name='sec_contam_filter',
        elapsed_seconds=(time.perf_counter() - started_at),
        stage_label='contaminant filter',
    )

    if bool(getattr(args, 'remove_tmp', False)):
        remove_intermediate_files(sra_stat, ext=inext, work_dir=output_dir)
        for input_name in input_names:
            run_file_state.discard(input_name)
        if os.path.isdir(mmseqs_root):
            shutil.rmtree(mmseqs_root)
    set_current_intermediate_extension(sra_stat, '.contam-filtered.fastq.gz')
    return finalize_run_fastp_return(
        metadata=metadata,
        run_file_state=run_file_state,
        return_files=return_files,
        return_file_state=return_file_state,
    )

def rename_reads(sra_stat, args, output_dir, files=None, file_state=None, return_file_state=False, *, keep_input=False):
    run_file_state = _resolve_run_file_state(work_dir=output_dir, files=files, file_state=file_state)
    inext = get_or_detect_intermediate_extension(sra_stat, work_dir=output_dir, file_state=run_file_state)
    outext = '.rename.fastq.gz'
    def rewrite_headers(infile, outfile, suffix, seqkit_threads):
        try:
            run_seqkit_replace_command(
                input_path=infile,
                output_path=outfile,
                suffix=suffix,
                args=args,
                command_label='Trinity read-header rewrite with seqkit',
                seqkit_threads=seqkit_threads,
            )
        except Exception as exc:
            sys.stderr.write(
                'Trinity read-header rewrite with seqkit failed for {}. '
                'Falling back to Python FASTQ header rewrite. {}\n'.format(infile, exc)
            )
            rewrite_fastq_headers_python(input_path=infile, output_path=outfile, suffix=suffix)

    total_seqkit_threads = resolve_seqkit_threads(args)
    if sra_stat['layout'] == 'single':
        inbase = os.path.join(output_dir, sra_stat['sra_id'])
        if run_file_state.has(sra_stat['sra_id'] + inext):
            infile = inbase + inext
            outfile = inbase + outext
            print('Rewriting read headers for Trinity format: {} -> {}'.format(infile, outfile))
            rewrite_headers(infile=infile, outfile=outfile, suffix='/1', seqkit_threads=total_seqkit_threads)
            run_file_state.add(sra_stat['sra_id'] + outext)
    elif sra_stat['layout'] == 'paired':
        inbase1 = os.path.join(output_dir, sra_stat['sra_id'] + '_1')
        inbase2 = os.path.join(output_dir, sra_stat['sra_id'] + '_2')
        if run_file_state.has(sra_stat['sra_id'] + '_1' + inext):
            infile1 = inbase1 + inext
            infile2 = inbase2 + inext
            outfile1 = inbase1 + outext
            outfile2 = inbase2 + outext
            rewrite_jobs = [
                (infile1, outfile1, '/1'),
                (infile2, outfile2, '/2'),
            ]
            worker_count = min(len(rewrite_jobs), total_seqkit_threads)
            worker_count = max(1, worker_count)
            threads_per_worker = max(1, int(total_seqkit_threads / worker_count))
            if worker_count <= 1:
                for infile, outfile, suffix in rewrite_jobs:
                    print('Rewriting read headers for Trinity format: {} -> {}'.format(infile, outfile))
                    rewrite_headers(
                        infile=infile,
                        outfile=outfile,
                        suffix=suffix,
                        seqkit_threads=threads_per_worker,
                    )
            else:
                print(
                    'Rewriting paired read headers with {:,} parallel worker(s), {:,} thread(s) each.'.format(
                        worker_count,
                        threads_per_worker,
                    ),
                    flush=True,
                )
                def rewrite_single_job(job_idx):
                    infile, outfile, suffix = rewrite_jobs[job_idx]
                    print('Rewriting read headers for Trinity format: {} -> {}'.format(infile, outfile))
                    rewrite_headers(
                        infile=infile,
                        outfile=outfile,
                        suffix=suffix,
                        seqkit_threads=threads_per_worker,
                    )
                    return job_idx
                _, failures = run_tasks_with_optional_threads(
                    task_items=list(range(len(rewrite_jobs))),
                    task_fn=rewrite_single_job,
                    max_workers=worker_count,
                )
                if failures:
                    details = '; '.join([
                        '{}: {}'.format(rewrite_jobs[job_idx][0], exc)
                        for job_idx, exc in failures
                    ])
                    raise_task_failures(
                        failures,
                        'Trinity read-header rewrite with seqkit failed for paired FASTQ(s). {}'.format(details),
                    )
            run_file_state.add(sra_stat['sra_id'] + '_1' + outext)
            run_file_state.add(sra_stat['sra_id'] + '_2' + outext)
    if args.remove_tmp and not keep_input:
        remove_intermediate_files(sra_stat, ext=inext, work_dir=output_dir)
        if sra_stat['layout'] == 'single':
            run_file_state.discard(sra_stat['sra_id'] + inext)
        elif sra_stat['layout'] == 'paired':
            run_file_state.discard(sra_stat['sra_id'] + '_1' + inext)
            run_file_state.discard(sra_stat['sra_id'] + '_2' + inext)
    set_current_intermediate_extension(sra_stat, outext)
    if return_file_state:
        return run_file_state
    return run_file_state.to_set()

def validate_paired_fastq_record_counts(sra_stat, output_dir, ext):
    if sra_stat['layout'] != 'paired':
        return None
    sra_id = sra_stat['sra_id']
    path1 = os.path.join(output_dir, sra_id + '_1' + ext)
    path2 = os.path.join(output_dir, sra_id + '_2' + ext)
    count = 0
    with _open_fastq_binary(path1) as handle1, _open_fastq_binary(path2) as handle2:
        while True:
            record1 = _read_fastq_record(handle1, path1)
            record2 = _read_fastq_record(handle2, path2)
            if (record1 is None) and (record2 is None):
                break
            if (record1 is None) or (record2 is None):
                count1 = count + int(record1 is not None)
                count2 = count + int(record2 is not None)
                while record1 is not None:
                    record1 = _read_fastq_record(handle1, path1)
                    count1 += int(record1 is not None)
                while record2 is not None:
                    record2 = _read_fastq_record(handle2, path2)
                    count2 += int(record2 is not None)
                raise ValueError(
                    'Paired FASTQ read count mismatch for {}: {} has {:,} records, '
                    '{} has {:,} records.'.format(
                        sra_id,
                        path1,
                        count1,
                        path2,
                        count2,
                    )
                )
            for record, path in [(record1, path1), (record2, path2)]:
                sequence = record[1].rstrip(b'\r\n')
                quality = record[3].rstrip(b'\r\n')
                if len(sequence) != len(quality):
                    raise ValueError(
                        'Malformed FASTQ (sequence and quality lengths differ): {}'.format(
                            path
                        )
                    )
            count += 1
            core1, mate1 = parse_paired_fastq_header(record1[0])
            core2, mate2 = parse_paired_fastq_header(record2[0])
            if (core1 == '') or (core2 == '') or (core1 != core2):
                raise ValueError(
                    'Paired FASTQ mate ID/order mismatch for {} at record {:,}: '
                    '{} != {}.'.format(
                        sra_id,
                        count,
                        parse_fastq_header_read_id(record1[0]),
                        parse_fastq_header_read_id(record2[0]),
                    )
                )
            if ((mate1 is not None) and (mate1 != 1)) or (
                (mate2 is not None) and (mate2 != 2)
            ):
                raise ValueError(
                    'Paired FASTQ mate field mismatch for {} at record {:,}: '
                    'read1 mate={}, read2 mate={}.'.format(
                        sra_id,
                        count,
                        mate1,
                        mate2,
                    )
                )
    if count <= 0:
        raise ValueError(
            'FASTQ file contains no records: {}, {}.'.format(path1, path2)
        )
    return count, count

def rename_fastq(sra_stat, output_dir, inext, outext, validate_fastq=False):
    def validate_single_file(path_fastq):
        try:
            num_records = shared_validate_fastq_structure(path_fastq)
            if num_records <= 0:
                raise ValueError('FASTQ file contains no records.')
        except Exception as exc:
            raise ValueError('FASTQ validation failed for {}. {}'.format(path_fastq, exc)) from exc

    def rename_single_file(in_path, out_path):
        if not os.path.exists(in_path):
            raise FileNotFoundError('Intermediate fastq file not found for renaming: {}'.format(in_path))
        if not os.path.isfile(in_path):
            raise IsADirectoryError('Intermediate path exists but is not a file: {}'.format(in_path))
        if os.path.exists(out_path) and (not os.path.isfile(out_path)):
            raise IsADirectoryError('Renaming destination exists but is not a file: {}'.format(out_path))
        os.replace(in_path, out_path)

    if sra_stat['layout'] == 'single':
        inbase = os.path.join(output_dir, sra_stat['sra_id'])
        if validate_fastq:
            validate_single_file(inbase + inext)
        rename_single_file(inbase + inext, inbase + outext)
    elif sra_stat['layout'] == 'paired':
        inbase1 = os.path.join(output_dir, sra_stat['sra_id'] + '_1')
        inbase2 = os.path.join(output_dir, sra_stat['sra_id'] + '_2')
        if validate_fastq:
            try:
                validate_paired_fastq_record_counts(sra_stat, output_dir, inext)
            except Exception as exc:
                raise ValueError(
                    'FASTQ validation failed for paired files {}, {}. {}'.format(
                        inbase1 + inext,
                        inbase2 + inext,
                        exc,
                    )
                ) from exc
        rename_single_file(inbase1 + inext, inbase1 + outext)
        rename_single_file(inbase2 + inext, inbase2 + outext)
    set_current_intermediate_extension(sra_stat, outext)

def calc_2nd_ranges(metadata):
    df = metadata.df
    if df.get('getfastq_sampling_method', pandas.Series('', index=df.index)).eq('random').any():
        df = df.sort_values('run')
        metadata.df = df
    sra_target_bp = pandas.to_numeric(df.loc[:, 'bp_until_target_size'], errors='coerce').to_numpy(dtype=float)
    rate_obtained = pandas.to_numeric(df.loc[:, 'rate_obtained'], errors='coerce').to_numpy(dtype=float)
    if 'spot_length_amalgkit' in df.columns:
        spot_length_series = df.loc[:, 'spot_length_amalgkit']
    elif 'spot_length' in df.columns:
        spot_length_series = df.loc[:, 'spot_length']
    else:
        spot_length_series = pandas.Series(numpy.nan, index=df.index)
    spot_lengths = pandas.to_numeric(spot_length_series, errors='coerce').to_numpy(dtype=float)
    total_spots = pandas.to_numeric(df.loc[:, 'total_spots'], errors='coerce').to_numpy(dtype=float)
    first_ends = df.loc[:, 'spot_end_1st'].copy()
    random_rows = df.get('getfastq_sampling_method', pandas.Series('', index=df.index)).eq('random')
    if random_rows.any():
        first_ends.loc[random_rows] = df.loc[random_rows, 'getfastq_sampling_end_1st']
    start_2nds = pandas.to_numeric(first_ends, errors='coerce').to_numpy(dtype=float) + 1.0

    sra_target_bp = numpy.where(numpy.isfinite(sra_target_bp) & (sra_target_bp > 0), sra_target_bp, 0.0)
    start_2nds = numpy.where(numpy.isfinite(start_2nds) & (start_2nds > 0), start_2nds, 1.0)
    valid_spot_length = numpy.isfinite(spot_lengths) & (spot_lengths > 0)
    safe_spot_lengths = numpy.where(valid_spot_length, spot_lengths, 1.0)
    safe_total_spots = numpy.where(
        numpy.isfinite(total_spots) & (total_spots >= 0),
        numpy.floor(total_spots),
        0.0,
    )
    available_reads = numpy.maximum(safe_total_spots - start_2nds + 1.0, 0.0)

    target_reads_base = numpy.divide(
        sra_target_bp,
        safe_spot_lengths,
        out=numpy.zeros_like(sra_target_bp, dtype=float),
        where=valid_spot_length,
    )
    use_rate = numpy.isfinite(rate_obtained) & (rate_obtained > 0)
    compensated_target_reads = numpy.divide(
        target_reads_base,
        rate_obtained,
        out=target_reads_base.copy(),
        where=use_rate,
    )
    compensated_target_reads = numpy.where(
        numpy.isfinite(compensated_target_reads) & (compensated_target_reads > 0),
        compensated_target_reads,
        0.0,
    )
    sra_target_reads = numpy.ceil(compensated_target_reads)
    allocated_reads = numpy.minimum(sra_target_reads, available_reads)
    overflow_reads = numpy.maximum(sra_target_reads - allocated_reads, 0.0)
    pooled_missing_bp = float((overflow_reads * safe_spot_lengths).sum())

    for _ in range(1000):
        if pooled_missing_bp <= 0:
            print('Enough read numbers were assigned for the 2nd round sequence extraction.', flush=True)
            break
        made_progress = False
        for i in range(allocated_reads.shape[0]):
            if pooled_missing_bp <= 0:
                break
            if not valid_spot_length[i]:
                continue
            remaining_reads = int(max(0.0, available_reads[i] - allocated_reads[i]))
            if remaining_reads <= 0:
                continue
            alloc_reads = int(numpy.ceil(pooled_missing_bp / safe_spot_lengths[i]))
            alloc_reads = min(alloc_reads, remaining_reads)
            if alloc_reads <= 0:
                continue
            allocated_reads[i] += alloc_reads
            pooled_missing_bp = max(
                0.0,
                pooled_missing_bp - (alloc_reads * safe_spot_lengths[i]),
            )
            made_progress = True
        if not made_progress:
            break
    if pooled_missing_bp > 0:
        print('Reached total spots in all SRAs.', flush=True)
    end_2nds = start_2nds + allocated_reads - 1.0
    metadata.df.loc[:, 'spot_start_2nd'] = start_2nds.astype(int)
    metadata.df.loc[:, 'spot_end_2nd'] = end_2nds.astype(int)
    if random_rows.any():
        for destination, values in [('getfastq_sampling_start_2nd', start_2nds), ('getfastq_sampling_end_2nd', end_2nds)]:
            metadata.df.loc[random_rows, destination] = values[random_rows.to_numpy()].astype(int)
        metadata.df.loc[random_rows, ['spot_start_2nd', 'spot_end_2nd']] = 0
    return metadata

def has_remaining_spots_after_first_round(metadata):
    df = metadata.df
    if ('total_spots' not in df.columns) or ('spot_end_1st' not in df.columns):
        return True
    total_spots = pandas.to_numeric(df.loc[:, 'total_spots'], errors='coerce').to_numpy(dtype=float)
    first_ends = df.loc[:, 'spot_end_1st'].copy()
    random_rows = df.get('getfastq_sampling_method', pandas.Series('', index=df.index)).eq('random')
    if random_rows.any():
        first_ends.loc[random_rows] = df.loc[random_rows, 'getfastq_sampling_end_1st']
    spot_end_1st = pandas.to_numeric(first_ends, errors='coerce').to_numpy(dtype=float)
    valid_mask = numpy.isfinite(total_spots) & numpy.isfinite(spot_end_1st)
    if not valid_mask.any():
        return True
    remaining = numpy.maximum(total_spots[valid_mask] - spot_end_1st[valid_mask], 0.0)
    return bool(float(remaining.sum()) > 0.0)

def is_2nd_round_needed(rate_obtained_1st, tol):
    # tol is acceptable percentage loss relative to --max_bp.
    required_rate = 1 - (tol * 0.01)
    return rate_obtained_1st < required_rate

def print_read_stats(args, metadata, g, sra_stat=None, individual=False):
    rrna_filter = is_rrna_filter_enabled(args)
    contam_filter = is_contam_filter_enabled(args)
    rrna_label = 'MMseqs2 rRNA filter'
    duration_specs = [
        ('sec_sra_download', 'SRA download wall time'),
        ('sec_fasterq_dump', 'fasterq-dump wall time'),
    ]
    if 'data_source' in metadata.df and metadata.df['data_source'].eq('gsa').any():
        if metadata.df['data_source'].eq('gsa').all():
            duration_specs = []
        duration_specs.append(('gsa_input_seconds', 'GSA input preparation wall time (download/cache and validation)'))
    if sra_stat is None:
        df = metadata.df
        print('Target size (--max_bp): {:,} bp'.format(g['max_bp']))
    else:
        df = metadata.df.loc[(metadata.df['run']==sra_stat['sra_id']),:]
        print('Individual target size: {:,} bp'.format(g['num_bp_per_sra']))
    print('Sum of extracted dumped reads: {:,} bp'.format(df['bp_dumped'].sum()))
    print('Sum of extracted rejected reads: {:,} bp'.format(df['bp_rejected'].sum()))
    print('Sum of extracted written reads: {:,} bp'.format(df['bp_written'].sum()))
    if args.fastp:
        print('Sum of fastp input reads: {:,} bp'.format(df['bp_fastp_in'].sum()))
        print('Sum of fastp output reads: {:,} bp'.format(df['bp_fastp_out'].sum()))
    if rrna_filter:
        print('Sum of {} input reads: {:,} bp'.format(rrna_label, df['bp_rrna_in'].sum()))
        print('Sum of {} non-rRNA reads: {:,} bp'.format(rrna_label, df['bp_rrna_out'].sum()))
    if contam_filter:
        print('Sum of contaminant-filter input reads: {:,} bp'.format(df['bp_contam_in'].sum()))
        print('Sum of contaminant-filter output reads: {:,} bp'.format(df['bp_contam_out'].sum()))
    if args.fastp:
        duration_specs.append(('sec_fastp', 'fastp wall time'))
    if rrna_filter:
        duration_specs.append(('sec_rrna_filter', '{} wall time'.format(rrna_label)))
        duration_specs.append(('sec_rrna_search', 'MMseqs rRNA search wall time'))
        duration_specs.append(('sec_rrna_rewrite', 'rRNA FASTQ rewrite wall time'))
    if contam_filter:
        duration_specs.append(('sec_contam_filter', 'contaminant-filter wall time'))
        # Keep the metadata column name for backward compatibility.
        duration_specs.append(('sec_ete_taxonomy', 'NCBI taxonomy wall time'))
    for column_name, label in duration_specs:
        print('Sum of {}: {}'.format(label, format_duration_seconds(sum_metadata_numeric_column(df, column_name))))
    if individual:
        print('Individual SRA IDs:', ' '.join(df['run'].values))
        read_types = list()
        keys = list()
        read_types = read_types + ['extracted dumped reads', 'extracted rejected reads',
                                   'extracted written reads']
        keys = keys + ['bp_dumped', 'bp_rejected', 'bp_written']
        if args.fastp:
            read_types = read_types + ['fastp input reads', 'fastp output reads']
            keys = keys + ['bp_fastp_in', 'bp_fastp_out']
        if rrna_filter:
            read_types = read_types + ['{} input reads'.format(rrna_label), '{} non-rRNA reads'.format(rrna_label)]
            keys = keys + ['bp_rrna_in', 'bp_rrna_out']
        if contam_filter:
            read_types = read_types + ['contaminant-filter input reads', 'contaminant-filter output reads']
            keys = keys + ['bp_contam_in', 'bp_contam_out']
        if len(read_types) > 0:
            for rt, key in zip(read_types, keys):
                values = ['{:,}'.format(s) for s in df[key].values]
                txt = ' '.join(values)
                print('Individual {} (bp): {}'.format(rt, txt))
        for column_name, label in duration_specs:
            values = ['{:.1f}'.format(seconds) for seconds in get_metadata_numeric_column_values(df, column_name)]
            print('Individual {} (sec): {}'.format(label, ' '.join(values)))
    print('')


def _apply_batch_to_entrez_metadata(metadata, args):
    batch_value = getattr(args, 'batch', None)
    if batch_value is None:
        return metadata
    batch = int(batch_value)
    if batch <= 0:
        raise ValueError('--batch must be >= 1.')
    total_rows = int(metadata.df.shape[0])
    if total_rows == 0:
        return metadata
    print('--batch is specified with --id/--id_list. Processing one SRA per job.', flush=True)
    txt = 'This is {:,}th job. In total, {:,} jobs will be necessary for this metadata table.'
    print(txt.format(batch, total_rows), flush=True)
    if batch > total_rows:
        raise AmalgkitExit('--batch {} is too large. Exiting.'.format(batch_value), exit_code=0)
    metadata.df = metadata.df.reset_index(drop=True).loc[[batch - 1], :].copy()
    return metadata

def ensure_contam_filter_metadata_rank_taxids(metadata, args):
    if not is_contam_filter_enabled(args):
        return metadata
    rank_name = resolve_contam_filter_rank(args)
    if 'taxid' not in metadata.df.columns:
        raise ValueError(
            '--contam_filter requires "taxid" column in metadata. '
            'Use metadata generated by `amalgkit metadata` or provide taxid values.'
        )
    metadata.df['taxid'] = pandas.to_numeric(metadata.df['taxid'], errors='coerce').astype('Int64')
    rank_cols_by_rank = {
        supported_rank: get_contam_filter_metadata_rank_columns(supported_rank)
        for supported_rank in CONTAM_FILTER_SUPPORTED_RANKS
    }
    rank_cols = list(dict.fromkeys([
        col
        for column_group in rank_cols_by_rank.values()
        for col in column_group
    ]))
    missing_rank_names = [
        supported_rank
        for supported_rank, column_group in rank_cols_by_rank.items()
        if not any(col in metadata.df.columns for col in column_group)
    ]
    for col in rank_cols:
        if col in metadata.df.columns:
            metadata.df[col] = pandas.to_numeric(metadata.df[col], errors='coerce').astype('Int64')

    required_cols = get_contam_filter_metadata_rank_columns(rank_name)

    def get_required_missing_mask():
        available_required_cols = [col for col in required_cols if col in metadata.df.columns]
        if len(available_required_cols) == 0:
            return metadata.df['taxid'].notna()
        has_required_taxid = pandas.Series(False, index=metadata.df.index)
        for col in available_required_cols:
            has_required_taxid = has_required_taxid | metadata.df[col].notna()
        return metadata.df['taxid'].notna() & (~has_required_taxid)

    should_refresh_rank_taxids = (len(missing_rank_names) > 0)
    if not should_refresh_rank_taxids:
        required_missing_mask = get_required_missing_mask()
        should_refresh_rank_taxids = bool(required_missing_mask.any())
    if should_refresh_rank_taxids:
        started_at = time.perf_counter()
        metadata.add_standard_rank_taxids(args=args)
        print_stage_duration('preparing metadata taxonomy ranks', time.perf_counter() - started_at)
        for col in rank_cols:
            if col in metadata.df.columns:
                metadata.df[col] = pandas.to_numeric(metadata.df[col], errors='coerce').astype('Int64')
    required_col_label = ' / '.join(required_cols)
    available_required_cols = [col for col in required_cols if col in metadata.df.columns]
    if len(available_required_cols) == 0:
        raise ValueError('Failed to resolve metadata taxonomy rank column: {}'.format(required_col_label))
    missing_mask = get_required_missing_mask()
    if missing_mask.any():
        run_values = metadata.df.loc[missing_mask, 'run'].fillna('').astype(str).tolist() if 'run' in metadata.df.columns else []
        run_values = [run_id for run_id in run_values if run_id.strip() != '']
        preview = ', '.join(run_values[:10])
        if len(run_values) > 10:
            preview += ', ...'
        raise ValueError(
            'Missing {} in metadata for {} run(s): {}'.format(
                required_col_label,
                int(missing_mask.sum()),
                preview if preview != '' else '(run IDs unavailable)',
            )
        )
    return metadata


def getfastq_metadata(args):
    if (args.id is not None) and (args.id_list is not None):
        raise ValueError('--id and --id_list are mutually exclusive. Specify only one.')
    if args.id is not None and is_gsa_accession(args.id):
        metadata = Metadata.from_DataFrame(_fetch_single_sra_metadata_frame(args, args.id))
    if args.id is not None and not is_gsa_accession(args.id):
        print('--id is specified. Downloading SRA metadata from Entrez.')
        Entrez.email = args.entrez_email
        sra_id = args.id
        search_term = getfastq_search_term(sra_id, args.entrez_additional_search_term)
        print('Entrez search term:', search_term)
        xml_root = _call_getfastq_getxml(search_term=search_term, args=args, verbose=True)
        metadata = Metadata.from_xml(xml_root=xml_root)
        print('Filtering SRA entry with --layout:', args.layout)
        layout = get_layout(args, metadata)
        layout_series = metadata.df['lib_layout'].fillna('').astype(str).str.strip().str.lower()
        metadata.df = metadata.df.loc[(layout_series == layout), :]
        if args.sci_name is not None:
            print('Filtering SRA entry with --sci_name:', args.sci_name)
            sci_series = metadata.df['scientific_name'].fillna('').astype(str).str.strip()
            metadata.df = metadata.df.loc[(sci_series == str(args.sci_name).strip()), :]
    if args.id_list is not None:
        print('--id_list is specified. Retrieving metadata from the accession archive.')
        Entrez.email = args.entrez_email
        id_list_path = os.path.realpath(args.id_list)
        if not os.path.exists(id_list_path):
            raise FileNotFoundError('SRA ID list file not found: {}'.format(id_list_path))
        if not os.path.isfile(id_list_path):
            raise IsADirectoryError('SRA ID list path exists but is not a file: {}'.format(id_list_path))
        sra_id_list = _read_sra_id_list(id_list_path)
        metadata_frames = _fetch_id_list_metadata_frames(args, sra_id_list)
        if len(metadata_frames)==0:
            raise RuntimeError('No associated SRA is found with --id_list.')
        metadata = Metadata.from_DataFrame(pandas.concat(metadata_frames, ignore_index=True))
        print('Filtering SRA entries with --layout:', args.layout)
        layout = get_layout(args, metadata)
        layout_series = metadata.df['lib_layout'].fillna('').astype(str).str.strip().str.lower()
        metadata.df = metadata.df.loc[(layout_series == layout), :]
        if args.sci_name is not None:
            print('Filtering SRA entries with --sci_name:', args.sci_name)
            sci_series = metadata.df['scientific_name'].fillna('').astype(str).str.strip()
            metadata.df = metadata.df.loc[(sci_series == str(args.sci_name).strip()), :]
    if (args.id is None)&(args.id_list is None):
        metadata = load_metadata(args)
    else:
        if has_gsa_rows(metadata.df):
            capture_gsa_accession_source(args, metadata, sra_id_list if args.id_list is not None else [args.id])
        metadata = _apply_batch_to_entrez_metadata(metadata, args)
    metadata.df['total_bases'] = pandas.to_numeric(metadata.df['total_bases'], errors='coerce')
    metadata.df['spot_length'] = pandas.to_numeric(metadata.df['spot_length'], errors='coerce')
    return metadata


def _get_getfastq_resume_stats_row(sra_stat):
    stats_row = read_getfastq_stats_row(sra_stat['getfastq_sra_dir'], sra_stat['sra_id'])
    if stats_row is None:
        raise ValueError('A valid getfastq_stats.tsv row is required for resume.')
    missing_columns = [col for col in GETFASTQ_RESUME_STATS_COLUMNS if col not in stats_row.index]
    if missing_columns:
        raise ValueError(
            'getfastq_stats.tsv predates resumable getfastq and lacks column(s): {}'.format(
                ', '.join(missing_columns)
            )
        )
    return stats_row


def _snapshot_getfastq_stats_row(stats_row):
    return {
        column_name: _normalize_getfastq_resume_value(stats_row[column_name])
        for column_name in GETFASTQ_STATS_COLUMNS + GETFASTQ_RESUME_STATS_COLUMNS + sampling.STATS_COLUMNS
        if column_name in stats_row.index
    }


def validate_getfastq_resume_output(
    sra_stat, state=None, is_private=False, full_validation=True, *, validated_outputs=None,
):
    run_dir = sra_stat['getfastq_sra_dir']
    stats_row = _get_getfastq_resume_stats_row(sra_stat)
    zero_output_stage = _detect_zero_output_stage_from_stats(run_dir, sra_stat['sra_id'])
    if is_private:
        has_private_output = any(
            os.path.isfile(os.path.join(run_dir, candidate_name))
            for candidates in _get_getfastq_output_candidates(sra_stat)
            for candidate_name in candidates
        )
        if has_private_output:
            zero_output_stage = None
    output_names = []
    for output_name, sentinel_name in _get_getfastq_output_candidates(sra_stat):
        output_path = os.path.join(run_dir, output_name)
        sentinel_path = os.path.join(run_dir, sentinel_name)
        output_exists = os.path.isfile(output_path)
        sentinel_exists = os.path.isfile(sentinel_path)
        if output_exists and sentinel_exists:
            raise ValueError('Both FASTQ and safely-removed sentinel exist: {}, {}'.format(output_path, sentinel_path))
        if zero_output_stage is not None:
            if output_exists or sentinel_exists:
                raise ValueError(
                    'Stats report zero output after {}, but an output marker exists.'.format(zero_output_stage)
                )
            continue
        if not output_exists and not sentinel_exists:
            raise FileNotFoundError('Expected getfastq output is missing: {}'.format(output_path))
        output_names.append(output_name if output_exists else sentinel_name)

    if state is not None and 'sampling_manifest_sha256' in state:
        if state['sampling_manifest_sha256'] != sampling.manifest_digest(run_dir):
            raise ValueError('sampling manifest changed or is missing')
    current_snapshots = _snapshot_getfastq_outputs(run_dir, output_names)
    if (state is not None) and (state.get('outputs') != current_snapshots):
        raise ValueError(
            'getfastq output snapshot differs from the published resume state for {}.'.format(
                sra_stat['sra_id']
            )
        )
    validated = {'stats_row': stats_row, 'outputs': current_snapshots, 'zero_output_stage': zero_output_stage}
    if not full_validation:
        return validated
    cache_key = (run_dir, sra_stat['layout'])
    if validated_outputs is not None and validated_outputs.get(cache_key) == current_snapshots:
        return validated

    actual_output_names = []
    for output_name in output_names:
        if output_name.endswith('.safely_removed'):
            continue
        actual_output_names.append(output_name)
    if sra_stat['layout'] == 'paired':
        if len(actual_output_names) == 1:
            raise ValueError(
                'Paired final getfastq output mixes a FASTQ and safely-removed sentinel '
                'for {}.'.format(sra_stat['sra_id'])
            )
        if len(actual_output_names) == 2:
            validate_paired_fastq_record_counts(
                sra_stat=sra_stat,
                output_dir=run_dir,
                ext='.amalgkit.fastq.gz',
            )
    else:
        for output_name in actual_output_names:
            output_path = os.path.join(run_dir, output_name)
            record_count = shared_validate_fastq_structure(output_path)
            if record_count <= 0:
                raise ValueError(
                    'Final getfastq FASTQ contains no reads: {}'.format(
                        output_path
                    )
                )
    if validated_outputs is not None:
        # The same invocation may recheck this run after releasing its lock.
        # Only reuse structural validation for the exact files that were read.
        if _snapshot_getfastq_outputs(run_dir, output_names) != current_snapshots:
            raise ValueError('getfastq outputs changed during FASTQ validation for {}.'.format(sra_stat['sra_id']))
        validated_outputs[cache_key] = current_snapshots
    return validated


def restore_getfastq_stats(metadata, sra_stat, stats_row):
    ind_sra = sra_stat.get('metadata_idx')
    if ind_sra is None:
        ind_sra = get_metadata_row_index_by_run(metadata, sra_stat['sra_id'])
    for column_name in GETFASTQ_STATS_COLUMNS + GETFASTQ_RESUME_STATS_COLUMNS + sampling.STATS_COLUMNS:
        if (column_name in metadata.df.columns) and (column_name in stats_row.index):
            metadata.df.at[ind_sra, column_name] = stats_row[column_name]
    return metadata


def write_getfastq_run_state(args, sra_stat, g, run_metadata, phase, full_validation=True):
    if phase not in [GETFASTQ_PHASE_FIRST_ROUND, GETFASTQ_PHASE_SECOND_ROUND_IN_PROGRESS, GETFASTQ_PHASE_COMPLETE]:
        raise ValueError('Unsupported getfastq resume phase: {}'.format(phase))
    is_private = False
    ind_sra = sra_stat.get('metadata_idx')
    if ind_sra is None:
        ind_sra = get_metadata_row_index_by_run(run_metadata, sra_stat['sra_id'])
    if 'private_file' in run_metadata.df.columns:
        is_private = is_private_file_value(run_metadata.df.at[ind_sra, 'private_file'])
    if phase == GETFASTQ_PHASE_SECOND_ROUND_IN_PROGRESS:
        output_names = []
        for output_name, sentinel_name in _get_getfastq_output_candidates(sra_stat):
            if os.path.isfile(os.path.join(sra_stat['getfastq_sra_dir'], output_name)):
                output_names.append(output_name)
            elif os.path.isfile(os.path.join(sra_stat['getfastq_sra_dir'], sentinel_name)):
                output_names.append(sentinel_name)
        outputs = _snapshot_getfastq_outputs(sra_stat['getfastq_sra_dir'], output_names)
        stats_row = _get_getfastq_resume_stats_row(sra_stat)
    else:
        validated = validate_getfastq_resume_output(
            sra_stat,
            state=None,
            is_private=is_private,
            full_validation=full_validation,
        )
        outputs = validated['outputs']
        stats_row = validated['stats_row']
    payload = {
        'schema_version': GETFASTQ_RESUME_SCHEMA_VERSION,
        'run': sra_stat['sra_id'],
        'layout': sra_stat['layout'],
        'fingerprint': build_getfastq_run_fingerprint(args, sra_stat, g, run_metadata),
        'phase': phase,
        'outputs': outputs,
        'stats': _snapshot_getfastq_stats_row(stats_row),
    }
    if sampling.random_sampling(args, run_metadata.df.loc[ind_sra]):
        payload['sampling_manifest_sha256'] = sampling.manifest_digest(sra_stat['getfastq_sra_dir'])
    if 'public_read_format' in sra_stat:
        payload['public_read_format'] = sra_stat['public_read_format']
    for key in ('original_fastq_identity', 'public_read_fallback'):
        if key in sra_stat:
            payload[key] = sra_stat[key]
    _atomic_write_json(payload, get_getfastq_run_state_path(sra_stat['getfastq_sra_dir']))
    return payload


def discard_getfastq_run_resume_data(sra_stat, reason):
    run_dir = sra_stat['getfastq_sra_dir']
    print('Discarding incomplete or incompatible getfastq output for {}: {}'.format(sra_stat['sra_id'], reason))
    for entry_name in find_run_prefixed_entries(list_run_dir_files(run_dir), sra_stat['sra_id']):
        entry_path = os.path.join(run_dir, entry_name)
        if entry_name.endswith('.sra'):
            continue
        if sra_stat.get('_gsa_fastp_checkpoint_stats') is not None and entry_name.endswith(_FASTP_OUTPUT_EXT):
            continue
        if os.path.isdir(entry_path) and (not os.path.islink(entry_path)):
            shutil.rmtree(entry_path)
        elif os.path.lexists(entry_path):
            os.remove(entry_path)
    for entry_name in ['getfastq_stats.tsv', GETFASTQ_RUN_STATE_FILENAME, sampling.MANIFEST, 'mmseqs_rrna_work', 'mmseqs_contam_work']:
        entry_path = os.path.join(run_dir, entry_name)
        if os.path.isdir(entry_path) and (not os.path.islink(entry_path)):
            shutil.rmtree(entry_path)
        elif os.path.lexists(entry_path):
            os.remove(entry_path)


def _validate_published_getfastq_resume_state(args, sra_stat, g, run_metadata, state):
    if state.get('schema_version') != GETFASTQ_RESUME_SCHEMA_VERSION:
        raise ValueError('resume-state schema version differs')
    if state.get('run') != sra_stat['sra_id'] or state.get('layout') != sra_stat['layout']:
        raise ValueError('resume-state run or layout differs')
    if state.get('fingerprint') != build_getfastq_run_fingerprint(args, sra_stat, g, run_metadata):
        raise ValueError('getfastq options, target size, or run metadata changed')
    selected_format = state.get('public_read_format')
    requested_format = getattr(args, 'read_source_format', 'auto')
    if (
        selected_format is not None and requested_format not in ('auto', selected_format)
        and getattr(args, 'allow_read_format_fallback', False) is not True
    ):
        raise ValueError('getfastq resume state uses a different public read format')
    phase = state.get('phase')
    if phase == GETFASTQ_PHASE_SECOND_ROUND_IN_PROGRESS:
        raise ValueError('the previous 2nd round did not complete')
    if phase not in [GETFASTQ_PHASE_FIRST_ROUND, GETFASTQ_PHASE_COMPLETE]:
        raise ValueError('unknown resume phase: {}'.format(phase))
    ind_sra = sra_stat.get('metadata_idx')
    if ind_sra is None:
        ind_sra = get_metadata_row_index_by_run(run_metadata, sra_stat['sra_id'])
    if sampling.random_sampling(args, run_metadata.df.loc[ind_sra]) and not state.get('sampling_manifest_sha256'):
        raise ValueError('sampling manifest changed or is missing')
    return phase


def _validate_published_getfastq_resume_output(
    sra_stat, state, is_private, full_validation=True, *, validated_outputs=None,
):
    validated = validate_getfastq_resume_output(
        sra_stat, state=state, is_private=is_private, full_validation=full_validation,
        validated_outputs=validated_outputs,
    )
    if state is not None and state.get('stats') != _snapshot_getfastq_stats_row(validated['stats_row']):
        raise ValueError('getfastq stats differ from the published resume state')
    return validated


def inspect_getfastq_resume_output(args, sra_stat, g, run_metadata):
    run_dir = sra_stat['getfastq_sra_dir']
    state_path = get_getfastq_run_state_path(run_dir)
    has_resume_candidate = os.path.isfile(state_path) or os.path.isfile(os.path.join(run_dir, 'getfastq_stats.tsv'))
    has_resume_candidate |= any(
        os.path.isfile(os.path.join(run_dir, candidate_name))
        for candidates in _get_getfastq_output_candidates(sra_stat)
        for candidate_name in candidates
    )
    if not has_resume_candidate:
        return None
    try:
        ind_sra = sra_stat.get('metadata_idx')
        if ind_sra is None:
            ind_sra = get_metadata_row_index_by_run(run_metadata, sra_stat['sra_id'])
        state = read_getfastq_run_state(run_dir)
        if state is not None:
            phase = _validate_published_getfastq_resume_state(args, sra_stat, g, run_metadata, state)
        else:
            if is_private_file_value(run_metadata.df.loc[ind_sra].get('private_file', '')):
                raise ValueError('legacy private output has no source-content provenance')
            if sampling.random_sampling(args, run_metadata.df.loc[ind_sra]):
                raise ValueError('legacy output has no random-sampling provenance')
            if bool(getattr(args, 'treat_identical_paired_as_single', False)):
                raise ValueError('legacy output has no record of the mate-conversion option')
            phase = GETFASTQ_PHASE_FIRST_ROUND
        is_private = (
            ('private_file' in run_metadata.df.columns)
            and (is_private_file_value(run_metadata.df.at[ind_sra, 'private_file']))
        )
        validated = _validate_published_getfastq_resume_output(
            sra_stat, state, is_private,
            validated_outputs=getattr(args, '_validated_getfastq_outputs', None),
        )
        if validated['zero_output_stage'] is not None:
            phase = GETFASTQ_PHASE_COMPLETE
        if state is None:
            state = write_getfastq_run_state(
                args,
                sra_stat,
                g,
                run_metadata,
                phase,
                full_validation=False,
            )
            print('Adopted validated legacy getfastq output for resume: {}'.format(sra_stat['sra_id']))
        selected_format = state.get('public_read_format')
        if selected_format is not None:
            if selected_format not in ('fastq', 'sra'):
                raise ValueError('Invalid public read format in the getfastq resume state')
            sra_stat['public_read_format'] = selected_format
            sra_stat['read_format_locked'] = True
        original_identity = state.get('original_fastq_identity')
        if original_identity is not None:
            if not isinstance(original_identity, str) or re.fullmatch(r'[0-9a-f]{64}', original_identity) is None:
                raise ValueError('Invalid original FASTQ identity in the getfastq resume state')
            sra_stat['original_fastq_identity'] = original_identity
        if isinstance(state.get('public_read_fallback'), dict):
            sra_stat['public_read_fallback'] = state['public_read_fallback']
        return {
            'phase': phase,
            'stats_row': validated['stats_row'],
            'state': state,
        }
    except Exception as exc:
        discard_getfastq_run_resume_data(sra_stat, str(exc))
        return None


def _rebind_getfastq_run_state(args, source_dir, sra_stat, g, metadata):
    destination_dir = sra_stat['getfastq_sra_dir']
    if os.path.samefile(source_dir, destination_dir):
        raise ValueError('Source and destination getfastq run directories must be distinct.')
    source_stat = dict(sra_stat, getfastq_sra_dir=source_dir)
    stats_name = 'getfastq_stats.tsv'
    companion_names = [GETFASTQ_RUN_STATE_FILENAME, stats_name]
    source_companions = _snapshot_getfastq_outputs(source_dir, companion_names, allow_symlinks=False)
    destination_companions = _snapshot_getfastq_outputs(destination_dir, companion_names, allow_symlinks=False)
    source_state = read_getfastq_run_state(source_dir)
    destination_state = read_getfastq_run_state(destination_dir)
    if source_state is None or destination_state is None:
        raise ValueError('Both directories require a published getfastq resume state.')
    phase = _validate_published_getfastq_resume_state(args, source_stat, g, metadata, source_state)
    if 'sampling_manifest_sha256' in source_state:
        companion_names.append(sampling.MANIFEST)
        source_companions += _snapshot_getfastq_outputs(source_dir, [sampling.MANIFEST], allow_symlinks=False)
        destination_companions += _snapshot_getfastq_outputs(destination_dir, [sampling.MANIFEST], allow_symlinks=False)
    output_names = [name for name, _ in _get_getfastq_output_candidates(sra_stat)]
    source_outputs = _snapshot_getfastq_outputs(source_dir, output_names, allow_symlinks=False)
    destination_outputs = _snapshot_getfastq_outputs(destination_dir, output_names, allow_symlinks=False)
    if source_state.get('outputs') != source_outputs:
        raise ValueError('Original FASTQ snapshot differs from the published resume state.')
    rebound_state = dict(source_state, outputs=destination_outputs)
    if destination_state != source_state and destination_state != rebound_state:
        raise ValueError('Copied resume state differs from the original published state.')

    is_private = is_private_file_value(metadata.df.loc[sra_stat['metadata_idx']].get('private_file', ''))
    _validate_published_getfastq_resume_output(source_stat, source_state, is_private)
    _validate_published_getfastq_resume_output(sra_stat, rebound_state, is_private, full_validation=False)
    for name in [stats_name, *output_names]:
        if _sha256_regular_file(os.path.join(source_dir, name)) != _sha256_regular_file(
            os.path.join(destination_dir, name)
        ):
            raise ValueError('Copied file differs from the original: {}'.format(name))
    for run_dir, files in [
        (source_dir, source_companions + source_outputs),
        (destination_dir, destination_companions + destination_outputs),
    ]:
        if _snapshot_getfastq_outputs(run_dir, companion_names + output_names, allow_symlinks=False) != files:
            raise ValueError('Files changed while verifying the getfastq copy: {}'.format(run_dir))
    if destination_state != rebound_state:
        _atomic_write_json(rebound_state, get_getfastq_run_state_path(destination_dir))
        print('Rebound copied getfastq resume state for {} (phase={}).'.format(sra_stat['sra_id'], phase), flush=True)
    else:
        print('Copied getfastq resume state already verified for {}.'.format(sra_stat['sra_id']), flush=True)


def is_getfastq_output_present(sra_stat, files=None):
    if files is None:
        files = list_run_dir_files(sra_stat['getfastq_sra_dir'])
    sra_stat = detect_layout_from_file(sra_stat, files=files)
    zero_output_stage = _detect_zero_output_stage_from_stats(sra_stat['getfastq_sra_dir'], sra_stat['sra_id'])
    prefixes = [sra_stat['sra_id'], ]
    if sra_stat['layout'] == 'single':
        sub_exts = ['', ]
    elif sra_stat['layout'] == 'paired':
        sub_exts = ['_1', '_2']
    exts = ['.amalgkit.fastq.gz', ]
    is_output_present = True
    for prefix, sub_ext, ext in itertools.product(prefixes, sub_exts, exts):
        out_name1 = prefix + sub_ext + ext
        out_name2 = prefix + sub_ext + ext + '.safely_removed'
        out_path1 = os.path.join(sra_stat['getfastq_sra_dir'], out_name1)
        out_path2 = os.path.join(sra_stat['getfastq_sra_dir'], out_name2)
        is_out1 = out_name1 in files
        is_out2 = out_name2 in files
        if is_out1 and (not is_out2) and (zero_output_stage is not None):
            print(
                'Ignoring getfastq output because {} retained zero reads: {}'.format(
                    zero_output_stage,
                    out_path1,
                )
            )
            is_out1 = False
        if is_out1:
            print('getfastq output detected: {}'.format(out_path1))
        if is_out2:
            print('getfastq output detected: {}'.format(out_path2))
        is_output_present = bool(is_output_present and (is_out1 or is_out2))
    return is_output_present


def filter_getfastq_eligible_metadata(metadata):
    eligible_mask = pandas.Series(True, index=metadata.df.index)
    if 'exclusion' in metadata.df.columns:
        exclusion = (
            metadata.df.loc[:, 'exclusion']
            .fillna('')
            .astype(str)
            .str.strip()
            .str.lower()
        )
        if exclusion.ne('').any():
            eligible_mask &= exclusion.eq('no')
    if 'is_sampled' in metadata.df.columns:
        sampled = (
            metadata.df.loc[:, 'is_sampled']
            .fillna('')
            .astype(str)
            .str.strip()
            .str.lower()
        )
        if sampled.ne('').any():
            invalid_sampled = sorted(
                set(
                    sampled.loc[
                        (sampled != '') & (~sampled.isin({'yes', 'no'}))
                    ].tolist()
                )
            )
            if invalid_sampled:
                raise ValueError(
                    'Column "is_sampled" contains invalid flag(s): {}'.format(
                        ', '.join(invalid_sampled)
                    )
                )
            eligible_mask &= sampled.eq('yes')
    metadata.df = metadata.df.loc[eligible_mask, :].copy().reset_index(drop=True)
    if metadata.df.shape[0] == 0:
        raise ValueError(
            'No eligible getfastq rows remained after exclusion/is_sampled filtering.'
        )
    return metadata


def remove_experiment_without_run(metadata):
    num_all_run = metadata.df.shape[0]
    run_ids = metadata.df.loc[:, 'run'].fillna('').astype(str).str.strip()
    metadata.df['run'] = run_ids
    is_missing_run = (run_ids == '')
    num_missing_run = is_missing_run.sum()
    if (num_missing_run > 0):
        print('There are {} out of {} Experiments without Run ID. Removing.'.format(num_missing_run, num_all_run))
        metadata.df = metadata.df.loc[~is_missing_run, :]
    return metadata


def collect_valid_run_ids(run_values, unique=False):
    run_ids = []
    seen = set()
    for run_value in run_values:
        if pandas.isna(run_value):
            continue
        run_id = str(run_value).strip()
        if run_id == '':
            continue
        if unique and (run_id in seen):
            continue
        seen.add(run_id)
        run_ids.append(run_id)
    validate_unique_run_ids(run_ids, context='getfastq inputs')
    return run_ids

def initialize_columns(metadata, g):
    time_keys = ['time_start_1st', 'time_end_1st', 'time_start_2nd', 'time_end_2nd',]
    duration_keys = list(GETFASTQ_DURATION_COLUMNS)
    spot_keys = ['spot_start_1st', 'spot_end_1st', 'spot_start_2nd', 'spot_end_2nd',]
    keys = (['num_dumped', 'num_rejected', 'num_written', 'num_fastp_in', 'num_fastp_out',
             'num_rrna_in', 'num_rrna_out', 'num_contam_in', 'num_contam_out', 'bp_amalgkit',
             'bp_dumped', 'bp_rejected', 'bp_written', 'bp_fastp_in', 'bp_fastp_out',
             'bp_rrna_in', 'bp_rrna_out', 'bp_contam_in', 'bp_contam_out', 'bp_discarded', 'spot_length_amalgkit',
             'bp_still_available', 'bp_specified_for_extraction','rate_obtained','layout_amalgkit',
             'fastp_duplication_rate', 'fastp_insert_size_peak',]
            + time_keys + duration_keys + spot_keys)
    for key in keys:
        if key=='layout_amalgkit':
            metadata.df[key] = pandas.Series([''] * metadata.df.shape[0], index=metadata.df.index, dtype=object)
        elif key in ['rate_obtained', 'fastp_duplication_rate', 'fastp_insert_size_peak']:
            metadata.df.loc[:, key] = numpy.nan
        elif key in (time_keys + duration_keys):
            metadata.df.loc[:, key] = 0.0
        else:
            metadata.df.loc[:,key] = 0
    for key in sampling.STATS_COLUMNS:
        if key in sampling.RANGE_COLUMNS + ['getfastq_sampling_candidate_spots', 'getfastq_sampling_candidate_bp']:
            metadata.df[key] = 0
        else:
            metadata.df[key] = pandas.Series([''] * len(metadata.df), index=metadata.df.index, dtype=object)
    metadata.df.loc[:, 'bp_until_target_size'] = g['num_bp_per_sra']
    # Fragment metadata is not a read/spot statistic. Preserve raw strings so
    # quant can validate them and distinguish invalid values from missing cells.
    cols = ['total_spots','total_bases','size','spot_length']
    for col in cols:
        if any([ dtype in str(metadata.df[col].dtype) for dtype in ['str','object'] ]):
            metadata.df[col] = metadata.df.loc[:,col].astype(str).str.replace('^$', 'nan', regex=True).astype(float)
    for col in (time_keys + duration_keys):
        metadata.df[col] = metadata.df[col].astype(float)
    return metadata

def get_target_obtained_bp(metadata, g):
    rows = metadata.df
    if 'sampling_run_ids' in g:
        rows = rows.loc[rows['run'].astype(str).isin(g['sampling_run_ids'])]
    return rows['bp_amalgkit'].sum()


def extract_random_spots(args, sra_stat, metadata, g, start, end):
    """Select intact spots from unfiltered input once per round."""
    sampling.validate_options(args)
    ind = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    row = metadata.df.loc[ind]
    work_dir, run = sra_stat['getfastq_sra_dir'], sra_stat['sra_id']
    total = int(sra_stat['total_spot'])
    original_layout = sra_stat['layout']
    suffixes = ['_1', '_2'] if original_layout == 'paired' else ['']
    outputs = [os.path.join(work_dir, run + suffix + '.fastq.gz') for suffix in suffixes]
    raw_args = clone_namespace(args, min_read_length=0)
    previous_counts = {col: metadata.df.at[ind, col] for col in sampling.COUNT_COLUMNS}
    if is_private_file_value(row.get('private_file', '')):
        paths = [str(row['read1_path'])]
        if original_layout == 'paired':
            paths.append(str(row['read2_path']))
        if set(map(os.path.realpath, paths)) & set(map(os.path.realpath, outputs)):
            raise ValueError('Private sampling output must not replace a source FASTQ')
    elif is_gsa_row(row):
        paths = []  # Stream the locked, validated cache without a full intermediate.
    else:
        # A single complete dump per round, never one dump per selected position.
        guard_fasterq_full_dump_disk_space(sra_stat=sra_stat, size_check=normalize_fasterq_size_check(
            getattr(args, 'fasterq_size_check', True)), reason='Random sampling scans the complete run.')
        metadata, sra_stat, _ = run_fasterq_dump(
            sra_stat, raw_args, metadata, 1, total, return_file_state=True)
        if sra_stat['layout'] != original_layout:
            raise ValueError('Random sampling requires the declared input layout to match the dumped FASTQ')
        ext = get_or_detect_intermediate_extension(sra_stat, work_dir=work_dir)
        paths = [os.path.join(work_dir, run + suffix + ext) for suffix in suffixes]
    with ExitStack() as sources:
        if is_gsa_row(row) and not is_private_file_value(row.get('private_file', '')):
            spots = sources.enter_context(open_gsa_spots(args, row))
        else:
            spots = sampling.iter_spots(paths)
            sources.callback(spots.close)
        counts, manifest = sampling.sample_spots(
            spots, outputs, total=total, start=int(start), end=int(end),
            seed=getattr(args, 'sampling_seed', 0), run=run,
            min_length=int(args.min_read_length), run_dir=work_dir,
            provenance={'target_bp_per_run': g['num_bp_per_sra'], 'max_bp': g['max_bp'],
                        'budget_runs': g.get('sampling_run_ids'),
                        'source': 'private' if is_private_file_value(row.get('private_file', ''))
                        else 'gsa' if is_gsa_row(row) else 'sra-or-original-fastq'})
    for col, value in counts.items():
        metadata.df.at[ind, col] = previous_counts[col] + value
    for key, value in [('getfastq_sampling_candidate_spots', manifest['candidate_spots']),
                       ('getfastq_sampling_candidate_bp', manifest['candidate_bp']), ('getfastq_sampling_method', 'random'), ('getfastq_sampling_seed', str(manifest['seed'])),
                       ('getfastq_sampling_algorithm', sampling.ALGORITHM),
                       ('getfastq_sampling_input_sha256', manifest['input_sha256'])]:
        metadata.df.at[ind, key] = value
    if not is_private_file_value(row.get('private_file', '')):
        for path in paths:
            if path not in outputs and os.path.isfile(path):
                os.remove(path)
    set_current_intermediate_extension(sra_stat, '.fastq.gz')
    return metadata, sra_stat, RunFileState(work_dir=work_dir)


def finish_random_extraction(args, sra_stat, metadata, g, start, empty=False):
    """Account for selected/remaining bases even when a round yields no reads."""
    ind = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    metadata.df.at[ind, 'bp_still_available'] = (
        metadata.df.at[ind, 'getfastq_sampling_candidate_bp'] - metadata.df.at[ind, 'bp_dumped'])
    metadata.df.at[ind, 'bp_specified_for_extraction'] = metadata.df.at[ind, 'bp_dumped']
    bp_source = resolve_bp_amalgkit_source_column(args)
    metadata.df.at[ind, 'bp_amalgkit'] = metadata.df.at[ind, bp_source]
    metadata.df.at[ind, 'rate_obtained'] = metadata.df.at[ind, 'bp_amalgkit'] / g['num_bp_per_sra']
    metadata.df.at[ind, 'bp_until_target_size'] = g['num_bp_per_sra'] - metadata.df.at[ind, 'bp_amalgkit']
    if empty and int(start) > 1:
        # A valid empty addition keeps the nonempty first round intact. The
        # merged output is still subjected to ordinary full FASTQ validation.
        suffixes = ['_1', '_2'] if sra_stat['layout'] == 'paired' else ['']
        for suffix in suffixes:
            path = os.path.join(sra_stat['getfastq_sra_dir'], sra_stat['sra_id'] + suffix + '.amalgkit.fastq.gz')
            with atomic_output_path(path) as tmp:
                with gzip.open(tmp, 'wb'):
                    pass
    write_getfastq_stats(sra_stat=sra_stat, metadata=metadata, output_dir=sra_stat['getfastq_sra_dir'])
    return metadata


_GSA_FASTP_CHECKPOINT = 'getfastq_gsa_fastp_checkpoint.json'
_FASTP_OUTPUT_EXT = '.fastp.fastq.gz'


def _gsa_fastp_checkpoint_path(sra_stat):
    return os.path.join(sra_stat['getfastq_sra_dir'], _GSA_FASTP_CHECKPOINT)


def _gsa_fastp_checkpoint_eligible(args, row):
    return (
        is_gsa_row(row)
        and not is_private_file_value(row.get('private_file', ''))
        and bool(re.fullmatch('[0-9a-f]{64}', str(row.get('gsa_input_fingerprint', ''))))
        and getattr(args, 'read_name', '') == 'trinity'
        and not bool(getattr(args, 'treat_identical_paired_as_single', False))
        and not sampling.random_sampling(args, row)
        and get_filter_execution_order(args) == ['fastp']
    )


def _gsa_fastp_files(sra_stat):
    names = [name.removesuffix('.amalgkit.fastq.gz') + _FASTP_OUTPUT_EXT
             for name, _ in _get_getfastq_output_candidates(sra_stat)]
    snapshots = _snapshot_getfastq_outputs(sra_stat['getfastq_sra_dir'], names, allow_symlinks=False)
    for row in snapshots:
        # Shared filesystem clients may assign different device numbers.
        row.pop('dev')
        row.pop('target_dev')
        if row['size'] <= 0:
            raise ValueError('Empty filtered GSA FASTQ')
    return snapshots


def _gsa_fastp_key(args, sra_stat, g, metadata, start, end):
    return {'run': sra_stat['sra_id'], 'layout': sra_stat['layout'],
            'fingerprint': build_getfastq_run_fingerprint(args, sra_stat, g, metadata),
            'range': [int(start), int(end)]}


def _record_gsa_fastp_checkpoint(args, sra_stat, g, metadata, start, end, index):
    payload = dict(schema_version=1, inputs=_gsa_fastp_key(args, sra_stat, g, metadata, start, end),
                   files=_gsa_fastp_files(sra_stat), stats=_snapshot_getfastq_stats_row(metadata.df.loc[index]))
    _atomic_write_json(payload, _gsa_fastp_checkpoint_path(sra_stat))


def _read_gsa_fastp_checkpoint(args, sra_stat, g, metadata):
    path = _gsa_fastp_checkpoint_path(sra_stat)
    if not os.path.isfile(path):
        return None
    try:
        start, end = get_range(sra_stat, 10000, g['total_sra_bp'], g['max_bp'])
        with open(path, encoding='utf-8') as source:
            doc = json.load(source)
        if doc['schema_version'] != 1 or doc['inputs'] != _gsa_fastp_key(args, sra_stat, g, metadata, start, end):
            raise ValueError('fastp checkpoint inputs changed')
        if doc['files'] != _gsa_fastp_files(sra_stat):
            raise ValueError('filtered GSA FASTQ files changed')
        stats = doc['stats']
        if any(key not in stats for key in GETFASTQ_RESUME_STATS_COLUMNS) or int(stats['bp_fastp_out']) <= 0:
            raise ValueError('filtered GSA FASTQ statistics are incomplete')
        return stats
    except (OSError, TypeError, ValueError, KeyError) as error:
        print(f"Ignoring unusable fastp checkpoint for {sra_stat['sra_id']}: {error}", flush=True)
        return None


def _discard_gsa_fastp_checkpoint(sra_stat, *, remove_fastq=False):
    path = _gsa_fastp_checkpoint_path(sra_stat)
    if os.path.lexists(path):
        if remove_fastq:
            remove_intermediate_files(sra_stat, _FASTP_OUTPUT_EXT, sra_stat['getfastq_sra_dir'])
        os.unlink(path)


def sequence_extraction(args, sra_stat, metadata, g, start, end, runtime_context=None):
    runtime_context = ensure_getfastq_runtime_context(runtime_context)
    sra_id = sra_stat['sra_id']
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_id))
    prev_num_written = metadata.df.at[ind_sra, 'num_written']
    prev_bp_dumped = metadata.df.at[ind_sra, 'bp_dumped']
    prev_bp_written = metadata.df.at[ind_sra, 'bp_written']
    if sampling.random_sampling(args, metadata.df.loc[ind_sra]):
        metadata, sra_stat, run_file_state = extract_random_spots(args, sra_stat, metadata, g, start, end)
    elif is_gsa_row(metadata.df.loc[ind_sra]):
        counts = extract_gsa_run(args, metadata.df.loc[ind_sra], sra_stat['getfastq_sra_dir'], start, end, return_stats=True)
        for column, value in counts.items():
            metadata.df.at[ind_sra, column] += value
        run_file_state = RunFileState(work_dir=sra_stat['getfastq_sra_dir'])
        set_current_intermediate_extension(sra_stat, '.fastq.gz')
    else:
        metadata, sra_stat, run_file_state = run_fasterq_dump(
            sra_stat,
            args,
            metadata,
            start,
            end,
            return_file_state=True,
        )
    filter_order = get_filter_execution_order(args)
    if bool(getattr(args, 'treat_identical_paired_as_single', False)):
        metadata, sra_stat, run_file_state = maybe_treat_paired_as_single(
            sra_stat=sra_stat,
            metadata=metadata,
            work_dir=sra_stat['getfastq_sra_dir'],
            file_state=run_file_state,
            allow_conversion=True,
            return_file_state=True,
        )
        current_ext = get_or_detect_intermediate_extension(
            sra_stat,
            work_dir=sra_stat['getfastq_sra_dir'],
            file_state=run_file_state,
        )
        if (len(filter_order) == 0) and (current_ext == '.fastq'):
            run_file_state = compress_fasterq_output_files(
                sra_stat=sra_stat,
                args=args,
                file_state=run_file_state,
                return_file_state=True,
            )
            set_current_intermediate_extension(sra_stat, '.fastq.gz')
    delta_num_written = metadata.df.at[ind_sra, 'num_written'] - prev_num_written
    delta_bp_dumped = metadata.df.at[ind_sra, 'bp_dumped'] - prev_bp_dumped
    delta_bp_written = metadata.df.at[ind_sra, 'bp_written'] - prev_bp_written
    latest_stage_counts = {
        'num_spots': max(0, int(delta_num_written)),
        'bp_total': max(0, int(delta_bp_written)),
    }
    latest_stage_source = 'fasterq'
    metadata.df.at[ind_sra, 'bp_discarded'] += max(0, delta_bp_dumped - delta_bp_written)
    metadata.df.at[ind_sra,'layout_amalgkit'] = sra_stat['layout']
    use_random = sampling.random_sampling(args, metadata.df.loc[ind_sra])
    no_read_written = (delta_num_written == 0) if use_random else (metadata.df.at[ind_sra, 'num_written'] == 0)
    if no_read_written:
        if use_random:
            return finish_random_extraction(args, sra_stat, metadata, g, start, empty=True)
        write_getfastq_stats(sra_stat=sra_stat, metadata=metadata, output_dir=sra_stat['getfastq_sra_dir'])
        return metadata
    for filter_name in filter_order:
        if filter_name == 'fastp':
            prev_num_fastp_out = metadata.df.at[ind_sra, 'num_fastp_out']
            prev_bp_fastp_in = metadata.df.at[ind_sra, 'bp_fastp_in']
            prev_bp_fastp_out = metadata.df.at[ind_sra, 'bp_fastp_out']
            metadata, run_file_state = run_fastp(
                sra_stat,
                args,
                sra_stat['getfastq_sra_dir'],
                metadata,
                file_state=run_file_state,
                return_file_state=True,
            )
            delta_num_out = metadata.df.at[ind_sra, 'num_fastp_out'] - prev_num_fastp_out
            delta_in = metadata.df.at[ind_sra, 'bp_fastp_in'] - prev_bp_fastp_in
            delta_out = metadata.df.at[ind_sra, 'bp_fastp_out'] - prev_bp_fastp_out
            metadata.df.at[ind_sra, 'bp_discarded'] += max(0, delta_in - delta_out)
            latest_stage_counts = {
                'num_spots': convert_record_count_to_spot_count(
                    record_count=delta_num_out,
                    layout=sra_stat['layout'],
                ),
                'bp_total': max(0, int(delta_out)),
            }
            latest_stage_source = 'fastp'
            if _stage_counts_indicate_no_reads(latest_stage_counts):
                if use_random:
                    return finish_random_extraction(args, sra_stat, metadata, g, start, empty=True)
                return _stop_after_zero_output_stage(metadata, sra_stat, 'fastp')
            continue
        if filter_name == 'rrna':
            prev_rrna_in = metadata.df.at[ind_sra, 'bp_rrna_in']
            prev_rrna_out = metadata.df.at[ind_sra, 'bp_rrna_out']
            prev_num_rrna_out = metadata.df.at[ind_sra, 'num_rrna_out']
            rrna_known_input_counts = latest_stage_counts if (latest_stage_source == 'fastp') else None
            metadata, run_file_state = run_rrna_filter(
                sra_stat=sra_stat,
                args=args,
                output_dir=sra_stat['getfastq_sra_dir'],
                metadata=metadata,
                file_state=run_file_state,
                known_input_counts=rrna_known_input_counts,
                return_file_state=True,
            )
            delta_num_out = metadata.df.at[ind_sra, 'num_rrna_out'] - prev_num_rrna_out
            delta_in = metadata.df.at[ind_sra, 'bp_rrna_in'] - prev_rrna_in
            delta_out = metadata.df.at[ind_sra, 'bp_rrna_out'] - prev_rrna_out
            metadata.df.at[ind_sra, 'bp_discarded'] += max(0, delta_in - delta_out)
            latest_stage_counts = {
                'num_spots': max(0, int(delta_num_out)),
                'bp_total': max(0, int(delta_out)),
            }
            latest_stage_source = 'rrna'
            if _stage_counts_indicate_no_reads(latest_stage_counts):
                if use_random:
                    return finish_random_extraction(args, sra_stat, metadata, g, start, empty=True)
                return _stop_after_zero_output_stage(metadata, sra_stat, 'rrna')
            continue
        if filter_name == 'contam':
            prev_contam_in = metadata.df.at[ind_sra, 'bp_contam_in']
            prev_contam_out = metadata.df.at[ind_sra, 'bp_contam_out']
            prev_num_contam_out = metadata.df.at[ind_sra, 'num_contam_out']
            metadata, run_file_state = run_mmseqs_contam_filter(
                sra_stat=sra_stat,
                args=args,
                output_dir=sra_stat['getfastq_sra_dir'],
                metadata=metadata,
                runtime_context=runtime_context,
                file_state=run_file_state,
                return_file_state=True,
            )
            delta_num_out = metadata.df.at[ind_sra, 'num_contam_out'] - prev_num_contam_out
            delta_in = metadata.df.at[ind_sra, 'bp_contam_in'] - prev_contam_in
            delta_out = metadata.df.at[ind_sra, 'bp_contam_out'] - prev_contam_out
            metadata.df.at[ind_sra, 'bp_discarded'] += max(0, delta_in - delta_out)
            latest_stage_counts = {
                'num_spots': max(0, int(delta_num_out)),
                'bp_total': max(0, int(delta_out)),
            }
            latest_stage_source = 'contam'
            if _stage_counts_indicate_no_reads(latest_stage_counts):
                if use_random:
                    return finish_random_extraction(args, sra_stat, metadata, g, start, empty=True)
                return _stop_after_zero_output_stage(metadata, sra_stat, 'contam')
            continue
        raise ValueError('Unsupported filter name in execution order: {}'.format(filter_name))
    keep_filtered = bool(sra_stat.get('_gsa_fastp_checkpoint_enabled'))
    if keep_filtered:
        _record_gsa_fastp_checkpoint(args, sra_stat, g, metadata, start, end, ind_sra)
    return _finish_read_processing(
        args, sra_stat, metadata, g, start, end, ind_sra, run_file_state, use_random, keep_filtered,
    )


def _finish_read_processing(args, sra_stat, metadata, g, start, end, ind_sra, run_file_state, use_random, keep_filtered):
    if args.read_name == 'trinity':
        keep_input = {'keep_input': True} if keep_filtered else {}
        rename_reads(
            sra_stat,
            args,
            sra_stat['getfastq_sra_dir'],
            file_state=run_file_state,
            return_file_state=True,
            **keep_input,
        )
    inext = get_or_detect_intermediate_extension(sra_stat, work_dir=sra_stat['getfastq_sra_dir'])
    outext = '.amalgkit.fastq.gz'
    rename_fastq(sra_stat, sra_stat['getfastq_sra_dir'], inext, outext, validate_fastq=True)
    if use_random:
        return finish_random_extraction(args, sra_stat, metadata, g, start)
    metadata.df.at[ind_sra,'bp_still_available'] = sra_stat['spot_length'] * (sra_stat['total_spot'] - end)
    bp_specified_for_extraction = sra_stat['spot_length'] * calculate_requested_spots(start, end)
    metadata.df.at[ind_sra, 'bp_specified_for_extraction'] += bp_specified_for_extraction
    bp_source_col = resolve_bp_amalgkit_source_column(args)
    metadata.df.at[ind_sra, 'bp_amalgkit'] = metadata.df.at[ind_sra, bp_source_col]
    metadata.df.at[ind_sra, 'rate_obtained'] = metadata.df.at[ind_sra, 'bp_amalgkit'] / g['num_bp_per_sra']
    metadata.df.at[ind_sra, 'bp_until_target_size'] -= metadata.df.at[ind_sra, 'bp_amalgkit']
    write_getfastq_stats(sra_stat=sra_stat, metadata=metadata, output_dir=sra_stat['getfastq_sra_dir'])
    return metadata

def sequence_extraction_1st_round(args, sra_stat, metadata, g, runtime_context=None):
    runtime_context = ensure_getfastq_runtime_context(runtime_context)
    offset = 10000
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    metadata.df.at[ind_sra, 'time_start_1st'] = time.time()
    use_random = sampling.random_sampling(args, metadata.df.loc[ind_sra])
    start, end = get_range(sra_stat, 1 if use_random else offset, g['total_sra_bp'], g['max_bp'])
    if use_random:
        end = min(int(sra_stat['total_spot']), int(end - start + 1))
        start = 1
    metadata.df.at[ind_sra, 'spot_length_amalgkit'] = sra_stat['spot_length']
    prefix = 'getfastq_sampling' if use_random else 'spot'
    metadata.df.at[ind_sra, prefix + '_start_1st'] = start
    metadata.df.at[ind_sra, prefix + '_end_1st'] = end
    pending = sra_stat.pop('_gsa_fastp_checkpoint_stats', None)
    if pending is None:
        metadata = sequence_extraction(args, sra_stat, metadata, g, start, end, runtime_context=runtime_context)
    else:
        restore_getfastq_stats(metadata, sra_stat, pandas.Series(pending))
        set_current_intermediate_extension(sra_stat, _FASTP_OUTPUT_EXT)
        run_file_state = RunFileState(work_dir=sra_stat['getfastq_sra_dir'])
        print(f"Resuming {sra_stat['sra_id']} after fastp", flush=True)
        metadata = _finish_read_processing(
            args, sra_stat, metadata, g, start, end, ind_sra, run_file_state, False, True,
        )
    txt = 'Time elapsed for 1st-round sequence extraction: {}, {:,.1f} sec'
    print(txt.format(sra_stat['sra_id'], int(time.time() - g['start_time'])))
    print('\n--- getfastq 1st-round sequence generation report ---')
    print_read_stats(args, metadata, g, sra_stat, individual=False)
    txt = '{:.2f}% of reads were obtained in the 1st-round sequence generation: {:,} bp out of the individual target amount of {:,} bp'
    percent_obtained = metadata.df.at[ind_sra,'rate_obtained']*100
    bp_amalgkit = metadata.df.at[ind_sra, 'bp_amalgkit']
    print(txt.format(percent_obtained, bp_amalgkit, g['num_bp_per_sra']), flush=True)
    metadata.df.at[ind_sra, 'time_end_1st'] = time.time()
    elapsed_time = metadata.df.at[ind_sra, 'time_end_1st'] - metadata.df.at[ind_sra, 'time_start_1st']
    txt = 'Time elapsed for 1st-round sequence extraction: {}, {:,.1f} sec'
    print(txt.format(sra_stat['sra_id'], elapsed_time))
    print('')
    return metadata

def sequence_extraction_2nd_round(args, sra_stat, metadata, g, runtime_context=None):
    runtime_context = ensure_getfastq_runtime_context(runtime_context)
    print('Starting the 2nd-round sequence extraction.')
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    metadata.df.at[ind_sra,'time_start_2nd'] = time.time()
    ext_main = '.amalgkit.fastq.gz'
    ext_1st_tmp = '.amalgkit_1st.fastq.gz'
    print('')
    sra_id = sra_stat['sra_id']
    layout = sra_stat['layout']
    prefix = 'getfastq_sampling' if sampling.random_sampling(args, metadata.df.loc[ind_sra]) else 'spot'
    start = metadata.df.at[ind_sra, prefix + '_start_2nd']
    end = metadata.df.at[ind_sra, prefix + '_end_2nd']
    if (start > end):
        txt = '{}: All spots have been extracted in the 1st trial. Cancelling the 2nd trial. start={:,}, end={:,}'
        print(txt.format(sra_id, start, end))
        return metadata
    no_read_in_1st = (metadata.df.at[ind_sra, 'bp_written'] == 0)
    if no_read_in_1st:
        print('No read was extracted in 1st round. Skipping 2nd round: {}'.format(sra_id))
        return metadata
    else:
        rename_fastq(sra_stat, sra_stat['getfastq_sra_dir'], inext=ext_main, outext=ext_1st_tmp)
    metadata = sequence_extraction(args, sra_stat, metadata, g, start, end, runtime_context=runtime_context)
    if (layout == 'single'):
        subexts = ['']
    elif (layout == 'paired'):
        subexts = ['_1', '_2']
    try:
        requested_workers = int(getattr(args, 'threads', 1))
    except (TypeError, ValueError):
        requested_workers = 1
    requested_workers = max(1, requested_workers)
    worker_count = min(len(subexts), requested_workers)

    def merge_single_subext(subext):
        added_path = os.path.join(sra_stat['getfastq_sra_dir'], sra_id + subext + ext_1st_tmp)
        adding_path = os.path.join(sra_stat['getfastq_sra_dir'], sra_id + subext + ext_main)
        if os.path.exists(added_path) and (not os.path.isfile(added_path)):
            raise IsADirectoryError('Dumped fastq path exists but is not a file: {}'.format(added_path))
        if os.path.exists(adding_path) and (not os.path.isfile(adding_path)):
            raise IsADirectoryError('Dumped fastq path exists but is not a file: {}'.format(adding_path))
        if not os.path.exists(added_path):
            raise FileNotFoundError('Dumped fastq not found: ' + added_path)
        if not os.path.exists(adding_path):
            raise FileNotFoundError('Dumped fastq not found: ' + adding_path)
        append_file_binary(adding_path, added_path)
        os.remove(adding_path)
        os.rename(added_path, adding_path)
        return subext

    if worker_count <= 1:
        for subext in subexts:
            merge_single_subext(subext)
    else:
        print(
            'Merging 2nd-round FASTQ chunks for {} using {:,} parallel worker(s).'.format(
                sra_id,
                worker_count,
            ),
            flush=True,
        )
        _, failures = run_tasks_with_optional_threads(
            task_items=subexts,
            task_fn=merge_single_subext,
            max_workers=worker_count,
        )
        if failures:
            details = '; '.join(['{}: {}'.format(subext, exc) for subext, exc in failures])
            raise_task_failures(
                failures,
                '2nd-round FASTQ merge failed for {}. {}'.format(sra_id, details),
            )
    if layout == 'paired':
        validate_paired_fastq_record_counts(sra_stat, sra_stat['getfastq_sra_dir'], ext_main)
    metadata.df.at[ind_sra, 'time_end_2nd'] = time.time()
    elapsed_time = metadata.df.at[ind_sra, 'time_end_2nd'] - metadata.df.at[ind_sra, 'time_start_2nd']
    txt = 'Time elapsed for 2nd-round sequence extraction: {}, {:,} sec'
    print(txt.format(sra_stat['sra_id'], elapsed_time))
    print('')
    return metadata

def record_private_fastq_input_stats(metadata, sra_stat, args):
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    single_path = None
    pair1_path = None
    pair2_path = None
    if sra_stat['layout'] == 'paired':
        pair1_path = os.path.join(
            sra_stat['getfastq_sra_dir'],
            sra_stat['sra_id'] + '_1.fastq.gz',
        )
        pair2_path = os.path.join(
            sra_stat['getfastq_sra_dir'],
            sra_stat['sra_id'] + '_2.fastq.gz',
        )
        expected_paths = [pair1_path, pair2_path]
    else:
        single_path = os.path.join(
            sra_stat['getfastq_sra_dir'],
            sra_stat['sra_id'] + '.fastq.gz',
        )
        expected_paths = [single_path]
    missing_paths = [path for path in expected_paths if not os.path.isfile(path)]
    if missing_paths:
        raise FileNotFoundError(
            'Private FASTQ input was not staged for {}: {}'.format(
                sra_stat['sra_id'],
                ', '.join(missing_paths),
            )
        )
    try:
        stats_by_path = scan_fastq_records_and_bases_with_seqkit_batch(
            path_fastq_paths=expected_paths,
            args=args,
        )
        path_stats = {
            path: stats_by_path[os.path.abspath(path)]
            for path in expected_paths
        }
    except Exception as exc:
        sys.stderr.write(
            'seqkit stats scan failed for private FASTQ input. '
            'Falling back to Python FASTQ parser. {}\n'.format(exc)
        )
        path_stats = {
            path: count_fastq_records_and_bases(path)
            for path in expected_paths
        }
    if sra_stat['layout'] == 'paired':
        num_pair1, bp_pair1 = path_stats[pair1_path]
        num_pair2, bp_pair2 = path_stats[pair2_path]
        if num_pair1 != num_pair2:
            raise ValueError(
                'Paired private FASTQ read count mismatch for {}: {} has {:,} records, '
                '{} has {:,} records.'.format(
                    sra_stat['sra_id'],
                    pair1_path,
                    num_pair1,
                    pair2_path,
                    num_pair2,
                )
            )
        num_spots = num_pair1
        bp_total = bp_pair1 + bp_pair2
    else:
        num_spots, bp_total = path_stats[single_path]
    if num_spots <= 0 or bp_total <= 0:
        raise ValueError(
            'Private FASTQ input contains no usable reads for {}.'.format(
                sra_stat['sra_id']
            )
        )
    metadata.df.at[ind_sra, 'num_dumped'] = num_spots
    metadata.df.at[ind_sra, 'num_written'] = num_spots
    metadata.df.at[ind_sra, 'bp_dumped'] = bp_total
    metadata.df.at[ind_sra, 'bp_written'] = bp_total
    metadata.df.at[ind_sra, 'bp_specified_for_extraction'] = bp_total
    metadata.df.at[ind_sra, 'spot_length_amalgkit'] = float(bp_total) / float(num_spots)
    metadata.df.at[ind_sra, 'layout_amalgkit'] = sra_stat['layout']
    return metadata


def sequence_extraction_private(metadata, sra_stat, args, runtime_context=None):
    runtime_context = ensure_getfastq_runtime_context(runtime_context)
    ind_sra = sra_stat.get('metadata_idx', get_metadata_row_index_by_run(metadata, sra_stat['sra_id']))
    required_columns = ['read1_path']
    if str(sra_stat.get('layout', '')).strip().lower() == 'paired':
        required_columns.append('read2_path')
    staged = []
    errors = []
    for col in required_columns:
        path_from_raw = metadata.df.at[ind_sra, col] if col in metadata.df.columns else None
        if pandas.isna(path_from_raw):
            path_from = ''
        else:
            path_from = str(path_from_raw).strip()
        if path_from == '' or path_from.lower() == 'nan':
            errors.append('Private fastq file path is missing in metadata column "{}".'.format(col))
            continue
        suffix = ''
        if sra_stat['layout'] == 'paired':
            suffix = '_1' if col == 'read1_path' else '_2'
        path_to = os.path.join(sra_stat['getfastq_sra_dir'], sra_stat['sra_id'] + suffix + '.fastq.gz')
        source = os.path.realpath(path_from)
        if not os.path.isfile(source):
            if os.path.exists(path_from) or os.path.exists(source):
                errors.append('Private fastq path exists but is not a file: {}'.format(path_from))
            else:
                errors.append('Private fastq file not found: {}'.format(path_from))
            continue
        staged.append((source, path_to, path_from))
    if errors:
        raise FileNotFoundError(' '.join(errors))
    for source, path_to, path_from in staged:
        if os.path.lexists(path_to):
            if os.path.isdir(path_to) and (not os.path.islink(path_to)):
                raise IsADirectoryError(
                    'Private output path exists but is not a file/symlink: {}'.format(path_to)
                )
            os.remove(path_to)
        if is_gzip_fastq_path(path_from) or is_gzip_fastq_path(source):
            os.symlink(src=source, dst=path_to)
        else:
            with atomic_output_path(path_to, suffix='.fastq.gz') as tmp_path:
                with open(source, 'rb') as handle, gzip.open(tmp_path, 'wb') as destination:
                    shutil.copyfileobj(handle, destination)
    metadata = record_private_fastq_input_stats(metadata=metadata, sra_stat=sra_stat, args=args)
    set_current_intermediate_extension(sra_stat, '.fastq.gz')
    latest_stage_counts = None
    latest_stage_source = None
    for filter_name in get_filter_execution_order(args):
        if filter_name == 'fastp':
            prev_num_fastp_out = metadata.df.at[ind_sra, 'num_fastp_out']
            prev_bp_fastp_out = metadata.df.at[ind_sra, 'bp_fastp_out']
            metadata = run_fastp(sra_stat, args, sra_stat['getfastq_sra_dir'], metadata)
            delta_num_out = metadata.df.at[ind_sra, 'num_fastp_out'] - prev_num_fastp_out
            delta_bp_out = metadata.df.at[ind_sra, 'bp_fastp_out'] - prev_bp_fastp_out
            latest_stage_counts = {
                'num_spots': convert_record_count_to_spot_count(
                    record_count=delta_num_out,
                    layout=sra_stat['layout'],
                ),
                'bp_total': max(0, int(delta_bp_out)),
            }
            latest_stage_source = 'fastp'
            if _stage_counts_indicate_no_reads(latest_stage_counts):
                return _stop_after_zero_output_stage(metadata, sra_stat, 'fastp')
            continue
        if filter_name == 'rrna':
            rrna_known_input_counts = latest_stage_counts if (latest_stage_source == 'fastp') else None
            metadata = run_rrna_filter(
                sra_stat=sra_stat,
                args=args,
                output_dir=sra_stat['getfastq_sra_dir'],
                metadata=metadata,
                known_input_counts=rrna_known_input_counts,
            )
            latest_stage_source = 'rrna'
            continue
        if filter_name == 'contam':
            prev_num_contam_out = metadata.df.at[ind_sra, 'num_contam_out']
            prev_bp_contam_out = metadata.df.at[ind_sra, 'bp_contam_out']
            metadata = run_mmseqs_contam_filter(
                sra_stat=sra_stat,
                args=args,
                output_dir=sra_stat['getfastq_sra_dir'],
                metadata=metadata,
                runtime_context=runtime_context,
            )
            delta_num_out = metadata.df.at[ind_sra, 'num_contam_out'] - prev_num_contam_out
            delta_bp_out = metadata.df.at[ind_sra, 'bp_contam_out'] - prev_bp_contam_out
            latest_stage_counts = {
                'num_spots': max(0, int(delta_num_out)),
                'bp_total': max(0, int(delta_bp_out)),
            }
            latest_stage_source = 'contam'
            continue
        raise ValueError('Unsupported filter name in execution order: {}'.format(filter_name))
    inext = get_or_detect_intermediate_extension(sra_stat, work_dir=sra_stat['getfastq_sra_dir'])
    if (inext=='no_extension_found')&(sra_stat['layout']=='paired'):
        raise ValueError('Paired-end file names may be invalid. They should contain _1 and _2 to indicate a pair: {}'.format(sra_stat['sra_id']))
    outext = '.amalgkit.fastq.gz'
    rename_fastq(sra_stat, sra_stat['getfastq_sra_dir'], inext, outext, validate_fastq=True)
    write_getfastq_stats(sra_stat=sra_stat, metadata=metadata, output_dir=sra_stat['getfastq_sra_dir'])
    return metadata

def check_metadata_validity(metadata):
    required_columns = ['run', 'total_bases', 'total_spots', 'spot_length']
    missing_columns = [col for col in required_columns if col not in metadata.df.columns]
    if len(missing_columns) > 0:
        raise ValueError(
            'Missing required metadata column(s) for getfastq: {}'.format(', '.join(missing_columns))
        )
    if metadata.df.shape[0] == 0:
        raise ValueError('No SRA entry found. Make sure whether --id or --id_list is compatible with --sci_name and --layout.')
    run_ids = metadata.df.loc[:, 'run'].fillna('').astype(str).str.strip()
    metadata.df['run'] = run_ids
    is_missing_run = (run_ids == '')
    if is_missing_run.any():
        raise ValueError('Missing Run ID(s) were detected in metadata.')
    unsafe_run_ids = []
    for run_id in run_ids.tolist():
        try:
            validate_safe_path_component(run_id, label='Run ID')
        except ValueError:
            unsafe_run_ids.append(run_id)
    if len(unsafe_run_ids) > 0:
        raise ValueError(
            'Unsafe Run ID(s) were detected in metadata. Run IDs must be single path components: {}'.format(
                ', '.join(unsafe_run_ids)
            )
        )
    duplicate_mask = run_ids.duplicated(keep=False)
    validate_unique_run_ids(run_ids, context='getfastq metadata')
    if duplicate_mask.any():
        duplicated_runs = run_ids.loc[duplicate_mask].drop_duplicates().tolist()
        raise ValueError('Duplicate Run ID(s) were detected in metadata: {}'.format(', '.join(duplicated_runs)))
    total_bases = pandas.to_numeric(metadata.df.loc[:, 'total_bases'], errors='coerce')
    is_total_bases_invalid = (~numpy.isfinite(total_bases.to_numpy(dtype=float))) | (total_bases <= 0)
    if is_total_bases_invalid.any():
        txt = 'Invalid value(s) of total_bases were detected in {}. Filling a placeholder value 999,999,999,999\n'
        run_ids = metadata.df.loc[is_total_bases_invalid, 'run'].astype(str).tolist()
        sys.stderr.write(txt.format(', '.join(run_ids)))
        total_bases.loc[is_total_bases_invalid] = 999999999999
    metadata.df['total_bases'] = total_bases.astype(int)

    total_spots = pandas.to_numeric(metadata.df.loc[:, 'total_spots'], errors='coerce')
    is_total_spots_invalid = (~numpy.isfinite(total_spots.to_numpy(dtype=float))) | (total_spots <= 0)
    if is_total_spots_invalid.any():
        spot_length = pandas.to_numeric(metadata.df.loc[is_total_spots_invalid, 'spot_length'], errors='coerce')
        new_values = metadata.df.loc[is_total_spots_invalid, 'total_bases'] / spot_length
        txt = 'Invalid value(s) of total_spots were detected in {}. Filling a placeholder value 999,999,999,999\n'
        run_ids = metadata.df.loc[is_total_spots_invalid, 'run'].astype(str).tolist()
        sys.stderr.write(txt.format(', '.join(run_ids)))
        invalid_new_values = (~numpy.isfinite(new_values.to_numpy(dtype=float))) | (new_values <= 0)
        new_values.loc[invalid_new_values] = 999999999999  # https://github.com/kfuku52/amalgkit/issues/110
        total_spots.loc[is_total_spots_invalid] = new_values.astype(int)
    metadata.df['total_spots'] = total_spots.astype(int)
    for run_id, total_bases in zip(metadata.df['run'].tolist(), metadata.df['total_bases'].tolist()):
        txt = 'Individual SRA size of {}: {:,} bp'
        print(txt.format(run_id, int(total_bases)))
    return metadata

def initialize_global_params(args, metadata):
    g = dict()
    g['start_time'] = time.time()
    max_bp_raw = str(args.max_bp).replace(',', '').strip()
    try:
        g['max_bp'] = int(max_bp_raw)
    except ValueError as exc:
        raise ValueError('--max_bp must be a positive integer: {}'.format(args.max_bp)) from exc
    if g['max_bp'] <= 0:
        raise ValueError('--max_bp must be > 0.')
    g['num_sra'] = metadata.df.shape[0]
    if g['num_sra'] <= 0:
        raise ValueError('No SRA entries were found in metadata.')
    target_metadata = metadata.df
    if sampling.random_sampling(args):
        target_metadata = metadata.df.loc[sampling.random_sampling_mask(args, metadata.df)]
        g['sampling_run_ids'] = sorted(target_metadata['run'].astype(str).tolist())
    target_runs = len(target_metadata)
    g['num_bp_per_sra'] = g['max_bp'] // max(1, target_runs)
    if g['num_bp_per_sra'] <= 0:
        raise ValueError(
            '--max_bp ({}) is too small for {:,} SRA runs. '
            'Increase --max_bp to at least {:,}.'.format(
                g['max_bp'],
                g['num_sra'],
                g['num_sra'],
            )
        )
    g['total_sra_bp'] = target_metadata.loc[:, 'total_bases'].sum()
    print('Number of SRAs to be processed: {:,}'.format(g['num_sra']))
    print('Total target size (--max_bp): {:,} bp'.format(g['max_bp']))
    print('The sum of SRA sizes: {:,} bp'.format(g['total_sra_bp']))
    print('Target size per SRA: {:,} bp'.format(g['num_bp_per_sra']))
    return g

def resolve_getfastq_run_lock_path(args, sra_id):
    sra_id = validate_safe_path_component(sra_id, label='Run ID')
    if getattr(args, 'read_stage', 'all') in ('prefetch', 'process'):
        lock_root = os.path.join(args.prefetch_dir, 'locks')
    else:
        lock_root = os.path.abspath(
            resolve_download_lock_dir(
                args,
                resolve_download_dir_fn=resolve_shared_download_dir,
            )
        )
    if os.path.lexists(lock_root) and (
        os.path.islink(lock_root) or not os.path.isdir(lock_root)
    ):
        raise NotADirectoryError(
            'Download lock path exists but is not a regular directory: {}'.format(
                lock_root
            )
        )
    os.makedirs(lock_root, exist_ok=True)
    run_lock_dir = os.path.join(lock_root, 'getfastq_runs')
    if os.path.lexists(run_lock_dir) and (
        os.path.islink(run_lock_dir) or not os.path.isdir(run_lock_dir)
    ):
        raise NotADirectoryError(
            'getfastq run-lock path exists but is not a regular directory: {}'.format(
                run_lock_dir
            )
        )
    os.makedirs(run_lock_dir, exist_ok=True)
    return os.path.join(run_lock_dir, '{}.lock'.format(sra_id))


def process_getfastq_run(args, row_index, sra_id, run_row_df, g, runtime_context=None):
    lock_path = resolve_getfastq_run_lock_path(args=args, sra_id=sra_id)
    with acquire_exclusive_lock(
        lock_path=lock_path,
        lock_label='getfastq run {}'.format(sra_id),
    ):
        return _process_getfastq_run_locked(
            args=args,
            row_index=row_index,
            sra_id=sra_id,
            run_row_df=run_row_df,
            g=g,
            runtime_context=runtime_context,
        )


def _process_getfastq_run_locked(
    args,
    row_index,
    sra_id,
    run_row_df,
    g,
    runtime_context=None,
):
    runtime_context = ensure_getfastq_runtime_context(runtime_context)
    print('')
    print('Processing SRA ID: {}'.format(sra_id))
    run_metadata = Metadata.from_DataFrame(run_row_df)
    sra_stat = get_sra_stat(sra_id, run_metadata, g['num_bp_per_sra'])
    sra_stat['getfastq_sra_dir'] = get_getfastq_run_dir(args, sra_id)
    sampling.validate_private_sources(args, run_metadata.df.iloc[0], sra_stat['getfastq_sra_dir'])
    run_dir_files = list_run_dir_files(sra_stat['getfastq_sra_dir'])
    if _gsa_fastp_checkpoint_eligible(args, run_metadata.df.iloc[0]):
        sra_stat['_gsa_fastp_checkpoint_enabled'] = True
        if not args.redo:
            sra_stat['_gsa_fastp_checkpoint_stats'] = _read_gsa_fastp_checkpoint(args, sra_stat, g, run_metadata)
    if args.redo:
        has_resume_artifacts = bool(run_dir_files) or any(
            os.path.lexists(os.path.join(sra_stat['getfastq_sra_dir'], entry_name))
            for entry_name in ['mmseqs_rrna_work', 'mmseqs_contam_work']
        )
        if has_resume_artifacts:
            discard_getfastq_run_resume_data(sra_stat, '--redo yes was specified')
            run_dir_files = list_run_dir_files(sra_stat['getfastq_sra_dir'])
        resume_result = None
    else:
        resume_result = inspect_getfastq_resume_output(args, sra_stat, g, run_metadata)
    if resume_result is not None:
        run_metadata = restore_getfastq_stats(run_metadata, sra_stat, resume_result['stats_row'])
        _discard_gsa_fastp_checkpoint(sra_stat, remove_fastq=bool(getattr(args, 'remove_tmp', False)))
        txt = 'Validated resumable output detected. Skipping the completed phase for {} (phase={}).'
        print(txt.format(sra_id, resume_result['phase']), flush=True)
        flag_private_file = False
        if 'private_file' in run_metadata.df.columns:
            flag_private_file = is_private_file_value(run_metadata.df.at[0, 'private_file'])
        return {
            'row_index': row_index,
            'sra_id': sra_id,
            'row': run_metadata.df.iloc[0].copy(),
            'flag_any_output_file_present': True,
            'flag_private_file': flag_private_file,
            'getfastq_sra_dir': sra_stat['getfastq_sra_dir'],
            'completion_phase': resume_result['phase'],
        }
    if sra_stat.get('_gsa_fastp_checkpoint_stats') is None:
        _discard_gsa_fastp_checkpoint(sra_stat)
        remove_old_intermediate_files(sra_id=sra_id, work_dir=sra_stat['getfastq_sra_dir'], files=run_dir_files)
    print('Library layout:', sra_stat['layout'])
    print('Number of reads:', "{:,}".format(sra_stat['total_spot']))
    print('Single/Paired read length:', sra_stat['spot_length'], 'bp')
    print('Total bases:', "{:,}".format(int(run_metadata.df.at[0, 'total_bases'])), 'bp')
    flag_private_file = False
    if 'private_file' in run_metadata.df.columns:
        if is_private_file_value(run_metadata.df.at[0, 'private_file']) and not sampling.random_sampling(args, run_metadata.df.iloc[0]):
            print('Processing {} as private data. --max_bp is disabled.'.format(sra_id), flush=True)
            flag_private_file = True
            sequence_extraction_private(run_metadata, sra_stat, args, runtime_context=runtime_context)
    if (not flag_private_file and sampling.random_sampling(args, run_metadata.df.iloc[0])
            and is_private_file_value(run_metadata.df.iloc[0].get('private_file', ''))):
        run_metadata = sequence_extraction_1st_round(args, sra_stat, run_metadata, g, runtime_context=runtime_context)
    elif not flag_private_file and is_gsa_row(run_metadata.df.iloc[0]):
        print('Processing {} as publicly available GSA FASTQ.'.format(sra_id), flush=True)
        run_metadata = sequence_extraction_1st_round(args, sra_stat, run_metadata, g, runtime_context=runtime_context)
    elif not flag_private_file:
        print('Processing {} as publicly available data from SRA.'.format(sra_id), flush=True)
        if getattr(args, 'read_stage', 'all') != 'process':
            download_started_at = time.perf_counter()
            download_sra(run_metadata, sra_stat, args, sra_stat['getfastq_sra_dir'], overwrite=False)
            run_metadata = accumulate_and_print_stage_duration(
                metadata=run_metadata,
                sra_stat=sra_stat,
                column_name='sec_sra_download',
                elapsed_seconds=(time.perf_counter() - download_started_at),
                stage_label='SRA download',
            )
        run_metadata = sequence_extraction_1st_round(args, sra_stat, run_metadata, g, runtime_context=runtime_context)
    zero_output_stage = _detect_zero_output_stage_from_stats(sra_stat['getfastq_sra_dir'], sra_id)
    completion_phase = (
        GETFASTQ_PHASE_COMPLETE
        if flag_private_file or (zero_output_stage is not None)
        else GETFASTQ_PHASE_FIRST_ROUND
    )
    write_getfastq_run_state(
        args,
        sra_stat,
        g,
        run_metadata,
        completion_phase,
        full_validation=False,
    )
    _discard_gsa_fastp_checkpoint(sra_stat, remove_fastq=bool(getattr(args, 'remove_tmp', False)))
    return {
        'row_index': row_index,
        'sra_id': sra_id,
        'row': run_metadata.df.iloc[0].copy(),
        'flag_any_output_file_present': False,
        'flag_private_file': bool(flag_private_file),
        'getfastq_sra_dir': sra_stat['getfastq_sra_dir'],
        'completion_phase': completion_phase,
    }


def _build_run_runtime_context_map(run_rows, runtime_context=None):
    if runtime_context is not None:
        shared_context = ensure_getfastq_runtime_context(runtime_context)
        return {
            sra_id: shared_context
            for _row_index, sra_id in run_rows
        }
    return {
        sra_id: GetfastqRuntimeContext()
        for _row_index, sra_id in run_rows
    }


def run_first_round_getfastq(args, metadata, run_rows, g, jobs, runtime_context=None):
    run_results_by_id = dict()
    runtime_context_by_run = _build_run_runtime_context_map(run_rows, runtime_context=runtime_context)
    if (jobs == 1) or (len(run_rows) <= 1):
        for row_index, sra_id in run_rows:
            run_results_by_id[sra_id] = process_getfastq_run(
                args=args,
                row_index=row_index,
                sra_id=sra_id,
                run_row_df=metadata.df.loc[[row_index], :].copy(),
                g=g,
                runtime_context=runtime_context_by_run[sra_id],
            )
        return run_results_by_id

    max_workers = min(jobs, len(run_rows))
    print('Running getfastq for {:,} SRA runs with {:,} parallel jobs.'.format(len(run_rows), max_workers), flush=True)
    results_by_row, failures = run_tasks_with_optional_threads(
        task_items=run_rows,
        task_fn=lambda run_row: process_getfastq_run(
            args,
            run_row[0],
            run_row[1],
            metadata.df.loc[[run_row[0]], :].copy(),
            g,
            runtime_context_by_run[run_row[1]],
        ),
        max_workers=max_workers,
        stop_scheduling_on_failure=True,
    )
    for run_row, run_result in results_by_row.items():
        run_results_by_id[run_row[1]] = run_result
    if failures:
        details = '; '.join(['{}: {}'.format(run_row[1], err) for run_row, err in failures])
        raise_task_failures(
            failures,
            'getfastq failed for {}/{} SRA runs. {}'.format(len(failures), len(run_rows), details),
        )
    return run_results_by_id


def apply_first_round_getfastq_results(metadata, run_rows, run_results_by_id):
    flag_private_file = False
    flag_any_output_file_present = False
    last_getfastq_sra_dir = None
    if len(run_rows) == 0:
        return metadata, flag_private_file, flag_any_output_file_present, last_getfastq_sra_dir
    first_row_series = run_results_by_id[run_rows[0][1]]['row']
    for column_name in SRA_DOWNLOAD_LINK_COLUMNS:
        if column_name in metadata.df.columns and column_name in first_row_series.index:
            _ensure_metadata_text_column(metadata, column_name)
    common_cols = [col for col in metadata.df.columns if col in first_row_series.index]
    for row_index, sra_id in run_rows:
        run_result = run_results_by_id[sra_id]
        row_series = run_result['row']
        metadata.df.loc[row_index, common_cols] = row_series.loc[common_cols].to_numpy()
        flag_any_output_file_present |= run_result['flag_any_output_file_present']
        flag_private_file |= run_result['flag_private_file']
        last_getfastq_sra_dir = run_result['getfastq_sra_dir']
    return metadata, flag_private_file, flag_any_output_file_present, last_getfastq_sra_dir


def _inspect_getfastq_run_after_lock(
    args,
    metadata,
    row_index,
    sra_id,
    g,
    runtime_context=None,
):
    sra_stat = get_sra_stat(sra_id, metadata, g['num_bp_per_sra'])
    sra_stat['getfastq_sra_dir'] = get_getfastq_run_dir(args, sra_id)
    run_dir = sra_stat['getfastq_sra_dir']
    had_resume_candidate = (
        os.path.isfile(get_getfastq_run_state_path(run_dir))
        or os.path.isfile(os.path.join(run_dir, 'getfastq_stats.tsv'))
        or any(
            os.path.isfile(os.path.join(run_dir, candidate_name))
            for candidates in _get_getfastq_output_candidates(sra_stat)
            for candidate_name in candidates
        )
    )
    resume_result = inspect_getfastq_resume_output(
        args=args,
        sra_stat=sra_stat,
        g=g,
        run_metadata=metadata,
    )
    reprocessed_first_round = False
    if resume_result is None:
        print(
            'Resume data for {} {} after acquiring the run lock. '
            'Re-running the 1st-round processing safely.'.format(
                sra_id,
                'was invalidated' if had_resume_candidate else 'was unavailable',
            ),
            flush=True,
        )
        run_result = _process_getfastq_run_locked(
            args=args,
            row_index=row_index,
            sra_id=sra_id,
            run_row_df=metadata.df.loc[[row_index], :].copy(),
            g=g,
            runtime_context=runtime_context,
        )
        common_columns = [
            column_name
            for column_name in metadata.df.columns
            if column_name in run_result['row'].index
        ]
        metadata.df.loc[row_index, common_columns] = (
            run_result['row'].loc[common_columns].to_numpy()
        )
        sra_stat = get_sra_stat(sra_id, metadata, g['num_bp_per_sra'])
        sra_stat['getfastq_sra_dir'] = get_getfastq_run_dir(args, sra_id)
        resume_result = inspect_getfastq_resume_output(
            args=args,
            sra_stat=sra_stat,
            g=g,
            run_metadata=metadata,
        )
        if resume_result is None:
            raise RuntimeError(
                'getfastq 1st-round reprocessing did not publish resumable state: {}'.format(
                    sra_id
                )
            )
        reprocessed_first_round = True
    if resume_result is not None:
        metadata = restore_getfastq_stats(
            metadata=metadata,
            sra_stat=sra_stat,
            stats_row=resume_result['stats_row'],
        )
    return metadata, sra_stat, resume_result, reprocessed_first_round


def _allocate_second_round_ranges_for_pending_runs(metadata, pending_run_ids):
    pending_run_ids = list(pending_run_ids)
    if len(pending_run_ids) == 0:
        return metadata
    pending_mask = metadata.df['run'].astype(str).isin(pending_run_ids)
    pending_metadata = Metadata.from_DataFrame(
        metadata.df.loc[pending_mask, :].copy()
    )
    pending_metadata = calc_2nd_ranges(pending_metadata)
    range_columns = ['spot_start_2nd', 'spot_end_2nd'] + [
        col for col in sampling.RANGE_COLUMNS[2:] if col in metadata.df.columns
    ]
    for sra_id in pending_run_ids:
        source_rows = pending_metadata.df.loc[
            pending_metadata.df['run'].astype(str) == sra_id,
            range_columns,
        ]
        target_rows = metadata.df.index[
            metadata.df['run'].astype(str) == sra_id
        ].tolist()
        if (source_rows.shape[0] != 1) or (len(target_rows) != 1):
            raise ValueError(
                'Expected one metadata row while allocating the 2nd round for {}.'.format(
                    sra_id
                )
            )
        metadata.df.loc[target_rows[0], range_columns] = (
            source_rows.iloc[0].to_numpy()
        )
    return metadata


def _process_getfastq_second_round_run(
    args,
    row_index,
    sra_id,
    run_row_df,
    g,
    runtime_context=None,
):
    run_metadata = Metadata.from_DataFrame(run_row_df)
    local_row_index = run_metadata.df.index[0]
    range_columns = ['spot_start_2nd', 'spot_end_2nd'] + [
        col for col in sampling.RANGE_COLUMNS[2:] if col in run_metadata.df.columns
    ]
    planned_range = run_metadata.df.loc[local_row_index, range_columns].copy()
    lock_path = resolve_getfastq_run_lock_path(args=args, sra_id=sra_id)
    with acquire_exclusive_lock(
        lock_path=lock_path,
        lock_label='getfastq run {}'.format(sra_id),
    ):
        (
            run_metadata,
            sra_stat,
            resume_result,
            reprocessed_first_round,
        ) = _inspect_getfastq_run_after_lock(
            args=args,
            metadata=run_metadata,
            row_index=local_row_index,
            sra_id=sra_id,
            g=g,
            runtime_context=runtime_context,
        )
        if (
            resume_result is not None
            and resume_result['phase'] == GETFASTQ_PHASE_COMPLETE
        ):
            return {
                'row_index': row_index,
                'sra_id': sra_id,
                'row': run_metadata.df.loc[local_row_index, :].copy(),
                'completion_phase': GETFASTQ_PHASE_COMPLETE,
            }
        if reprocessed_first_round:
            run_metadata = _allocate_second_round_ranges_for_pending_runs(
                metadata=run_metadata,
                pending_run_ids=[sra_id],
            )
        else:
            # First-round checkpoint restoration includes zero-valued second-
            # round columns. Keep the allocation made from the validated stats.
            run_metadata.df.loc[local_row_index, range_columns] = planned_range.to_numpy()
        write_getfastq_run_state(
            args,
            sra_stat,
            g,
            run_metadata,
            GETFASTQ_PHASE_SECOND_ROUND_IN_PROGRESS,
        )
        run_metadata = sequence_extraction_2nd_round(
            args,
            sra_stat,
            run_metadata,
            g,
            runtime_context=runtime_context,
        )
        write_getfastq_stats(
            sra_stat=sra_stat,
            metadata=run_metadata,
            output_dir=sra_stat['getfastq_sra_dir'],
        )
        write_getfastq_run_state(
            args,
            sra_stat,
            g,
            run_metadata,
            GETFASTQ_PHASE_COMPLETE,
            full_validation=False,
        )
        return {
            'row_index': row_index,
            'sra_id': sra_id,
            'row': run_metadata.df.loc[local_row_index, :].copy(),
            'completion_phase': GETFASTQ_PHASE_COMPLETE,
        }


def maybe_run_getfastq_second_round(
    args,
    metadata,
    run_rows,
    g,
    flag_private_file,
    flag_any_output_file_present,
    completion_phase_by_run=None,
    runtime_context=None,
):
    runtime_context = ensure_getfastq_runtime_context(runtime_context)
    _ = (flag_private_file, flag_any_output_file_present)
    if completion_phase_by_run is None:
        default_phase = GETFASTQ_PHASE_COMPLETE if flag_any_output_file_present else GETFASTQ_PHASE_FIRST_ROUND
        completion_phase_by_run = {sra_id: default_phase for _, sra_id in run_rows}
    pending_run_ids = [
        sra_id
        for _, sra_id in run_rows
        if completion_phase_by_run.get(sra_id) != GETFASTQ_PHASE_COMPLETE
    ]
    rechecked_pending_run_ids = []
    row_index_by_run = {sra_id: row_index for row_index, sra_id in run_rows}
    for sra_id in pending_run_ids:
        lock_path = resolve_getfastq_run_lock_path(args=args, sra_id=sra_id)
        with acquire_exclusive_lock(
            lock_path=lock_path,
            lock_label='getfastq run {}'.format(sra_id),
        ):
            (
                metadata,
                _sra_stat,
                resume_result,
                _reprocessed_first_round,
            ) = _inspect_getfastq_run_after_lock(
                args=args,
                metadata=metadata,
                row_index=row_index_by_run[sra_id],
                sra_id=sra_id,
                g=g,
                runtime_context=runtime_context,
            )
            if (
                resume_result is not None
                and resume_result['phase'] == GETFASTQ_PHASE_COMPLETE
            ):
                completion_phase_by_run[sra_id] = GETFASTQ_PHASE_COMPLETE
                continue
            rechecked_pending_run_ids.append(sra_id)
    pending_run_ids = rechecked_pending_run_ids
    if len(pending_run_ids) == 0:
        print('All getfastq runs have validated complete outputs. Skipping the 2nd round.', flush=True)
        return metadata
    g['rate_obtained_1st'] = get_target_obtained_bp(metadata, g) / g['max_bp']
    if is_2nd_round_needed(g['rate_obtained_1st'], args.tol):
        txt = 'Only {:,.2f}% ({:,}/{:,}) of the target size (--max_bp) was obtained in the 1st round. Proceeding to the 2nd round read extraction.'
        print(txt.format(g['rate_obtained_1st'] * 100, get_target_obtained_bp(metadata, g), g['max_bp']), flush=True)
        pending_metadata = Metadata.from_DataFrame(
            metadata.df.loc[
                metadata.df['run'].astype(str).isin(pending_run_ids),
                :,
            ].copy()
        )
        if not has_remaining_spots_after_first_round(pending_metadata):
            print('All spots were already extracted in the 1st round. Skipping the 2nd round.', flush=True)
        else:
            metadata = _allocate_second_round_ranges_for_pending_runs(
                metadata=metadata,
                pending_run_ids=pending_run_ids,
            )
            try:
                second_round_jobs = max(1, int(getattr(args, 'internal_jobs', 1)))
            except (TypeError, ValueError):
                second_round_jobs = 1
            ordered_pending_rows = [
                (row_index, sra_id)
                for row_index, sra_id in run_rows
                if sra_id in pending_run_ids
            ]
            if second_round_jobs > 1 and len(ordered_pending_rows) > 1:
                worker_count = min(second_round_jobs, len(ordered_pending_rows))
                print(
                    'Running 2nd-round extraction for {:,} SRA runs with {:,} parallel jobs.'.format(
                        len(ordered_pending_rows),
                        worker_count,
                    ),
                    flush=True,
                )
                runtime_context_by_run = {
                    sra_id: GetfastqRuntimeContext()
                    for _row_index, sra_id in ordered_pending_rows
                }
                results_by_row, failures = run_tasks_with_optional_threads(
                    task_items=ordered_pending_rows,
                    task_fn=lambda run_row: _process_getfastq_second_round_run(
                        args=args,
                        row_index=run_row[0],
                        sra_id=run_row[1],
                        run_row_df=metadata.df.loc[[run_row[0]], :].copy(),
                        g=g,
                        runtime_context=runtime_context_by_run[run_row[1]],
                    ),
                    max_workers=worker_count,
                    stop_scheduling_on_failure=True,
                )
                if failures:
                    details = '; '.join([
                        '{}: {}'.format(run_row[1], exc)
                        for run_row, exc in failures
                    ])
                    raise_task_failures(
                        failures,
                        'getfastq 2nd-round extraction failed for {}/{} SRA runs. {}'.format(
                            len(failures),
                            len(ordered_pending_rows),
                            details,
                        )
                    )
                for run_row in ordered_pending_rows:
                    run_result = results_by_row[run_row]
                    row_series = run_result['row']
                    common_columns = [
                        column_name
                        for column_name in metadata.df.columns
                        if column_name in row_series.index
                    ]
                    metadata.df.loc[run_result['row_index'], common_columns] = (
                        row_series.loc[common_columns].to_numpy()
                    )
                    completion_phase_by_run[run_result['sra_id']] = (
                        run_result['completion_phase']
                    )
            else:
                for _, sra_id in ordered_pending_rows:
                    range_columns = ['spot_start_2nd', 'spot_end_2nd'] + [
                        col for col in sampling.RANGE_COLUMNS[2:] if col in metadata.df.columns
                    ]
                    planned_range = metadata.df.loc[row_index_by_run[sra_id], range_columns].copy()
                    lock_path = resolve_getfastq_run_lock_path(args=args, sra_id=sra_id)
                    with acquire_exclusive_lock(
                        lock_path=lock_path,
                        lock_label='getfastq run {}'.format(sra_id),
                    ):
                        (
                            metadata,
                            sra_stat,
                            resume_result,
                            reprocessed_first_round,
                        ) = (
                            _inspect_getfastq_run_after_lock(
                                args=args,
                                metadata=metadata,
                                row_index=row_index_by_run[sra_id],
                                sra_id=sra_id,
                                g=g,
                                runtime_context=runtime_context,
                            )
                        )
                        if (
                            resume_result is not None
                            and resume_result['phase'] == GETFASTQ_PHASE_COMPLETE
                        ):
                            completion_phase_by_run[sra_id] = GETFASTQ_PHASE_COMPLETE
                            continue
                        if reprocessed_first_round:
                            metadata = _allocate_second_round_ranges_for_pending_runs(
                                metadata=metadata,
                                pending_run_ids=[sra_id],
                            )
                        else:
                            metadata.df.loc[row_index_by_run[sra_id], range_columns] = planned_range.to_numpy()
                        write_getfastq_run_state(
                            args,
                            sra_stat,
                            g,
                            metadata,
                            GETFASTQ_PHASE_SECOND_ROUND_IN_PROGRESS,
                        )
                        metadata = sequence_extraction_2nd_round(
                            args,
                            sra_stat,
                            metadata,
                            g,
                            runtime_context=runtime_context,
                        )
                        write_getfastq_stats(
                            sra_stat=sra_stat,
                            metadata=metadata,
                            output_dir=sra_stat['getfastq_sra_dir'],
                        )
                        write_getfastq_run_state(
                            args,
                            sra_stat,
                            g,
                            metadata,
                            GETFASTQ_PHASE_COMPLETE,
                            full_validation=False,
                        )
                        completion_phase_by_run[sra_id] = GETFASTQ_PHASE_COMPLETE
    else:
        print('Sufficient data were obtained in the 1st-round sequence extraction. Proceeding without the 2nd round.')
    for sra_id in pending_run_ids:
        if completion_phase_by_run.get(sra_id) == GETFASTQ_PHASE_COMPLETE:
            continue
        lock_path = resolve_getfastq_run_lock_path(args=args, sra_id=sra_id)
        with acquire_exclusive_lock(
            lock_path=lock_path,
            lock_label='getfastq run {}'.format(sra_id),
        ):
            (
                metadata,
                sra_stat,
                resume_result,
                _reprocessed_first_round,
            ) = _inspect_getfastq_run_after_lock(
                args=args,
                metadata=metadata,
                row_index=row_index_by_run[sra_id],
                sra_id=sra_id,
                g=g,
                runtime_context=runtime_context,
            )
            if (
                resume_result is not None
                and resume_result['phase'] == GETFASTQ_PHASE_COMPLETE
            ):
                completion_phase_by_run[sra_id] = GETFASTQ_PHASE_COMPLETE
                continue
            write_getfastq_run_state(
                args,
                sra_stat,
                g,
                metadata,
                GETFASTQ_PHASE_COMPLETE,
                full_validation=False,
            )
            completion_phase_by_run[sra_id] = GETFASTQ_PHASE_COMPLETE
    g['rate_obtained_2nd'] = get_target_obtained_bp(metadata, g) / g['max_bp']
    txt = '2nd round read extraction improved % bp from {:,.2f}% to {:,.2f}%'
    print(txt.format(g['rate_obtained_1st'] * 100, g['rate_obtained_2nd'] * 100), flush=True)
    return metadata


def write_getfastq_completion_manifest(args, metadata, run_rows, g):
    sorted_run_ids = sorted({sra_id for _, sra_id in run_rows})
    with ExitStack() as lock_stack:
        for sra_id in sorted_run_ids:
            lock_stack.enter_context(
                acquire_exclusive_lock(
                    lock_path=resolve_getfastq_run_lock_path(
                        args=args,
                        sra_id=sra_id,
                    ),
                    lock_label='getfastq run {}'.format(sra_id),
                )
            )
        return _write_getfastq_completion_manifest_locked(
            args=args,
            metadata=metadata,
            run_rows=run_rows,
            g=g,
        )


def _write_getfastq_completion_manifest_locked(args, metadata, run_rows, g):
    run_entries = []
    for _, sra_id in run_rows:
        sra_stat = get_sra_stat(sra_id, metadata, g['num_bp_per_sra'])
        sra_stat['getfastq_sra_dir'] = get_getfastq_run_dir(args, sra_id)
        state = read_getfastq_run_state(sra_stat['getfastq_sra_dir'])
        if state is None:
            raise RuntimeError('Missing getfastq resume state for completed run: {}'.format(sra_id))
        if state.get('schema_version') != GETFASTQ_RESUME_SCHEMA_VERSION:
            raise RuntimeError('getfastq resume-state schema mismatch at completion: {}'.format(sra_id))
        expected_fingerprint = build_getfastq_run_fingerprint(args, sra_stat, g, metadata)
        if state.get('fingerprint') != expected_fingerprint:
            raise RuntimeError('getfastq resume fingerprint mismatch at completion: {}'.format(sra_id))
        if state.get('phase') != GETFASTQ_PHASE_COMPLETE:
            raise RuntimeError(
                'getfastq run did not reach the complete phase: {} ({})'.format(sra_id, state.get('phase'))
            )
        ind_sra = sra_stat.get('metadata_idx')
        if ind_sra is None:
            ind_sra = get_metadata_row_index_by_run(metadata, sra_id)
        is_private = (
            ('private_file' in metadata.df.columns)
            and (is_private_file_value(metadata.df.at[ind_sra, 'private_file']))
        )
        validated = validate_getfastq_resume_output(
            sra_stat=sra_stat,
            state=state,
            is_private=is_private,
            validated_outputs=getattr(args, '_validated_getfastq_outputs', None),
        )
        if state.get('outputs') != validated['outputs']:
            raise RuntimeError(
                'getfastq output snapshot changed after state publication: {}'.format(
                    sra_id
                )
            )
        run_entries.append({
            'run': sra_id,
            'layout': sra_stat['layout'],
            'fingerprint': expected_fingerprint,
            'outputs': state.get('outputs', []),
        })
    combined_fingerprint = hashlib.sha256(
        json.dumps(run_entries, sort_keys=True, separators=(',', ':')).encode('utf-8')
    ).hexdigest()
    payload = {
        'schema_version': GETFASTQ_RESUME_SCHEMA_VERSION,
        'status': GETFASTQ_PHASE_COMPLETE,
        'run_count': len(run_entries),
        'runs': run_entries,
        'fingerprint': combined_fingerprint,
    }
    completion_path = resolve_getfastq_completion_manifest_path(args)
    _atomic_write_json(payload, completion_path)
    print('Wrote validated getfastq completion manifest: {}'.format(completion_path), flush=True)
    return completion_path


def resolve_getfastq_completion_manifest_path(args):
    getfastq_root = os.path.abspath(
        os.path.join(os.path.realpath(args.out_dir), 'getfastq')
    )
    if os.path.lexists(getfastq_root) and os.path.islink(getfastq_root):
        raise NotADirectoryError(
            'getfastq path exists but is not a regular directory: {}'.format(
                getfastq_root
            )
        )
    if os.path.exists(getfastq_root) and (not os.path.isdir(getfastq_root)):
        raise NotADirectoryError(
            'getfastq path exists but is not a directory: {}'.format(
                getfastq_root
            )
        )
    return os.path.join(getfastq_root, GETFASTQ_COMPLETION_FILENAME)


def remove_stale_getfastq_completion_manifest(args):
    completion_path = resolve_getfastq_completion_manifest_path(args)
    if not os.path.lexists(completion_path):
        return
    completion_stat = os.stat(completion_path, follow_symlinks=False)
    if not stat.S_ISREG(completion_stat.st_mode):
        raise IsADirectoryError(
            'getfastq completion path exists but is not a regular file: {}'.format(
                completion_path
            )
        )
    try:
        os.remove(completion_path)
    except FileNotFoundError:
        return
    print('Removed stale getfastq completion manifest: {}'.format(completion_path), flush=True)


def run_getfastq_postprocessing(args, metadata, last_getfastq_sra_dir, flag_any_output_file_present, g):
    if args.remove_sra:
        remove_sra_files(metadata=metadata, amalgkit_out_dir=args.out_dir)
    else:
        if last_getfastq_sra_dir is not None:
            print('SRA files not removed: {}'.format(last_getfastq_sra_dir))
        else:
            print('SRA files not removed.')
    if not flag_any_output_file_present:
        print('')
        print('\n--- getfastq final report ---')
        print_read_stats(args, metadata, g, sra_stat=None, individual=True)


def _rebind_copied_getfastq_runs(args, source_out_dir, metadata):
    source_args = clone_namespace(args, out_dir=source_out_dir)
    source_root = safe_join_existing_input_component(source_out_dir, 'getfastq', label='Source getfastq directory')
    destination_root = safe_join_existing_input_component(args.out_dir, 'getfastq', label='Copied getfastq directory')
    if os.path.samefile(source_root, destination_root):
        raise ValueError('--rebind_resume_from and --out_dir must refer to different workspaces.')
    for _, row in metadata.df.iterrows():
        if is_gsa_row(row) and row.get('read_count_status') != 'measured':
            raise ValueError('Rebinding GSA output requires the measured getfastq metadata via --metadata.')
    metadata = check_metadata_validity(metadata)
    g = initialize_global_params(args, metadata)
    # Use the input library layout, as normal getfastq does before any run is processed.
    metadata.df = metadata.df.drop(columns=['layout_amalgkit'], errors='ignore')
    run_ids = metadata.df['run'].tolist()
    requested_runs = set(getattr(args, 'rebind_resume_run', None) or [])
    if requested_runs:
        unselected_runs = requested_runs.difference(run_ids)
        if unselected_runs:
            raise ValueError('Requested rebind run(s) are outside the getfastq selection: ' + ', '.join(sorted(unselected_runs)))
        run_ids = [sra_id for sra_id in run_ids if sra_id in requested_runs]
    for sra_id in run_ids:
        try:
            sra_stat = get_sra_stat(sra_id, metadata, g['num_bp_per_sra'])
            source_dir = safe_join_existing_input_component(source_root, sra_id, label='Source run directory')
            sra_stat['getfastq_sra_dir'] = safe_join_existing_input_component(
                destination_root, sra_id, label='Copied run directory',
            )
            lock_paths = {resolve_getfastq_run_lock_path(workspace, sra_id) for workspace in (source_args, args)}
            with ExitStack() as lock_stack:
                for lock_path in sorted(lock_paths):
                    lock_stack.enter_context(acquire_exclusive_lock(lock_path, lock_label='getfastq run ' + sra_id))
                _rebind_getfastq_run_state(args, source_dir, sra_stat, g, metadata)
        except (OSError, ValueError) as exc:
            raise ValueError('Cannot rebind copied getfastq resume state for {}: {}'.format(sra_id, exc)) from exc


def getfastq_main(args):
    sampling.validate_options(args)
    read_stage = getattr(args, 'read_stage', 'all')
    prefetch_dir = getattr(args, 'prefetch_dir', None)
    if read_stage != 'all':
        if not prefetch_dir or not os.fspath(prefetch_dir).strip():
            raise ValueError('--read_stage prefetch or process requires --prefetch_dir.')
        args = clone_namespace(args, prefetch_dir=os.path.abspath(os.path.expanduser(prefetch_dir)))
        if read_stage == 'prefetch':
            os.makedirs(os.path.dirname(args.prefetch_dir), exist_ok=True)
        elif not os.path.isdir(args.prefetch_dir):
            raise ValueError('Prefetch cache is missing: {}'.format(args.prefetch_dir))
        _assert_private_resume_directory(args.prefetch_dir)
    elif prefetch_dir is not None:
        raise ValueError('--prefetch_dir requires --read_stage prefetch or process.')
    rebind_source = getattr(args, 'rebind_resume_from', None)
    if rebind_source is not None and read_stage != 'all':
        raise ValueError('--rebind_resume_from requires --read_stage all.')
    if rebind_source is not None and (not os.fspath(rebind_source).strip() or getattr(args, 'redo', False)):
        raise ValueError('--rebind_resume_from requires a source path and --redo no.')
    if rebind_source is None and getattr(args, 'rebind_resume_run', None) is not None:
        raise ValueError('--rebind_resume_run requires --rebind_resume_from.')
    if not is_auto_parallel_option(getattr(args, 'threads', 'auto')):
        validate_positive_int_option(getattr(args, 'threads', 'auto'), 'threads')
    if not is_auto_parallel_option(getattr(args, 'internal_jobs', 'auto')):
        validate_positive_int_option(getattr(args, 'internal_jobs', 'auto'), 'internal_jobs')
    validate_positive_int_option(
        getattr(args, 'sra_download_wait_timeout_seconds', SRA_DOWNLOAD_WAIT_TIMEOUT_SECONDS),
        'sra_download_wait_timeout_seconds',
    )
    validate_positive_int_option(
        getattr(args, 'sra_download_transfer_timeout_seconds', SRA_DOWNLOAD_TRANSFER_TIMEOUT_SECONDS),
        'sra_download_transfer_timeout_seconds',
    )
    requested_workers = getattr(args, 'internal_jobs', 'auto')
    worker_option_name = 'internal_jobs'
    if read_stage != 'prefetch' and is_rrna_filter_enabled(args):
        requested_workers = resolve_rrna_filter_jobs(args)
        worker_option_name = 'rrna_filter_jobs'
        resolve_rrna_filter_chunk_spots(args)
        resolve_rrna_filter_memory_limit(args)
    metadata_args = clone_namespace(args, _capture_gsa_source=rebind_source is None)
    metadata = getfastq_metadata(metadata_args)
    metadata = filter_getfastq_eligible_metadata(metadata)
    metadata = remove_experiment_without_run(metadata)
    if rebind_source is not None:
        _rebind_copied_getfastq_runs(args, os.path.expanduser(rebind_source), metadata)
        return
    run_rows = list(zip(metadata.df.index.tolist(), metadata.df['run'].tolist()))
    threads, jobs, _ = resolve_thread_worker_allocation(
        requested_threads=getattr(args, 'threads', 'auto'),
        requested_workers=requested_workers,
        internal_cpu_budget=getattr(args, 'internal_cpu_budget', 'auto'),
        worker_option_name=worker_option_name,
        context='getfastq:',
        disable_workers=(getattr(args, 'batch', None) is not None),
        task_count=len(run_rows),
    )
    runtime_args = clone_namespace(metadata_args, threads=threads, internal_jobs=jobs, rrna_filter_jobs=jobs)
    runtime_args._validated_getfastq_outputs = {}
    runtime_args._requires_sra_toolkit = not all_gsa_rows(metadata.df)
    if read_stage != 'prefetch':
        check_getfastq_dependency(runtime_args)
    metadata = prepare_gsa_metadata(runtime_args, metadata, download_file_from_candidate_sources,
                                    max_workers=jobs, cache_only=read_stage == 'process')
    if read_stage == 'prefetch':
        prefetch_getfastq_inputs(runtime_args, check_metadata_validity(metadata), jobs)
        return
    if has_gsa_rows(metadata.df):
        metadata = publish_gsa_snapshot(runtime_args, metadata)
        metadata = filter_getfastq_eligible_metadata(metadata)
        run_rows = list(zip(metadata.df.index.tolist(), metadata.df['run'].tolist()))
    metadata = ensure_contam_filter_metadata_rank_taxids(metadata, runtime_args)
    metadata = check_metadata_validity(metadata)
    if read_stage == 'process':
        runtime_args._prefetched_inputs = {}
        for _, run in public_archive_runs(metadata):
            paths, identities = read_prefetched_run(runtime_args, run)
            check_prefetched_read_format(runtime_args, paths, run)
            runtime_args._prefetched_inputs[run] = identities
    g = initialize_global_params(runtime_args, metadata)
    metadata = initialize_columns(metadata, g)
    remove_stale_getfastq_completion_manifest(runtime_args)
    run_results_by_id = run_first_round_getfastq(
        args=runtime_args,
        metadata=metadata,
        run_rows=run_rows,
        g=g,
        jobs=jobs,
    )
    metadata, flag_private_file, flag_any_output_file_present, last_getfastq_sra_dir = apply_first_round_getfastq_results(
        metadata=metadata,
        run_rows=run_rows,
        run_results_by_id=run_results_by_id,
    )
    completion_phase_by_run = {
        sra_id: run_results_by_id[sra_id].get(
            'completion_phase',
            GETFASTQ_PHASE_COMPLETE
            if run_results_by_id[sra_id].get('flag_any_output_file_present')
            else GETFASTQ_PHASE_FIRST_ROUND,
        )
        for _, sra_id in run_rows
    }
    metadata = maybe_run_getfastq_second_round(
        args=runtime_args,
        metadata=metadata,
        run_rows=run_rows,
        g=g,
        flag_private_file=flag_private_file,
        flag_any_output_file_present=flag_any_output_file_present,
        completion_phase_by_run=completion_phase_by_run,
    )
    write_getfastq_completion_manifest(
        args=runtime_args,
        metadata=metadata,
        run_rows=run_rows,
        g=g,
    )
    run_getfastq_postprocessing(
        args=runtime_args,
        metadata=metadata,
        last_getfastq_sra_dir=last_getfastq_sra_dir,
        flag_any_output_file_present=flag_any_output_file_present,
        g=g,
    )
