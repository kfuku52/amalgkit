import json
import hashlib
import math
import os
import re
import shlex
import shutil
import stat
import subprocess
import sys
import tempfile

import numpy
import pandas
from amalgkit.table_io import read_annotation_tsv
from amalgkit.quant_provenance import (
    PROVENANCE_KEY as INPUT_PROVENANCE_KEY,
    build_quant_provenance,
    file_identity,
    load_verified_fastq_proof,
    validate_quant_provenance,
)
from amalgkit.gsa_select import validate_selection_ready
from amalgkit.fastq_cleanup import safely_remove_quant_fastq_files
from amalgkit.fastq_utils import validate_fastq_structure
from amalgkit.fragment_length import (
    PROVENANCE_KEY,
    fragment_file_records,
    has_explicit_fragment_input,
    positive_fragment_value,
    resolve_fragment_distribution,
    validate_fragment_args,
    validate_fragment_provenance,
)

from amalgkit.arg_utils import clone_namespace
from amalgkit.command_context import PrefetchedDirEntries, QuantRuntimeContext
from amalgkit.download_utils import acquire_exclusive_lock
from amalgkit.filter_utils import staged_output_dir
from amalgkit.getfastq_stats import read_getfastq_stats_row
from amalgkit.metadata_utils import (
    Metadata,
    apply_metadata_batch,
    get_metadata_row_index_by_run,
    get_newest_intermediate_file_extension,
    get_sra_stat,
    is_private_fastq_scientific_name_placeholder,
    load_metadata,
    metadata_species_token_map,
)
from amalgkit.output_utils import atomic_output_path
from amalgkit.output_contracts import inspect_quant_output_files, read_quant_run_info_json, validate_quant_output_files
from amalgkit.parallel_utils import (
    is_auto_parallel_option,
    raise_task_failures,
    resolve_detected_cpu_count,
    resolve_thread_worker_allocation,
    run_tasks_with_optional_threads,
    validate_positive_int_option,
)
from amalgkit.runtime_utils import (
    normalize_species_token,
    resolve_species_token as resolve_species_token,
    safe_join_existing_input_component,
    safe_join_component,
    validate_safe_path_component,
    validate_unique_species_tokens,
    validate_unique_run_ids,
)
from amalgkit.prefix_utils import find_run_prefixed_entries, find_species_prefixed_entries
from amalgkit.subprocess_utils import (
    DEPENDENCY_PROBE_TIMEOUT_SECONDS,
    probe_dependency_command,
    resolve_timeout_seconds,
    run_logged_command,
)

INDEX_BUILD_LOCK_POLL_SECONDS = 5
INDEX_BUILD_LOCK_TIMEOUT_SECONDS = 3600
# Default wall-clock timeouts for external quantification tools. A hung
# kallisto/oarfish process (NFS stall, dead lock on a busy cluster) must not
# block the whole run forever; each run also accepts an explicit
# --tool_timeout_seconds override from the CLI.
QUANT_TOOL_TIMEOUT_SECONDS = 12 * 3600

INDEX_FASTA_SUFFIXES = ('.fa', '.fasta', '.fa.gz', '.fasta.gz')
KALLISTO_INDEX_SUFFIX = '.idx'
OARFISH_INDEX_SUFFIX = '.mmi'
SPEARFISH_INDEX_SUFFIX = '.sfi'
FASTA_REFERENCE_STEM_SUFFIXES = ('_for_kallisto_index',)
QUANT_BACKENDS = ('auto', 'kallisto', 'oarfish')
OARFISH_SEQ_TECHS = ('auto', 'ont-cdna', 'ont-drna', 'pac-bio', 'pac-bio-hifi')
SHORT_READ_SPOT_LENGTH_THRESHOLD = 1000

PLATFORM_REGEX_BY_FAMILY = {
    'ont': (
        r'oxford[\s_/-]*nanopore',
        r'\bnanopore\b',
        r'\bpromethion\b',
        r'\bgridion\b',
        r'\bminion\b',
        r'\bont\b',
    ),
    'pacbio': (
        r'\bpacbio\b',
        r'pacific[\s_/-]*biosciences',
        r'\bsmrt\b',
        r'\bsequel\b',
        r'\brevio\b',
        r'\brs[\s_-]*ii\b',
    ),
    'illumina': (
        r'\billumina\b',
        r'\bnovaseq\b',
        r'\bhiseq\b',
        r'\bnextseq\b',
        r'\bmiseq\b',
        r'\biseq\b',
        r'genome[\s_-]*analyzer',
    ),
}

OARFISH_PACBIO_HIFI_PATTERNS = (
    r'\bhifi\b',
    r'\bccs\b',
    r'\biso[\s_-]*seq\b',
    r'\bisoseq\b',
)
OARFISH_ONT_DIRECT_RNA_PATTERNS = (
    r'\bdirect[\s_-]*rna\b',
    r'\bd[\s_-]*rna\b',
    r'\bdrna\b',
)


def _managed_quant_output_filenames(sra_id):
    sra_id = validate_safe_path_component(sra_id, label='run ID')
    return frozenset([
        sra_id + '_abundance.tsv',
        sra_id + '_run_info.json',
        sra_id + '_abundance.h5',
        'abundance.tsv',
        'run_info.json',
        'abundance.h5',
        sra_id + '.quant',
        sra_id + '.meta_info.json',
        sra_id + '.ambig_info.tsv',
        sra_id + '.infreps.pq',
        sra_id + '.prob',
        sra_id + '.prob.lz4',
    ])


def purge_existing_quant_outputs(sra_id, output_dir):
    for stale_name in _managed_quant_output_filenames(sra_id):
        stale_path = os.path.join(output_dir, stale_name)
        if not os.path.exists(stale_path):
            continue
        if not os.path.isfile(stale_path):
            raise IsADirectoryError('Quant output path exists but is not a file: {}'.format(stale_path))
        os.remove(stale_path)


def _preserve_unknown_quant_sidecars(sra_id, source_dir, stage_dir):
    managed_names = _managed_quant_output_filenames(sra_id)
    preserved_names = []
    with os.scandir(source_dir) as entries:
        for entry in entries:
            if entry.name in managed_names:
                continue
            if entry.is_symlink() or not entry.is_file(follow_symlinks=False):
                continue
            safe_name = validate_safe_path_component(
                entry.name,
                label='quant sidecar filename',
            )
            destination_path = os.path.join(stage_dir, safe_name)
            if os.path.lexists(destination_path):
                # A sidecar emitted by the current backend takes precedence over
                # an unknown file retained from the previous run.
                continue
            source_fd = None
            destination_fd = None
            try:
                source_flags = os.O_RDONLY | getattr(os, 'O_NOFOLLOW', 0)
                source_fd = os.open(entry.path, source_flags)
                source_stat = os.fstat(source_fd)
                if not stat.S_ISREG(source_stat.st_mode):
                    os.close(source_fd)
                    source_fd = None
                    continue
                destination_fd = os.open(
                    destination_path,
                    os.O_WRONLY | os.O_CREAT | os.O_EXCL,
                    0o600,
                )
                with os.fdopen(source_fd, 'rb') as source_handle:
                    source_fd = None
                    with os.fdopen(destination_fd, 'wb') as destination_handle:
                        destination_fd = None
                        shutil.copyfileobj(source_handle, destination_handle)
                        os.fchmod(
                            destination_handle.fileno(),
                            stat.S_IMODE(source_stat.st_mode),
                        )
            except Exception:
                if source_fd is not None:
                    os.close(source_fd)
                if destination_fd is not None:
                    os.close(destination_fd)
                if os.path.lexists(destination_path):
                    os.remove(destination_path)
                raise
            preserved_names.append(safe_name)
    if preserved_names:
        print(
            'Preserved existing quant diagnostic sidecar(s): {}'.format(
                ', '.join(sorted(preserved_names))
            ),
            flush=True,
        )
    return preserved_names


def validate_quant_outputs(sra_id, output_dir):
    """Compatibility wrapper around the shared quant output contract."""
    sra_id = validate_safe_path_component(sra_id, label='run ID')
    return validate_quant_output_files(sra_id=sra_id, output_dir=output_dir)


def quant_output_exists(sra_id, output_dir):
    is_valid, validation_error = validate_quant_outputs(sra_id=sra_id, output_dir=output_dir)
    _report_quant_output(sra_id, output_dir, validation_error)
    return is_valid


def _report_quant_output(sra_id, output_dir, validation_error):
    if validation_error:
        print(validation_error)
    else:
        print(
            'Validated quant output files: {}, {}'.format(
                os.path.join(output_dir, sra_id + '_abundance.tsv'),
                os.path.join(output_dir, sra_id + '_run_info.json'),
            )
        )


def _normalize_metadata_text(value):
    if pandas.isna(value):
        return ''
    text = str(value).strip()
    if text.lower() in {'', 'nan', 'none'}:
        return ''
    return re.sub(r'\s+', ' ', text)


def _normalize_search_text(text):
    text = _normalize_metadata_text(text).lower()
    return re.sub(r'[^0-9a-z]+', ' ', text).strip()


def _metadata_row_index(metadata, sra_id):
    return get_metadata_row_index_by_run(metadata, sra_id)


def _metadata_value(metadata, sra_id, column_name, default=''):
    if column_name not in metadata.df.columns:
        return default
    return metadata.df.at[_metadata_row_index(metadata, sra_id), column_name]


def _metadata_numeric_value(metadata, sra_id, column_name):
    if column_name not in metadata.df.columns:
        return numpy.nan
    return pandas.to_numeric(metadata.df.at[_metadata_row_index(metadata, sra_id), column_name], errors='coerce')


def _is_positive_finite_number(value):
    try:
        numeric_value = float(value)
    except (TypeError, ValueError):
        return False
    return numpy.isfinite(numeric_value) and (numeric_value > 0)


def _metadata_with_quant_input_sra_stats(metadata, sra_id, output_dir_getfastq):
    total_spots = _metadata_numeric_value(metadata, sra_id, 'total_spots')
    total_bases = _metadata_numeric_value(metadata, sra_id, 'total_bases')
    spot_length = _metadata_numeric_value(metadata, sra_id, 'spot_length')
    needs_total_spots = not _is_positive_finite_number(total_spots)
    needs_total_bases = not _is_positive_finite_number(total_bases)
    needs_spot_length = not _is_positive_finite_number(spot_length)
    if not (needs_total_spots or needs_total_bases or needs_spot_length):
        return metadata

    stats_path = os.path.join(output_dir_getfastq, 'getfastq_stats.tsv')
    stats_row = read_getfastq_stats_row(output_dir_getfastq, sra_id)
    if stats_row is None or ('num_written' not in stats_row.index):
        return metadata
    extracted_spots = pandas.to_numeric(stats_row.get('num_written'), errors='coerce')
    if not _is_positive_finite_number(extracted_spots):
        return metadata
    extracted_spots = int(extracted_spots)

    extracted_base_candidates = []
    for column_name in ('bp_fastp_in', 'bp_rrna_in', 'bp_contam_in'):
        value = pandas.to_numeric(stats_row.get(column_name), errors='coerce')
        if _is_positive_finite_number(value):
            extracted_base_candidates.append((int(value), column_name))
    extracted_bases = numpy.nan
    extracted_bases_source = ''
    if extracted_base_candidates:
        extracted_bases, extracted_bases_source = max(extracted_base_candidates)

    resolved_total_spots = total_spots
    if needs_total_spots:
        resolved_total_spots = extracted_spots

    resolved_spot_length = spot_length
    if needs_spot_length:
        if _is_positive_finite_number(extracted_bases):
            resolved_spot_length = float(extracted_bases) / float(extracted_spots)
        elif _is_positive_finite_number(total_spots) and _is_positive_finite_number(total_bases):
            resolved_spot_length = float(total_bases) / float(total_spots)

    resolved_total_bases = total_bases
    if (
        needs_total_bases
        and _is_positive_finite_number(resolved_total_spots)
        and _is_positive_finite_number(resolved_spot_length)
    ):
        resolved_total_bases = int(round(float(resolved_total_spots) * float(resolved_spot_length)))

    replacements = {}
    if needs_total_spots and _is_positive_finite_number(resolved_total_spots):
        replacements['total_spots'] = int(resolved_total_spots)
    if needs_total_bases and _is_positive_finite_number(resolved_total_bases):
        replacements['total_bases'] = int(resolved_total_bases)
    if needs_spot_length and _is_positive_finite_number(resolved_spot_length):
        replacements['spot_length'] = float(resolved_spot_length)
    if not replacements:
        return metadata

    quant_metadata = Metadata.from_DataFrame(metadata.df)
    idx = _metadata_row_index(quant_metadata, sra_id)
    recovered = []
    for column_name, value in replacements.items():
        # pandas 3 preserves TSV numeric columns with missing values as a
        # nullable string dtype and rejects assigning recovered numbers into
        # that column. This copy is quant-only, so normalize the affected
        # column explicitly before recording the numeric fallback.
        quant_metadata.df[column_name] = pandas.to_numeric(
            quant_metadata.df[column_name],
            errors='coerce',
        ).astype('float64')
        quant_metadata.df.at[idx, column_name] = value
        if column_name in {'total_spots', 'total_bases'}:
            recovered.append('{}={:,}'.format(column_name, value))
        else:
            recovered.append('{}={:g}'.format(column_name, value))
    source_description = 'num_written'
    if extracted_bases_source != '':
        source_description += ' and {}'.format(extracted_bases_source)
    sys.stderr.write(
        'Using extracted-read statistics as a quant-only fallback for missing SRA metadata in {}. '
        'The source metadata is unchanged. Source: {} ({}); {}\n'.format(
            sra_id,
            stats_path,
            source_description,
            ', '.join(recovered),
        )
    )
    return quant_metadata


def metadata_with_quant_input_sra_stats_for_tasks(args, metadata, tasks):
    quant_metadata = metadata
    getfastq_root = os.path.join(args.out_dir, 'getfastq')
    for sra_id, _sci_name in tasks:
        output_dir_getfastq = safe_join_existing_input_component(
            getfastq_root,
            sra_id,
            label='run ID',
        )
        quant_metadata = _metadata_with_quant_input_sra_stats(
            quant_metadata,
            sra_id,
            output_dir_getfastq,
        )
    return quant_metadata


def _collect_metadata_text_fragments(metadata, sra_id):
    fragments = []
    for column_name in [
        'platform',
        'instrument',
        'protocol',
        'lib_strategy',
        'lib_selection',
        'lib_source',
        'lib_name',
        'exp_title',
        'design',
        'sample_title',
        'sample_description',
    ]:
        text = _normalize_metadata_text(_metadata_value(metadata, sra_id, column_name, default=''))
        if text != '':
            fragments.append(text)
    return fragments


def _describe_metadata_backend_context(metadata, sra_id):
    values = []
    for column_name in ['platform', 'instrument', 'lib_layout', 'spot_length', 'total_spots', 'total_bases']:
        if column_name in metadata.df.columns:
            values.append('{}={}'.format(column_name, _metadata_value(metadata, sra_id, column_name, default='')))
    if not values:
        return 'no platform-related metadata columns were available'
    return ', '.join(values)


def _estimate_spot_length_from_metadata(metadata, sra_id):
    spot_length = _metadata_numeric_value(metadata, sra_id, 'spot_length')
    if numpy.isfinite(spot_length) and (float(spot_length) > 0):
        return float(spot_length)
    total_spots = _metadata_numeric_value(metadata, sra_id, 'total_spots')
    total_bases = _metadata_numeric_value(metadata, sra_id, 'total_bases')
    if (
        numpy.isfinite(total_spots)
        and numpy.isfinite(total_bases)
        and (float(total_spots) > 0)
        and (float(total_bases) > 0)
    ):
        return float(total_bases) / float(total_spots)
    return numpy.nan


def _matches_search_patterns(search_text, patterns):
    if search_text == '':
        return False
    for pattern in patterns:
        if re.search(pattern, search_text):
            return True
    return False


def _platform_family_from_text(text):
    search_text = _normalize_search_text(text)
    for family, patterns in PLATFORM_REGEX_BY_FAMILY.items():
        if _matches_search_patterns(search_text, patterns):
            return family
    return None


def infer_platform_family(metadata, sra_id):
    # Run-specific instrument metadata takes precedence over study descriptions,
    # which may mention several technologies used for other assays.
    for column in ('instrument', 'platform'):
        family = _platform_family_from_text(_metadata_value(metadata, sra_id, column, default=''))
        if family is not None:
            return family
    family = _platform_family_from_text(' '.join(_collect_metadata_text_fragments(metadata, sra_id)))
    if family is not None:
        return family
    layout = _normalize_metadata_text(_metadata_value(metadata, sra_id, 'lib_layout', default='')).lower()
    if layout == 'paired':
        return 'illumina'
    spot_length = _estimate_spot_length_from_metadata(metadata, sra_id)
    if numpy.isfinite(spot_length):
        if float(spot_length) <= SHORT_READ_SPOT_LENGTH_THRESHOLD:
            return 'illumina'
        return 'long-read-unknown'
    return 'unknown'


def resolve_quant_backend(args, metadata, sra_id):
    requested_backend = str(getattr(args, 'quant_backend', 'kallisto')).strip().lower()
    if requested_backend not in QUANT_BACKENDS:
        raise ValueError('Unsupported quant backend: {}'.format(requested_backend))
    if requested_backend in {'kallisto', 'oarfish'}:
        return requested_backend
    platform_family = infer_platform_family(metadata, sra_id)
    if platform_family == 'illumina':
        return 'kallisto'
    if platform_family in {'ont', 'pacbio', 'long-read-unknown'}:
        return 'oarfish'
    raise ValueError(
        'Could not infer quant backend for run {} from metadata ({}). '
        'Populate metadata platform/instrument fields or set --quant_backend explicitly.'.format(
            sra_id,
            _describe_metadata_backend_context(metadata, sra_id),
        )
    )


def resolve_oarfish_seq_tech(args, metadata, sra_id):
    requested_seq_tech = str(getattr(args, 'oarfish_seq_tech', 'auto')).strip().lower()
    if requested_seq_tech not in OARFISH_SEQ_TECHS:
        raise ValueError('Unsupported oarfish sequencing technology preset: {}'.format(requested_seq_tech))
    if requested_seq_tech != 'auto':
        return requested_seq_tech
    platform_family = infer_platform_family(metadata, sra_id)
    search_text = _normalize_search_text(' '.join(_collect_metadata_text_fragments(metadata, sra_id)))
    if platform_family == 'ont':
        if _matches_search_patterns(search_text, OARFISH_ONT_DIRECT_RNA_PATTERNS):
            return 'ont-drna'
        return 'ont-cdna'
    if platform_family == 'pacbio':
        if _matches_search_patterns(search_text, OARFISH_PACBIO_HIFI_PATTERNS):
            return 'pac-bio-hifi'
        return 'pac-bio'
    raise ValueError(
        'Could not infer oarfish sequencing technology for run {} from metadata ({}). '
        'Populate metadata platform/instrument fields or set --oarfish_seq_tech explicitly.'.format(
            sra_id,
            _describe_metadata_backend_context(metadata, sra_id),
        )
    )


def resolve_quant_backends_for_tasks(args, metadata, tasks):
    backend_by_run = {}
    oarfish_seq_tech_by_run = {}
    for sra_id, _sci_name in tasks:
        backend = resolve_quant_backend(args, metadata, sra_id)
        backend_by_run[sra_id] = backend
        if backend == 'oarfish':
            oarfish_seq_tech_by_run[sra_id] = resolve_oarfish_seq_tech(args, metadata, sra_id)
    return backend_by_run, oarfish_seq_tech_by_run


def resolve_nominal_length_for_kallisto(metadata, sra_id, sra_stat):
    """Compatibility facade; metadata raw values take precedence over coerced stats."""
    row = metadata.df.loc[get_metadata_row_index_by_run(metadata, sra_id)].to_dict()
    for field in ('nominal_length', 'nominal_sdev'):
        if field not in row:
            row[field] = sra_stat.get(field)
    model = resolve_fragment_distribution(None, row, sra_id, {})
    return model['mean']['value'], model['sd']['value']


def resolve_run_fragment_model(args, metadata, sra_id, layout, backend='kallisto', emit_warning=True):
    validate_fragment_args(args)
    row = metadata.df.loc[get_metadata_row_index_by_run(metadata, sra_id)].to_dict()
    records = fragment_file_records(args, set(metadata.df['run'].astype(str).str.strip()))
    if backend == 'kallisto' and layout == 'single':
        model = resolve_fragment_distribution(args, row, sra_id, records, emit_warning=emit_warning)
        model['metadata_layout'] = _normalize_metadata_text(row.get('layout_amalgkit')) or _normalize_metadata_text(row.get('lib_layout'))
        model['kallisto_options'] = parse_quant_option_args(getattr(args, 'kallisto_options', None), '--kallisto_options')
        return model
    if sra_id in records:
        raise ValueError('Run {}: --fragment_length_file applies only to single-end kallisto inputs.'.format(sra_id))
    if getattr(args, 'fragment_length_mean', None) is not None and emit_warning:
        print('WARNING: Run {}: ignoring common fragment length options for {} {} input.'.format(
            sra_id, backend, layout,
        ), file=sys.stderr)
    return {
        'schema_version': 1, 'layout': 'paired', 'source': 'kallisto_paired_estimation',
        'metadata_layout': _normalize_metadata_text(row.get('layout_amalgkit')) or _normalize_metadata_text(row.get('lib_layout')),
        'kallisto_options': parse_quant_option_args(getattr(args, 'kallisto_options', None), '--kallisto_options'),
    } if backend == 'kallisto' else None


def _fragment_reuse_layout(args, row, sra_id, output_dir, stored, runtime_context):
    """Use current inputs when present, or the recorded correction after cleanup."""
    metadata_layout = _normalize_metadata_text(row.get('layout_amalgkit')) or _normalize_metadata_text(row.get('lib_layout'))
    layout = metadata_layout.lower() or 'single'
    root = getattr(args, 'out_dir', os.path.dirname(os.path.dirname(output_dir)))
    input_dir = safe_join_existing_input_component(os.path.join(root, 'getfastq'), sra_id, label='run ID')
    files = runtime_context.run_files_by_run.get(sra_id) if isinstance(runtime_context, QuantRuntimeContext) else None
    if files is None:
        files = list_getfastq_run_files(input_dir)
    has_fastq = any('.fastq' in name for name in find_run_prefixed_entries(files, sra_id))
    if has_fastq:
        return check_layout_mismatch({'sra_id': sra_id, 'layout': layout}, input_dir, files=files)['layout']
    if stored and stored.get('metadata_layout') == metadata_layout:
        return stored['layout']
    return layout


def check_fragment_model_reuse(args, metadata, sra_id, output_dir, backend=None, runtime_context=None):
    """Check settings before skipping a completed run, including retired FASTQs."""
    return _check_fragment_model_reuse(args, metadata, sra_id, output_dir, backend, runtime_context, info=None)


def _check_fragment_model_reuse(args, metadata, sra_id, output_dir, backend, runtime_context, info):
    validate_fragment_args(args)
    sra_id = validate_safe_path_component(sra_id, label='run ID')
    row = metadata.df.loc[get_metadata_row_index_by_run(metadata, sra_id)].to_dict()
    records = fragment_file_records(args, set(metadata.df['run'].astype(str).str.strip()))
    if info is None:
        with open(os.path.join(output_dir, sra_id + '_run_info.json'), encoding='utf-8') as handle:
            info = json.load(handle)
    if not isinstance(info, dict):
        raise ValueError('Run {}: invalid quant run-info JSON.'.format(sra_id))
    if backend is None and isinstance(runtime_context, QuantRuntimeContext):
        backend = runtime_context.quant_backend_by_run.get(sra_id)
    if backend is None:
        backend = resolve_quant_backend(args, metadata, sra_id)
    if backend != info.get('quant_backend', 'kallisto'):
        raise ValueError('Run {}: quant backend differs from existing output; use --redo yes.'.format(sra_id))
    if backend == 'oarfish':
        resolve_run_fragment_model(args, metadata, sra_id, 'single', backend='oarfish')
        seq_tech = resolve_oarfish_seq_tech(args, metadata, sra_id)
        options = parse_quant_option_args(getattr(args, 'oarfish_options', None), '--oarfish_options')
        if info.get('oarfish_seq_tech') != seq_tech:
            raise ValueError('Run {}: oarfish seq-tech differs from existing output; use --redo yes.'.format(sra_id))
        stored_options = info.get('oarfish_options')
        if stored_options is None:
            raise ValueError('Run {}: existing output has unknown oarfish option provenance; use --redo yes.'.format(sra_id))
        if stored_options != options:
            raise ValueError('Run {}: oarfish options differ from existing output; use --redo yes.'.format(sra_id))
        return
    stored = info.get(PROVENANCE_KEY)
    if stored is not None:
        error = validate_fragment_provenance(stored)
        if error:
            raise ValueError('Run {}: {}'.format(sra_id, error))
    layout = _fragment_reuse_layout(args, row, sra_id, output_dir, stored, runtime_context)
    if stored is None:
        if getattr(args, 'kallisto_options', None) or (layout == 'single' and (has_explicit_fragment_input(args, row, records, sra_id) or getattr(args, 'fragment_length_policy', 'assume') == 'error')):
            raise ValueError('Run {}: existing output has unknown fragment length provenance; use --redo yes.'.format(sra_id))
        resolve_run_fragment_model(args, metadata, sra_id, layout, emit_warning=False)
        if info.get('quant_backend', 'kallisto') == 'kallisto':
            print('WARNING: Run {}: existing output has unknown fragment length provenance; use --redo yes to apply current fragment settings.'.format(sra_id), file=sys.stderr)
        return
    current = resolve_run_fragment_model(args, metadata, sra_id, layout, emit_warning=False)
    # Command/tool metadata is informational; compare the resolved distribution and its provenance.
    previous = {key: stored.get(key) for key in current}
    if current != previous:
        raise ValueError('Run {}: fragment length settings differ from existing output; use --redo yes.'.format(sra_id))


def _uses_spearfish(options):
    return any(
        option == '--mapper=spearfish'
        or (option == '--mapper' and options[index + 1:index + 2] == ['spearfish'])
        for index, option in enumerate(options)
    )


def _oarfish_uses_spearfish(args):
    return _uses_spearfish(parse_quant_option_args(getattr(args, 'oarfish_options', None), '--oarfish_options'))


def parse_quant_option_args(option_string, option_name):
    if not option_string:
        return []
    try:
        parsed = shlex.split(option_string)
    except ValueError as e:
        raise ValueError('Invalid {} string: {}'.format(option_name, option_string)) from e
    reserved_by_option = {
        '--kallisto_options': {
            '-i', '--index', '-o', '--output-dir', '--threads', '-t',
            '--single', '-l', '--fragment-length', '-s', '--sd',
        },
        '--oarfish_options': {
            '-j', '--threads', '--reads', '--index', '--seq-tech', '-o', '--output',
        },
    }
    reserved = reserved_by_option.get(option_name, set())
    if option_name == '--oarfish_options' and _uses_spearfish(parsed):
        reserved.update({'--annotated', '--novel'})
    reserved_short_options = {
        token for token in reserved if token.startswith('-') and not token.startswith('--')
    }
    for token in parsed:
        option_token = token.split('=', 1)[0]
        is_attached_short_option = any(
            token.startswith(short_option) and token != short_option
            for short_option in reserved_short_options
        )
        if option_token in reserved or is_attached_short_option:
            message = '{} must not override amalgkit-managed option "{}".'.format(option_name, option_token)
            if option_name == '--kallisto_options' and (
                option_token in {'--fragment-length', '--sd'} or token.startswith(('-l', '-s'))
            ):
                message += ' Use --fragment_length_mean/--fragment_length_sd or --fragment_length_file.'
            raise ValueError(message)
    return parsed


def build_kallisto_quant_command(args, in_files, lib_layout, output_dir, index, nominal_length=None, fragment_sd=None):
    extra_option_args = parse_quant_option_args(getattr(args, 'kallisto_options', None), '--kallisto_options')
    if lib_layout == 'single':
        mean = positive_fragment_value(nominal_length, 'kallisto fragment length mean')
        sd = positive_fragment_value(fragment_sd, 'kallisto fragment length SD')
        if mean is None or sd is None:
            raise ValueError('Single-end kallisto requires a fragment length mean and SD.')
        if len(in_files) != 1:
            txt = "Library layout: {} and expected 1 input file. " \
                  "Received {} input file[s]. Please check your inputs and metadata."
            raise ValueError(txt.format(lib_layout, len(in_files)))
        return [
            'kallisto', 'quant', '--threads', str(args.threads), '--index', index, '-o', output_dir,
            '--single', '-l', str(nominal_length), '-s', str(fragment_sd),
        ] + extra_option_args + [in_files[0]]
    if lib_layout == 'paired':
        if len(in_files) != 2:
            txt = "Library layout: {} and expected 2 input files. " \
                  "Received {} input file[s]. Please check your inputs and metadata."
            raise ValueError(txt.format(lib_layout, len(in_files)))
        return [
            'kallisto', 'quant', '--threads', str(args.threads), '-i', index, '-o', output_dir,
        ] + extra_option_args + [in_files[0], in_files[1]]
    raise ValueError("Unsupported library layout: {}. Expected 'single' or 'paired'.".format(lib_layout))


def build_oarfish_quant_command(args, in_files, output_prefix, index, seq_tech):
    extra_option_args = parse_quant_option_args(getattr(args, 'oarfish_options', None), '--oarfish_options')
    if len(in_files) != 1:
        raise ValueError(
            'oarfish requires exactly one input read file per run. Received {} input file(s).'.format(len(in_files))
        )
    reference_flag = (
        '--annotated'
        if _uses_spearfish(extra_option_args) and not os.fspath(index).endswith(SPEARFISH_INDEX_SUFFIX)
        else '--index'
    )
    return [
        'oarfish', '-j', str(args.threads),
        '--reads', in_files[0],
        reference_flag, index,
        '--seq-tech', seq_tech,
    ] + extra_option_args + ['-o', output_prefix]


def rename_kallisto_outputs(output_dir, sra_id):
    output_specs = [
        ('run_info.json', sra_id + '_run_info.json', True),
        ('abundance.tsv', sra_id + '_abundance.tsv', True),
        ('abundance.h5', sra_id + '_abundance.h5', False),
    ]
    for src_name, dst_name, is_required in output_specs:
        src_path = os.path.join(output_dir, src_name)
        dst_path = os.path.join(output_dir, dst_name)
        if not os.path.exists(src_path):
            if is_required:
                raise FileNotFoundError('kallisto output file was not generated: {}'.format(src_path))
            continue
        if not os.path.isfile(src_path):
            raise IsADirectoryError('kallisto output path exists but is not a file: {}'.format(src_path))
        if os.path.exists(dst_path) and (not os.path.isfile(dst_path)):
            raise IsADirectoryError('kallisto renamed output path exists but is not a file: {}'.format(dst_path))
        os.replace(src_path, dst_path)


def _compute_counts_per_million(counts):
    """Return unlength-normalized counts per million.

    Oarfish does not include an effective-length term. Compatibility TPM for
    that backend is therefore per-million scaling of estimated counts, not
    counts divided by annotated transcript length.
    """
    counts = numpy.asarray(counts, dtype=float)
    finite = numpy.isfinite(counts) & (counts >= 0.0)
    total = float(numpy.nansum(numpy.where(finite, counts, 0.0)))
    if total <= 0:
        return numpy.zeros(counts.shape[0], dtype=float)
    tpm = numpy.zeros(counts.shape[0], dtype=float)
    tpm[finite] = counts[finite] * 1e6 / total
    return tpm


def _normalize_oarfish_quant_columns(quant_df):
    rename_map = {}
    for column_name in quant_df.columns:
        normalized = re.sub(r'[^0-9a-z]+', '', str(column_name).strip().lower())
        if normalized in {'tname', 'targetid', 'targetname', 'name'}:
            rename_map[column_name] = 'target_id'
        elif normalized in {'len', 'length'}:
            rename_map[column_name] = 'length'
        elif normalized in {'numreads', 'numread', 'estcounts', 'estcount'}:
            rename_map[column_name] = 'est_counts'
        elif normalized == 'tpm':
            rename_map[column_name] = 'tpm'
    return quant_df.rename(columns=rename_map)


def adapt_oarfish_outputs(output_dir, sra_id, sra_stat, output_prefix, seq_tech, input_read_count=None):
    quant_path = output_prefix + '.quant'
    meta_info_path = output_prefix + '.meta_info.json'
    if not os.path.exists(quant_path):
        raise FileNotFoundError('oarfish output file was not generated: {}'.format(quant_path))
    if not os.path.isfile(quant_path):
        raise IsADirectoryError('oarfish output path exists but is not a file: {}'.format(quant_path))
    if not os.path.exists(meta_info_path):
        raise FileNotFoundError('oarfish output file was not generated: {}'.format(meta_info_path))
    if not os.path.isfile(meta_info_path):
        raise IsADirectoryError('oarfish output path exists but is not a file: {}'.format(meta_info_path))

    # Oarfish accepts several target-column spellings. Read its small schema as
    # text before normalizing names, then explicitly coerce measurement columns.
    quant_df = read_annotation_tsv(quant_path, header=0)
    quant_df = _normalize_oarfish_quant_columns(quant_df)
    required_columns = ['target_id', 'length', 'est_counts']
    missing_columns = [col for col in required_columns if col not in quant_df.columns]
    if missing_columns:
        raise ValueError(
            'oarfish quant output is missing required column(s): {}. Found columns: {}'.format(
                ', '.join(missing_columns),
                ', '.join([str(col) for col in quant_df.columns.tolist()]),
            )
        )

    target_ids = quant_df['target_id'].fillna('').astype(str).str.strip()
    if target_ids.eq('').any():
        raise ValueError('oarfish quant output contains an empty target_id.')
    if target_ids.duplicated().any():
        raise ValueError('oarfish quant output contains duplicate target_id values.')
    lengths = pandas.to_numeric(quant_df['length'], errors='coerce')
    est_counts = pandas.to_numeric(quant_df['est_counts'], errors='coerce')
    for column_name, values in [('length', lengths), ('est_counts', est_counts)]:
        numeric_values = values.to_numpy(dtype=float)
        if values.isna().any() or not numpy.isfinite(numeric_values).all():
            raise ValueError(
                'oarfish quant output contains non-finite values in {}.'.format(
                    column_name
                )
            )
        if (values < 0).any():
            raise ValueError(
                'oarfish quant output contains negative values in {}.'.format(
                    column_name
                )
            )
    if 'tpm' in quant_df.columns:
        tpm = pandas.to_numeric(quant_df['tpm'], errors='coerce')
        if (
            tpm.isna().any()
            or not numpy.isfinite(tpm.to_numpy(dtype=float)).all()
            or (tpm < 0).any()
        ):
            raise ValueError(
                'oarfish quant output contains invalid values in tpm.'
            )
    else:
        tpm = pandas.Series(_compute_counts_per_million(est_counts.to_numpy()))

    abundance_df = pandas.DataFrame({
        'target_id': target_ids,
        'length': lengths,
        'eff_length': numpy.ones(len(target_ids), dtype=float),
        'est_counts': est_counts,
        'tpm': tpm,
    })
    abundance_path = os.path.join(output_dir, sra_id + '_abundance.tsv')
    abundance_df.to_csv(abundance_path, sep='\t', index=False, encoding='utf-8')

    with open(meta_info_path, encoding='utf-8') as meta_handle:
        meta_info = json.load(meta_handle)
    if not isinstance(meta_info, dict):
        meta_info = {'oarfish_meta_info': meta_info}
    try:
        # Original library size is not the number of reads passed to quant
        # after sampling/filtering. Callers must supply the measured input size.
        total_reads = float(input_read_count)
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError('Measured input_read_count is required for oarfish output adaptation.') from exc
    if (not math.isfinite(total_reads)) or total_reads <= 0 or not total_reads.is_integer():
        raise ValueError('Invalid input_read_count for oarfish output adaptation.')
    mapped_reads = math.fsum(est_counts)
    # Summing fractional assignments can exceed the observed count by a few
    # floating-point steps when every read maps. Allow only roundoff here.
    if mapped_reads - total_reads > 8 * math.ulp(total_reads):
        raise ValueError(
            'oarfish mapped-read count exceeds input_read_count: {} > {}.'.format(
                mapped_reads,
                total_reads,
            )
        )
    mapped_reads = min(mapped_reads, total_reads)
    p_pseudoaligned = mapped_reads / total_reads * 100.0
    run_info = dict(meta_info)
    run_info['quant_backend'] = 'oarfish'
    run_info['length_model'] = 'none'
    run_info['oarfish_seq_tech'] = seq_tech
    run_info['num_processed'] = total_reads
    run_info['num_pseudoaligned'] = mapped_reads
    run_info['p_pseudoaligned'] = p_pseudoaligned
    run_info_path = os.path.join(output_dir, sra_id + '_run_info.json')
    with open(run_info_path, 'w', encoding='utf-8') as run_info_handle:
        json.dump(run_info, run_info_handle, indent=2, sort_keys=True)


def call_kallisto(args, in_files, metadata, sra_stat, output_dir, index):
    sra_id = sra_stat['sra_id']
    lib_layout = sra_stat['layout']
    fragment_model = resolve_run_fragment_model(args, metadata, sra_id, lib_layout)
    if lib_layout == 'single':
        print('Single end reads detected. Proceeding in single mode')
        nominal_length = fragment_model['mean']['value']
        fragment_sd = fragment_model['sd']['value']
        kallisto_cmd = build_kallisto_quant_command(
            args=args,
            in_files=in_files,
            lib_layout=lib_layout,
            output_dir=output_dir,
            index=index,
            nominal_length=format(nominal_length, '.17g'),
            fragment_sd=format(fragment_sd, '.17g'),
        )
    else:
        if lib_layout == 'paired':
            print('Paired-end reads detected. Running in paired read mode.')
        kallisto_cmd = build_kallisto_quant_command(
            args=args,
            in_files=in_files,
            lib_layout=lib_layout,
            output_dir=output_dir,
            index=index,
        )

    kallisto_out, stdout_txt, stderr_txt = run_logged_command(
        command=kallisto_cmd,
        runner=subprocess.run,
        print_command=True,
        print_output=True,
        stdout_label='kallisto quant stdout:',
        stderr_label='kallisto quant stderr:',
        timeout_seconds=resolve_quant_tool_timeout_seconds(args),
    )
    if kallisto_out.returncode != 0:
        sys.stderr.write('kallisto did not finish safely.\n')
        if 'Zero reads pseudoaligned' in stderr_txt:
            sys.stderr.write(
                'No reads are mapped to the reference. This sample will be excluded by downstream filtering/final export.'
            )
        raise RuntimeError(
            'kallisto quant failed with exit code {} for {}.'.format(kallisto_out.returncode, sra_id)
        )

    rename_kallisto_outputs(output_dir=output_dir, sra_id=sra_id)
    info_path = os.path.join(output_dir, sra_id + '_run_info.json')
    with open(info_path, encoding='utf-8') as handle:
        run_info = json.load(handle)
    fragment_model['command'] = kallisto_cmd
    fragment_model['kallisto_version'] = run_info.get('kallisto_version', 'unknown')
    if fragment_model.get('input_source', '').startswith('run_file:') and getattr(args, 'fragment_length_file', None):
        fragment_model['source_file'] = os.path.realpath(args.fragment_length_file)
    run_info[PROVENANCE_KEY] = fragment_model
    with atomic_output_path(info_path) as temporary_path:
        with open(temporary_path, 'w', encoding='utf-8') as handle:
            json.dump(run_info, handle, indent=2, sort_keys=True, allow_nan=False)
    return kallisto_out


def call_oarfish(args, in_files, metadata, sra_stat, output_dir, index, seq_tech):
    sra_id = sra_stat['sra_id']
    resolve_run_fragment_model(args, metadata, sra_id, sra_stat['layout'], backend='oarfish')
    if sra_stat['layout'] != 'single':
        raise ValueError(
            'oarfish backend currently supports single-end long-read runs only. '
            'Run {} was labeled as {}.'.format(sra_id, sra_stat['layout'])
        )
    output_prefix = os.path.join(output_dir, sra_id)
    oarfish_cmd = build_oarfish_quant_command(
        args=args,
        in_files=in_files,
        output_prefix=output_prefix,
        index=index,
        seq_tech=seq_tech,
    )
    input_read_count = validate_fastq_structure(in_files[0])
    if input_read_count <= 0:
        raise ValueError('oarfish input FASTQ contains no reads: {}'.format(in_files[0]))
    oarfish_out, _stdout_txt, _stderr_txt = run_logged_command(
        command=oarfish_cmd,
        runner=subprocess.run,
        print_command=True,
        print_output=True,
        stdout_label='oarfish quant stdout:',
        stderr_label='oarfish quant stderr:',
        timeout_seconds=resolve_quant_tool_timeout_seconds(args),
    )
    if oarfish_out.returncode != 0:
        raise RuntimeError(
            'oarfish quant failed with exit code {} for {}.'.format(oarfish_out.returncode, sra_id)
        )
    adapt_oarfish_outputs(
        output_dir=output_dir,
        sra_id=sra_id,
        sra_stat=sra_stat,
        output_prefix=output_prefix,
        seq_tech=seq_tech,
        input_read_count=input_read_count,
    )
    info_path = os.path.join(output_dir, sra_id + '_run_info.json')
    with open(info_path, encoding='utf-8') as handle:
        run_info = json.load(handle)
    run_info['oarfish_options'] = parse_quant_option_args(getattr(args, 'oarfish_options', None), '--oarfish_options')
    with atomic_output_path(info_path) as temporary_path:
        with open(temporary_path, 'w', encoding='utf-8') as handle:
            json.dump(run_info, handle, indent=2, sort_keys=True, allow_nan=False)
    return oarfish_out


def check_kallisto_dependency(args=None):
    probe_dependency_command(
        command=['kallisto', 'version'],
        label='kallisto',
        runner=subprocess.run,
        timeout_seconds=resolve_dependency_probe_timeout_seconds(args),
    )


def check_oarfish_dependency(args=None):
    probe_dependency_command(
        command=['oarfish', '--version'],
        label='oarfish',
        runner=subprocess.run,
        timeout_seconds=resolve_dependency_probe_timeout_seconds(args),
    )


def check_quant_dependencies(backend_by_run, args=None):
    backends = set([backend for backend in backend_by_run.values() if backend != ''])
    if 'kallisto' in backends:
        check_kallisto_dependency(args)
    if 'oarfish' in backends:
        check_oarfish_dependency(args)


def resolve_quant_tool_timeout_seconds(args, default_seconds=QUANT_TOOL_TIMEOUT_SECONDS):
    return resolve_timeout_seconds(
        args=args,
        attribute_name='tool_timeout_seconds',
        default_seconds=default_seconds,
    )


def resolve_dependency_probe_timeout_seconds(args, default_seconds=DEPENDENCY_PROBE_TIMEOUT_SECONDS):
    return resolve_timeout_seconds(
        args=args,
        attribute_name='dependency_probe_timeout_seconds',
        default_seconds=default_seconds,
    )


def list_getfastq_run_files(output_dir):
    return list_dir_entries(output_dir)


def list_dir_entries(path_dir):
    try:
        with os.scandir(path_dir) as entries:
            return {
                entry.name
                for entry in entries
                if entry.is_file()
            }
    except FileNotFoundError:
        return set()


def _normalize_index_suffixes(suffixes):
    if suffixes is None:
        return None
    return tuple([str(suffix).lower() for suffix in suffixes])


def _strip_filename_suffix(filename, suffixes):
    filename = str(filename)
    filename_lower = filename.lower()
    for suffix in sorted(suffixes, key=len, reverse=True):
        suffix_lower = str(suffix).lower()
        if filename_lower.endswith(suffix_lower):
            return filename[:-len(suffix_lower)]
    return filename


def _normalize_species_stem_from_entry(entry_name, suffixes, trailing_suffixes=()):
    stem = _strip_filename_suffix(os.path.basename(str(entry_name)), suffixes)
    stem_lower = stem.lower()
    for trailing_suffix in trailing_suffixes:
        trailing_suffix_lower = str(trailing_suffix).lower()
        if stem_lower.endswith(trailing_suffix_lower):
            stem = stem[:-len(trailing_suffix_lower)]
            break
    try:
        return _normalize_species_identifier(stem)
    except ValueError:
        return ''  # An unrelated filename cannot match a valid species token.


def _find_species_prefixed_files(
    path_dir,
    species_prefix,
    entries=None,
    suffixes=None,
    exact_stem_suffixes=(),
):
    if entries is None:
        entries = list_dir_entries(path_dir)
    normalized_suffixes = _normalize_index_suffixes(suffixes)
    candidate_paths = [
        os.path.join(path_dir, entry)
        for entry in entries
        if (
            (normalized_suffixes is None)
            or str(entry).lower().endswith(normalized_suffixes)
        )
        and not os.path.islink(os.path.join(path_dir, entry))
        and os.path.isfile(os.path.join(path_dir, entry))
    ]
    matched_paths = [
        os.path.join(path_dir, entry)
        for entry in find_species_prefixed_entries(entries, species_prefix)
        if (
            (normalized_suffixes is None)
            or str(entry).lower().endswith(normalized_suffixes)
        )
        and not os.path.islink(os.path.join(path_dir, entry))
        and os.path.isfile(os.path.join(path_dir, entry))
    ]
    normalized_prefix = _normalize_species_identifier(species_prefix)
    exact_paths = sorted([
        path
        for path in candidate_paths
        if _normalize_species_stem_from_entry(
            path,
            suffixes=suffixes or (),
            trailing_suffixes=exact_stem_suffixes,
        ) == normalized_prefix
    ])
    return exact_paths, matched_paths


def _is_nonempty_regular_file(path):
    try:
        return (not os.path.islink(path)) and os.path.isfile(path) and os.path.getsize(path) > 0
    except OSError:
        return False


def _index_ready_marker_path(index_path):
    return index_path + '.amalgkit.ready.json'


def _file_fingerprint(path):
    resolved_path = os.path.realpath(path)
    stat_result = os.stat(resolved_path, follow_symlinks=False)
    digest = hashlib.sha256()
    with open(resolved_path, 'rb') as handle:
        while True:
            chunk = handle.read(1024 * 1024)
            if chunk == b'':
                break
            digest.update(chunk)
    return {
        'path': resolved_path,
        'size': int(stat_result.st_size),
        'mtime_ns': int(stat_result.st_mtime_ns),
        'sha256': digest.hexdigest(),
    }


def _index_tool_fingerprint(backend):
    executable = shutil.which('kallisto' if backend == 'kallisto' else 'oarfish')
    if executable is None:
        return None
    return _file_fingerprint(executable)


def _write_index_ready_marker(index_path, backend, fasta_path=None):
    stat_result = os.stat(index_path, follow_symlinks=False)
    payload = {
        'schema_version': 2 if fasta_path is not None else 1,
        'backend': backend,
        'index_size': int(stat_result.st_size),
        'index_mtime_ns': int(stat_result.st_mtime_ns),
        'reference_fingerprint': (
            None if fasta_path is None else _file_fingerprint(fasta_path)
        ),
        'tool_fingerprint': _index_tool_fingerprint(backend),
    }
    marker_path = _index_ready_marker_path(index_path)
    with atomic_output_path(marker_path, suffix='.json') as temporary_marker:
        with open(temporary_marker, 'w', encoding='utf-8') as handle:
            json.dump(payload, handle, indent=2, sort_keys=True)


def _validate_index_commit_target(path, label):
    if not os.path.lexists(path):
        return
    if os.path.islink(path):
        raise ValueError('Refusing symbolic-link {}: {}'.format(label, path))
    if not os.path.isfile(path):
        raise IsADirectoryError('{} exists but is not a regular file: {}'.format(label, path))


def _commit_index_with_ready_marker(
    temporary_index_path,
    index_path,
    temporary_marker_path,
):
    marker_path = _index_ready_marker_path(index_path)
    _validate_index_commit_target(index_path, 'index output')
    _validate_index_commit_target(marker_path, 'index ready marker')
    # The caller removes its build directory even on failure. Keep prior
    # outputs outside it until both replacements or their rollback succeed.
    recovery_dir = tempfile.mkdtemp(prefix='.amalgkit_index_backup_', dir=os.path.dirname(os.path.abspath(index_path)))
    files = [(temporary_index_path, index_path, os.path.lexists(index_path)),
             (temporary_marker_path, marker_path, os.path.lexists(marker_path))]
    try:
        for source, target, had_original in files:
            if had_original:
                os.replace(target, os.path.join(recovery_dir, os.path.basename(target)))
            os.replace(source, target)
    except BaseException as exc:
        for source, target, had_original in reversed(files):
            backup = os.path.join(recovery_dir, os.path.basename(target))
            try:
                if os.path.lexists(backup):
                    os.replace(backup, target)
                elif not had_original and not os.path.lexists(source) and os.path.lexists(target):
                    os.remove(target)
            except BaseException as rollback_exc:
                exc.add_note(f'Index rollback failed for {target}: {rollback_exc}')
        if os.listdir(recovery_dir):
            exc.add_note(f'Previous index files preserved for recovery at: {recovery_dir}')
        else:
            os.rmdir(recovery_dir)
        raise
    shutil.rmtree(recovery_dir)


def _is_ready_index_file(
    index_path,
    backend,
    require_ready_marker=False,
    fasta_path=None,
):
    if not _is_nonempty_regular_file(index_path):
        return False
    if not require_ready_marker:
        return True
    marker_path = _index_ready_marker_path(index_path)
    if (not os.path.isfile(marker_path)) or os.path.islink(marker_path):
        return False
    try:
        with open(marker_path, 'r', encoding='utf-8') as handle:
            payload = json.load(handle)
        stat_result = os.stat(index_path, follow_symlinks=False)
        is_matching_index = (
            isinstance(payload, dict)
            and payload.get('backend') == backend
            and int(payload.get('index_size', -1)) == int(stat_result.st_size)
            and int(payload.get('index_mtime_ns', -1)) == int(stat_result.st_mtime_ns)
        )
        if not is_matching_index:
            return False
        if fasta_path is not None:
            if payload.get('reference_fingerprint') != _file_fingerprint(fasta_path):
                return False
            current_tool_fingerprint = _index_tool_fingerprint(backend)
            marker_tool_fingerprint = payload.get('tool_fingerprint')
            if (
                current_tool_fingerprint is not None
                and marker_tool_fingerprint != current_tool_fingerprint
            ):
                return False
        return True
    except (OSError, TypeError, ValueError, OverflowError):
        return False


def _remove_empty_regular_file(path):
    try:
        if os.path.isfile(path) and os.path.getsize(path) == 0:
            os.remove(path)
            print('Removed empty index file before rebuilding: {}'.format(path), flush=True)
    except OSError as exc:
        raise RuntimeError('Failed to remove empty index file {}: {}'.format(path, exc)) from exc


def find_species_index_files(index_dir, sci_name, entries=None, suffixes=(KALLISTO_INDEX_SUFFIX,)):
    if entries is None:
        entries = list_dir_entries(index_dir)
    normalized_suffixes = _normalize_index_suffixes(suffixes)
    normalized_prefix = _normalize_species_identifier(sci_name)
    return [
        os.path.join(index_dir, entry)
        for entry in entries
        if (
            (normalized_suffixes is None)
            or str(entry).lower().endswith(normalized_suffixes)
        )
        and (
            _normalize_species_stem_from_entry(
                entry,
                suffixes=suffixes or (),
            ) == normalized_prefix
        )
        and _is_nonempty_regular_file(os.path.join(index_dir, entry))
    ]


def find_species_fasta_files(path_fasta_dir, sci_name, entries=None, alias_names=None):
    _, matched_files = _find_species_fasta_files(
        path_fasta_dir,
        sci_name,
        entries=entries,
        alias_names=alias_names,
    )
    return matched_files


def _find_species_fasta_files(path_fasta_dir, sci_name, entries=None, alias_names=None):
    _ = alias_names
    if os.path.exists(path_fasta_dir) and (not os.path.isdir(path_fasta_dir)):
        raise NotADirectoryError('Fasta path exists but is not a directory: {}'.format(path_fasta_dir))
    if entries is None:
        entries = list_dir_entries(path_fasta_dir)
    species_prefixes = _build_species_identifier_candidates_from_values(sci_name)
    for species_prefix in species_prefixes:
        exact_matches, _matched_paths = _find_species_prefixed_files(
            path_fasta_dir,
            species_prefix,
            entries=entries,
            suffixes=INDEX_FASTA_SUFFIXES,
            exact_stem_suffixes=FASTA_REFERENCE_STEM_SUFFIXES,
        )
        if exact_matches:
            return species_prefix, exact_matches
    return None, []


def _normalize_fasta_candidate_key(fasta_file):
    filename = os.path.basename(fasta_file)
    filename_lower = filename.lower()
    for suffix in sorted(INDEX_FASTA_SUFFIXES, key=len, reverse=True):
        if filename_lower.endswith(suffix):
            return filename_lower[:-len(suffix)]
    return filename_lower


def _resolve_duplicate_fasta_candidates(fasta_files):
    preferred_by_key = {}
    for fasta_file in fasta_files:
        key = _normalize_fasta_candidate_key(fasta_file)
        existing = preferred_by_key.get(key)
        if existing is None:
            preferred_by_key[key] = fasta_file
            continue
        existing_is_gz = str(existing).lower().endswith('.gz')
        current_is_gz = str(fasta_file).lower().endswith('.gz')
        if existing_is_gz and (not current_is_gz):
            preferred_by_key[key] = fasta_file
    return sorted(preferred_by_key.values())


def check_layout_mismatch(sra_stat, output_dir, files=None):
    if files is None:
        files = list_getfastq_run_files(output_dir)
    if sra_stat['layout'] == 'paired':
        fastq_files = [
            f for f in find_run_prefixed_entries(files, sra_stat['sra_id'])
            if '.fastq' in f
        ]
        if len(fastq_files) == 1:
            sys.stderr.write('Single-end fastq was detected even though layout = {}\n'.format(sra_stat['layout']))
            sys.stderr.write('This sample will be treated as single-end sequencing.\n')
            sra_stat['layout'] = 'single'
    return sra_stat


def resolve_input_fastq_files(sra_stat, output_dir_getfastq, ext, files=None):
    if files is None:
        files = list_getfastq_run_files(output_dir_getfastq)
    sra_id = sra_stat['sra_id']
    if sra_stat['layout'] == 'paired':
        pair1 = sra_id + '_1' + ext
        pair2 = sra_id + '_2' + ext
        if (pair1 in files) and (pair2 in files):
            return [
                os.path.join(output_dir_getfastq, pair1),
                os.path.join(output_dir_getfastq, pair2),
            ]
    elif sra_stat['layout'] == 'single':
        single = sra_id + ext
        if single in files:
            return [os.path.join(output_dir_getfastq, single)]

    matched = sorted([
        f for f in find_run_prefixed_entries(files, sra_id)
        if f.endswith(ext)
    ])
    return [os.path.join(output_dir_getfastq, f) for f in matched]


def _safely_remove_quant_fastq_files(in_files):
    return safely_remove_quant_fastq_files(in_files, atomic_writer=atomic_output_path)


def _quant_identity_cache(args):
    cache = getattr(args, '_quant_identity_cache', None)
    if cache is None:
        cache = {}
        args._quant_identity_cache = cache
    return cache


def _check_quant_run_identity(sra_id, info):
    """A valid foreign identity requires explicit redo, even with a missing table."""
    if info is None or INPUT_PROVENANCE_KEY not in info:
        return
    run = info[INPUT_PROVENANCE_KEY]['run']
    if run != sra_id:
        raise ValueError('Run {}: existing quant output belongs to run {}; use --redo yes.'.format(sra_id, run))


def _preflight_quant_runs(args, tasks):
    """Reject conflicts before tool or index setup. Recheck under the run lock."""
    root = os.path.join(args.out_dir, 'quant')
    if getattr(args, 'redo', False) or not os.path.isdir(root):
        return
    for sra_id, _ in tasks:
        # The locked path performs the directory-wide alias check.
        output_dir = safe_join_component(root, sra_id, label='run ID', check_alias=False)
        path = os.path.join(output_dir, sra_id + '_run_info.json')
        if os.path.isfile(path):
            info, _ = read_quant_run_info_json(path)
            _check_quant_run_identity(sra_id, info)


def check_quant_input_reuse(args, metadata, sra_id, output_dir, index):
    with open(os.path.join(output_dir, sra_id + '_run_info.json'), encoding='utf-8') as handle:
        info = json.load(handle)
    return _check_quant_input_reuse(args, metadata, sra_id, output_dir, index, info)


def _check_quant_input_reuse(args, metadata, sra_id, output_dir, index, info):
    stored = info.get(INPUT_PROVENANCE_KEY)
    error = validate_quant_provenance(stored)
    if error:
        raise ValueError('Run {}: existing output has unknown or invalid input/reference provenance; use --redo yes. {}'.format(sra_id, error))
    _check_quant_run_identity(sra_id, info)
    cache = _quant_identity_cache(args)
    if file_identity(index, cache) != stored['index']:
        raise ValueError('Run {}: reference index differs from existing output; use --redo yes.'.format(sra_id))
    input_dir = safe_join_existing_input_component(os.path.join(args.out_dir, 'getfastq'), sra_id, label='run ID')
    files = list_getfastq_run_files(input_dir)
    row = metadata.df.loc[get_metadata_row_index_by_run(metadata, sra_id)].to_dict()
    layout = _fragment_reuse_layout(args, row, sra_id, output_dir, info.get(PROVENANCE_KEY), None)
    sra_stat = {'sra_id': sra_id, 'layout': layout}
    ext = get_newest_intermediate_file_extension(sra_stat, work_dir=input_dir, files=files)
    if ext == '.safely_removed':
        # Only explicit retirement of the recorded managed entries permits
        # reuse without their content. Arbitrary missing inputs cannot certify it.
        markers = [os.path.join(input_dir, entry['name'] + '.safely_removed') for entry in stored['inputs']]
        if all(os.path.isfile(path) and not os.path.islink(path) for path in markers):
            return
        raise ValueError('Run {}: retired FASTQ markers differ from existing output; restore inputs and use --redo yes.'.format(sra_id))
    inputs = resolve_input_fastq_files(sra_stat, input_dir, ext, files=files)
    if not inputs:
        raise ValueError('Run {}: FASTQ input provenance cannot be verified; restore inputs and use --redo yes.'.format(sra_id))
    current = build_quant_provenance(sra_id, index, inputs, cache, getattr(args, '_verified_fastqs', None))
    if current != stored:
        raise ValueError('Run {}: FASTQ inputs differ from existing output; use --redo yes.'.format(sra_id))


def _run_quant_unlocked(
    args,
    metadata,
    sra_id,
    index,
    runtime_context=None,
    backend=None,
    oarfish_seq_tech=None,
):
    sra_id = validate_safe_path_component(sra_id, label='run ID')
    quant_root = os.path.join(args.out_dir, 'quant')
    if os.path.exists(quant_root) and (not os.path.isdir(quant_root)):
        raise NotADirectoryError('Quant output path exists but is not a directory: {}'.format(quant_root))
    os.makedirs(quant_root, exist_ok=True)
    output_dir = safe_join_component(quant_root, sra_id, label='run ID')
    if os.path.exists(output_dir) and (not os.path.isdir(output_dir)):
        raise NotADirectoryError('Quant run output path exists but is not a directory: {}'.format(output_dir))
    info, validation_error = inspect_quant_output_files(sra_id, output_dir)
    if not args.redo:
        _check_quant_run_identity(sra_id, info)
    preserve_settings = getattr(args, '_preserve_quant_settings', False)
    if preserve_settings and (info is not None or os.path.isfile(os.path.join(output_dir, sra_id + '_run_info.json'))):
        # Run under the same run lock as output replacement, even if abundance
        # is damaged. A generic repair must not discard prior fragment settings.
        try:
            _check_fragment_model_reuse(args, metadata, sra_id, output_dir, backend, runtime_context, info)
        except ValueError as exc:
            raise ValueError(
                'Run {}: rerun cannot safely recover prior quant settings. Run amalgkit quant directly '
                'with the intended fragment settings and --redo yes. {}'.format(sra_id, exc)
            ) from exc
    _report_quant_output(sra_id, output_dir, validation_error)
    is_quant_output_available = not validation_error
    if is_quant_output_available:
        if args.redo:
            print('The output will be overwritten. Set "--redo no" to not overwrite results.')
        else:
            if not preserve_settings:
                _check_fragment_model_reuse(args, metadata, sra_id, output_dir, backend, runtime_context, info)
            _check_quant_input_reuse(args, metadata, sra_id, output_dir, index, info)
            print('Continued. The output will not be overwritten. If you want to overwrite the results, set "--redo yes".')
            return
    output_dir_getfastq = safe_join_existing_input_component(
        os.path.join(args.out_dir, 'getfastq'),
        sra_id,
        label='run ID',
    )
    if os.path.exists(output_dir_getfastq) and (not os.path.isdir(output_dir_getfastq)):
        raise NotADirectoryError(
            'getfastq run path exists but is not a directory: {}'.format(output_dir_getfastq)
        )
    quant_metadata = _metadata_with_quant_input_sra_stats(metadata, sra_id, output_dir_getfastq)
    sra_stat = get_sra_stat(sra_id, quant_metadata, num_bp_per_sra=None)
    if backend is None:
        if isinstance(runtime_context, QuantRuntimeContext) and (sra_id in runtime_context.quant_backend_by_run):
            backend = runtime_context.quant_backend_by_run[sra_id]
        else:
            backend = resolve_quant_backend(args, quant_metadata, sra_id)
    if (backend == 'oarfish') and (oarfish_seq_tech is None):
        if isinstance(runtime_context, QuantRuntimeContext) and (sra_id in runtime_context.oarfish_seq_tech_by_run):
            oarfish_seq_tech = runtime_context.oarfish_seq_tech_by_run[sra_id]
        else:
            oarfish_seq_tech = resolve_oarfish_seq_tech(args, quant_metadata, sra_id)
    run_files = None
    if isinstance(runtime_context, QuantRuntimeContext):
        run_files = runtime_context.run_files_by_run.get(sra_id, None)
    if run_files is None:
        run_files = list_getfastq_run_files(output_dir_getfastq)
    sra_stat = check_layout_mismatch(sra_stat, output_dir_getfastq, files=run_files)
    sra_stat['getfastq_sra_dir'] = output_dir_getfastq
    ext = get_newest_intermediate_file_extension(sra_stat, work_dir=output_dir_getfastq, files=run_files)
    if ext == '.safely_removed':
        if is_quant_output_available:
            reason = '--redo requires re-quantification'
        else:
            reason = 'valid quant outputs are missing or invalid'
        raise FileNotFoundError(
            'Cannot run quant for {} because its FASTQ inputs were safely removed and {}. '
            'Re-run `amalgkit getfastq --id {} -w {}` before quant.'.format(
                sra_id,
                reason,
                sra_id,
                args.out_dir,
            )
        )
    if ext == 'no_extension_found':
        sys.stderr.write('getfastq output not found in: {}, layout = {}\n'.format(sra_stat['getfastq_sra_dir'], sra_stat['layout']))
        txt = 'Exiting. If you wish to obtain the .fastq file(s), run: getfastq --id {}\n'
        sys.stderr.write(txt.format(sra_stat['sra_id']))
        raise FileNotFoundError('getfastq output not found for {}.'.format(sra_stat['sra_id']))
    in_files = resolve_input_fastq_files(sra_stat, output_dir_getfastq, ext, files=run_files)
    if len(in_files) == 0:
        run_files = list_getfastq_run_files(output_dir_getfastq)
        in_files = resolve_input_fastq_files(sra_stat, output_dir_getfastq, ext, files=run_files)
    if not in_files:
        raise FileNotFoundError('{}: Fastq file not found. Check {}'.format(sra_id, output_dir_getfastq))
    print('Input fastq detected:', ', '.join(in_files))
    print('Quant backend selected for {}: {}'.format(sra_id, backend))
    identity_cache = _quant_identity_cache(args)
    verified_fastqs = getattr(args, '_verified_fastqs', None)
    input_provenance = build_quant_provenance(sra_id, index, in_files, identity_cache, verified_fastqs)
    with staged_output_dir(output_dir, redo=True, prefix='amalgkit_quant_stage_') as stage_output_dir:
        if backend == 'kallisto':
            call_kallisto(args, in_files, quant_metadata, sra_stat, stage_output_dir, index)
        elif backend == 'oarfish':
            print('oarfish seq-tech selected for {}: {}'.format(sra_id, oarfish_seq_tech))
            call_oarfish(args, in_files, quant_metadata, sra_stat, stage_output_dir, index, oarfish_seq_tech)
        else:
            raise ValueError('Unsupported quant backend: {}'.format(backend))
        if build_quant_provenance(sra_id, index, in_files, identity_cache, verified_fastqs) != input_provenance:
            raise ValueError('Run {}: FASTQ inputs or reference index changed during quantification.'.format(sra_id))
        info_path = os.path.join(stage_output_dir, sra_id + '_run_info.json')
        with open(info_path, encoding='utf-8') as handle:
            run_info = json.load(handle)
        run_info[INPUT_PROVENANCE_KEY] = input_provenance
        with atomic_output_path(info_path, suffix='.json') as temporary_info:
            with open(temporary_info, 'w', encoding='utf-8') as handle:
                json.dump(run_info, handle, indent=2, sort_keys=True)
                handle.write('\n')
        is_valid, validation_error = validate_quant_outputs(sra_id=sra_id, output_dir=stage_output_dir)
        if not is_valid:
            raise RuntimeError(
                'Quant backend finished without valid outputs for {}: {}'.format(sra_id, validation_error)
            )
        if bool(args.redo) and os.path.isdir(output_dir):
            _preserve_unknown_quant_sidecars(
                sra_id=sra_id,
                source_dir=output_dir,
                stage_dir=stage_output_dir,
            )
    if (args.clean_fastq and quant_output_exists(sra_id, output_dir)):
        print('Safe-deleting getfastq files.', flush=True)
        for in_file in in_files:
            print('Output file detected. Safely removing fastq:', in_file)
        _safely_remove_quant_fastq_files(in_files)
    else:
        print('Skipping the deletion of getfastq files.', flush=True)


def run_quant(
    args,
    metadata,
    sra_id,
    index,
    runtime_context=None,
    backend=None,
    oarfish_seq_tech=None,
):
    sra_id = validate_safe_path_component(sra_id, label='run ID')
    quant_root = os.path.join(args.out_dir, 'quant')
    if os.path.exists(quant_root) and not os.path.isdir(quant_root):
        raise NotADirectoryError(
            'Quant output path exists but is not a directory: {}'.format(quant_root)
        )
    os.makedirs(quant_root, exist_ok=True)
    lock_path = os.path.join(quant_root, '.{}.lock'.format(sra_id))
    with acquire_exclusive_lock(
        lock_path=lock_path,
        lock_label='Quant run lock',
        poll_seconds=int(
            getattr(args, 'quant_lock_poll', INDEX_BUILD_LOCK_POLL_SECONDS)
        ),
        timeout_seconds=int(
            getattr(args, 'quant_lock_timeout', INDEX_BUILD_LOCK_TIMEOUT_SECONDS)
        ),
    ):
        return _run_quant_unlocked(
            args=args,
            metadata=metadata,
            sra_id=sra_id,
            index=index,
            runtime_context=runtime_context,
            backend=backend,
            oarfish_seq_tech=oarfish_seq_tech,
        )


def _resolve_index_lock_options(args):
    lock_poll_seconds = int(getattr(args, 'index_lock_poll', INDEX_BUILD_LOCK_POLL_SECONDS))
    lock_timeout_seconds = int(getattr(args, 'index_lock_timeout', INDEX_BUILD_LOCK_TIMEOUT_SECONDS))
    if lock_poll_seconds <= 0:
        raise ValueError('--index_lock_poll must be > 0 (seconds).')
    if lock_timeout_seconds <= 0:
        raise ValueError('--index_lock_timeout must be > 0 (seconds).')
    return lock_poll_seconds, lock_timeout_seconds


def _index_dir_path(args):
    index_dir = getattr(args, 'index_dir', None)
    return index_dir if index_dir is not None else os.path.join(args.out_dir, 'index')


def _resolve_index_dir(args):
    index_dir = _index_dir_path(args)
    if (not os.path.exists(index_dir)) and args.build_index:
        os.makedirs(index_dir, exist_ok=True)
    if not os.path.exists(index_dir):
        raise FileNotFoundError('Could not find index folder at: {}'.format(index_dir))
    if not os.path.isdir(index_dir):
        raise NotADirectoryError('Index path exists but is not a directory: {}'.format(index_dir))
    if args.build_index and os.path.islink(index_dir):
        raise ValueError(
            'Refusing to build an index through a symbolic-link directory: {}'.format(index_dir)
        )
    return index_dir


def _normalize_species_identifier(text):
    if str(text).strip() == '':
        return ''
    return normalize_species_token(text, label='scientific_name-derived index token')


def _collect_species_identifier_values(sci_name, alias_names=None):
    _ = alias_names
    values = []

    def add(value):
        text = _normalize_metadata_text(value)
        if (text != '') and (text not in values):
            values.append(text)

    add(sci_name)
    return values


def _build_species_identifier_candidates(sci_name):
    normalized = _normalize_species_identifier(sci_name)
    if normalized == '':
        return []
    return [normalized]


def _build_species_identifier_candidates_from_values(sci_name, alias_names=None):
    _ = alias_names
    return _build_species_identifier_candidates(sci_name)


def _resolve_task_species_identifier_values(sra_id, sci_name, runtime_context=None):
    if isinstance(runtime_context, QuantRuntimeContext):
        stored_values = runtime_context.species_identifier_values_by_run.get(sra_id)
        if stored_values:
            return list(stored_values)
    return _collect_species_identifier_values(sci_name)


def _resolve_quant_species_identifier_values(metadata, tasks):
    token_by_run = _build_quant_species_token_by_run(metadata)
    species_identifier_values_by_run = {}
    for sra_id, sci_name in tasks:
        species_token = token_by_run.get(sra_id)
        if species_token is None:
            species_token = normalize_species_token(sci_name)
        species_identifier_values_by_run[sra_id] = [
            species_token
        ]
    return species_identifier_values_by_run


def quant_index_species_tokens(metadata):
    token_by_species = metadata_species_token_map(metadata.df, context='quant index')
    # Index filenames normalize explicit tokens too, so compare their actual stems.
    validate_unique_species_tokens(
        ((species, _normalize_species_identifier(token)) for species, token in token_by_species.items()),
        context='quant index',
    )
    return token_by_species


def _build_quant_species_token_by_run(metadata):
    token_by_species = quant_index_species_tokens(metadata)
    runs = metadata.df['run'].fillna('').astype(str).str.strip()
    names = metadata.df['scientific_name'].fillna('').astype(str).str.strip()
    return {run: token_by_species[name] for run, name in zip(runs, names) if run and name}


def _resolve_index_suffix(backend):
    if backend == 'kallisto':
        return KALLISTO_INDEX_SUFFIX
    if backend == 'oarfish':
        return OARFISH_INDEX_SUFFIX
    if backend == 'spearfish':
        return SPEARFISH_INDEX_SUFFIX
    raise ValueError('Unsupported quant backend: {}'.format(backend))


def _build_index_stem(sci_name, backend='kallisto', oarfish_seq_tech=None):
    normalized_sci_name = _normalize_species_identifier(sci_name)
    if backend in {'kallisto', 'spearfish'}:
        return normalized_sci_name
    if oarfish_seq_tech in {None, ''}:
        raise ValueError('oarfish index stem requires sequencing technology.')
    return '{}.{}'.format(normalized_sci_name, oarfish_seq_tech)


def _build_index_cache_key(backend, sci_name, oarfish_seq_tech=None, alias_names=None):
    _ = alias_names
    normalized_sci_name = _normalize_species_identifier(sci_name)
    if backend == 'kallisto':
        return normalized_sci_name
    return (backend, normalized_sci_name, str(oarfish_seq_tech))


class AmbiguousQuantReferenceError(ValueError):
    """Multiple references match the same quant target."""


def _find_single_index_file(
    index_dir,
    sci_name,
    entries=None,
    backend='kallisto',
    oarfish_seq_tech=None,
    alias_names=None,
    require_ready_marker=False,
    fasta_path=None,
    verbose=True,
):
    _ = alias_names
    backend_label = {'kallisto': 'Kallisto', 'spearfish': 'Spearfish'}.get(backend, 'oarfish')
    index_suffix = _resolve_index_suffix(backend)
    species_prefixes = _build_species_identifier_candidates_from_values(sci_name)
    for species_prefix in species_prefixes:
        prefix = _build_index_stem(species_prefix, backend=backend, oarfish_seq_tech=oarfish_seq_tech)
        index_files, _matched_paths = _find_species_prefixed_files(
            index_dir,
            prefix,
            entries=entries,
            suffixes=(index_suffix,),
        )
        index_files = [
            path
            for path in index_files
            if _is_ready_index_file(
                path,
                backend=backend,
                require_ready_marker=require_ready_marker,
                fasta_path=fasta_path,
            )
        ]
        if len(index_files) > 1:
            raise AmbiguousQuantReferenceError(
                'Found multiple {} index files for species. Please make sure there is only one index file for this species.'.format(
                    backend_label
                )
            )
        if len(index_files) == 1:
            index_file = index_files[0]
            if verbose:
                print('{} index file found: {}'.format(backend_label, index_file), flush=True)
            return index_file
    return None


def _resolve_prefetched_index_entries(index_dir, runtime_context=None):
    if isinstance(runtime_context, QuantRuntimeContext):
        return runtime_context.prefetched_index.resolve_entries(index_dir)
    return None


def _find_single_fasta_match(args, sci_name, runtime_context=None, alias_names=None):
    if args.fasta_dir == 'inferred':
        path_fasta_dir = os.path.join(args.out_dir, 'fasta')
    else:
        path_fasta_dir = args.fasta_dir
    prefetched_entries = None
    if isinstance(runtime_context, QuantRuntimeContext):
        prefetched_entries = runtime_context.prefetched_fasta.resolve_entries(path_fasta_dir)
    try:
        matched_prefix, fasta_files = _find_species_fasta_files(
            path_fasta_dir=path_fasta_dir,
            sci_name=sci_name,
            entries=prefetched_entries,
            alias_names=alias_names,
        )
    except TypeError as exc:
        if ('unexpected keyword argument' not in str(exc)) or ('alias_names' not in str(exc)):
            raise
        matched_prefix, fasta_files = _find_species_fasta_files(
            path_fasta_dir=path_fasta_dir,
            sci_name=sci_name,
            entries=prefetched_entries,
        )
    fasta_files = _resolve_duplicate_fasta_candidates(fasta_files)
    if len(fasta_files) > 1:
        txt = 'Found multiple reference fasta files for this species: {}\n'
        txt += 'Please make sure there is only one index file for this species.\n{}'
        raise AmbiguousQuantReferenceError(txt.format(sci_name, ', '.join(fasta_files)))
    if len(fasta_files) == 0:
        txt = 'Could not find reference fasta file for this species: {}\n'.format(sci_name)
        txt += 'Expected a filename stem matching scientific_name in {}: for example {}.fa.gz. '.format(
            path_fasta_dir, str(sci_name).replace(' ', '_')
        )
        txt += ('Remove assembly/version suffixes from the filename; .fa, .fasta, .fa.gz, and .fasta.gz are supported. '
                'The legacy _for_kallisto_index stem suffix is also accepted.')
        raise FileNotFoundError(txt)
    return matched_prefix, fasta_files[0]


def _resolve_single_fasta_file(args, sci_name, runtime_context=None, alias_names=None):
    _matched_prefix, fasta_file = _find_single_fasta_match(
        args,
        sci_name,
        runtime_context=runtime_context,
        alias_names=alias_names,
    )
    return fasta_file


def _build_kallisto_index(index_path, fasta_file, sci_name, args=None):
    absolute_index_path = os.path.abspath(index_path)
    if os.path.lexists(absolute_index_path) and os.path.islink(absolute_index_path):
        raise ValueError(
            'Refusing to replace symbolic-link index output: {}'.format(absolute_index_path)
        )
    index_path = os.path.join(
        os.path.realpath(os.path.dirname(absolute_index_path)),
        os.path.basename(absolute_index_path),
    )
    _validate_index_commit_target(
        _index_ready_marker_path(index_path),
        'index ready marker',
    )
    fasta_file = os.path.realpath(fasta_file)
    index_dir = os.path.dirname(index_path)
    print('Reference fasta file found: {}'.format(fasta_file), flush=True)
    print('Building index: {}'.format(index_path), flush=True)
    with tempfile.TemporaryDirectory(prefix='amalgkit_kallisto_index_', dir=index_dir) as build_cwd:
        temporary_index_path = os.path.join(build_cwd, os.path.basename(index_path))
        kallisto_build_cmd = ['kallisto', 'index', '-i', temporary_index_path, fasta_file]
        print('Using isolated kallisto index work directory: {}'.format(build_cwd), flush=True)

        def run_in_build_cwd(command, stdout, stderr, timeout=None):
            try:
                return subprocess.run(  # noqa: S603 - command is an argv list for validated index tooling
                    command, stdout=stdout, stderr=stderr, cwd=build_cwd, timeout=timeout
                )
            except TypeError as exc:
                message = str(exc)
                is_unsupported_keyword = (
                    ('unexpected keyword argument' in message)
                    and (("'cwd'" in message) or ("'timeout'" in message))
                )
                if not is_unsupported_keyword:
                    raise
                try:
                    return subprocess.run(  # noqa: S603 - compatibility path preserves the validated argv list
                        command, stdout=stdout, stderr=stderr, cwd=build_cwd
                    )
                except TypeError as exc2:
                    message = str(exc2)
                    if ('unexpected keyword argument' not in message) or ("'cwd'" not in message):
                        raise
                    # Injected test runners may accept neither cwd nor timeout.
                    return subprocess.run(  # noqa: S603 - injected test runners receive the validated argv list
                        command, stdout=stdout, stderr=stderr
                    )

        index_out, _stdout_txt, _stderr_txt = run_logged_command(
            command=kallisto_build_cmd,
            runner=run_in_build_cwd,
            print_command=True,
            print_output=True,
            stdout_label='kallisto index stdout:',
            stderr_label='kallisto index stderr:',
            timeout_seconds=resolve_quant_tool_timeout_seconds(args),
        )
        if index_out.returncode != 0:
            raise RuntimeError('kallisto index failed for {}.'.format(sci_name))
        if not _is_nonempty_regular_file(temporary_index_path):
            raise RuntimeError('Index file was not generated: {}'.format(temporary_index_path))
        _write_index_ready_marker(
            temporary_index_path,
            backend='kallisto',
            fasta_path=fasta_file,
        )
        _commit_index_with_ready_marker(
            temporary_index_path=temporary_index_path,
            index_path=index_path,
            temporary_marker_path=_index_ready_marker_path(temporary_index_path),
        )


def _build_oarfish_index(args, index_path, fasta_file, sci_name, seq_tech):
    absolute_index_path = os.path.abspath(index_path)
    if os.path.lexists(absolute_index_path) and os.path.islink(absolute_index_path):
        raise ValueError(
            'Refusing to replace symbolic-link index output: {}'.format(absolute_index_path)
        )
    index_path = os.path.join(
        os.path.realpath(os.path.dirname(absolute_index_path)),
        os.path.basename(absolute_index_path),
    )
    _validate_index_commit_target(
        _index_ready_marker_path(index_path),
        'index ready marker',
    )
    print('Reference fasta file found: {}'.format(fasta_file), flush=True)
    print('Building index: {}'.format(index_path), flush=True)
    index_dir = os.path.dirname(os.path.realpath(index_path))
    with tempfile.TemporaryDirectory(prefix='amalgkit_oarfish_index_', dir=index_dir) as build_dir:
        temporary_index_path = os.path.join(build_dir, os.path.basename(index_path))
        oarfish_build_cmd = [
            'oarfish', '-j', str(args.threads),
            '--annotated', fasta_file,
            '--seq-tech', seq_tech,
            '--only-index',
            '--index-out', temporary_index_path,
        ]
        index_out, _stdout_txt, _stderr_txt = run_logged_command(
            command=oarfish_build_cmd,
            runner=subprocess.run,
            print_command=True,
            print_output=True,
            stdout_label='oarfish index stdout:',
            stderr_label='oarfish index stderr:',
            timeout_seconds=resolve_quant_tool_timeout_seconds(args),
        )
        if index_out.returncode != 0:
            raise RuntimeError('oarfish index failed for {}.'.format(sci_name))
        if not _is_nonempty_regular_file(temporary_index_path):
            raise RuntimeError('Index file was not generated: {}'.format(temporary_index_path))
        _write_index_ready_marker(
            temporary_index_path,
            backend='oarfish',
            fasta_path=fasta_file,
        )
        _commit_index_with_ready_marker(
            temporary_index_path=temporary_index_path,
            index_path=index_path,
            temporary_marker_path=_index_ready_marker_path(temporary_index_path),
        )


def find_existing_quant_reference(args, sci_name, backend, seq_tech=None, runtime_context=None, verbose=True):
    """Resolve an existing reference without building an index or acquiring a lock."""
    spearfish = backend == 'oarfish' and _oarfish_uses_spearfish(args)
    index_dir = _index_dir_path(args)
    path = _find_single_index_file(
        index_dir, sci_name, entries=_resolve_prefetched_index_entries(index_dir, runtime_context),
        backend='spearfish' if spearfish else backend, oarfish_seq_tech=seq_tech, verbose=verbose,
    )
    if path is None and spearfish:
        return _resolve_single_fasta_file(args, sci_name, runtime_context=runtime_context)
    return path


def get_index(args, sci_name, runtime_context=None, backend=None, oarfish_seq_tech=None, alias_names=None):
    _ = alias_names
    backend = str(backend if backend is not None else getattr(args, 'quant_backend', 'kallisto')).strip().lower()
    if backend == 'auto':
        backend = 'kallisto'
    if backend == 'oarfish' and _oarfish_uses_spearfish(args):
        return find_existing_quant_reference(args, sci_name, backend, oarfish_seq_tech, runtime_context)
    lock_poll_seconds, lock_timeout_seconds = _resolve_index_lock_options(args)
    index_dir = _resolve_index_dir(args)
    if not args.build_index:
        index = find_existing_quant_reference(args, sci_name, backend, oarfish_seq_tech, runtime_context)
        if index is None:
            raise FileNotFoundError(f'Could not find index file for {sci_name} in {index_dir}. Try --fasta_dir PATH and --build_index yes.')
        return index
    build_sci_name = sci_name
    index_stem = _build_index_stem(build_sci_name, backend=backend, oarfish_seq_tech=oarfish_seq_tech)
    index_suffix = _resolve_index_suffix(backend)
    index_path = os.path.join(index_dir, index_stem + index_suffix)
    lock_path = os.path.join(index_dir, '.{}.lock'.format(os.path.basename(index_path)))
    prefetched_index_lookup_entries = _resolve_prefetched_index_entries(index_dir, runtime_context=runtime_context)
    try:
        _, fasta_file = _find_single_fasta_match(args, sci_name, runtime_context=runtime_context)
    except FileNotFoundError:
        # A concurrent builder may still publish an index before we acquire the lock.
        fasta_file = None
    index = _find_single_index_file(
        index_dir=index_dir, sci_name=sci_name, entries=prefetched_index_lookup_entries,
        backend=backend, oarfish_seq_tech=oarfish_seq_tech, require_ready_marker=True, fasta_path=fasta_file,
    )
    if index is not None:
        return index

    with acquire_exclusive_lock(
        lock_path=lock_path,
        lock_label='Index lock',
        poll_seconds=lock_poll_seconds,
        timeout_seconds=lock_timeout_seconds,
    ):
        index = _find_single_index_file(
            index_dir=index_dir,
            sci_name=sci_name,
            entries=None,
            backend=backend,
            oarfish_seq_tech=oarfish_seq_tech,
            require_ready_marker=True,
            fasta_path=fasta_file,
        )
        if index is not None:
            print('Detected completed index after lock acquisition: {}'.format(index), flush=True)
            return index

        print('--build_index set. Building index for {}'.format(sci_name))
        _remove_empty_regular_file(index_path)
        if fasta_file is None:
            _, fasta_file = _find_single_fasta_match(
                args,
                sci_name,
                runtime_context=runtime_context,
            )
        if backend == 'kallisto':
            try:
                _build_kallisto_index(
                    index_path=index_path,
                    fasta_file=fasta_file,
                    sci_name=build_sci_name,
                    args=args,
                )
            except TypeError as exc:
                message = str(exc)
                if ('unexpected keyword argument' not in message) or ("'args'" not in message):
                    raise
                _build_kallisto_index(index_path=index_path, fasta_file=fasta_file, sci_name=build_sci_name)
        elif backend == 'oarfish':
            _build_oarfish_index(
                args=args,
                index_path=index_path,
                fasta_file=fasta_file,
                sci_name=build_sci_name,
                seq_tech=oarfish_seq_tech,
            )
        else:
            raise ValueError('Unsupported quant backend: {}'.format(backend))
        print('Index file found: {}'.format(index_path), flush=True)
        return index_path


def _get_index_for_backend(args, sci_name, runtime_context=None, backend='kallisto', oarfish_seq_tech=None, alias_names=None):
    _ = alias_names
    if (backend == 'kallisto') and (oarfish_seq_tech in {None, ''}):
        return get_index(args, sci_name, runtime_context=runtime_context)
    return get_index(
        args,
        sci_name,
        runtime_context=runtime_context,
        backend=backend,
        oarfish_seq_tech=oarfish_seq_tech,
    )


def run_quant_for_sra(args, metadata, sra_id, sci_name, runtime_context=None):
    print('')
    print('Species: {}'.format(sci_name))
    print('SRA Run ID: {}'.format(sra_id))
    quant_metadata = metadata_with_quant_input_sra_stats_for_tasks(
        args,
        metadata,
        [(sra_id, sci_name)],
    )
    normalized_sci_name = _normalize_species_identifier(
        _resolve_task_species_identifier_values(
            sra_id,
            sci_name,
            runtime_context=runtime_context,
        )[0]
    )
    backend = None
    oarfish_seq_tech = None
    index_cache = None
    if isinstance(runtime_context, QuantRuntimeContext):
        backend = runtime_context.quant_backend_by_run.get(sra_id, None)
        oarfish_seq_tech = runtime_context.oarfish_seq_tech_by_run.get(sra_id, None)
        index_cache = runtime_context.resolved_index_cache
    if backend is None:
        backend = resolve_quant_backend(args, quant_metadata, sra_id)
    if (backend == 'oarfish') and (oarfish_seq_tech is None):
        oarfish_seq_tech = resolve_oarfish_seq_tech(args, quant_metadata, sra_id)
    index_cache_key = _build_index_cache_key(
        backend,
        normalized_sci_name,
        oarfish_seq_tech=oarfish_seq_tech,
    )
    if isinstance(index_cache, dict) and (index_cache_key in index_cache):
        index = index_cache[index_cache_key]
        uses_fasta = (backend == 'oarfish' and _oarfish_uses_spearfish(args)
                      and not os.fspath(index).endswith(SPEARFISH_INDEX_SUFFIX))
        kind = 'FASTA' if uses_fasta else 'index'
        print('Using pre-resolved {}: {}'.format(kind, index))
    else:
        _preflight_quant_runs(args, [(sra_id, sci_name)])
        print('Looking for index folder in {}'.format(args.out_dir))
        index = _get_index_for_backend(
            args,
            normalized_sci_name,
            runtime_context=runtime_context,
            backend=backend,
            oarfish_seq_tech=oarfish_seq_tech,
        )
    run_quant(
        args,
        quant_metadata,
        sra_id,
        index,
        runtime_context=runtime_context,
        backend=backend,
        oarfish_seq_tech=oarfish_seq_tech,
    )


def _resolve_task_backend_info(args, tasks, runtime_context=None):
    task_info = []
    for sra_id, sci_name in tasks:
        backend = 'kallisto'
        oarfish_seq_tech = None
        if isinstance(runtime_context, QuantRuntimeContext):
            backend = runtime_context.quant_backend_by_run.get(sra_id, backend)
            oarfish_seq_tech = runtime_context.oarfish_seq_tech_by_run.get(sra_id, None)
        elif str(getattr(args, 'quant_backend', 'kallisto')).strip().lower() == 'oarfish':
            backend = 'oarfish'
            requested_seq_tech = str(getattr(args, 'oarfish_seq_tech', 'auto')).strip().lower()
            if requested_seq_tech == 'auto':
                raise ValueError(
                    'pre_resolve_species_indices requires metadata-backed oarfish seq-tech resolution '
                    'or an explicit --oarfish_seq_tech override.'
                )
            oarfish_seq_tech = requested_seq_tech
        task_info.append((
            sra_id,
            _normalize_species_identifier(
                _resolve_task_species_identifier_values(
                    sra_id,
                    sci_name,
                    runtime_context=runtime_context,
                )[0]
            ),
            backend,
            oarfish_seq_tech,
        ))
    return task_info


def pre_resolve_species_indices(args, tasks, runtime_context=None):
    if runtime_context is None:
        runtime_context = QuantRuntimeContext()
    target_info = _resolve_task_backend_info(args, tasks, runtime_context=runtime_context)
    unique_targets = sorted(set([
        (backend, sci_name, '' if oarfish_seq_tech is None else oarfish_seq_tech)
        for _sra_id, sci_name, backend, oarfish_seq_tech in target_info
    ]))
    if len(unique_targets) == 0:
        return {}
    use_spearfish = any(target[0] == 'oarfish' for target in unique_targets) and _oarfish_uses_spearfish(args)
    build_managed_indices = getattr(args, 'build_index', False) and (
        not use_spearfish or any(target[0] != 'oarfish' for target in unique_targets)
    )
    prefetched_fasta_entries = None
    prefetched_fasta_dir = None
    if use_spearfish or build_managed_indices:
        if args.fasta_dir == 'inferred':
            path_fasta_dir = os.path.join(args.out_dir, 'fasta')
        else:
            path_fasta_dir = args.fasta_dir
        if os.path.exists(path_fasta_dir) and (not os.path.isdir(path_fasta_dir)):
            raise NotADirectoryError('Fasta path exists but is not a directory: {}'.format(path_fasta_dir))
        prefetched_fasta_entries = list_dir_entries(path_fasta_dir)
        prefetched_fasta_dir = path_fasta_dir
    runtime_context.prefetched_fasta = PrefetchedDirEntries.from_entries(
        entries=prefetched_fasta_entries,
        path_dir=prefetched_fasta_dir,
    )
    index_dir = _index_dir_path(args)
    if os.path.exists(index_dir) and (not os.path.isdir(index_dir)):
        raise NotADirectoryError('Index path exists but is not a directory: {}'.format(index_dir))
    if (not os.path.exists(index_dir)) and build_managed_indices:
        os.makedirs(index_dir, exist_ok=True)
    runtime_context.prefetched_index = PrefetchedDirEntries.from_entries(
        entries=list_dir_entries(index_dir),
        path_dir=index_dir,
    )
    label = 'references' if use_spearfish else 'indices'
    print('Resolving quant {} for {:,} target(s).'.format(label, len(unique_targets)), flush=True)
    requested_jobs = getattr(args, 'internal_jobs', 'auto')
    if is_auto_parallel_option(requested_jobs):
        requested_jobs = resolve_detected_cpu_count()
    try:
        max_workers = min(max(1, int(requested_jobs)), len(unique_targets))
    except (TypeError, ValueError):
        max_workers = 1

    def resolve_one_target(target):
        backend, sci_name, oarfish_seq_tech = target
        seq_tech_arg = None if oarfish_seq_tech == '' else oarfish_seq_tech
        return _get_index_for_backend(
            args,
            sci_name,
            runtime_context=runtime_context,
            backend=backend,
            oarfish_seq_tech=seq_tech_arg,
        )

    if max_workers <= 1:
        resolved = dict()
        for backend, sci_name, oarfish_seq_tech in unique_targets:
            kind = 'reference' if use_spearfish and backend == 'oarfish' else 'index'
            print('Pre-resolving {} for {} ({})'.format(kind, sci_name, backend), flush=True)
            cache_key = _build_index_cache_key(
                backend,
                sci_name,
                oarfish_seq_tech=None if oarfish_seq_tech == '' else oarfish_seq_tech,
            )
            resolved[cache_key] = resolve_one_target((backend, sci_name, oarfish_seq_tech))
        return resolved

    print('Pre-resolving indices with {:,} parallel jobs.'.format(max_workers), flush=True)
    resolved_by_target, failures = run_tasks_with_optional_threads(
        task_items=unique_targets,
        task_fn=resolve_one_target,
        max_workers=max_workers,
    )
    if failures:
        details = '; '.join([
            '{}:{}: {}'.format(target[0], target[1], err)
            for target, err in failures
        ])
        raise_task_failures(
            failures,
            'Failed to pre-resolve index for {}/{} target(s). {}'.format(
                len(failures),
                len(unique_targets),
                details,
            )
        )
    resolved = dict()
    for backend, sci_name, oarfish_seq_tech in unique_targets:
        cache_key = _build_index_cache_key(
            backend,
            sci_name,
            oarfish_seq_tech=None if oarfish_seq_tech == '' else oarfish_seq_tech,
        )
        resolved[cache_key] = resolved_by_target[(backend, sci_name, oarfish_seq_tech)]
    return resolved


def prefetch_getfastq_run_files(args, tasks):
    run_ids = sorted(set([sra_id for sra_id, _ in tasks]))
    if len(run_ids) == 0:
        return {}
    getfastq_root = os.path.join(args.out_dir, 'getfastq')
    prefetched = {}
    for run_id in run_ids:
        try:
            run_dir = safe_join_existing_input_component(
                getfastq_root,
                run_id,
                label='run ID',
            )
            with os.scandir(run_dir) as run_entries:
                prefetched[run_id] = {
                    run_entry.name
                    for run_entry in run_entries
                    if run_entry.is_file()
                }
        except (FileNotFoundError, NotADirectoryError):
            continue
    return prefetched


def prepare_quant_runtime_context(args, tasks, metadata=None, backend_by_run=None, oarfish_seq_tech_by_run=None):
    runtime_context = QuantRuntimeContext()
    runtime_context.run_files_by_run = prefetch_getfastq_run_files(args, tasks)
    quant_metadata = metadata
    if metadata is not None:
        quant_metadata = metadata_with_quant_input_sra_stats_for_tasks(
            args,
            metadata,
            tasks,
        )
    if backend_by_run is None or oarfish_seq_tech_by_run is None:
        if quant_metadata is None:
            backend_by_run = {sra_id: 'kallisto' for sra_id, _sci_name in tasks}
            oarfish_seq_tech_by_run = {}
        else:
            backend_by_run, oarfish_seq_tech_by_run = resolve_quant_backends_for_tasks(
                args,
                quant_metadata,
                tasks,
            )
    runtime_context.quant_backend_by_run = dict(backend_by_run)
    runtime_context.oarfish_seq_tech_by_run = dict(oarfish_seq_tech_by_run)
    runtime_context.species_identifier_values_by_run = _resolve_quant_species_identifier_values(
        quant_metadata,
        tasks,
    )
    runtime_context.resolved_index_cache = pre_resolve_species_indices(
        args,
        tasks,
        runtime_context=runtime_context,
    )
    return runtime_context


def build_quant_tasks(metadata):
    validate_selection_ready(metadata.df)
    required_columns = ['run', 'scientific_name']
    missing_columns = [col for col in required_columns if col not in metadata.df.columns]
    if len(missing_columns) > 0:
        raise ValueError('Missing required metadata column(s) for quant: {}'.format(', '.join(missing_columns)))
    eligible_mask = pandas.Series(True, index=metadata.df.index)
    if 'exclusion' in metadata.df.columns:
        exclusion = metadata.df['exclusion'].fillna('').astype(str).str.strip().str.lower()
        if exclusion.ne('').any():
            eligible_mask &= exclusion.eq('no')
    if 'is_sampled' in metadata.df.columns:
        sampled = metadata.df['is_sampled'].fillna('').astype(str).str.strip().str.lower()
        if sampled.ne('').any():
            invalid_sampled = sorted(
                set(sampled.loc[(sampled != '') & (~sampled.isin({'yes', 'no'}))].tolist())
            )
            if invalid_sampled:
                raise ValueError(
                    'Column "is_sampled" contains invalid flag(s): {}'.format(', '.join(invalid_sampled))
                )
            eligible_mask &= sampled.eq('yes')
    metadata.df = metadata.df.loc[eligible_mask, :].copy().reset_index(drop=True)
    if metadata.df.shape[0] == 0:
        raise ValueError('No eligible quant rows remained after exclusion/is_sampled filtering.')
    runs = metadata.df['run'].fillna('').astype(str).str.strip()
    validate_unique_run_ids(runs[runs.ne('')], context='quant metadata')
    species = metadata.df['scientific_name'].fillna('').astype(str).str.strip()
    metadata.df['run'] = runs
    metadata.df['scientific_name'] = species
    _build_quant_species_token_by_run(metadata)
    missing_species_runs = []
    placeholder_species_runs = []
    missing_run_count = 0
    duplicate_runs = []
    seen_runs = set()
    tasks = []
    for run_id, sci_name in zip(runs.tolist(), species.tolist()):
        if run_id == '':
            missing_run_count += 1
            continue
        run_id = validate_safe_path_component(run_id, label='run ID')
        if sci_name == '':
            missing_species_runs.append(run_id)
            continue
        if is_private_fastq_scientific_name_placeholder(sci_name):
            placeholder_species_runs.append(run_id)
            continue
        if run_id in seen_runs:
            duplicate_runs.append(run_id)
            continue
        seen_runs.add(run_id)
        tasks.append((run_id, sci_name))
    if missing_run_count > 0:
        raise ValueError('Missing run ID in metadata for {:,} row(s).'.format(missing_run_count))
    if len(missing_species_runs) > 0:
        raise ValueError('Missing scientific_name in metadata for run(s): {}'.format(', '.join(missing_species_runs)))
    if len(placeholder_species_runs) > 0:
        raise ValueError(
            'Placeholder scientific_name from amalgkit integrate was found for run(s): {}. '
            'Edit the "scientific_name" column before running quant.'.format(
                ', '.join(placeholder_species_runs)
            )
        )
    if len(duplicate_runs) > 0:
        duplicate_runs = list(dict.fromkeys(duplicate_runs))
        raise ValueError('Duplicate run ID in metadata for run(s): {}'.format(', '.join(duplicate_runs)))
    if len(tasks) == 0:
        raise ValueError('No valid run/scientific_name entries were found in metadata.')
    return tasks


def quant_main(args):
    requested_threads = getattr(args, 'threads', 'auto')
    requested_workers = getattr(args, 'internal_jobs', 'auto')
    if not is_auto_parallel_option(requested_threads):
        validate_positive_int_option(requested_threads, 'threads')
    if not is_auto_parallel_option(requested_workers):
        validate_positive_int_option(requested_workers, 'internal_jobs')
    out_dir = os.path.realpath(args.out_dir)
    if os.path.exists(out_dir) and (not os.path.isdir(out_dir)):
        raise NotADirectoryError('Output path exists but is not a directory: {}'.format(out_dir))
    quant_dir = os.path.join(out_dir, 'quant')
    if os.path.exists(quant_dir) and (not os.path.isdir(quant_dir)):
        raise NotADirectoryError('Quant path exists but is not a directory: {}'.format(quant_dir))
    metadata_args = clone_namespace(args, out_dir=out_dir, _prefer_gsa_snapshot=True)
    # Validate a shared fragment TSV against the full input, before load_metadata's
    # usual run-batch reduction. Reuse that same snapshot for batch selection.
    has_fragment_file = bool(getattr(metadata_args, 'fragment_length_file', None))
    load_args = clone_namespace(metadata_args, batch=None) if has_fragment_file else metadata_args
    metadata = load_metadata(load_args)
    validate_fragment_args(metadata_args)
    metadata_args._fragment_length_by_run = fragment_file_records(
        metadata_args, set(metadata.df['run'].astype(str).str.strip()),
    )
    if has_fragment_file:
        metadata = apply_metadata_batch(metadata, metadata_args)
    tasks = build_quant_tasks(metadata)
    _preflight_quant_runs(metadata_args, tasks)
    threads, jobs, _ = resolve_thread_worker_allocation(
        requested_threads=requested_threads,
        requested_workers=requested_workers,
        internal_cpu_budget=getattr(args, 'internal_cpu_budget', 'auto'),
        worker_option_name='internal_jobs',
        context='quant:',
        disable_workers=(getattr(args, 'batch', None) is not None),
        task_count=len(tasks),
    )
    runtime_args = clone_namespace(metadata_args, threads=threads, internal_jobs=jobs)
    proof_path = getattr(args, 'verified_fastq_proof', None)
    if proof_path is not None:
        runtime_args._verified_fastqs = load_verified_fastq_proof(proof_path, os.path.join(out_dir, 'getfastq'))
    quant_metadata = metadata_with_quant_input_sra_stats_for_tasks(
        runtime_args,
        metadata,
        tasks,
    )
    backend_by_run, oarfish_seq_tech_by_run = resolve_quant_backends_for_tasks(
        runtime_args,
        quant_metadata,
        tasks,
    )
    check_quant_dependencies(backend_by_run, runtime_args)
    runtime_context = prepare_quant_runtime_context(
        runtime_args,
        tasks,
        metadata=quant_metadata,
        backend_by_run=backend_by_run,
        oarfish_seq_tech_by_run=oarfish_seq_tech_by_run,
    )
    if jobs == 1:
        for sra_id, sci_name in tasks:
            run_quant_for_sra(runtime_args, quant_metadata, sra_id, sci_name, runtime_context=runtime_context)
        return

    print('Running quant for {:,} SRA runs with {:,} parallel jobs.'.format(len(tasks), jobs), flush=True)
    _, failures = run_tasks_with_optional_threads(
        task_items=tasks,
        task_fn=lambda task: run_quant_for_sra(
            runtime_args,
            quant_metadata,
            task[0],
            task[1],
            runtime_context=runtime_context,
        ),
        max_workers=jobs,
    )
    if failures:
        details = '; '.join(['{}: {}'.format(task[0], err) for task, err in failures])
        raise_task_failures(
            failures,
            'quant failed for {}/{} SRA runs. {}'.format(len(failures), len(tasks), details),
        )
