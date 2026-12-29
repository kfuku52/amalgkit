import os
import sys
import traceback

from amalgkit.__init__ import __version__
from amalgkit.cli_parser import build_parser
from amalgkit.cli_utils import (
    build_timed_command_handler,
    print_runtime_banner,
    resolve_active_command,
    should_print_runtime_banner,
)
from amalgkit.exceptions import AmalgkitExit
from amalgkit.logging_utils import configure_logging, get_logger
from amalgkit.redaction import redact_url_for_logging

SCRIPT_DIR = os.path.realpath(os.path.dirname(__file__))
SCRIPT_PARENT_DIR = os.path.realpath(os.path.dirname(SCRIPT_DIR))


def sanitize_sys_path():
    cleaned = []
    for path_entry in sys.path:
        real_entry = os.path.realpath(path_entry if path_entry != '' else os.getcwd())
        if real_entry == SCRIPT_DIR:
            continue
        cleaned.append(path_entry)
    sys.path[:] = cleaned
    if SCRIPT_PARENT_DIR not in [os.path.realpath(p if p != '' else os.getcwd()) for p in sys.path]:
        sys.path.insert(0, SCRIPT_PARENT_DIR)


COMMAND_SPECS = [
    ('metadata', 'amalgkit.metadata', 'metadata_main'),
    ('select', 'amalgkit.select', 'select_main'),
    ('getfastq', 'amalgkit.getfastq', 'getfastq_main'),
    ('quant', 'amalgkit.quant', 'quant_main'),
    ('merge', 'amalgkit.merge', 'merge_main'),
    ('busco', 'amalgkit.busco', 'busco_main'),
    ('cstmm', 'amalgkit.cstmm', 'cstmm_main'),
    ('wsfilter', 'amalgkit.wsfilter', 'wsfilter_main'),
    ('csfilter', 'amalgkit.csfilter', 'csfilter_main'),
    ('finalize', 'amalgkit.finalize', 'finalize_main'),
    ('sanity', 'amalgkit.sanity', 'sanity_main'),
    ('rerun', 'amalgkit.rerun', 'rerun_main'),
    ('integrate', 'amalgkit.integrate', 'integrate_main'),
    ('dataset', 'amalgkit.dataset', 'dataset_main'),
]


def build_main_parser():
    command_handlers = {
        name: build_timed_command_handler(name, module_name, function_name)
        for name, module_name, function_name in COMMAND_SPECS
    }
    command_names = list(command_handlers)
    return build_parser(
        command_handlers=command_handlers,
        command_names=command_names,
        version=__version__,
        prog='amalgkit',
    )


def _concise_error_notes(exc):
    """Visit explicit causes and grouped tasks in order, ignoring implicit context."""
    pending = [exc]
    seen = set()
    while pending:
        error = pending.pop()
        if id(error) in seen:
            continue
        seen.add(id(error))
        for note in getattr(error, '__notes__', ()):
            if not note.startswith('Parallel task:'):
                yield note
        if error.__cause__ is not None:
            pending.append(error.__cause__)
        if isinstance(error, BaseExceptionGroup):
            pending.extend(reversed(error.exceptions))


def _explicit_file_paths(args, command):
    """Mirror file options' sentinel rules without loading command modules."""
    inferable = ('metadata', 'report', 'select_rules_tsv', 'summary_tsv', 'queue_tsv', 'manifest_tsv', 'manifest')
    for name in inferable + (
        'species_tsv', 'organ_terms_tsv', 'id_list', 'fragment_length_file', 'verified_fastq_proof',
        'fasta', 'orthogroup_table', 'ruvseq_control_file', 'contam_filter_db', 'output_metadata',
    ):
        path = getattr(args, name, None) or ''
        rerun_metadata = name == 'metadata' and command == 'rerun'
        if rerun_metadata or name in ('manifest', 'output_metadata', 'contam_filter_db'):
            path = path.strip()
        if not path or (name in inferable and path == 'inferred'):
            continue
        if rerun_metadata and path == 'report':
            continue
        if name == 'manifest' and path.lower() == 'none':
            continue
        if name == 'contam_filter_db' and path.lower() == 'inferred':
            continue
        if name in ('manifest', 'output_metadata'):
            # These writers collapse ".." before resolving parent links.
            path = os.path.abspath(path)
        yield name, path


def _default_file_paths(args, command):
    """Mirror selected workspace paths without loading command modules."""
    if command == 'rerun' and args.report == 'inferred':
        yield '--report', os.path.join(args.out_dir, 'sanity', 'sanity_report.json')
    elif command == 'sanity':
        # Only the report root collapses ".." before resolving parent links.
        report = os.path.join(os.path.abspath(args.out_dir), 'sanity', 'sanity_report.json')
        yield 'the previous sanity report (sanity_report.json)', report
        if args.metadata == 'inferred':
            yield '--metadata', os.path.join(args.out_dir, 'metadata', 'metadata.tsv')
    elif command == 'select':
        out_dir = os.path.realpath(args.out_dir)
        if args.select_rules_tsv == 'inferred':
            yield '--select_rules_tsv', os.path.join(out_dir, 'select_rules.tsv')
        if not args.species_tsv:
            # Regular select manages these files even when --metadata points elsewhere.
            metadata_dir = os.path.join(out_dir, 'metadata')
            yield 'the default --metadata table (metadata.tsv)', os.path.join(metadata_dir, 'metadata.tsv')
            yield 'the --metadata baseline (metadata_original.tsv)', os.path.join(metadata_dir, 'metadata_original.tsv')
            for filename in ('pivot_qualified.tsv', 'pivot_selected.tsv'):
                yield f'the select output {filename}', os.path.join(metadata_dir, filename)


def _check_log_file(log_file, args, command):
    log_path = os.path.realpath(os.path.expanduser(log_file))

    def check(label, path):
        data_path = os.path.realpath(path)
        try:
            conflict = os.path.samefile(log_path, data_path)
        except FileNotFoundError:
            # Use the same portable comparison as select and rerun for missing files.
            import unicodedata

            conflict = (
                unicodedata.normalize('NFC', log_path).casefold()
                == unicodedata.normalize('NFC', data_path).casefold()
            )
        if conflict:
            raise ValueError(f'--log_file must be different from {label}.')

    for name, path in _explicit_file_paths(args, command):
        check(f'--{name}', path)
    for label, path in _default_file_paths(args, command):
        try:
            check(label, path)
        except NotADirectoryError:
            # A file in place of a workspace directory is for the command to diagnose.
            continue


def main(argv=None):
    sanitize_sys_path()
    parser = build_main_parser()
    if argv is None:
        argv = sys.argv
    args = parser.parse_args(argv[1:])
    active_command = resolve_active_command(argv, args)
    logger = None
    try:
        log_file = getattr(args, 'log_file', None)
        if log_file is not None and active_command == 'merge' and args.gzip_matrices:
            raise ValueError('--log_file cannot be used with merge --gzip-matrices. Use --log_level for stderr logging.')
        if log_file is not None and active_command == 'merge' and args.gzip:
            raise ValueError('--log_file cannot be used with merge --gzip. Use --log_level for stderr logging.')
        if log_file:
            _check_log_file(log_file, args, active_command)
        configure_logging(
            level=getattr(args, 'log_level', None),
            log_file=log_file,
        )
        logger = get_logger('main')
        if should_print_runtime_banner(active_command):
            print_runtime_banner(argv, args=args)
        if hasattr(args, 'handler'):
            args.handler(args)
        else:
            parser.print_help()
        return 0
    except AmalgkitExit as exc:
        if exc.message != '':
            if exc.use_stderr:
                sys.stderr.write(redact_url_for_logging(exc.message).rstrip('\n') + '\n')
            else:
                print(redact_url_for_logging(exc.message))
        return exc.exit_code
    except KeyboardInterrupt as exc:
        if logger is not None:
            logger.warning('command_interrupted', extra={'event': 'command_interrupted', 'command': active_command})
        sys.stderr.write('Interrupted.\n')
        for note in getattr(exc, '__notes__', ()):
            sys.stderr.write(redact_url_for_logging(note) + '\n')
        return 130
    except Exception as exc:
        if logger is not None and not getattr(args, '_amalgkit_failure_logged', False):
            logger.exception('command_failed', extra={'event': 'command_failed', 'command': active_command})
        if getattr(args, 'debug', False):
            sys.stderr.write(redact_url_for_logging(traceback.format_exc()))
            return 1
        context = 'Cannot configure logging: ' if logger is None else ''
        sys.stderr.write('ERROR: {}{}\n'.format(context, redact_url_for_logging(exc)))
        for note in _concise_error_notes(exc):
            sys.stderr.write(redact_url_for_logging(note) + '\n')
        return 1
