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


def main(argv=None):
    sanitize_sys_path()
    parser = build_main_parser()
    if argv is None:
        argv = sys.argv
    args = parser.parse_args(argv[1:])
    active_command = resolve_active_command(argv, args)
    logger = None
    try:
        configure_logging(
            level=getattr(args, 'log_level', None),
            log_file=getattr(args, 'log_file', None),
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
