"""Check documentation against the local CLI and source tree, without network I/O.

This checks syntax, literal defaults and local links, not biological validity or
external tools. Small executable workflow examples live in the test suite.
"""

import argparse
import contextlib
import io
import re
import shlex
import sys
from itertools import chain
from pathlib import Path
from urllib.parse import unquote, urlsplit

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from amalgkit.main import build_main_parser  # noqa: E402


def _markdown_lines(text):
    """Yield (language, line) with None for prose, '' for unlabelled code and blank fence lines."""
    fence = language = None
    for line in text.splitlines():
        match = re.fullmatch(r' {0,3}(`{3,}|~{3,})(.*)', line)
        if match:
            marker, info = match.groups()
            if fence is None and (marker[0] == '~' or '`' not in info):
                fence = marker
                language = info.split(maxsplit=1)[0] if info.strip() else ''
                line = ''
            elif fence and marker.startswith(fence) and not info.strip(' \t'):
                fence = language = None
                line = ''
        yield language, line


def _prose(text):
    # Keep line numbers and table boundaries intact when omitting examples.
    return '\n'.join(line if language is None else '' for language, line in _markdown_lines(text))


def shell_commands(text):
    pending = ''
    # Treat EOF like a closing fence, including for an unclosed code block.
    lines = chain(_markdown_lines(text), [(None, '')])
    for line_number, (language, line) in enumerate(lines, 1):
        if language in ('bash', 'sh', 'shell'):
            if not pending:
                start_line = line_number
            line = line.rstrip()
            trailing_backslashes = len(line) - len(line.rstrip('\\'))
            if trailing_backslashes % 2:
                pending += line[:-1].strip() + ' '
                continue
            pending += line.strip() + ' '
        elif pending:
            # Restore the unfinished escape so shlex reports it at the original start line.
            pending += '\\'
        if pending.lstrip().startswith(('amalgkit ', 'amalgkit\t')):
            yield start_line, pending.strip()
        pending = ''


def _project_path(target):
    """Check each step before probing it, even when a later symlink leads back into ROOT."""
    links = {}

    def resolve(path):
        if not path.is_relative_to(ROOT):
            raise ValueError('target outside project')
        current = ROOT
        for part in path.relative_to(ROOT).parts:
            if part == '..':
                if current == ROOT:
                    raise ValueError('target outside project')
                current = current.parent
                continue
            current /= part
            if current.is_symlink():
                if current not in links:
                    links[current] = None  # A second visit during resolution is a cycle.
                    links[current] = resolve(current.parent / current.readlink())
                current = links[current]
                if current is None:
                    raise ValueError('symlink loop')
        return current

    if '\0' in str(target):
        raise ValueError('null character in path')
    try:
        resolve(target)
    except RecursionError as exc:
        raise ValueError('too many symlinks') from exc
    # Keep the link spelling for Wiki shorthand and .md aliases.
    return target


def local_link_target(path, url):
    parsed = urlsplit(url)
    location = unquote(parsed.path)
    anchor = unquote(parsed.fragment)
    wiki_prefix = '/kfuku52/amalgkit/wiki'
    if parsed.netloc == 'github.com' and (location == wiki_prefix or location.startswith(wiki_prefix + '/')):
        page = location[len(wiki_prefix):].strip('/') or 'Home'
        return _project_path(ROOT / '.wiki' / (page + '.md')), anchor
    repo_prefix = '/kfuku52/amalgkit/'
    if parsed.netloc == 'github.com' and location.startswith(repo_prefix):
        for kind in ('blob/master/', 'tree/master/'):
            if location.startswith(repo_prefix + kind):
                return _project_path(ROOT / location[len(repo_prefix + kind):]), anchor
    if parsed.scheme or parsed.netloc:
        return None
    target = _project_path(path.parent / location if location else path)
    if path.parent == ROOT / '.wiki' and location and not target.exists():
        target = _project_path(Path(str(target) + '.md'))
    return target, anchor


def heading_anchors(text):
    used = {}
    anchors = set()
    for heading in re.findall(r'^#{1,6}[ \t]+(.+?)[ \t]*#*$', _prose(text), re.M):
        heading = re.sub(r'\[([^]]+)\]\([^)]+\)', r'\1', heading)
        slug = re.sub(r'[^\w\-\s]', '', heading.lower()).replace(' ', '-')
        suffix = used.get(slug, 0)
        used[slug] = suffix + 1
        anchors.add(slug + ('-' + str(suffix) if suffix else ''))
    return anchors


def _read_page(path):
    if not path.is_file():
        raise ValueError('target is not a regular file')
    return path.read_text(encoding='utf-8')


def _link_problem(url, target, anchor):
    if not target.exists():
        return f'missing link target {url}'
    if anchor and target.suffix == '.md' and anchor not in heading_anchors(_read_page(target)):
        return f'missing heading {url}'
    return None


def check_documents(paths):
    parser = build_main_parser()
    commands = next(action.choices for action in parser._actions if isinstance(action, argparse._SubParsersAction))
    errors = []
    counts = {'commands': 0, 'defaults': 0, 'links': 0}
    substitutions = {'$SLURM_CPUS_PER_TASK': '2', '$SLURM_ARRAY_TASK_ID': '1'}
    for path in paths:
        try:
            text = _read_page(_project_path(path))
        except (ValueError, OSError) as exc:
            page = path.relative_to(ROOT) if path.is_relative_to(ROOT) else path
            errors.append(f'{page}: cannot read page ({exc})')
            continue
        historical = path.name.startswith('Release-notes-')
        for line, command in ([] if historical else shell_commands(text)):
            capture = io.StringIO()
            try:
                args = [substitutions.get(value, value) for value in shlex.split(command)[1:]]
                with contextlib.redirect_stdout(capture), contextlib.redirect_stderr(capture):
                    parser.parse_args(args)
            except SystemExit as exc:
                if exc.code:
                    errors.append(f'{path.relative_to(ROOT)}:{line}: {capture.getvalue().strip()}')
            except ValueError as exc:
                errors.append(f'{path.relative_to(ROOT)}:{line}: {exc}')
            counts['commands'] += 1
        prose = _prose(text)
        command_name = path.stem.removeprefix('amalgkit-')
        if command_name in commands and not historical:
            options = {option: action for action in commands[command_name]._actions for option in action.option_strings}
            default_column = None
            for line_number, line in enumerate(prose.splitlines(), 1):
                if not line.startswith('|'):
                    default_column = None
                    continue
                cells = [cell.strip() for cell in line.strip('|').split('|')]
                if 'Default' in cells:
                    default_column = cells.index('Default')
                    continue
                if default_column is None or len(cells) <= default_column:
                    continue
                option = re.fullmatch(r'`(--[\w_]+)`', cells[0])
                value = re.fullmatch(r'`([\w.\-]+)`', cells[default_column])
                if option and option[1] not in options:
                    errors.append(f'{path.relative_to(ROOT)}:{line_number}: unknown {command_name} option {option[1]}')
                elif option and value:
                    default = options[option[1]].default
                    if str(default) != value[1]:
                        errors.append(f'{path.relative_to(ROOT)}:{line_number}: {option[1]} default '
                                      f'is {default!r}, documented as {value[1]!r}')
                    counts['defaults'] += 1
        for match in re.finditer(r'\[[^\]\n]*\]\(([^\s)]+)\)', prose):
            url = match[1]
            try:
                resolved = local_link_target(path, url)
                if resolved is None:
                    continue
                problem = _link_problem(url, *resolved)
            except (OSError, UnicodeError) as exc:
                problem = f'cannot read link target {url} ({exc})'
            except ValueError as exc:
                problem = f'invalid link {url} ({exc})'
            counts['links'] += 1
            if problem:
                line = prose.count('\n', 0, match.start()) + 1
                errors.append(f'{path.relative_to(ROOT)}:{line}: {problem}')
    return errors, counts


def main():
    paths = []
    errors = []
    for directory in (ROOT, ROOT / '.wiki'):
        try:
            paths.extend(sorted(_project_path(directory).glob('*.md')))
        except (ValueError, OSError) as exc:
            errors.append(f'{directory.relative_to(ROOT)}: cannot list pages ({exc})')
    paths += [ROOT / path for path in ('tests/README.md', 'tests/reference/README.md', 'benchmarks/README.md')]
    paths = [path for path in paths if path.name != 'AGENTS.md']
    page_errors, counts = check_documents(paths)
    errors.extend(page_errors)
    for error in errors:
        print(error, file=sys.stderr)
    print(f'Documentation checked: {len(paths)} files, {counts}, {len(errors)} errors')
    return bool(errors)


if __name__ == '__main__':
    raise SystemExit(main())
