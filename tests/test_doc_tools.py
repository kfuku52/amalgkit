"""Check that documentation validation and publication safeguards catch drift."""

import runpy
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]


def _doc_tool(root):
    tool = runpy.run_path(str(ROOT / '.github/scripts/check_docs.py'))
    tool['check_documents'].__globals__['ROOT'] = root
    return tool


@pytest.fixture
def check_documents(tmp_path):
    return _doc_tool(tmp_path)['check_documents']


def test_documentation_checker_reports_bad_cli_default_and_links(tmp_path, check_documents):
    wiki = tmp_path / '.wiki'
    wiki.mkdir()
    page = wiki / 'amalgkit-finalize.md'
    page.write_text(
        '```bash\namalgkit finalize --no_such_option yes\n```\n'
        '| Option | Default |\n| --- | --- |\n| `--seed` | `auto` |\n'
        '| `--removed_flag` | inferred |\n'
        '[Missing](./Missing)\n[Bad heading](./Target#absent)\n')
    (wiki / 'Target.md').write_text('# Present\n')
    errors, counts = check_documents([page])
    assert len(errors) == 5
    assert any('unknown finalize option --removed_flag' in error for error in errors)
    assert any('--seed default' in error for error in errors)
    assert counts == {'commands': 1, 'defaults': 1, 'links': 2}


def test_local_links_cannot_use_files_outside_the_project(tmp_path):
    root = tmp_path / 'project'
    wiki = root / '.wiki'
    wiki.mkdir(parents=True)
    outside = tmp_path / 'project-other'
    outside.mkdir()
    guide = outside / 'Guide.md'
    guide.write_text('# Present\n')
    (wiki / 'Shortcut.md').symlink_to(guide)
    (root / 'alias').symlink_to(outside, target_is_directory=True)
    (outside / 'Back.md').symlink_to(wiki / 'Index.md')
    links = [
        '../../project-other/Guide.md#present',
        '%2e%2e/%2E%2E%2Fproject-other/Guide.md',
        guide.as_uri().removeprefix('file://'),
        'Shortcut#present',
        '../alias/Guide.md#present',
        '../alias/Back.md',
        'https://github.com/kfuku52/amalgkit/wiki/../../project-other/Guide#present',
        'https://github.com/kfuku52/amalgkit/blob/master/%2e%2e/project-other/Guide.md',
        'https://github.com/kfuku52/amalgkit/tree/master/../project-other',
        '../../project-other/missing.md',
    ]
    page = wiki / 'Index.md'
    page.write_text(''.join(f'[Link]({url})\n' for url in links))
    errors, counts = _doc_tool(root)['check_documents']([page])
    assert errors == [f'.wiki/Index.md:{line}: invalid link {url} (target outside project)'
                      for line, url in enumerate(links, 1)]
    assert counts['links'] == len(links)


def test_discovered_markdown_entries_cannot_bypass_link_checks(tmp_path, capsys):
    root = tmp_path / 'project'
    for folder in ('tests', 'tests/reference', 'benchmarks'):
        (root / folder).mkdir(parents=True)
        (root / folder / 'README.md').write_text('# Readme\n')
    outside = tmp_path / 'Outside.md'
    outside.write_text('[Must not be checked](private.md)\n')
    (root / 'Alias.md').symlink_to(outside)
    (root / '.wiki').symlink_to(tmp_path, target_is_directory=True)
    (root / 'Folder.md').mkdir()
    (root / 'Index.md').write_text('[File](Alias.md#title)\n[Directory](Folder.md#title)\n')
    assert _doc_tool(root)['main']()
    report = capsys.readouterr().err
    assert 'private.md' not in report and 'Outside.md' not in report
    assert '.wiki:' in report and 'target outside project' in report
    assert 'Index.md:1:' in report and 'Alias.md#title' in report
    assert 'Index.md:2:' in report and 'Folder.md#title' in report


def test_local_and_github_links_keep_heading_and_wiki_semantics(tmp_path, check_documents):
    wiki = tmp_path / '.wiki'
    wiki.mkdir()
    (tmp_path / 'README.md').write_text('# Start\n')
    (wiki / 'Home.md').write_text('# Welcome\n')
    (wiki / 'User Guide.md').write_text('# First step\n')
    (wiki / 'Alias.md').symlink_to('../README.md')
    page = wiki / 'Index.md'
    page.write_text(
        '# Here\n[Same](#here) [Parent](../README.md#start) [Alias](Alias.md#start)\n'
        '[Guide](User%20Guide#first%2Dstep) [Home](https://github.com/kfuku52/amalgkit/wiki#welcome)\n'
        '[Folder](https://github.com/kfuku52/amalgkit/tree/master/.wiki)\n'
        '[File](https://github.com/kfuku52/amalgkit/blob/master/README.md#start)\n'
        '[Outside](https://example.invalid/other.md) [Email](mailto:user@example.invalid)\n'
        '[Bad](https://github.com/kfuku52/amalgkit/wiki/User%20Guide#absent)\n')
    errors, counts = check_documents([page])
    assert errors == ['.wiki/Index.md:7: missing heading https://github.com/kfuku52/amalgkit/wiki/User%20Guide#absent']
    assert counts['links'] == 8


@pytest.mark.parametrize('url,problem', [
    ('https://[broken/path', 'invalid link'),
    ('bad%00name.md', 'invalid link'),
    ('loop.md#usage', 'symlink loop'),
    ('folder.md#usage', 'not a regular file'),
    ('binary.md#usage', 'cannot read'),
])
def test_bad_links_do_not_interrupt_the_report(tmp_path, check_documents, url, problem):
    (tmp_path / 'folder.md').mkdir()
    (tmp_path / 'loop.md').symlink_to('loop.md')
    (tmp_path / 'binary.md').write_bytes(b'\xff')
    page = tmp_path / 'Index.md'
    page.write_text(f'[Directory](folder.md)\n[Bad]({url}) [Later](missing.md)\n')
    other = tmp_path / 'Other.md'
    other.write_text('[Later](#absent)\n')
    errors, counts = check_documents([page, other])
    assert len(errors) == 3
    assert errors[0].startswith('Index.md:2: ') and problem in errors[0] and url in errors[0]
    assert errors[1:] == ['Index.md:2: missing link target missing.md', 'Other.md:1: missing heading #absent']
    assert counts['links'] == 4


def test_fenced_comments_do_not_create_or_renumber_headings(tmp_path, check_documents):
    (tmp_path / 'Target.md').write_text(
        '```bash\n# Example only\n# Usage\n```\n'
        '## Usage\n## Usage\n')
    page = tmp_path / 'Index.md'
    page.write_text(
        '[Comment](Target.md#example-only)\n'
        '[First](Target.md#usage) [Second](Target.md#usage-1)\n'
        '[Extra](Target.md#usage-2)\n')
    errors, counts = check_documents([page])
    assert errors == [
        'Index.md:1: missing heading Target.md#example-only',
        'Index.md:3: missing heading Target.md#usage-2',
    ]
    assert counts['links'] == 4


def test_fenced_examples_are_not_links_commands_or_default_tables(tmp_path, check_documents):
    page = tmp_path / 'amalgkit-finalize.md'
    page.write_text(
        '   ````markdown\n'
        '```bash\namalgkit finalize --removed_flag\n```\n'
        '~~~~\n```` trailing text\n    ````\n'
        '[Example](example.md)\n'
        '| Option | Default |\n| --- | --- |\n| `--seed` | `42` |\n'
        '  ````` \t\n'
        '| Option | Default |\n| --- | --- |\n| `--seed` | `auto` |\n'
        '[Broken](missing.md)\n')
    errors, counts = check_documents([page])
    assert counts == {'commands': 0, 'defaults': 1, 'links': 1}
    assert errors == [
        "amalgkit-finalize.md:15: --seed default is 0, documented as 'auto'",
        'amalgkit-finalize.md:16: missing link target missing.md',
    ]


@pytest.mark.parametrize('opening,closing', [
    ('```bash', '```'),
    ('  ~~~~ sh', '   ~~~~~\t'),
    ('   ````shell', ' ````'),
])
def test_fenced_shell_commands_keep_original_lines(tmp_path, check_documents, opening, closing):
    page = tmp_path / 'Commands.md'
    page.write_text(
        f'{opening}\n\n'
        '# [Example](fake.md)\n'
        'amalgkit finalize --seed "$SLURM_ARRAY_TASK_ID"\n'
        'amalgkit finalize \\\n    --removed_flag yes\n'
        f'{closing}\n'
        '[Comment](#example)\n')
    errors, counts = check_documents([page])
    assert counts == {'commands': 2, 'defaults': 0, 'links': 1}
    assert len(errors) == 2
    assert errors[0].startswith('Commands.md:5:') and '--removed_flag' in errors[0]
    assert errors[1] == 'Commands.md:8: missing heading #example'


def test_unfinished_shell_commands_report_start_lines_and_keep_checking(tmp_path, check_documents):
    page = tmp_path / 'Commands.md'
    page.write_text(
        '```bash\n'
        'amalgkit finalize \\\n'
        '    --seed 3 \\\n'
        '```\n'
        '~~~sh\n'
        'amalgkit finalize --removed_flag\n'
        '~~~\n'
        '[Broken](missing.md)\n'
        '```shell\n'
        'amalgkit --version \\')
    errors, counts = check_documents([page])
    assert counts == {'commands': 3, 'defaults': 0, 'links': 1}
    assert len(errors) == 4
    assert errors[0].startswith('Commands.md:2:')
    assert errors[1].startswith('Commands.md:6:') and '--removed_flag' in errors[1]
    assert errors[2].startswith('Commands.md:10:')
    assert errors[3] == 'Commands.md:8: missing link target missing.md'


def test_escaped_backslash_ends_command_unless_another_backslash_follows(tmp_path):
    literal = r'amalgkit finalize --out_dir results\\'
    text = (
        '```sh\n'
        f'{literal}\n'
        'amalgkit --version\n'
        f'{literal}\\\n'
        '    --seed 3\n'
        '```\n')
    assert list(_doc_tool(tmp_path)['shell_commands'](text)) == [
        (2, literal),
        (3, 'amalgkit --version'),
        (4, f'{literal} --seed 3'),
    ]


def test_tab_separated_shell_commands_require_the_exact_program_name(tmp_path, check_documents):
    page = tmp_path / 'Commands.md'
    page.write_text(
        '~~~shell\n'
        '  amalgkit\tfinalize --removed_flag\n'
        'amalgkit-other\tfinalize --removed_flag\n'
        'echo amalgkit \\\n'
        '~~~\n')
    errors, counts = check_documents([page])
    assert counts == {'commands': 1, 'defaults': 0, 'links': 0}
    assert len(errors) == 1
    assert errors[0].startswith('Commands.md:2:') and '--removed_flag' in errors[0]


def test_literal_backticks_do_not_hide_prose_and_unclosed_fence_runs_to_eof(tmp_path, check_documents):
    page = tmp_path / 'Guide.md'
    page.write_text(
        '```inline code```\n[First](one.md)\n'
        '    ```text\n[Second](two.md)\n'
        '~~~\n[Example](example.md)\n')
    errors, counts = check_documents([page])
    assert counts['links'] == 2
    assert errors == ['Guide.md:2: missing link target one.md', 'Guide.md:4: missing link target two.md']


def test_release_notes_check_prose_links_but_exempt_old_commands(tmp_path, check_documents):
    page = tmp_path / 'Release-notes-old.md'
    page.write_text(
        '```bash\namalgkit finalize --removed_flag\n[Example](fake.md)\n```\n'
        '[Broken](missing.md)\n')
    errors, counts = check_documents([page])
    assert counts == {'commands': 0, 'defaults': 0, 'links': 1}
    assert errors == ['Release-notes-old.md:5: missing link target missing.md']


@pytest.fixture
def wiki_checkouts(tmp_path):
    tool = runpy.run_path(str(ROOT / '.github/scripts/sync_wiki.py'))
    git = tool['git']
    source = tmp_path / 'source'
    wiki = tmp_path / 'published'
    for directory in (source, wiki):
        directory.mkdir()
        git(directory, 'init', '-q')
        git(directory, 'config', 'user.name', 'Docs test')
        git(directory, 'config', 'user.email', 'docs-test@example.invalid')
        git(directory, 'config', 'commit.gpgsign', 'false')
    (source / '.wiki').mkdir()
    (source / '.wiki' / 'Home.md').write_text('# Current documentation\n')
    (source / 'amalgkit').mkdir()
    (source / 'amalgkit' / '__init__.py').write_text('__version__ = "1.2.3"\n')
    (wiki / 'Home.md').write_text('# Old documentation\n')
    for directory in (source, wiki):
        git(directory, 'add', '.')
        git(directory, 'commit', '-qm', 'fixture')
    git(wiki, 'remote', 'add', 'origin', 'https://github.com/kfuku52/amalgkit.wiki.git')
    return tool, source, wiki, git(wiki, 'rev-parse', 'HEAD')


def test_wiki_check_is_read_only_and_apply_stamps_source(wiki_checkouts):
    tool, source, wiki, head = wiki_checkouts
    synchronize = tool['synchronize']
    assert synchronize(wiki, source=source) == [('changed', 'Home.md'), ('missing', '_Footer.md')]
    assert (wiki / 'Home.md').read_text() == '# Old documentation\n'
    assert not (wiki / '_Footer.md').exists()
    synchronize(wiki, source=source, apply=True, expected_head=head)
    assert not synchronize(wiki, source=source)
    footer = (wiki / '_Footer.md').read_text()
    assert '1.2.3' in footer
    assert tool['git'](source, 'rev-parse', 'HEAD') in footer


def add_wiki_guide(git, source):
    (source / '.wiki/Guide.md').write_text('# Reviewed guide\n')
    git(source, 'add', '.wiki/Guide.md')
    git(source, 'commit', '-qm', 'add guide')


@pytest.mark.parametrize('checkout,relative,change', [
    ('source', '.wiki/Local draft.md', 'missing'),
    ('wiki', 'Guide.md', 'changed'),
    ('wiki', '_Footer.md', 'changed'),
])
def test_wiki_apply_rejects_ignored_pages_before_writing(wiki_checkouts, checkout, relative, change):
    tool, source, wiki, head = wiki_checkouts
    git = tool['git']
    add_wiki_guide(git, source)
    directory = source if checkout == 'source' else wiki
    (directory / '.git/info/exclude').write_text(f'/{relative}\n')
    page = directory / relative
    page.write_text('Local work\n')
    assert git(directory, 'status', '--porcelain', '--untracked-files=all') == ''
    before = {path.name: path.read_bytes() for path in wiki.glob('*.md')}
    assert (change, page.name) in tool['synchronize'](wiki, source=source)
    with pytest.raises(ValueError, match='[Ii]gnored') as error:
        tool['synchronize'](wiki, source=source, apply=True, expected_head=head)
    assert page.name in str(error.value)
    assert page.read_text() == 'Local work\n'
    assert {path.name: path.read_bytes() for path in wiki.glob('*.md')} == before


@pytest.mark.parametrize('checkout', ['source', 'wiki'])
def test_wiki_apply_checks_untracked_files_even_when_hidden(wiki_checkouts, checkout):
    tool, source, wiki, head = wiki_checkouts
    directory = source if checkout == 'source' else wiki
    tool['git'](directory, 'config', 'status.showUntrackedFiles', 'no')
    (directory / 'notes.txt').write_text('Unreviewed notes\n')
    with pytest.raises(ValueError):
        tool['synchronize'](wiki, source=source, apply=True, expected_head=head)
    assert (wiki / 'Home.md').read_text() == '# Old documentation\n'
    assert not (wiki / '_Footer.md').exists()


def test_wiki_apply_allows_tracked_pages_new_pages_and_unrelated_ignored_files(wiki_checkouts):
    tool, source, wiki, head = wiki_checkouts
    add_wiki_guide(tool['git'], source)
    for directory in (source, wiki):
        (directory / '.git/info/exclude').write_text('Home.md\n*.tmp\nnotes/\n')
        (directory / 'notes').mkdir()
        (directory / 'notes/Draft.md').write_text('Personal notes\n')
    (source / '.wiki/editor.tmp').write_text('Autosave\n')
    (wiki / 'editor.tmp').write_text('Autosave\n')
    tool['synchronize'](wiki, source=source, apply=True, expected_head=head)
    assert not tool['synchronize'](wiki, source=source)
    assert (wiki / 'Guide.md').read_text() == '# Reviewed guide\n'
    assert (wiki / 'notes/Draft.md').read_text() == 'Personal notes\n'
    assert (wiki / 'editor.tmp').read_text() == 'Autosave\n'


@pytest.mark.parametrize('problem', ['wrong_head', 'dirty_source', 'dirty_wiki', 'public_only', 'wrong_remote', 'symlink'])
def test_wiki_apply_preserves_unreviewed_content(wiki_checkouts, problem, tmp_path):
    tool, source, wiki, head = wiki_checkouts
    if problem == 'wrong_head':
        head = '0' * 40
    elif problem == 'dirty_source':
        (source / '.wiki/Home.md').write_text('uncommitted source')
    elif problem == 'dirty_wiki':
        (wiki / 'untracked.txt').write_text('unreviewed notes')
    elif problem == 'public_only':
        (wiki / 'Extra.md').write_text('public-only page')
        tool['git'](wiki, 'add', '.')
        tool['git'](wiki, 'commit', '-qm', 'extra page')
        head = tool['git'](wiki, 'rev-parse', 'HEAD')
    elif problem == 'wrong_remote':
        tool['git'](wiki, 'remote', 'set-url', 'origin', 'https://example.invalid/not-the-wiki.git')
    else:
        target = tmp_path / 'valuable.md'
        target.write_text('must not be overwritten')
        (wiki / 'Home.md').unlink()
        (wiki / 'Home.md').symlink_to(target)
    original = (wiki / 'Home.md').read_bytes()
    with pytest.raises(ValueError):
        tool['synchronize'](wiki, source=source, apply=True, expected_head=head)
    assert (wiki / 'Home.md').read_bytes() == original
    assert not (wiki / '_Footer.md').exists()
