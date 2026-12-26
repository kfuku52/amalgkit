"""Check that documentation validation and publication safeguards catch drift."""

import runpy
from pathlib import Path

import pytest


ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture
def check_documents(tmp_path):
    tool = runpy.run_path(str(ROOT / '.github/scripts/check_docs.py'))
    check = tool['check_documents']
    check.__globals__['ROOT'] = tmp_path
    return check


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
