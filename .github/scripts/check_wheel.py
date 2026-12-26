"""Run with the wheel environment's Python -I, outside the source checkout."""

import csv
import gzip
import os
import subprocess
import sys
import tempfile
from importlib import resources
from pathlib import Path

import amalgkit

prefix = Path(sys.prefix).resolve()
installed_module = Path(amalgkit.__file__).resolve()
if not installed_module.is_relative_to(prefix):
    raise RuntimeError(f'Wheel smoke test imported outside its environment: {installed_module}')
console = prefix / ('Scripts/amalgkit.exe' if sys.platform == 'win32' else 'bin/amalgkit')
if sys.prefix == sys.base_prefix or not console.resolve().is_relative_to(prefix):
    raise RuntimeError(f'Expected a console script inside the wheel venv: {console}')

# The console launcher does not inherit the parent interpreter's -I.
console_env = dict(os.environ, PYTHONPATH='', PYTHONHOME='', PYTHONNOUSERSITE='1')


def run_init(workspace):
    subprocess.run(  # noqa: S603 - fixed command from the wheel venv
        [console, 'dataset', '--name', 'init', '--out_dir', workspace], cwd=workspace.parent, check=True,
        env=console_env,
    )


data = resources.files('amalgkit')
presets = {}
for name in ('base', 'plantae', 'test', 'vertebrate'):
    rules = data.joinpath(f'select_rule_sets/{name}/select_rules.tsv')
    presets[name] = rules.read_bytes() if rules.is_file() else b''
    if not presets[name].strip():
        raise RuntimeError(f'Missing or empty wheel rule preset: {name}')

with tempfile.TemporaryDirectory(prefix='amalgkit-wheel-data-') as scratch:
    workspace = Path(scratch) / 'init'
    run_init(workspace)
    species = workspace / 'species.tsv'
    default_rules = workspace / 'select_rules.tsv'
    if species.read_text(encoding='utf-8') != 'scientific_name\tspecies_token\n':
        raise RuntimeError('Unexpected species.tsv template')
    if (workspace / 'organ_terms.tsv').read_text(encoding='utf-8') != 'sample_group\ttitle_terms\n':
        raise RuntimeError('Unexpected organ_terms.tsv template')
    if 'species.tsv' not in (workspace / 'WORKSPACE_README.md').read_text(encoding='utf-8'):
        raise RuntimeError('Missing species.tsv instructions in WORKSPACE_README.md')
    if default_rules.read_bytes() != presets['base']:
        raise RuntimeError('Initialized select_rules.tsv differs from the bundled base preset')

    local_edit = b'local edit\n'
    for path in (species, default_rules):
        path.write_bytes(local_edit)
    run_init(workspace)
    for path in (species, default_rules):
        if path.read_bytes() != local_edit:
            raise RuntimeError(f'Repeated init overwrote {path.name}')

    conflict = subprocess.run(  # noqa: S603 - fixed command from the wheel venv
        [console, '--log_file', default_rules, 'select', '--out_dir', workspace],
        cwd=scratch, env=console_env, capture_output=True, text=True, check=False,
    )
    diagnostic = 'ERROR: Cannot configure logging: --log_file must be different from --select_rules_tsv.'
    if conflict.returncode != 1 or conflict.stdout or not conflict.stderr.startswith(diagnostic):
        raise RuntimeError(f'Expected a logging conflict with inferred select rules: {conflict}')
    if default_rules.read_bytes() != local_edit:
        raise RuntimeError('Logging conflict modified select_rules.tsv')

    for args in (['--version'], ['dataset', '--list'], ['dataset', '--name', 'yeast', '--out_dir', scratch]):
        subprocess.run(  # noqa: S603 - fixed CLI commands in an isolated environment
            [sys.executable, '-I', '-m', 'amalgkit', *args], cwd=scratch, check=True,
        )
    with gzip.open(Path(scratch) / 'fasta' / 'Saccharomyces_cerevisiae.fa.gz', 'rt') as handle:
        if not handle.readline().startswith('>'):
            raise RuntimeError('Extracted wheel dataset is not a FASTA')
    metadata_path = Path(scratch) / 'metadata' / 'metadata.tsv'
    metadata_path.write_text(
        'run\tscientific_name\ttaxid\ttaxid_species\tsample_group\ttotal_spots\tbioproject\tbiosample\texclusion\n'
        '0001\tSaccharomyces cerevisiae\t4932\t4932\twild_type\t2000000\tP1\tB1\tno\n'
        'NA\tSaccharomyces cerevisiae\t4932\t4932\theat_stress\t2000000\tP1\tB2\tno\n',
        encoding='utf-8',
    )
    subprocess.run(  # noqa: S603 - fixed CLI command on synthetic, network-free metadata
        [sys.executable, '-I', '-m', 'amalgkit', 'select', '--out_dir', scratch], cwd=scratch, check=True,
    )
    with metadata_path.open() as handle:
        selected = {row['run']: row['sample_group'] for row in csv.DictReader(handle, delimiter='\t')
                    if row['exclusion'] == 'no' and row['is_sampled'] == 'yes'}
    if selected != {'0001': 'wild type', 'NA': 'heat stress'}:
        raise RuntimeError(f'Packaged yeast rules lost reviewed groups or lexical run IDs: {selected}')
print(f'Wheel import, console init, rule presets, bundled dataset and yeast selection verified: {installed_module}')
