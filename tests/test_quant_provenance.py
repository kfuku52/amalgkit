import json
import os
from types import SimpleNamespace

import pandas
import pytest

from amalgkit.fragment_length import PROVENANCE_KEY as FRAGMENT_KEY
from amalgkit.metadata_utils import Metadata
from amalgkit.output_contracts import validate_quant_output_files
from amalgkit.quant import (
    quant_main,
    quant_output_exists,
    resolve_run_fragment_model,
    run_quant,
    run_quant_for_sra,
    validate_quant_outputs,
)
from amalgkit.quant_provenance import PROVENANCE_KEY, validate_quant_provenance


@pytest.fixture(params=['kallisto', 'oarfish'])
def completed_quant(tmp_path, monkeypatch, request):
    backend = request.param
    inputs = tmp_path / 'getfastq' / 'R1'
    inputs.mkdir(parents=True)
    reads = inputs / 'R1.fastq'
    reads.write_text('@r1\nAAAA\n+\nIIII\n')
    index = tmp_path / 'reference.idx'
    index.write_bytes(b'reference A')
    data = Metadata.from_DataFrame(pandas.DataFrame([dict(
        run='R1', scientific_name='Species A', lib_layout='single',
        total_spots=1, total_bases=4, spot_length=4, nominal_length=200, nominal_sdev=20,
    )]))
    args = SimpleNamespace(out_dir=str(tmp_path), redo=False, clean_fastq=False, threads=1,
                           quant_backend=backend, oarfish_seq_tech='ont-cdna')
    calls = []

    def quantify(args, in_files, metadata, stat, output, index, *extra):
        calls.append(in_files)
        info = {'p_pseudoaligned': 100, 'quant_backend': backend}
        if backend == 'kallisto':
            info[FRAGMENT_KEY] = resolve_run_fragment_model(args, metadata, 'R1', 'single')
        else:
            info.update(oarfish_seq_tech='ont-cdna', oarfish_options=[])
        with open(os.path.join(output, 'R1_run_info.json'), 'w') as handle:
            json.dump(info, handle)
        with open(os.path.join(output, 'R1_abundance.tsv'), 'w') as handle:
            handle.write('target_id\tlength\teff_length\test_counts\ttpm\ng1\t100\t90\t1\t1000000\n')

    monkeypatch.setattr('amalgkit.quant.call_' + backend, quantify)
    run_quant(args, data, 'R1', str(index), backend=backend, oarfish_seq_tech='ont-cdna')
    return SimpleNamespace(args=args, data=data, index=index, reads=reads, calls=calls,
                           output=tmp_path / 'quant' / 'R1', backend=backend, quantify=quantify)


def rerun(fixture):
    run_quant(fixture.args, fixture.data, 'R1', str(fixture.index), backend=fixture.backend,
              oarfish_seq_tech='ont-cdna')


def test_unchanged_inputs_are_reused(completed_quant):
    rerun(completed_quant)
    assert len(completed_quant.calls) == 1
    info = json.loads((completed_quant.output / 'R1_run_info.json').read_text())
    assert validate_quant_provenance(info[PROVENANCE_KEY]) == ''


@pytest.mark.parametrize('changed', ['reads', 'index'])
def test_changed_content_requires_explicit_redo(completed_quant, changed):
    fixture = completed_quant
    path = getattr(fixture, changed)
    original_stat = path.stat()
    content = path.read_bytes()
    path.write_bytes(content.replace(b'A', b'C'))
    os.utime(path, ns=(original_stat.st_atime_ns, original_stat.st_mtime_ns))
    original = (fixture.output / 'R1_run_info.json').read_bytes()
    with pytest.raises(ValueError, match='differs? from existing output.*--redo yes'):
        rerun(fixture)
    assert len(fixture.calls) == 1
    assert (fixture.output / 'R1_run_info.json').read_bytes() == original
    fixture.args.redo = True
    rerun(fixture)
    assert len(fixture.calls) == 2


def test_cleanup_retains_verifiable_reuse(completed_quant):
    fixture = completed_quant
    fixture.args.redo = True
    fixture.args.clean_fastq = True
    rerun(fixture)
    assert not fixture.reads.exists()
    assert fixture.reads.with_name(fixture.reads.name + '.safely_removed').is_file()
    fixture.args.redo = False
    rerun(fixture)
    assert len(fixture.calls) == 2
    fixture.index.write_bytes(b'changed reference')
    with pytest.raises(ValueError, match='reference index differs'):
        rerun(fixture)


def test_missing_fastqs_without_cleanup_markers_cannot_certify_reuse(completed_quant):
    completed_quant.reads.unlink()
    with pytest.raises(ValueError, match='provenance cannot be verified'):
        rerun(completed_quant)


def test_legacy_output_remains_readable_but_requires_redo(completed_quant):
    fixture = completed_quant
    path = fixture.output / 'R1_run_info.json'
    info = json.loads(path.read_text())
    del info[PROVENANCE_KEY]
    path.write_text(json.dumps(info))
    assert validate_quant_output_files('R1', str(fixture.output)) == (True, '')
    assert quant_output_exists('R1', str(fixture.output))
    with pytest.raises(ValueError, match='unknown or invalid input/reference provenance.*--redo yes'):
        rerun(fixture)


@pytest.mark.parametrize('changed', ['reads', 'index'])
def test_mutation_during_quant_rolls_back(completed_quant, monkeypatch, changed):
    fixture = completed_quant
    original = (fixture.output / 'R1_run_info.json').read_bytes()
    fixture.args.redo = True

    def mutate(*args):
        fixture.quantify(*args)
        getattr(fixture, changed).write_bytes(b'changed during quant')

    monkeypatch.setattr('amalgkit.quant.call_' + fixture.backend, mutate)
    with pytest.raises(ValueError, match='changed during quantification'):
        rerun(fixture)
    assert (fixture.output / 'R1_run_info.json').read_bytes() == original


def record_run(path, run):
    info = json.loads(path.read_text())
    info[PROVENANCE_KEY]['run'] = run
    info[PROVENANCE_KEY]['inputs'][0]['name'] = run + '.fastq'
    assert validate_quant_provenance(info[PROVENANCE_KEY]) == ''
    path.write_text(json.dumps(info))


@pytest.mark.parametrize('expected,foreign', [('0001', '1'), ('NA', 'na')])
def test_output_files_require_exact_run_identity(completed_quant, expected, foreign):
    output = completed_quant.output
    path = output / (expected + '_run_info.json')
    (output / 'R1_run_info.json').rename(path)
    (output / 'R1_abundance.tsv').rename(output / (expected + '_abundance.tsv'))
    record_run(path, expected)
    assert validate_quant_output_files(expected, str(output)) == (True, '')
    assert quant_output_exists(expected, str(output))

    record_run(path, foreign)
    valid, error = validate_quant_output_files(expected, str(output))
    assert not valid
    assert f"records run {foreign!r}, expected {expected!r}" in error
    assert validate_quant_outputs(expected, str(output)) == (False, error)
    assert not quant_output_exists(expected, str(output))


def test_run_identity_is_lexical(completed_quant):
    record_run(completed_quant.output / 'R1_run_info.json', 'r1')
    from amalgkit.merge import collect_quant_models
    from amalgkit.sanity import _validate_quant_content
    errors = _validate_quant_content('R1', str(completed_quant.output.parent), str(completed_quant.output / 'absent'))
    assert any(issue['issue_type'] == 'invalid_content' and "expected 'R1'" in issue['message'] for issue in errors)
    with pytest.raises(ValueError, match="expected 'R1'"):
        collect_quant_models(['R1'], [str(completed_quant.output / 'R1_abundance.tsv')])
    with pytest.raises(ValueError, match='belongs to run r1'):
        rerun(completed_quant)


@pytest.mark.parametrize('entry', ['run', 'repair', 'damaged_info', 'task', 'main'])
def test_foreign_run_stops_before_writes_or_execution(completed_quant, monkeypatch, entry):
    fixture = completed_quant
    fixture.args.clean_fastq = True
    path = fixture.output / 'R1_run_info.json'
    record_run(path, 'r1')
    if entry == 'repair':
        fixture.args._preserve_quant_settings = True
        (fixture.output / 'R1_abundance.tsv').unlink()
    elif entry == 'damaged_info':
        info = json.loads(path.read_text())
        del info['p_pseudoaligned']
        path.write_text(json.dumps(info))

    def snapshot():
        return {path: (path.stat().st_mtime_ns, path.read_bytes())
                for folder in (fixture.output, fixture.reads.parent) for path in folder.iterdir()}

    def unexpected(*args, **kwargs):
        pytest.fail('Foreign run reached tool setup, output staging or FASTQ cleanup')

    before = snapshot()
    monkeypatch.setattr('amalgkit.quant.load_metadata', lambda args: fixture.data)
    for name in ('check_quant_dependencies', '_get_index_for_backend', 'staged_output_dir',
                 '_safely_remove_quant_fastq_files'):
        monkeypatch.setattr('amalgkit.quant.' + name, unexpected)
    with pytest.raises(ValueError, match='belongs to run r1.*--redo yes'):
        if entry == 'main':
            quant_main(fixture.args)
        elif entry == 'task':
            run_quant_for_sra(fixture.args, fixture.data, 'R1', 'Species A')
        else:
            rerun(fixture)
    assert len(fixture.calls) == 1
    assert snapshot() == before


def test_run_identity_is_rechecked_after_preflight(completed_quant, monkeypatch):
    fixture = completed_quant
    path = fixture.output / 'R1_run_info.json'

    def resolve_index(*args, **kwargs):
        record_run(path, 'r1')
        return str(fixture.index)

    monkeypatch.setattr('amalgkit.quant._get_index_for_backend', resolve_index)
    with pytest.raises(ValueError, match='belongs to run r1.*--redo yes'):
        run_quant_for_sra(fixture.args, fixture.data, 'R1', 'Species A')
    assert len(fixture.calls) == 1
    assert json.loads(path.read_text())[PROVENANCE_KEY]['run'] == 'r1'


def test_explicit_redo_replaces_foreign_run(completed_quant, monkeypatch):
    fixture = completed_quant
    path = fixture.output / 'R1_run_info.json'
    record_run(path, 'r1')
    fixture.args.redo = True
    monkeypatch.setattr('amalgkit.quant.load_metadata', lambda args: fixture.data)
    monkeypatch.setattr('amalgkit.quant.check_quant_dependencies', lambda *args: None)
    monkeypatch.setattr('amalgkit.quant.get_index', lambda *args, **kwargs: str(fixture.index))
    quant_main(fixture.args)
    assert len(fixture.calls) == 2
    assert json.loads(path.read_text())[PROVENANCE_KEY]['run'] == 'R1'
    assert quant_output_exists('R1', str(fixture.output))


@pytest.mark.parametrize('damage', ['missing_table', 'invalid_json', 'invalid_provenance'])
def test_damaged_output_can_be_rebuilt_without_redo(completed_quant, damage):
    fixture = completed_quant
    path = fixture.output / 'R1_run_info.json'
    if damage == 'missing_table':
        (fixture.output / 'R1_abundance.tsv').unlink()
    elif damage == 'invalid_json':
        path.write_text('{')
    else:
        info = json.loads(path.read_text())
        info[PROVENANCE_KEY]['run'] = 'r1'  # Inconsistent with the recorded FASTQ name.
        path.write_text(json.dumps(info))
    rerun(fixture)
    assert len(fixture.calls) == 2
    assert quant_output_exists('R1', str(fixture.output))


@pytest.mark.parametrize('field,value', [('run', ''), ('run', '../R1'), ('inputs', []),
                                       ('inputs', [{'name': '../reads.fastq'}]), ('index', None),
                                       ('index', {'size': -1, 'sha256': '0' * 64}),
                                       ('index', {'size': 10, 'sha256': 'wrong'})])
def test_invalid_provenance_is_rejected(completed_quant, field, value):
    info = json.loads((completed_quant.output / 'R1_run_info.json').read_text())[PROVENANCE_KEY]
    info[field] = value
    assert validate_quant_provenance(info)
