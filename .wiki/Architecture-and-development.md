# Architecture and development

AMALGKIT keeps command modules as stable public facades and moves reusable work
into focused boundaries. The main boundaries are:

- `output_contracts`: streaming quant/BUSCO validation
- `parallel_utils`: deterministic concurrency and preserved task tracebacks
- `subprocess_utils`: timeouts and cached dependency probes
- `cross_species_computation`: numerical kernels
- `getfastq_file_state` and `getfastq_probes`: file inventory and probe parsing
- `logging_utils`: optional structured JSONL events
- `redaction`: credential-safe diagnostic messages and exception chains
- `table_io` and `identifier_validation`: lexical IDs and bounded exact duplicate checks
- `getfastq_resume`: fingerprints and state/file identities
- `fastq_cleanup`: reversible cleanup of managed files and private links

The full maintainer map and migration rules are in
[`ARCHITECTURE.md`](https://github.com/kfuku52/amalgkit/blob/master/ARCHITECTURE.md).

## Diagnostic logging

Put global options before the command. Structured logging is off by default.
Normal command output stays on stdout.

- `--log_file PATH` alone appends events at `INFO` and above to the file only.
  AMALGKIT creates missing parent directories.
- `--log_level LEVEL` alone sends events at that level and above to stderr.
  Choose `DEBUG`, `INFO`, `WARNING` or `ERROR`.
- With both options, AMALGKIT sends events to stderr and appends them to
  the file. The selected level applies to both.

```bash
amalgkit --log_file ./logs/quant.jsonl quant --out_dir ./work
amalgkit --log_level DEBUG quant --out_dir ./work
amalgkit --log_file ./logs/dataset.jsonl --log_level INFO dataset --list
```

Each event occupies one line of JSON (JSONL) and can include the command,
run, species, duration, return code or traceback. Errors can also appear as
plain text on stderr. When parallel tasks fail, the error summary on stderr
includes any rollback or cleanup notes and paths to preserved backups,
even without `--debug`.

Timed commands log `command_start` and, on success, one `command_end` at
`INFO`. This includes early exits such as `dataset --rule_set base` keeping
an existing `select_rules.tsv`. Nonzero command exits and exceptions log
`command_failed` at `ERROR`. Both `command_end` and `command_failed` report
`duration_seconds` using a monotonic clock. Ctrl+C logs `command_interrupted`
at `WARNING`.

An invalid level or misplaced global option gives a usage error (exit 2).
If the log path conflicts with a file listed below, is a directory or
cannot be opened for writing, AMALGKIT reports `ERROR: Cannot configure logging`
on stderr and exits with status 1 before the command starts. Use `--debug`
before the command to print a full traceback on stderr for unexpected errors,
including log setup failures.

Before creating directories or opening `--log_file`, AMALGKIT checks the
following explicitly named files for conflicts.

| Command | File options | Values that do not name a file directly |
| --- | --- | --- |
| All commands accepting metadata | `--metadata` | `inferred`, also `report` in `rerun` |
| `metadata`, `select` | `--species_tsv` | — |
| `metadata` | `--organ_terms_tsv` | — |
| `select` | `--select_rules_tsv`, `--summary_tsv`, `--queue_tsv`, `--manifest_tsv` | `inferred` |
| `getfastq` | `--id_list`, `--contam_filter_db` | `inferred` for `--contam_filter_db` only |
| `quant` | `--fragment_length_file`, `--verified_fastq_proof` | — |
| `busco` | `--fasta` | — |
| `cstmm`, `csfilter` | `--orthogroup_table` | — |
| `finalize` | `--ruvseq_control_file` | — |
| `integrate` | `--output_metadata` | — |
| `rerun` | `--report`, `--manifest` | `inferred` for both, `none` for `--manifest` only |

The check also covers these files under `--out_dir`, even if opening the
log would create the file.

- `rerun` checks `sanity/sanity_report.json` when `--report` is inferred.
  The check does not infer a metadata path because the report can determine
  the workspace.
- `sanity` checks the previous `sanity/sanity_report.json` and, when
  `--metadata` is inferred, `metadata/metadata.tsv`.
- Both regular and batch `select` check `select_rules.tsv` when
  `--select_rules_tsv` is inferred.
- Without `--species_tsv`, `select` also checks four files in `metadata/`
  even when `--metadata` points elsewhere. These are `metadata.tsv`, the
  baseline `metadata_original.tsv`, `pivot_qualified.tsv` and `pivot_selected.tsv`.

The check resolves symbolic links and detects existing hard links. If either
path is missing, it compares resolved paths after Unicode NFC normalization
and case folding. For example, `rerun --metadata report` uses a reference in
the report, while `sanity --metadata report` names a file called `report`.

Choose a separate log path for other inferred files and derived outputs
such as manifest sidecars. The check does not read file contents, scan
directories or follow references inside reports. It cannot detect path
changes made after the check.

AMALGKIT removes URL userinfo, query strings and fragments from CLI argument
errors, JSON fields, exception chains, timeout stderr and debug tracebacks.
Parsed arguments and raw subprocess results remain unchanged. URL hosts and
paths stay visible for diagnosis, so keep credentials out of paths.

## Fast feedback

```bash
python -m pytest -q -n 2 -m "not integration and not slow and not optional_dependency"
python .github/scripts/check_quality.py
python benchmarks/benchmark_core.py --quick
```

CI additionally runs the complete suite with branch coverage, a dependency-floor
environment, distribution checks, and a scheduled real-tool end-to-end workflow.

`check_quality.py` also validates documented CLI syntax, literal defaults and
local links/headings. Small workflow tests execute the tutorial metadata edit,
yeast selection, private-metadata handoffs, and generated workspace steps with
network fixtures. The installed-wheel smoke test includes yeast selection.

## Publishing documentation

The canonical Wiki pages live in the main repository's `.wiki/` directory.
After verification and the source push, maintainers compare and stage them in
a separate Wiki checkout with `.github/scripts/sync_wiki.py`, review the diff,
and commit/push the Wiki normally. The generated footer records the source
version and commit. See the [publication procedure](https://github.com/kfuku52/amalgkit/blob/master/CONTRIBUTING.md#documentation-and-public-wiki).

## Batch correction contract

See [batch correction models and diagnostics](Batch-correction-models) for the
whole-species skip policy, protected-design encoding, model scales, and schema 2
outputs. Normalization and downstream aggregation retain their own definitions.
