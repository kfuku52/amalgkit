# Architecture

AMALGKIT is a Python CLI whose commands exchange files in a workspace. The
public command modules remain stable import surfaces; reusable kernels and file
contracts live in smaller modules so they can be tested without initializing a
whole workflow.

## Runtime flow

```text
cli_entry / __main__
        |
        v
main.py -> cli_parser.py -> lazy command handler
                              |
                              v
       metadata/select/getfastq/quant/merge/... command module
                              |
                 +------------+------------+
                 |                         |
          shared contracts            external tools
     metadata, paths, outputs,      subprocess timeouts,
       parallel execution              cached probes
```

`main.py` owns process-level error handling and optional JSONL logging.
`cli_parser.py` owns argument compatibility. Command modules own orchestration,
not low-level reusable algorithms.

The timed handler in `cli_utils.py` logs one `command_end` on success, including
an early `AmalgkitExit` with exit code 0. Early exits omit the usual stdout
footer. Nonzero exits and other exceptions log `command_failed`. Both events
use a monotonic clock for `duration_seconds`.

## Stable boundaries

| Module | Responsibility |
| --- | --- |
| `output_contracts.py` | streaming/frame validation and required schemas for quant/BUSCO files and count matrices |
| `quant_provenance.py` | content identities for quant inputs/reference indices and reuse provenance |
| `fragment_length.py` | single-end fragment mean/SD resolution, run-specific inputs and provenance validation |
| `table_io.py` | lexical identifier/annotation reads, separate from numeric missing values |
| `identifier_validation.py` | exact duplicate detection with bounded RAM and a temporary SQLite inventory |
| `fastq_cleanup.py` | reversible retirement of managed FASTQs and private-input links |
| `gsa.py` | public GSA search, provider page parsing, and portable remote FASTQ manifests |
| `gsa_fastq.py` | validated original FASTQ cache, real input counts, and paired spot extraction |
| `gsa_select.py` / `gsa_snapshot.py` | deferred count-based selection and atomic measured metadata handoff |
| `getfastq_resume.py` | versioned fingerprints, atomic state serialization and file identities |
| `parallel_utils.py` | CPU allocation, task execution, ordered failures with tracebacks |
| `subprocess_utils.py` | command execution, timeouts, output decoding, successful probe cache |
| `logging_utils.py` | namespaced JSONL event logging |
| `redaction.py` | URL credential redaction at diagnostic output boundaries |
| `cross_species_computation.py` | correlation, imputation-cache, and embedding kernels |
| `getfastq_file_state.py` | bounded directory inventories for a getfastq run |
| `getfastq_probes.py` | pure fasterq-dump output/version parsing |
| `linalg_utils.py` | shared numerical-stability decisions |
| `text_utils.py` | first-seen-order text normalization |

Historical functions imported directly from command modules are re-exported or
wrapped there. New code should import the stable boundary directly; compatibility
facades can be removed only in a documented breaking release.

## Data and failure contracts

The main parser and its subparsers pass argument error messages through
`redact_url_for_logging` before argparse writes them to stderr. For valid URLs
the redactor removes credentials, query strings and fragments while keeping
the host and path. The arguments themselves are unchanged.

Before creating log directories or opening `--log_file`, `main.py` checks for
conflicts with the explicit file options and selected workspace paths listed
in [Diagnostic logging](.wiki/Architecture-and-development.md#diagnostic-logging).
It resolves symlinks and detects existing hard links. If either path is
missing, it compares resolved names after Unicode NFC normalization and case
folding. The check does not read files, scan directories or detect later
path changes. Keep logs separate from paths named inside reports, other
inferred files and derived outputs such as manifest sidecars.

Large tables must be validated or transformed in chunks unless the algorithm
requires the full matrix. `output_contracts.py` is the source of truth for
cross-command schemas. Avoid adding a second validator to a producer or to
`sanity`.

Use `metadata_utils.read_metadata_tsv` for species lists, metadata tables and
GSA snapshots. It preserves lexical IDs and rejects duplicate `run`,
`scientific_name` or `species_token` headers before pandas can rename them.
It also rejects implicit indexes from extra fields.

For standard full reads of local TSVs, `table_io.read_identifier_tsv` and
`read_annotation_tsv` reject surplus fields that pandas would use as an
implicit index, even sequential integers. Before pandas can rename headers,
`read_identifier_tsv` rejects duplicates only for columns requested by name
in `identifier_columns`. Positional requests and unrelated headers do not
trigger this check. Literal names such as `run` and `run.1` are distinct.

Merge checks one header record for duplicate required names before pandas can
rename them. It reads the selected columns in one data pass per input and
applies the same ID and numeric checks as the streaming validator.
Merge rejects an implicit pandas index even when the target IDs match the
first run.

For plain abundance `.tsv` files with exactly the five required columns in
any order, merge reads all columns and disables low-memory batching to
avoid silently dropping surplus fields. For these files and plain merged
matrix `.tsv` files checked by `sanity`, the streaming validator parses each
bounded chunk independently with the complete original header record.
This catches surplus fields even on the first row of a later chunk.

Identifier columns are read as lexical tokens before type inference.
`0001`, `1`, and `NA` are different identifiers.
Only empty annotation cells represent missing IDs. Numeric columns retain their
own NA/finite/nonnegative checks. Merge retains one canonical target-ID vector
and at most the worker count of transient input vectors.

Run IDs remain lexical, but case/Unicode-normalization collisions are rejected
before creating run paths so metadata behaves consistently across filesystems.
Per-species workers validate complete raw/CSTMM count matrices (unique nonempty
target IDs and finite nonnegative counts) before selecting samples or normalizing.
New quant run-info files carry content identities for the Run ID, FASTQs and
reference index (or the managed FASTA when Spearfish indexes in memory).
Reuse requires matching identities or explicit safe-removal
markers for recorded FASTQs; legacy quant results remain readable downstream but
must be re-quantified to establish input provenance.

The streaming validator retains at most 50,000 prior IDs in Python. Larger
inventories spill to a private SQLite file with a 2 MiB page cache, preserving
exact cross-chunk duplicate detection. Allow enough temporary disk space for
the ID inventory. The validator tries to remove the scratch directory after
success or failure, even if SQLite fails to close. Close and removal errors
include the scratch path. They fail an otherwise successful scan or appear
as notes on the original error.

When staging `metadata/`, `select` copies unrelated symlinks as links, including
directory and dangling links. It rejects symlinks at `metadata.tsv`,
`metadata_original.tsv`, `pivot_qualified.tsv` or `pivot_selected.tsv` before
replacing the directory.

During atomic output preparation, `output_utils.py` uses `fstat` to identify
the temporary file and file permission probe before closing each descriptor.
If `close` fails, cleanup attempts removal only when `lstat` still matches the
recorded device and inode. Replaced or unidentified entries stay in place.
Cleanup failures and skipped removals add path details to the original error.

Before `chmod`, `atomic_output_path` checks for a regular file and
`staged_output_dir` checks for a directory. Both use `lstat` on the temporary
path and recheck the destination for symlinks before publication. If this
check finds a symlink at the temporary path, publication stops and cleanup
unlinks the symlink without following it. On failure, cleanup recurses only
into the original staging directory.

Output directory commits keep the previous directory if rollback fails and
attach its recovery path to the original exception. Cleanup must never delete
an un-restored backup. Private FASTQ links are retired as directory entries;
their original source files are not owned or removed by AMALGKIT.

`run_tasks_with_optional_threads` reports failures in input order, one per
failed occurrence even when labels repeat. For each label, the result comes
from its last successful input occurrence, regardless of completion order.
`raise_task_failures` keeps the requested summary type and message. Its
`ExceptionGroup` cause preserves the same order and worker tracebacks.
For a task that raises `SystemExit`, the group contains a `RuntimeError`
with the original `SystemExit` as its cause.

The startup banner checks external tools by path only. Version/help probes
use a 30-second default timeout. Only successful probes with the default
runner enter the process-local cache in `probe_dependency_command`. The key
includes the original `argv[0]`, remaining arguments and timeout. Each lookup
rechecks the executable's absolute path, device, inode, size, mtime and ctime
(both timestamps in nanoseconds). If the identity changes or is unavailable,
the cache drops the entry and the probe runs again. Results without an identity
are never cached. Long-lived callers can use `clear_dependency_probe_cache()`.

## Incremental modernization

The current codebase predates uniform formatting and typing. CI therefore
enforces Ruff formatting and mypy on migrated boundary modules, while Ruff lint
and the lowered complexity ceiling apply repository-wide. When extracting or
substantially editing another module, add it to the formatted/typed boundary
only after its checks pass; this avoids a repository-wide mechanical diff.

The shared list is `[tool.mypy].files` in `pyproject.toml`; run
`python .github/scripts/check_quality.py` for both formatting and typing checks.
Getfastq orchestration still owns filter execution and restart decisions, while
state serialization and fingerprint changes can be reviewed in isolation.

Performance-sensitive changes should update or run `benchmarks/benchmark_core.py`.
The scheduled end-to-end workflow retains benchmark JSON and exercises real
`sra-tools`, `seqkit`, and `kallisto` binaries.

`linalg_utils.py` shares classical MDS coordinates across filtering/finalization
plots. Separated spectra use partial decomposition; tied or unsupported
boundaries retain the full solver. SVA similarly retains direct SVD at unstable
rank boundaries. Filtering-state correlations are shared by statistics and
overview plots only while that expression state remains unchanged.

PCA imputation preserves its centered reconstruction input exactly when the
requested rank covers the number of exactly distinct profiles on the smaller
axis. This certifies a
mathematical rank bound without a tolerance, avoiding reconstruction noise in
null spaces. Small independent signals still follow the requested rank model;
numerical-rank estimates alone never select the identity shortcut.
After two full iterations, large Gram matrices with a small requested rank
can use a partial eigensolve. The extra eigenvalue below the retained
subspace checks its separation; unresolved boundaries retain the full solver.

Random FASTQ sampling retains the SHA-256 permutation and manifest contracts.
Its private sorted position inventory uses compact integers and a bounded dense
swap table for dense requests, with sparse storage for large populations. The
public `selected_indices` return types remain compatible. Merge QC summaries
stream numeric columns; fractional sums may change at rounding precision without
changing the count tables or normalization calculations.

Cross-species numerical and t-SNE caches validate the original input through a
weak reference and discard entries when that DataFrame is collected. Inputs
must remain unchanged while cached; clear entries before changing values or
axis labels in place. The filtering pipeline retains its inputs during reuse
and explicitly evicts large intermediates when they are no longer needed.
