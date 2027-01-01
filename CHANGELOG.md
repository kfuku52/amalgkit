# Changelog

All notable user-visible and maintainer-facing changes are recorded here. GitHub
Releases provide generated notes only for tagged releases. Patch-only updates
remain on the default branch and are recorded below; consult this file rather
than the Releases page for those changes.

### 0.16.128 - 2027-01-01

- Correct symmetric duplicated mate suffixes such as `@x/1/1` and `@x/2/2`
  and matching `+` line IDs when reading paired GSA FASTQs. Report the pair
  count once per affected run and preserve the original files and checksums.
  Recheck older paired caches without replacing files or partial downloads.
- Report the run, spot, short ID hashes and mate markers when paired GSA
  reads disagree in ID, order, markers or count. Keep raw FASTQ text out of
  errors, including those from damaged compression streams. Retain the
  paired diagnostic if a corrupt download cannot be recovered.

### 0.16.127 - 2026-12-30

- Write the three species matrices directly as gzip with `merge --gzip-matrices`.
  The separate `merge_gzip_matrices/` export keeps metadata and quantification
  models plain and leaves the standard `merge/` directory untouched.

### 0.16.126 - 2026-12-29

- Accept gzip-compressed (`.gz`) accession lists with `getfastq --id_list`,
  including when rechecking GSA inputs before saving measured metadata.
- Add `merge --gzip` to export plain and gzip copies of `metadata.tsv` and
  the species tables. Each run prints its new `merge_gzip_<random>/tables/`
  path and leaves earlier snapshots and `merge/` unchanged. This mode
  rejects `--log_file` before opening a log.

### 0.16.125 - 2026-12-27

- Run the wheel smoke test and Combat-seq tests before dependency audits.
  Audits still run after test failures and still block releases on findings.

### 0.16.124 - 2026-12-27

- Use the default tool or dependency probe timeout when a positive integer
  is too large to convert to a float. Zero and all negative integers disable
  the timeout.
- Show the correct command banner and tool list when using `--log_file` or
  `--log_level`. If the log file cannot be opened, report the error and exit
  before the command starts. Keep the active logging configuration if setup
  of replacement handlers fails.
- Log one `command_end` on successful early exits. Timed commands use a
  monotonic clock for `duration_seconds` on both `command_end` and `command_failed`.
- Reject `--log_file` conflicts with explicit file options and selected
  workspace paths before creating log directories or opening the log.
  See [Diagnostic logging](.wiki/Architecture-and-development.md#diagnostic-logging)
  for the exact scope. Keep logs separate from other inferred and derived files.
- Keep JSONL diagnostics on one line even when paths contain non-UTF-8
  bytes or messages contain Unicode line separators.
- Use the shared URL redactor for argument errors from the main parser and
  its subcommands. Redact credentials, queries and fragments even when a
  URL contains an apostrophe.
- Reject duplicate required abundance column names in `quant`, `sanity` and
  `merge`. Merge checks one header record before reading the selected data
  columns in one pass per input.
- Reject implicit row indexes in `merge` and count matrix readers. Detect
  surplus fields even at chunk boundaries in standard five-column abundance
  TSVs (`quant` and `sanity`) and merged count, effective length and TPM
  matrices (`sanity`).
- If closing the SQLite target ID inventory or removing its scratch directory
  fails, report the path and keep any earlier validation error first.
- Reject duplicate `run`, `scientific_name` or `species_token` headers and rows
  wider than the header in species lists, metadata TSVs and measured GSA
  snapshots. Preserve IDs such as `0001` and `NA` as text.
- Reject implicit indexes in standard full reads of local identifier and
  annotation TSVs. Reject duplicate headers for IDs requested by name.
  `merge` warns and skips optional stats files that fail these checks.
- `select` stops before writing batch outputs if `--species_tsv` is empty or
  every `scientific_name` is blank. Before processing any species, it checks
  all eight output paths for conflicts with one another, inputs and per-species
  files, including hard links. It rejects symlinks and non-regular destinations.
- `select` preserves unrelated symlinks in `metadata/`, including dangling
  links. If either pivot TSV is a symlink, it stops before replacing the directory.
- On a close failure during atomic output preparation, attempt cleanup only
  if the temporary file or permission probe still matches the original.
  Leave replaced or unidentified entries in place and report their paths.
- Check temporary entry types before `chmod` in atomic file writes and staged
  directory updates. At publication, remove a symlink that replaced the
  temporary file or directory without following it.
- For repeated task labels, threaded runs now keep the result of the last
  successful input occurrence, matching serial runs.
- Report task failures in input order even when labels repeat. Preserve the
  original `SystemExit` as the cause of the task's `RuntimeError`. Show cleanup
  and rollback notes from nested task failures in CLI errors.
- Refresh cached dependency probes when the executable path or file identity
  changes or the executable disappears.
- Preserve the previous output file if `getfastq` concatenation fails while
  writing its replacement. Each output is replaced independently.
- Clean categorical text in TSV output like other text by trimming surrounding
  whitespace and replacing runs of tabs and line breaks with a single space.
- Avoid retrying an injected runner when it raises an internal `TypeError`
  about the `timeout` keyword. Timeout messages now retain fractional seconds.
- Check `dataset` file destinations before copying. Workspace initialization
  reads the required rule preset before writing templates and uses an explicit
  `--rule_set` in place of `base`.
- Require an exact Run ID match in `quant`, `sanity` and `merge` when input
  provenance is present. By default, `quant` refuses to replace another run's
  result even when the abundance table is missing.
- Match multiword names in `sanity --species`. The `--run` and `--species`
  filters limit which runs and species `sanity` checks and counts. Outputs
  from other eligible runs and species no longer trigger orphan warnings.
  Workspace-wide checks still run. `orphan_output` warnings never select
  `rerun` targets, even with `--include_warnings yes`.
- Both `sanity` and `rerun` reject unknown `--check` names even alongside `all`.
- Before `sanity` runs any checks, reject output paths that point to the
  metadata input, symbolic links or non-regular files. If the previous
  report is unreadable or invalid, warn and skip only the comparison.
- Prevent the `rerun` manifest and runtime log from overwriting each other,
  the report or the metadata, even during a dry run.
- Reject malformed `sanity` reports before `rerun` builds a plan or writes its
  manifest or runtime log. Invalid transaction journals halt recovery and leave
  backups intact. Both checks reject duplicate JSON keys and constants such
  as `NaN`.
- If a `merge` or `finalize` rerun stops before installation, recovery halts
  on unexpected outputs and leaves the backups intact.
- Reject local documentation links that lead outside the project. Block
  Wiki updates that would copy or overwrite ignored, untracked pages.
- Check tab-separated `amalgkit` commands in shell examples and report
  unfinished continuations at the command's first line.

### 0.16.123 - 2026-12-26

- Add a square project logo for software listings.

### 0.16.122 - 2026-12-22

- Resume interrupted ENA and GSA range requests from the received prefix
  when the response matches the requested range and any known strong ETag.
  Final size, checksum and gzip checks still apply before publication.

### 0.16.121 - 2026-12-18

- Check for public AWS SRA archives for ERR and DRR runs under the same
  automatic fallback conditions as SRR runs. If no archive is confirmed,
  verified ENA FASTQ files remain eligible.

### 0.16.120 - 2026-12-15

- In automatic fallback mode, check AWS for a public full-quality SRR archive
  when enabled metadata sources supply no usable SRA link. Keep verified
  ENA FASTQ selection available when discovery finds no archive.

### 0.16.119 - 2026-12-08

- Reuse verified first-round GSA fastp outputs and QC metrics when Trinity
  header rewriting or final FASTQ validation previously stopped. Changed
  inputs, filter settings, or checkpoint files still require reprocessing.

### 0.16.118 - 2026-12-08

- Preserve an existing matching `/1` or `/2` suffix during Trinity read-header
  rewriting so correctly paired archive reads pass mate validation.

### 0.16.117 - 2026-12-06

- Validate and reuse complete staged original FASTQ downloads before contacting
  a provider again.
- Apply the configured single-end fragment policy to a zero nominal SD reported
  without a mean in legacy SRA experiment metadata.

### 0.16.116 - 2026-12-02

- Count nonempty gene IDs in orthogroups, trimming whitespace and ignoring
  standalone `-` elements. For example, `gene,` counts as one copy and `,`
  counts as zero. This can change which orthogroups enter CSTMM and csfilter.
  A failed species BUSCO table now stops aggregation and preserves the prior output.
- Check each run's quantification reference in `sanity`, including Oarfish
  technology-specific indices and Spearfish FASTA inputs. Reserve species tokens
  starting with `.` or `tmp.` so downstream directory scans cannot omit a species.
- Reject mismatched run provenance and ambiguous count matrices, preserve lexical
  identifiers and batch annotations on partial reruns, and recover the prior
  quant index if publication is interrupted.
- Restore command defaults for getfastq and quant repairs. Species BUSCO repairs
  accept the original lineage and tool options.
- Deprecate the Python helpers `filter_utils.prepare_output_dir`,
  `filter_utils.copy_per_species_plots`, and `select.normalize_select_row`.
  They remain callable with a `DeprecationWarning` until the next
  compatibility-breaking release.

### 0.16.115 - 2026-11-27

- Allow checksum-verified ENA FASTQ when full-quality SRA is definitively
  unavailable, with per-run provenance and reuse of verified reads.
- Skip duplicate HTTP requests after definitive archive errors in automatic mode.

### 0.16.114 - 2026-11-25

- Resume original FASTQ transfers across mirrors with the same reported size
  and MD5. Require explicit permission to switch between original FASTQ and
  full-quality SRA archives after a failure.
- Verify compressed FASTQ checksums and gzip integrity in a single file pass.

### 0.16.113 - 2026-11-25

- Fetch separate GSA FASTQs for one run concurrently within the existing
  transfer and CPU budgets, retaining completed files and partial transfers.

### 0.16.112 - 2026-11-25

- Run GSA read acquisition concurrently within the configured download limit.
- Prefetch public reads separately and process them from a verified shared cache.
- Reuse fresh FASTQ hashes supplied by a trusted workflow during quantification
  after checking the current file identities.

### 0.16.111 - 2026-11-25

- Resume interrupted GSA FASTQ transfers with bounded byte ranges and resolve
  older SRA AWS download links.
- Validate GSA FASTQ structure, read counts, and checksums in one pass and expose
  verified measured metadata to workflows that supply explicit input metadata.
- Choose the quantification backend using the run's instrument or platform
  before inferring the technology from study descriptions.

### 0.16.110 - 2026-11-19

- Verify copied getfastq FASTQs and statistics against the original workspace
  before updating the destination's per-run resume state.
- Allow a separate private scratch directory for public original FASTQ
  fallback downloads and their locks.
- Avoid repeated FASTQ structure scans when a getfastq invocation rechecks
  the same file identities during resume and completion.

### 0.16.107 - 2026-10-26

- Remove tests that fix internal cache layouts, library calls or incidental
  failures for fabricated internal states. Retain input-boundary validation,
  numerical results, output ownership and cache invalidation checks.

### 0.16.106 - 2026-10-26

- Distinguish SRA Toolkit numeric spot names from paired-read mate indicators.
  Continue checking spot IDs, order, counts, explicit slash suffixes and CASAVA
  mate fields, including rejection of reversed private FASTQ inputs.

### 0.16.103 - 2026-10-22

- Select exact TMM trim boundaries without sorting every count ratio/product;
  preserve average ties, reference choices and independent numerical oracles.
- Build cross-species plot averages in one table and reuse group membership,
  reducing repeated metadata scans and full expression-matrix copies.
- Match repeated selection annotations once per unique string, with bounded
  cardinality probes and invocation-local compressed codes.
- Reuse finite Pearson pairs and batch score writes while retaining lexical
  conversion behavior, duplicate metadata labels and reference exclusions.
- Batch scratch SQLite ID inserts and reuse SHA-256 hashing buffers, preserving
  exact duplicate detection, bounded inventories and input-change checks.
- Extend isolated revision benchmarks, fail comparisons when outputs differ,
  and preserve timed outputs during separate allocation scans.
- Remove scalar recycling and repeated reference-quantile work exposed by the
  faster TMM path, without changing factors or reference choices.
- Preserve exact profile spans during PCA imputation, avoiding null-space
  reconstruction noise that split identical inputs and raw-scale TMM trim ties
  differently across numerical backends.

### 0.16.102 - 2026-10-15

- Retain the full MDS solver when a numerical backend returns an incomplete
  partial eigensystem at tied spectra; cover empty and truncated results so
  Linux and macOS preserve the established embedding.

### 0.16.101 - 2026-10-15

- Stream merge QC summaries in bounded chunks and store random FASTQ sampling
  positions compactly, preserving permutation ranks, FASTQ digests and resume
  manifests. Fractional QC totals may differ at floating-point rounding precision.
- Reuse each filtering state's correlation matrix for statistics and overview
  plots; avoid singleton unit construction for the default run-level tau mean.
- Use smaller decompositions for separated SVA subspaces and large MDS plots,
  retaining direct solvers for rank-deficient or tied boundaries.
- Avoid repeated column conversion in GSA snapshots, vectorize retrieval source
  flags, and hoist repeated membership inventories from plotting/filtering loops.
- Add reproducible revision benchmarks and numerical/sampling contract checks.

### 0.16.100 - 2026-10-15

- Reuse numeric expression columns across wsfilter references and avoid the
  gene-by-group integer product when all input values are finite, retaining
  pandas' established mean/correlation arithmetic and strict margin decisions.
- Index cross-species reference membership once and reuse sample finite masks
  and reference arrays instead of repeatedly scanning metadata and columns.
- Restrict selection regex matching and safe-context checks to eligible rows;
  cache repeated organ-text validation within each ruleset with a bounded cache.
- Materialize rows and publish statuses only for pending GSA selection recipes,
  preserving incomplete-group handling and array-job identifiers.
- Extend isolated revision comparisons with selection workloads, process CPU
  time, load information, and exact output comparisons; add data-contract tests.

### 0.16.99 - 2026-10-09

- Shorten test-only lock polling and replace retry backoff waits with delay
  assertions while retaining real concurrent snapshot publication.
- Consolidate duplicate extraction-failure coverage and use fixture Trace XML
  responses for missing-input and lookup-error paths instead of network access.
- Replace repeated PDF encoding in plot-data regressions with valid placeholders;
  retain dedicated real-rendering tests and the existing integration coverage.

### 0.16.98 - 2026-10-02

- Reject symbolic-link metadata destinations in `integrate`, preserving their targets.
- Record and verify FASTQ/reference-index SHA-256 identities before reusing quant
  outputs. Detect input changes during quantification before publishing results.
  Legacy outputs remain readable by downstream commands, but quant reuse requires
  re-quantification with `--redo yes`; restore cleaned FASTQs with `getfastq` first.
- Reject run IDs that collide by case or Unicode normalization, including aliases
  of existing run directories, before mixing inputs or replacing outputs.
- Exclude blank or whitespace-only selected-rank taxonomy values during selection.
- Preserve lexical annotations such as sample groups `0001` and `NA` through
  cross-species filtering and metadata merges.
- Validate all raw/CSTMM count matrices before per-species filtering or finalization,
  including normalization methods that do not use effective lengths.

### 0.16.96 - 2026-09-22

- Preserve compression suffixes when atomically writing tables so compressed
  outputs can be read back, including compound extensions such as `.tar.gz`.
- Remove temporary output files when permission-mode preparation fails, while
  preserving previously published data.
- Preserve the original rerun installation error when rollback also fails;
  attach the rollback failure and retained transaction path for recovery.
- Add regressions for compressed identifier round trips, preparation cleanup,
  and recovery after a failed rollback.

### 0.16.95 - 2026-09-22

- Share rerun report issue filtering between target collection and global checks,
  preserving selection order, warning handling, and early termination.

### 0.16.94 - 2026-09-22

- Exclude unselected runs from merged matrices even when old quant results remain;
  preserve absent/blank selection-column compatibility and reject invalid flags.
- Resolve selection seeds as explicit CLI, then rule-file parameter, then zero,
  in both regular and species-wise selection.
- Skip library-layout plots with no layout data without a pandas dtype error.
- Add saved-output and real CLI regressions for all three documentation-audit findings.

### 0.16.93 - 2026-09-22

- Clarify isolated installation, taxonomy cache precedence, per-run output paths,
  output units and scales, incomplete merge inputs, and Oarfish reuse requirements.
- Record documentation audit evidence and unresolved selection/merge discrepancies
  without changing pipeline behavior.

### 0.16.92 - 2026-09-22

- Add repository-specific agent entry points, change-based test selection and
  a reusable CLI/documentation verification skill using the existing checks.
- Clarify isolated developer setup and delivery checks; ignore the documented
  local virtual environment.

### 0.16.91 - 2026-09-22

- Remove redundant test scaffolding, implementation-mirroring assertions, and
  weak type/shape smoke tests; consolidate normalization and command-option cases.
- Test numeric CLI boundaries once per validator and retain wiring checks for
  every consumer; move choice/timeout checks out of repeated subprocess launches.
- Retain independent scientific references, data-integrity regressions, and
  workflow recovery tests. See `tests/AUDIT.md` for the pruning rationale.

### 0.16.90 - 2026-09-22

- Reject symbolic-link merge outputs before resolving paths, preserving files
  outside the workspace. Reject the reserved run ID `target_id` at metadata,
  private-input discovery and merge boundaries instead of overwriting gene IDs.
- Preserve metadata-backed samples named `length` during CSTMM while retaining
  compatibility with legacy length annotations.
- Verify private FASTQ source content for every sampling mode before resuming.
  Previous private resume states without this provenance are regenerated; public
  resume fingerprints remain compatible.
- Compute Oarfish mapping rates from the actual input FASTQ read count after
  sampling/filtering, and compare resolved sequencing presets and extra options
  before reusing results. Existing outputs without option provenance require
  `quant --redo yes`; restore retired FASTQs with getfastq first when necessary.
- Add regression coverage for all six integrity failures and require real
  fastp, Oarfish and kallisto integration checks in nightly CI, preserving the
  existing private-input and normalization workflow.

### 0.16.89 - 2026-09-17

- Prune redundant fixture, wrapper, parser, validation, and CLI contract tests.
- Keep cross-component, security, scientific, and workflow guarantees while
  removing assertions tied only to internal implementation details.

### 0.16.85 - 2026-09-11

- Add direct parser regression coverage for numeric CLI options, including valid
  boundaries, nonfinite values, malformed inputs, and argparse exit status 2.
  Runtime validation behavior is unchanged.

### 0.16.84 - 2026-09-11

- Resolve private FASTQ sources to absolute paths and validate required inputs
  before staging. Ignore unused single-end read2 paths to preserve read1.
- Apply the same case- and whitespace-insensitive private flag interpretation to
  extraction, random sampling, resume fingerprints, and GSA dispatch.

- Make the zero-margin correlation regression portable across platforms while
  retaining exact pandas agreement and explicit signed-rounding coverage.

### 0.16.82 - 2026-09-10

- Add reproducible opt-in random FASTQ spot sampling with candidate validation,
  paired-read preservation, and auditable selection manifests. Avoid redundant
  FASTQ staging and preserve single-end fragment models when reusing quant outputs.
- Add repeatable runtime and peak-RSS comparisons for recent changes, documenting
  increased CSTMM diagnostic and tau aggregation costs and output-equivalence checks.

- Preserve true zero expression under log-only normalization when finalizing,
  including all-zero tau status and finite unchanged-cell diagnostics. Clear
  obsolete batch-skip reasons from merged metadata after successful reruns.

- Added opt-in filter sensitivity controls for minimum finite gene support,
  species/project reference exclusion, species-group robust z, and bounded
  wsfilter iterations. Existing scientific defaults and automatic exclusion are
  retained; synthetic quality/biological-shift evaluation documents tradeoffs.
- Preserved wsfilter removal-round scores, refreshed csfilter metrics on reruns,
  recorded reference/support/iteration settings, and enforced both group and
  project limits for `--one_outlier_per_iter yes` with deterministic selection.
- Handled undefined constant-pair correlations without numerical warnings.
- Clear stale scores when a filter rerun becomes unscoreable, preserve prior
  removal evidence and thresholds, and keep existing exclusion reasons through
  mapping-rate filtering. Reject missing project placeholders for project
  references and verify exclusion independence from PCA imputation.

- Impute the CSTMM reference in library-size-adjusted CPM space, preserving
  observed counts and the single-copy threshold. Record convergence and
  orthology missingness; require explicit acceptance of unconverged estimates.
- Export observed-only pairwise versus global TMM factor comparisons by default,
  including shared-gene support and a two-panel PDF, without changing the applied
  factors. Reject malformed counts and empty or duplicate target IDs.
- Add CPM expression normalization using original all-target library sizes so
  CSTMM composition corrections remain effective for length-free quantification.
  Validate matching CSTMM count/metadata inputs before downstream transforms.
- Default batch-model failures to a whole-species skip, with an explicit strict
  policy and shared biological-design diagnostics; remove ComBat group-dropping
  retries and RUV model/control substitutions.
- Remove unsupported SVA directions and separate IRW iterations from dimension
  permutations. Name the experimental log-linear latent model accurately and
  require explicit opt-in to uncalibrated latent/RUV automatic dimension criteria.
- Align after-QC with saved expression values and export complete designs, factors,
  removal bases and postprocessing diagnostics. See the batch-correction guide for
  migration, count-input restrictions and scientific validation limits.
- Calculate tau from linear arithmetic replicate means, with explicit donor,
  BioSample and project weights, fixed tissue panels and auditable input tables.
- Preserve escaped tissue names across per-species and cross-species processing,
  reject ambiguous tau panels and prevent missing runs from being silently
  dropped in tau plots. Stabilize tiny log2p1 values and large finite means.

### 0.16.81 - 2026-09-10

- Validated shared download lock paths with one file-status observation to avoid
  false non-file errors when another worker releases a lock, while retaining
  rejection of directories and symbolic links.

### 0.16.80 - 2026-09-09

- Automatically resumed interrupted original FASTQ transfers with bounded
  retries and a shared transfer deadline, retaining partial inputs after retry
  exhaustion. Download failures now report redacted error details and status.
- Reported GSA input preparation time in getfastq and honored explicit tool
  paths in the startup inventory.
- Clarified exact species-stem reference FASTA naming in quant help and errors,
  replacing a version-suffixed example that the reference lookup did not accept.

- Added native public GSA short-read FASTQ retrieval from metadata accession or
  species queries through getfastq, including portable file manifests, validated
  resumable original-input caches, paired multi-file extraction, and measured
  read counts. GSA-only runs no longer require SRA Toolkit.
- Deferred GSA size-dependent selection until counts are measured and added a
  fingerprint-checked metadata snapshot for quant/merge and concurrent batch jobs.
- Kept complete accession collections across GSA array jobs and checked source
  generations before publishing measurements. Extraction and merge verify input
  content fingerprints; measured tables can be reused with supported pandas
  versions. GSA mate parsing distinguishes explicit mate markers from sample
  numbers, corrupt files receive independent bounded retries, and extraction
  normalizes missing final FASTQ newlines before combining file groups.
- Preserved allocated second-round spot ranges when restoring first-round
  getfastq checkpoints, preventing a valid additional extraction from receiving
  a zero range.
- Preserved GSA JSON columns during selection, rebuilt deferred selection rules
  on reselection, and enforced pending-selection checks for explicit downstream
  metadata. Snapshot inputs now share immutable generations across array jobs,
  source labels are normalized, and HTTP downloads validate declared transfer
  lengths before accepting FASTQ inputs.

### 0.16.79 - 2026-09-08

- Allowed concurrent creation of shared download directories while retaining
  rejection of symbolic links and non-directory paths.
- Honored explicit species tokens during merge and preserved quoted BUSCO
  annotations when writing multi-species tables.
- Preserved sample labels through TMM factor estimation and application, and
  retained lexical batch/group labels such as `01` and `NA` in backend metadata.
- Stabilized Pearson correlations for extreme finite scales and excluded
  infinite pairs from Spearman and Kendall correlations.

### 0.16.78 - 2026-09-03

- Recorded actual input spot and base counts for private FASTQ runs so
  `getfastq_stats.tsv` no longer reports `num_written=0` for valid outputs.
  Paired private inputs now fail early when mate record counts differ.
- Kept rRNA search sensitivity on MMseqs2 `easy-search` while omitting it from
  nucleotide `createindex`, avoiding invalid k-mer threshold derivation for
  the nucleotide index without patching MMseqs2.

### 0.16.76 - 2026-08-31

- Verify public original FASTQ downloads against ENA's per-file MD5 and byte
  count, then read every gzip member and trailer before publishing or trimming.
  A corrupt transfer is retried once in private staging; persistent corruption
  remains a failure and cannot become a completed run. Legacy sources without
  published checksums still require a complete non-empty gzip stream.

### 0.16.75 - 2026-08-31

- Made `cstmm --metadata` effective, validated species/run alignment, and excluded
  unselected runs from factor estimation and corrected count tables. Explicit
  metadata must retain a row for every input count column; use exclusion flags
  to remove runs. Previously ignored metadata overrides can now change results
  or produce an actionable error. Recompute CSTMM and downstream outputs from
  the matching merge inputs when adopting corrected selection.
- Rejected FPKM from CSTMM counts without valid original `tmm_library_size`
  values, preventing accidental cancellation of TMM when old metadata is used.
- Migrated bundled yeast rules to the current parameter schema, preserved
  reviewed biological group assignments instead of applying plant rules, and
  limited tutorial sampling to three runs per species/group. Standard text
  normalization still applies to group labels.
- Fixed generated species-workspace instructions and CLI examples to pass the
  correct metadata directories and rule file without replacing yeast rules.
- Corrected private FASTQ metadata handoffs, reference/index prerequisites,
  metadata inference, Oarfish abundance scales and compatible normalization,
  run/species batch units, external dependencies, output names, and defaults.
  Made the tutorial metadata edit non-destructive and preserved lexical IDs
  and annotations. Shortened the README and restored a current workflow diagram.
- Added network-free documentation syntax/default/link checks to existing CI,
  executable small-fixture workflow examples, and installed-wheel yeast selection.
- Added a guarded Wiki synchronization tool with version/source-commit footers
  and documented the separate publication step. Aligned security-update and
  changelog guidance with the default-branch patch release policy.

### 0.16.74 - 2026-08-31

- Preserved previous output directories after failed commits, failed rollback
  and interrupts; recovery paths are reported without deleting the last copy.
- Redacted URL credentials in structured log fields, exception chains, timeout
  diagnostics and debug tracebacks while keeping raw subprocess data usable.
- Rejected empty, non-finite and negative quant tables before merge publication.
  Preserved lexical gene/run identifiers through quant, orthology, normalization
  and finalization, including leading zeroes and literal `NA` identifiers.
- Allowed default quant cleanup of managed private-gzip symlinks without
  deleting their source files, and made marker/input rollback interruption-safe.
- Added mate-conversion settings to getfastq resume schema 3. Older state files
  require reprocessing because they cannot prove the setting; `.sra` downloads
  are retained.
- Recognized the getfastq completion manifest during sanity checks instead of
  reporting it as an orphan run output.
- Stabilized TMM trimming ranks and reference ties, verified with independent
  60-digit and edgeR fixtures. Boundary cases can differ from older results;
  regenerate CSTMM and downstream outputs together to adopt the new convention.
- Fixed integer DataFrame correction under pandas 3 in TMM and Combat-seq
  without truncating fractional values or modifying input matrices.
- Bounded duplicate-validation memory with a temporary SQLite inventory and
  retained one canonical target vector while merging quant tables. Added
  reproducible wall-time, allocation/RSS and output-hash benchmarks.
- Extracted resume, FASTQ cleanup, table I/O, identifier validation and redaction
  boundaries with shared formatting/type checks. Reused cached CI installs,
  removed the duplicate Python 3.14 fast lane, gated macOS by relevant paths,
  and extended real-tool E2E through default cleanup, TMM and finalization.
- Verified built wheels outside the checkout by importing their installed
  modules and extracting the bundled FASTA dataset.

### Earlier default-branch updates

- Allowed `quant` to reuse a canonical, existing `getfastq` directory through
  a symbolic-link input root while retaining path-component containment and
  symbolic-link rejection for run directories and output roots.

- Added `tmm_effective_library_size` to `cstmm/metadata.tsv` as the product of
  `tmm_library_size` and `tmm_normalization_factor`, and documented safe edgeR
  handoff without recomputing or double-applying TMM normalization.

- Defined Oarfish abundance as unlength-normalized counts per million, stored annotated length separately from a unit effective-length term, propagated that model through merge and CSTMM outputs, and rejected FPKM for those runs because the transformation is undefined without an effective length.

- Preserved undefined within-species sample correlations instead of fabricating r=0 (including a zero self-correlation) in finalize/overview embeddings.

- Rejected ambiguous metadata merges with empty or duplicate run IDs and
  prevented missing, duplicate, or whitespace-padded quantification target IDs
  from corrupting merged abundance tables.
- Made SVA input scales explicit: raw and fractional estimated counts are
  corrected on the log(count + 1) scale, pre-transformed inputs retain valid
  negative values, and collinear surrogate variables cannot remove protected
  sample-group effects.
- Preserved undefined cross-species correlations without fabricating zeroes,
  retained valid absent/multicopy ortholog cells, and aligned finite-only
  embeddings and dendrogram labels.
- Hardened SRA/ENA download handling by validating each HTTPS redirect before
  connecting, using exact endpoint allowlists and private temporary directories,
  and redacting credentials from URL-like command arguments.
- Restored major/minor-only release automation: patch-only versions no longer
  create Git tags or GitHub Releases and therefore do not trigger Bioconda
  autobump pull requests.

## 0.16.59 - 2026-08-10

- Restored CI compatibility with pandas 3 string dtypes, current NumPy stubs,
  and the minimum Matplotlib dependency set.

## 0.16.58 - 2026-08-10

- Reduced startup dependency-probe latency and added successful probe caching.
- Unified bounded-memory output validation and shared BUSCO/quant schemas.
- Preserved original tracebacks for failures from parallel workflows.
- Added structured JSONL logging, typed computational boundaries, coverage and
  complexity gates, nightly real-tool end-to-end testing, and core benchmarks.
- Changed release automation to publish patch releases with wheel and source
  distributions.
