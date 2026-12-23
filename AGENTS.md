<!-- BEGIN KF AGENT POLICY: source=https://github.com/kfuku52/kf-agent-policy; version=15; sha256=5b1ab97e403fd5da6de89933816e78c124a0d6d6cfc52d395f8639cf4d33824d -->
# Common agent policy

Repository-specific instructions refine or override these defaults.

## Goal and deliverables

Identify the requested outcome, deliverables and observable acceptance criteria.
Use relevant examples and contracts to choose a check that could fail. For a review,
investigation or plan, deliver that analysis. For implementation, keep working
through verification within the authorized scope. Resolve routine choices
without asking for approval of intermediate steps.

## Execution and verification

- Choose the simplest approach that meets the criteria. For long work, check
  progress against them and resume unfinished items after interruptions.
- Exercise affected behavior in the actual target. Use the repository's checks
  for the change and phase. On failure, diagnose the cause, correct it within
  scope and rerun affected checks. Change approach if progress stalls. Never
  weaken checks or hide errors to get a pass.
- If a decision, permission or dependency blocks one part, finish independent
  work. Verify the outcome of an uncertain external write before retrying.
  Stop at verified completion, an explicit limit or a concrete blocker
  with no authorized way forward.
- Finish by checking each deliverable and reviewing the diff. Report results,
  evidence and any unmet criteria, including skipped checks and blockers.

## Document editing

In Word and similar editors, use the application's default user name for new
tracked changes and comments, with configured initials as-is where supported,
unless explicitly directed otherwise. Never guess missing values or use the
assistant's name as a fallback. Preserve attribution for the original creator
and existing reviewers. Verify attribution in the saved document.

## Repository constraints

- Inspect the worktree and preserve unrelated edits. Keep the task branch or
  use the default branch for new work unless directed otherwise.
- Preserve public APIs, formats and saved data unless a breaking change is
  authorized. Update affected consumers, tests and docs together.
- Validate at trust boundaries and after relevant mutation. Reuse internal
  guarantees. Add runtime checks for concrete failure modes or requirements.
  Keep one-off audits out of normal runs.
- Require demonstrated incompatibility for library pins or upper bounds.
  Keep reproducibility locks separate.

Use the matching skill in `.agents/skills/` for the work in scope.

| Work | Skill | Acceptance |
| --- | --- | --- |
| GitHub push or release | `prepare-github-push` | Version bumped for push, protections and scope preserved |
| Software performance | `benchmark-performance` | Comparable measurements and equivalent results |
| GitHub Actions | `optimize-github-actions` | Required coverage retained, no untrusted PR code on self-hosted runners |
<!-- END KF AGENT POLICY -->

# Working in AMALGKIT

## Start here

Use [CONTRIBUTING.md](CONTRIBUTING.md) for environment and delivery, [README.md](README.md)
for pipeline context and `.wiki/amalgkit-<command>.md` for command behavior.
The local Wiki is canonical. For command boundaries and file contracts consult
[ARCHITECTURE.md](ARCHITECTURE.md).

The CLI enters through `amalgkit/cli_entry.py` / `amalgkit/__main__.py`, then
`main.py` and `cli_parser.py`; handlers dispatch to command modules. Shared
boundaries and their compatibility rules are mapped in ARCHITECTURE.md.

## Execute and verify

Run commands from the repository root with the environment in CONTRIBUTING.md
activated. `python -m amalgkit --version` and `python -m amalgkit help quant`
check the local CLI without fetching data.

- Use [tests/README.md](tests/README.md#choose-checks-for-a-change) to select
  component tests and consumer/workflow checks. The fast lane deliberately
  omits integration and real CLI subprocess tests; it is not full validation.
- `python .github/scripts/check_quality.py` runs repository lint, formatting
  and mypy on the configured boundaries, and offline documentation checks.
  Do not format or type-check the whole legacy codebase as an incidental edit.
- Run CONTRIBUTING.md's delivery checks before push. Report failed checks and
  skips, including missing external tools or optional extras; a skip is not
  evidence that that path works. CI adds platform/dependency lanes.
- For CLI/example changes, use
  [.agents/skills/verify-cli-docs/SKILL.md](.agents/skills/verify-cli-docs/SKILL.md).

## Preserve research and data contracts

Selection presets and CLI defaults are scientific choices, not environment
fixes. Do not adjust sample groups, thresholds, seeds, normalization or batch
models simply to make a run pass. Consult `.wiki/Metadata-and-normalization.md`
for original library sizes and kallisto/Oarfish length models, and
`.wiki/Batch-correction-models.md` for protected designs and failure policy.
Keep independent numerical references and their provenance; see
`tests/reference/README.md` before changing TMM fixtures or tolerances.

Preserve public command-module imports, lexical identifiers (including `0001`
and `NA`), output schemas and resume/provenance compatibility. ARCHITECTURE.md
defines the shared validators, rollback and private-FASTQ ownership rules.

Use pytest's temporary fixtures or a fresh temporary workspace for experiments.
Do not edit users' FASTQs, reference databases/indices, metadata, selection
rules, or analysis outputs to validate code. Bundled datasets and reference
fixtures are intentional source assets, not disposable outputs. Keep local
environments, caches, build products and benchmark output out of commits.

For changes to a shared boundary, verify affected consumers and distinguish
offline checks from integration and real CLI coverage.
