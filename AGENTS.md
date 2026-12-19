<!-- BEGIN KF AGENT POLICY: source=https://github.com/kfuku52/kf-agent-policy; version=14; sha256=797b50c1d11bb656731d0e3ea2f4d5f47d56bd715badc5aabe89fe00d8f36369 -->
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

Read [README.md](README.md) for the pipeline and [CONTRIBUTING.md](CONTRIBUTING.md)
for environment setup and delivery checks. Read [ARCHITECTURE.md](ARCHITECTURE.md)
before changing command boundaries or file contracts. Use the relevant local
`.wiki/amalgkit-<command>.md` for command behavior; `.wiki/` is the canonical
Wiki source. No remote Wiki lookup is needed to find these instructions.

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
  Push and performance work use the existing skills below.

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

At completion review the diff and report changed behavior, executed checks,
static-only checks, unavailable coverage, and any remaining limitations.


