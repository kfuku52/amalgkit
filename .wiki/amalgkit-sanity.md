## Overview

`amalgkit sanity` scans a workspace and reports missing or ambiguous outputs for selected pipeline steps.

It writes `sanity_report.json`, which can be consumed by `amalgkit rerun`.

## Basic Use

Check all supported targets:

```bash
amalgkit sanity --out_dir ./ --all
```

Check selected targets:

```bash
amalgkit sanity --out_dir ./ --check getfastq,quant,merge
```

## Targets

By default, `sanity` runs all checks. If you select targets, it combines
the `--check` list with any individual target flags.
Unknown names in `--check` are rejected even when the list includes `all`
or you pass `--all`.

Supported check targets are:

- `getfastq`
- `index`
- `quant`
- `merge`
- `busco`
- `finalize`
- `all`

The older boolean flags are still available:

```bash
amalgkit sanity --out_dir ./ --getfastq --quant --merge
```

`--check` is more convenient for scripts:

```bash
amalgkit sanity --out_dir ./ --check getfastq,index,quant
```

`--check index` selects the reference for each included run using the same
backend and sequencing-technology rules as `quant`. Short- and long-read
indices can share the index directory. A missing reference for either required
technology makes that species unavailable. Pass the same `--quant_backend`,
`--oarfish_seq_tech`, `--oarfish_options` and reference path (`--index_dir`, `--fasta_dir`) overrides used
for quantification. With the Spearfish mapper the check accepts the managed
FASTA when a prebuilt `.sfi` is absent.

## Limit Scope

Limit run-based checks:

```bash
amalgkit sanity \
    --out_dir ./ \
    --run SRR000001,SRR000002 \
    --check getfastq,quant
```

Quote the entire `--species` list. Each comma-separated name must match
`scientific_name` exactly. Spaces around commas are ignored.

```bash
amalgkit sanity \
    --out_dir ./ \
    --species "Homo sapiens, Mus musculus" \
    --check merge,busco,finalize
```

`--run` and `--species` limit which runs and species `sanity` validates and
counts. Workspace-wide checks still apply. To identify `orphan_output` entries,
`sanity` uses all metadata rows eligible under `exclusion` and `is_sampled`
before applying either filter. For example, checking one run leaves another
eligible run's outputs and its species' index alone. Unexpected entries still
produce warnings and can fail `--strict_level warning`.

Use explicit directories when outputs live outside the default workspace layout:

```bash
amalgkit sanity \
    --out_dir ./ \
    --check quant,merge \
    --quant_dir ./custom_quant \
    --merge_dir ./custom_merge
```

## Strict Mode

Use strict mode in CI or cluster scripts:

```bash
amalgkit sanity --out_dir ./ --all --strict yes --strict_level error
amalgkit sanity --out_dir ./ --all --strict yes --strict_level warning
```

`--strict_level error` fails only on errors.

`--strict_level warning` fails on warnings or errors.

Content checks validate FASTQ record structure, supported nonempty index files,
quant table schemas and finite nonnegative values, quant JSON ranges, BUSCO
tables, and downstream metadata tables. Missing-item and rerun manifest files
are rewritten on every check, including as empty files after a successful
recheck, so stale targets are not retained.

## Report and Rerun

Default report path:

```text
out_dir/sanity/sanity_report.json
```

Before running any checks or replacing files, `sanity` inspects existing
destinations for the report, summary, issues, runtime log and the selected
checks' missing-item and rerun lists. It checks `sanity_comparison.tsv` only
when a comparison will be written. A symbolic link, a non-regular file or
an output that refers to the metadata input stops the run. This includes
hard links to the metadata. Other regular files can be replaced.

`sanity` rejects a symbolic link at the report path before reading it.
Read-only inputs such as `--metadata` may still use symbolic links.
Each file is replaced atomically. A later write failure can leave earlier
files updated.

When a previous report has a usable summary, `sanity` writes
`sanity_comparison.tsv` with changes in unavailable and warning counts for
each check. The first run skips comparison silently.

If the previous report is unreadable or has invalid summary rows or counts,
`sanity` warns with the report path and skips only the comparison. It leaves
any older comparison file untouched and writes a fresh report with
`comparison_path` set to `""`. The next run can compare against that report.
Only issues from the current checks affect strict mode.

Preview reruns from that report without writing a rerun manifest or runtime log.

```bash
amalgkit rerun --out_dir ./ --dry_run yes --manifest none
```
