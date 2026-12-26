## Overview

`amalgkit select` applies `select_rules.tsv` to metadata and marks rows for downstream analysis.

It updates fields such as:

- `sample_group`
- `exclusion`
- `is_qualified`
- `is_sampled`

Current releases use one TSV rule file. The former config-directory workflow has been removed.

For GSA inputs, read-count checks can be deferred until getfastq measures the
original FASTQs. See [GSA native inputs](./GSA-native-inputs) for the measured
metadata snapshot and downstream handoff.

## Basic Use

Create a starter rule file, review and edit it for your biological groups, then run `select`:

```bash
amalgkit dataset --rule_set base --out_dir ./ --overwrite yes
amalgkit select --out_dir ./
```

With an explicit rule path:

```bash
amalgkit select \
    --out_dir ./ \
    --metadata ./metadata/metadata.tsv \
    --select_rules_tsv ./select_rules.tsv
```

If `--select_rules_tsv inferred` is used, AMALGKIT reads:

```text
out_dir/select_rules.tsv
```

Selection thresholds and `sampling_strategy` are configured by `parameter`
rows in the TSV, not by similarly named CLI flags. The CLI exposes
`--random_seed`, which takes precedence over the `random_seed` parameter in
`select_rules.tsv`. When neither is supplied, the effective seed is 0; an
explicit `--random_seed 0` overrides a nonzero rule-file seed.
Before 0.16.94, the CLI default shadowed rule-file seeds; a nonzero rule-file
seed now takes effect on rerun. Check the saved `sampling_seed` when comparing
selections across versions.
No environment variable overrides these selection parameters.

## Rule Stages

`select_rules.tsv` uses stage rows to describe selection behavior:

| Stage | Role |
| --- | --- |
| `parameter` | set values such as `min_nspots`, `max_sample`, `sample_group`, and `sampling_strategy` |
| `aggregate` | append sparse metadata fields into a target field |
| `normalize` | assign normalized values such as `sample_group` from matching metadata text |
| `exclude` | set `exclusion` for unwanted library types, keywords, or other patterns |
| `control` | keep control-like samples within a project/group scope |
| `filter` | apply numeric or missing-value filters |
| `dedup` | remove redundant records such as repeated BioSample entries |
| `validate` | collect rule-validation hints |

The default deduplication key is `(bioproject, biosample)`, retaining the run with the highest `total_spots`. This does not establish donor independence or remove cross-project duplicates. For downstream tau weighting, see [Tau and replicate aggregation](Tau-and-replicate-aggregation.md).

Available bundled rule sets are `base`, `test`, `plantae`, and `vertebrate`.

All four currently default to `sample_group=flower,leaf,root`. For liver or other
non-plant groups, edit the `parameter` row with `parameter_name=sample_group`
and review normalization/exclusion rules before selection. An incompatible
group allowlist can leave zero rows. Omit that parameter row to keep all
reviewed groups. The `yeast` dataset has separate rules without this allowlist
or plant normalization; see [Tutorial 1](https://github.com/kfuku52/amalgkit/wiki/Tutorial-1).

```bash
amalgkit dataset --list
amalgkit dataset --rule_set plantae --out_dir ./ --overwrite yes
```

## Species-Wise Batch Mode

For large species lists, `select` can operate on per-species metadata written by `metadata --species_tsv`.

```bash
amalgkit metadata \
    --out_dir ./work \
    --species_tsv ./work/species.tsv \
    --entrez_email example@email.com
amalgkit select \
    --out_dir ./work/batch \
    --species_tsv ./work/species.tsv \
    --metadata_specieswise_dir ./work/metadata_specieswise \
    --select_rules_tsv ./work/select_rules.tsv
```

`--species_tsv` must contain a `scientific_name` column. Blank names are ignored.
If no names remain, `select` stops before creating or replacing batch outputs.
In both the species list and per-species metadata, rows cannot have more fields
than the header, and the headers `scientific_name`, `species_token`, and `run` cannot repeat.

Useful batch options:

| Option | Default |
| --- | --- |
| `--metadata_specieswise_dir` | `dirname(out_dir)/metadata_specieswise` |
| `--summary_tsv` | `out_dir/select_summary.tsv` |
| `--queue_tsv` | `out_dir/select_queue.tsv` |
| `--manifest_tsv` | `out_dir/external_manifest.tsv` |
| `--batch_label` | `basename(out_dir)` |

Sampling is reproducible. Use `--random_seed INT` (default `0`) to control
tie-breaking and the `random` strategy. The selected metadata records the
effective values in `sampling_strategy` and `sampling_seed`.

Batch mode writes:

- `normalization_summary.tsv`
- `select_summary.tsv`
- `select_queue.tsv`
- `external_manifest.tsv`
- manifest sidecars for `all_tissues_ge30`, `all_tissues_ge3`, `all_tissues_ge1`, and `any_tissues_ge1`

Before processing any species, `select` checks that these eight files have distinct
paths and that none doubles as a directory or aliases `--species_tsv`,
`--select_rules_tsv`, or per-species metadata files. This includes hard links.
Existing regular files can be replaced. Symbolic-link destinations are rejected.

Follow the species workspace paths in `external_manifest.tsv` for `getfastq`
and later commands. The metadata inputs and root rules above are explicit:
batch output under `work/batch` does not imply `work/batch/select_rules.tsv` exists.

## Main Outputs

For regular mode:

- updated metadata under `metadata/`

For batch mode:

- summary, queue, and manifest TSVs under `--out_dir`
- species-specific selected metadata in batch workspaces

Downstream processing honors populated selection columns: rows with
`exclusion != no` or `is_sampled != yes` are skipped. As in `quant`, `merge`
retains compatibility with metadata whose `is_sampled` column is absent or
entirely blank. If any sampling flag is populated, only `yes` rows enter the
merged matrices; flags ignore case and surrounding whitespace, and invalid
nonempty values are rejected.

In regular inferred-metadata mode, the first run creates
`metadata/metadata_original.tsv`; later runs preserve and reload that baseline.
Aggregate rules deduplicate semicolon-separated values, so rerunning `select`
does not repeatedly append the same text.

When updating `metadata/`, `select` preserves unrelated symbolic links,
including links to directories and missing targets. If `metadata.tsv`,
`metadata_original.tsv`, `pivot_qualified.tsv`, or `pivot_selected.tsv` is a
symbolic link, `select` stops before replacing the directory.

## Next Steps

```bash
amalgkit getfastq --out_dir ./
amalgkit quant --out_dir ./ --build_index yes
```
