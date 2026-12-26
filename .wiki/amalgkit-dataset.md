## Overview

`amalgkit dataset` extracts bundled datasets, initializes empty workspaces, and exports bundled `select_rules.tsv` rule sets.

Use it before `metadata` and `select` when you want a ready-made workspace or a starting rule file.

## Quick Commands

```bash
amalgkit dataset --list
amalgkit dataset --name init --out_dir ./work
amalgkit dataset --name yeast --out_dir ./demo
amalgkit dataset --rule_set base --out_dir ./work --overwrite yes
```

## Workspace Scaffold

`--name init` creates a workspace or fills gaps in an existing one:

```bash
amalgkit dataset --name init --out_dir ./work
```

Main files and directories:

- `species.tsv`
- `organ_terms.tsv`
- `select_rules.tsv`
- `WORKSPACE_README.md`
- `fasta/`
- `private_fastq/`
- `downloads/`
- `metadata/`
- `metadata_specieswise/`

Use this mode for species-wise metadata collection or private FASTQ projects.

## Bundled Dataset

`--name yeast` extracts a compact tutorial dataset:

```bash
amalgkit dataset --name yeast --out_dir ./test_run
```

It includes:

- small FASTA files for *Saccharomyces cerevisiae* and *Schizosaccharomyces pombe*
- precomputed BUSCO full tables
- a yeast-oriented `select_rules.tsv`
- standard workspace directories

## Rule Sets

Used alone, `--rule_set` writes only `select_rules.tsv`:

```bash
amalgkit dataset --rule_set plantae --out_dir ./plant_run --overwrite yes
```

Available rule sets are:

- `base`
- `test`
- `plantae`
- `vertebrate`

These are editable starting points, not automatic selectors for every taxon.
Currently all four presets include a `sample_group` parameter of
`flower,leaf,root`. Change that parameter and the normalization/exclusion rules
for other groups (for example, liver). Changing the preset name alone is not
sufficient. The separate yeast dataset supplies tutorial-specific rules that
preserve manually reviewed groups.

Run `amalgkit dataset --list` to show available datasets and rule sets in the installed version.

## Output Behavior

By default (`--overwrite no`), repeating `--name init` fills in missing files
and preserves edited templates and `select_rules.tsv`. It needs `base` only
when writing the rules. Repeating `--name yeast` also skips existing regular files.

An explicit `--rule_set` overrides the default preset or the dataset's own
rules. If `select_rules.tsv` already exists and overwrite is off, the command
prints `Output select rules already exists` and exits successfully before
initialization or extraction. Omit `--rule_set` to fill gaps while keeping
your rules.

Back up edits before using `--overwrite yes`. It applies to every requested
file, including the templates with `--name init`. To replace just the rules,
use `--rule_set` without `--name`.

If a destination is rejected, check the reported path. `dataset` refuses a
file or symbolic link as `--out_dir`. A directory or symbolic link at any
planned file path stops the command before it copies or replaces any files,
even with overwrite enabled. `init` also reads any required preset before
writing templates.

Each file is replaced atomically. A failed write preserves that file's previous
contents, but earlier changes and newly created directories can remain.
Avoid concurrent writes and inspect the workspace before retrying.

## Next Steps

After `--name init`:

Fill `work/species.tsv` and review `work/select_rules.tsv` first. Both are templates.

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

Continue from each species workspace listed in `work/batch/external_manifest.tsv`.
Species-wise retrieval does not create `work/metadata/metadata.tsv`, and
selection into `work/batch` does not infer rules from its parent directory.

After `--rule_set base`:

```bash
amalgkit metadata \
    --out_dir ./work \
    --entrez_email example@email.com \
    --search_string '("type rnaseq"[Filter])'
amalgkit select --out_dir ./work
```

After `--name yeast`, continue with [Tutorial 1](https://github.com/kfuku52/amalgkit/wiki/Tutorial-1).
