## Overview

`amalgkit rerun` reads `sanity_report.json`, resolves failed pipeline targets, and reruns selected commands.

By default, it saves the rerun plan as a JSON manifest.
For index or quant repairs, repeat any `--quant_backend`, `--oarfish_seq_tech`,
`--oarfish_options` and reference path (`--index_dir`, `--fasta_dir`) overrides used for the original run.

For changes to single-end fragment parameters, invoke `quant --redo yes` with
the intended settings explicitly, then rebuild affected downstream results.
`rerun` does not reconstruct historical common CLI/file overrides from run-info
JSON. It checks surviving quant run-info under the run lock and stops if a repair
would lose or change those settings. This also protects runs whose abundance
table is damaged; if run-info is missing, historical settings cannot be recovered.
See [fragment provenance and re-quantification](./amalgkit-quant#fragment-provenance-and-re-quantification).

## Basic Flow

Run `sanity` first:

```bash
amalgkit sanity --out_dir ./ --all
```

If `rerun` reports an invalid sanity report, it stops before loading metadata,
writing the manifest or runtime log, or running any checks. Regenerate the
report with the original `amalgkit sanity` options, then preview the targets
with `--dry_run yes --manifest none`.

`--dry_run yes` prints the targets without running the selected commands.
By default, it still writes `rerun_manifest.json` and `rerun_runtime.log`.
Add `--manifest none` to preview the targets without writing either file.

```bash
amalgkit rerun --out_dir ./ --dry_run yes --manifest none
```

Execute the rerun:

```bash
amalgkit rerun --out_dir ./
```

## Default Paths

```text
Report:      out_dir/sanity/sanity_report.json
Manifest:    out_dir/sanity/rerun_manifest.json
Runtime log: out_dir/sanity/rerun_runtime.log
```

`--metadata report` is the default. It uses the metadata path recorded in the sanity report and is usually the safest choice.

## Target Selection

Without `--check`, `rerun` uses the recognized checks in the report summary.
If there are none, it considers all supported checks. An explicit `--check`
list overrides this default. Unknown names are rejected even when the list
includes `all`.

Supported targets:

- `getfastq`
- `index`
- `quant`
- `merge`
- `busco`
- `finalize`
- `all`

Rerun selected target families:

```bash
amalgkit rerun --out_dir ./ --check getfastq,quant
```

Use `--run` to limit `getfastq` and `quant` to specific runs.

```bash
amalgkit rerun \
    --out_dir ./ \
    --check getfastq,quant \
    --run SRR000001,SRR000002
```

Use `--species` to filter both run and species targets by scientific name.

```bash
amalgkit rerun \
    --out_dir ./ \
    --check merge,busco,finalize \
    --species "Homo sapiens"
```

Use `--include_warnings yes` to include stale outputs and missing global summary PDFs.

```bash
amalgkit rerun --out_dir ./ --include_warnings yes
```

`orphan_output` warnings call for manual review or cleanup. They never select a
target, even if its ID matches the current metadata or a `--run` or `--species`
filter. A separate error or another warning can still select the same target.

## Manifest Control

Write the default manifest:

```bash
amalgkit rerun --out_dir ./ --manifest inferred
```

Write to an explicit path:

```bash
amalgkit rerun --out_dir ./ --manifest ./rerun_manifest.json
```

The runtime log stays in the resolved workspace's `sanity/` directory even
when you choose a different directory for the manifest. The JSON records
`runtime_log_path`. Only the log contains the start time, so repeating the
same plan produces the same JSON.

When the manifest is enabled, `rerun` checks both paths before writing either
file or dispatching a check, even with `--dry_run yes`.

- The manifest and log must be distinct from each other and from the selected
  report and metadata, including through hard links. For new files, avoid
  names that differ only in case or Unicode normalization. Neither file can
  serve as a directory for the other.
- Use real directories for `sanity/` and the manifest's parent. Neither
  directory nor either output file may be a symbolic link.
- Existing outputs must be regular files. Each is replaced atomically,
  leaving other hard links to its old contents unchanged.

Use `--manifest none` on its own to run the selected commands without writing
the manifest or runtime log.

```bash
amalgkit rerun --out_dir ./ --manifest none
```

## Operational Notes

- `--redo yes` is the default so broken outputs can be overwritten.
- After an interrupted `merge` or `finalize` rerun, recovery stops if it finds
  an unexpected file or directory before installation (`prepared`). Stop other
  writers and inspect the reported target and backup paths. Move the unexpected
  item to a safe location outside the output directory and retry. Leave the
  backup and journal in place.
- `--download_dir` and `--download_lock_dir` are shared with download-heavy targets.
- Use `--dry_run yes` before large cluster reruns.
- Report targets are intersected with the current metadata before execution, so
  runs or species removed since the report was generated are skipped.
- Supply the original `--lineage` and any `--tool` or `--tool_args` overrides when rerunning species BUSCO tables. A summary-only repair reads existing tables.
- BUSCO repairs are staged and replace the existing BUSCO directory only after
  all requested species work and the summary plot complete.
