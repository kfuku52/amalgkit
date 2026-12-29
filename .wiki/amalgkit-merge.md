## Overview

`amalgkit merge` consolidates per-run `quant` outputs into per-species abundance tables.

The merged tables are the standard input for:

- `amalgkit cstmm`
- `amalgkit wsfilter`
- `amalgkit csfilter`
- `amalgkit finalize`

`merge` is Python-only in current releases.

For GSA inputs, read-count checks can be deferred until getfastq measures the
original FASTQs. See [GSA native inputs](./GSA-native-inputs) for the measured
metadata snapshot and downstream handoff.

## Compressed matrices for external workflows

`amalgkit merge --out_dir ./work --gzip-matrices` writes the three species
matrices directly as `*_eff_length.tsv.gz`, `*_est_counts.tsv.gz`, and
`*_tpm.tsv.gz` under `work/merge_gzip_matrices/<species>/`. The quantification
model and metadata stay plain. A successful run replaces that export as a
unit. Failure leaves the previous export intact. The normal `merge/` directory
remains available to downstream AMALGKIT commands. Use the default mode to
populate it. The direct export cannot be combined with `--gzip` (a separate
snapshot containing both formats) or `--log_file`.

## Basic Use

By default, `merge` uses [inferred metadata](./Metadata-and-normalization#which-metadata-is-read).

```bash
amalgkit merge --out_dir ./
```

Use an explicit metadata table:

```bash
amalgkit merge \
    --out_dir ./ \
    --metadata ./metadata/metadata.tsv
```

## Inputs

`merge` expects:

- selected metadata
- completed `quant` outputs for selected runs

Rows with `exclusion != no` are ignored. Populated `is_sampled` flags also
restrict merged matrices to `yes` rows, including when old quant outputs remain
after reselection. See [selection flags](amalgkit-select#main-outputs) for
legacy metadata with absent or blank sampling flags.
This selection check was fixed in 0.16.94. If an earlier merge included
unselected runs, rerun `merge` and the affected downstream stages; upgrading
does not rewrite existing results.

The header of `quant/<run>/<run>_abundance.tsv` must contain `target_id`,
`length`, `eff_length`, `est_counts` and `tpm` exactly once each.
Labelled extra columns are ignored, including `est_counts.1` and repeated
`note` columns.

For each input, `merge` checks one record (the full TSV header), then makes
one pass over the data to read and validate the five selected columns.
If the read fails, use the run and path in the error to inspect the original
TSV as plain text with tabs visible.

- `duplicate column names` means a required name appears more than once.
  Look for quoted copies such as `est_counts` and `"est_counts"`.
- `more fields than its header` means a data row has an extra field with no
  matching header column. Look for a stray tab, including one at the end
  of a row, or an unlabelled index at the start.

Regenerate the affected table with a matching header before retrying.

As in `quant` and `sanity`, tables need data rows, unique nonempty `target_id`
values and finite nonnegative reference lengths, effective lengths, counts and
TPM. Each selected run also needs valid quant run-info JSON with a mapping
percentage from 0 to 100.

If an abundance table or run-info file fails validation, `merge` stops and
leaves the previous merge directory in place.
If rollback fails while replacing `merge/`, keep the directory named in
`Previous output preserved for recovery at`. It may be the only copy of the
previous results. Check its contents and any existing `merge/` directory
before restoring the results or retrying.

A duplicate `run` header or an implicit index in an optional
`getfastq_stats.tsv` or `fastp_stats.tsv` file triggers a warning.
`merge` skips that file and keeps the run's valid abundance data.

For confirmed older **kallisto** outputs that have no run-info JSON, pass
`--legacy_kallisto_run_info`. This records `backend=kallisto` and
`length_model=effective` for those runs. The option does not accept malformed
JSON or relax validation for existing run-info files. Do not use it for Oarfish.

Target identifiers remain text throughout quant, merge, orthology joins and
normalization: `0001`, `1` and `NA` are distinct IDs. Empty cells are missing
identifiers; numeric missing values are still rejected in abundance columns.

## Main Outputs

For each species:

- `merge/<Species>/<Species>_est_counts.tsv`
- `merge/<Species>/<Species>_eff_length.tsv`
- `merge/<Species>/<Species>_tpm.tsv`
- `merge/<Species>/<Species>_quant_model.tsv` (run, backend, and length model)

Each abundance matrix has a first column named `target_id` and one column per
run with available quantification output. Counts can be fractional; effective
lengths are in bases for kallisto. Missing quant files are reported and omitted,
so a successful merge alone does not prove that every intended run is present.
Compare matrix columns with the intended run list and run `amalgkit sanity`.

If `sanity` reports surplus fields, inspect the named matrix with a TSV reader
that treats tabs and newlines inside quoted fields as data. Keep target and
run IDs as text. Compare records with the header and look for a stray tab
or an unlabelled sequential index before `target_id`.

`merge/metadata.tsv` is the metadata handoff to CSTMM or downstream filters.
Oarfish uses `length_model=none`: its effective-length entries are unit
placeholders, and its `tpm` values have no length correction. Preserve the
quant-model sidecar and use `--norm log2p1-cpm` for Oarfish in downstream
filters/finalization. See [metadata and normalization](https://github.com/kfuku52/amalgkit/wiki/Metadata-and-normalization)
for backend-specific scales and CSTMM compatibility. The examples below use
short-read, effective-length inputs.

Summary PDFs are also produced at the merge level, including mapping, library-layout, duplication, insert-size, and expression summary plots.

## Parallel Options

`merge` accepts the shared CPU-budget options:

- `--threads`
- `--internal_jobs`
- `--internal_cpu_budget`

Most users should set only `--threads`.

## Next Steps

For a simple workflow:

```bash
amalgkit finalize --out_dir ./ --batch_effect_alg no
```

For cross-species normalization and filtering:

```bash
amalgkit busco --out_dir ./ --lineage eukaryota_odb12
amalgkit cstmm --out_dir ./ --dir_busco ./busco
amalgkit wsfilter --out_dir ./
amalgkit csfilter --out_dir ./ --metadata ./wsfilter/metadata.tsv --dir_busco ./busco
amalgkit finalize --out_dir ./ --metadata ./csfilter/metadata.tsv
```
