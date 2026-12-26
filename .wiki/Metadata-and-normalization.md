# Metadata, abundance models, and batch selection

This page describes the current default-branch CLI. Use matching counts and
metadata throughout a workflow; a metadata path is part of the analysis input.

## Which metadata is read?

An explicit `--metadata PATH` selects that file even when a measured GSA
snapshot exists.

| Command | With `--metadata inferred` |
| --- | --- |
| `getfastq` (without `--id` or `--id_list`) | `out_dir/metadata/metadata.tsv` |
| `quant`, `merge` | A verified [GSA snapshot](./GSA-native-inputs#unknown-read-counts-and-selection) at `out_dir/getfastq/metadata.tsv` takes precedence over the source table at `out_dir/metadata/metadata.tsv` |
| `cstmm` | `dir_count/metadata.tsv`, normally `out_dir/merge/metadata.tsv` |
| `wsfilter`, `csfilter`, `finalize` | Last successful filter recorded in `out_dir/filter_metadata_state.json`; otherwise the selected input directory's `metadata.tsv` |

With inferred metadata, `quant` and `merge` read the source table if
`out_dir/getfastq/gsa_metadata_state.json` is absent or the source fingerprint
has changed. If the fingerprint matches, a missing, altered or malformed
snapshot stops the command. Even with an explicit path, both commands stop
if GSA selection is still pending for any eligible run.

AMALGKIT rejects duplicate `run`, `scientific_name` or `species_token` headers
in metadata TSVs, species lists and measured GSA snapshots. Remove extra
fields, including trailing tabs that make rows wider than the header.
Keep IDs as text so `0001`, `1` and `NA` stay distinct.

For filters and finalization, `--input_dir inferred` chooses `out_dir/cstmm`
if present, otherwise `out_dir/merge`. When the state file is absent or invalid,
existing `csfilter/metadata.tsv` takes precedence over `wsfilter/metadata.tsv`,
with a compatibility warning. Modification times do not determine the order.
If no prior filter metadata exists, AMALGKIT uses the selected input directory's
metadata; an invalid state still produces a warning. Review that warning before
continuing or specify the intended metadata explicitly.

To start from a particular stage, specify **both** paths; changing only
`--input_dir` does not disable prior filter metadata inference:

```bash
amalgkit wsfilter --out_dir ./ --input_dir ./cstmm --metadata ./cstmm/metadata.tsv
```

For raw merged counts instead, use `--input_dir ./merge --metadata ./merge/metadata.tsv`.
The resulting filter metadata retains the normalization information needed by
the next filter and `finalize`.

`integrate` does not replace the default metadata file. Explicitly pass its
output to `getfastq`, `quant`, and `merge`; see the
[private FASTQ workflow](https://github.com/kfuku52/amalgkit/wiki/amalgkit-integrate).
After `merge`, continue with `merge/metadata.tsv`, then `cstmm/metadata.tsv` or
its filtered descendants.

## Counts, lengths, and normalization

Single-end kallisto fragment means/SDs and their sources are described in
[quant](./amalgkit-quant#single-end-fragment-lengths). `nominal_length` and
`nominal_sdev` originate from SRA experiment `LIBRARY_LAYOUT/PAIRED` attributes:
submitted expected insert statistics, not FASTQ read lengths or verified run-level
measurements. XML imports preserve their origin in `nominal_length_source` and
`nominal_length_source_detail`. Selection retains `mean_insert_size` separately
instead of concatenating different numeric values. Private/GSA read and spot
statistics do not fill fragment parameters.
Conflicting or similarly named SAMPLE fragment attributes are retained under
`sample_attribute_*` during XML import, without changing the EXPERIMENT values.

For measured or deliberately specified run-level values, use
`fragment_length_mean`, `fragment_length_sd`, `fragment_length_source`, and
`fragment_length_source_detail`. These columns survive metadata reordering and
downstream handoffs. Quant records the resolved values and any 200/20 assumptions
in each run-info JSON; changing input metadata does not rewrite historical results.

| Quantification model | `abundance.tsv` / merged table meaning | Downstream normalization |
| --- | --- | --- |
| kallisto, `length_model=effective` | Estimated counts, effective lengths, length-normalized TPM | FPKM or TPM with raw `merge` counts; FPKM or CPM with CSTMM counts |
| oarfish, `length_model=none` | Estimated counts; `length` is the reference annotation length, `eff_length` is a unit placeholder; `tpm` is count abundance per million, without length correction | Use `--norm log2p1-cpm` with CSTMM counts; use `*-cpm` for raw `merge` counts as well |

Oarfish's unit effective length does **not** make FPKM biologically defined.
AMALGKIT rejects FPKM for this model. The adapter preserves a supplied `tpm`
column after validation; otherwise it computes `count / sum(count) * 1e6`.
Do not interpret that column as kallisto's length-normalized TPM.

`merge/<Species>/<Species>_quant_model.tsv` records each run's backend and length
model, and `cstmm` copies it forward. Keep these sidecars with the tables.
Legacy inputs without a sidecar are treated as effective-length data; that
compatibility behavior is not appropriate for Oarfish data.

The default `--norm` for all three downstream commands is `log2p1-fpkm`.
For a long-read workflow after `merge`, explicitly use:

```bash
amalgkit cstmm --out_dir ./ --dir_busco ./busco
amalgkit wsfilter --out_dir ./ --metadata ./cstmm/metadata.tsv --norm log2p1-cpm
amalgkit csfilter --out_dir ./ --metadata ./wsfilter/metadata.tsv --dir_busco ./busco --norm log2p1-cpm
amalgkit finalize --out_dir ./ --metadata ./csfilter/metadata.tsv --batch_effect_alg no --norm log2p1-cpm
```

`*-none` uses estimated counts (already divided by TMM factors after CSTMM),
with only the requested log transformation. It does not remove sequencing-depth
differences. `*-cpm` divides by the original library size and multiplies by one
million. For CSTMM counts this is TMM-CPM: `1e6 * raw_count / (L * factor)`.
`log2p1-cpm` means `log2(CPM + 1)`, not edgeR logCPM with its library-scaled
prior count. Neither transformation guarantees comparability across protocols.

For 3′ tag libraries designed to count a tag per molecule, compare a
count-based normalization such as `--norm log2p1-cpm` with length
normalization on suitable controls. In the
[short-read spike-in comparison](https://github.com/kfuku52/amalgkit/blob/master/benchmarks/results/2026-11-11/README.md#3-prime-tag-sequencing-and-length-correction),
relative ERCC counts were closer to the known mixture than length-corrected
TPM in two QuantSeq REV batches from the same study. This comparison does
not validate endogenous transcript or isoform abundance.

CSTMM and TPM cannot be combined: dividing by each corrected library's column
sum would cancel the TMM factor. For the same reason, FPKM or CPM from CSTMM counts
requires the **original** `tmm_library_size` in `cstmm/metadata.tsv` or a filtered
descendant. AMALGKIT rejects missing or invalid library sizes instead of
recomputing them from corrected counts. See
[CSTMM normalization metadata](https://github.com/kfuku52/amalgkit/wiki/amalgkit-cstmm#normalization-metadata).

## What does `--batch` select?

| Commands | One-based `--batch N` unit |
| --- | --- |
| `getfastq`, `quant` | Nth run after `is_sampled=yes` filtering, in metadata table order |
| `wsfilter`, `csfilter`, `finalize` | Nth nonempty scientific name in sorted unique order; all its metadata rows are selected before downstream exclusions |

Species batch jobs are not equivalent to one joint cross-species analysis.
In particular, splitting `csfilter` by species removes its cross-species context.
Do not run concurrent filter/finalize batch jobs into the same output directory:
their published metadata and output directories are shared. Prefer internal
parallelism with `--threads`, or separate output directories and explicit input
paths for independent analyses. See
[Parallel processing](https://github.com/kfuku52/amalgkit/wiki/Parallel-processing).

Tau aggregation requires explicit replicate identities when using BioSample or donor weights. See [Tau and replicate aggregation](Tau-and-replicate-aggregation.md) for the `donor` metadata contract, project weighting, missing groups, and the distinction between linear tau inputs and transformed-scale mean tables.

## Batch correction contract

See [batch correction models and diagnostics](Batch-correction-models) for the
whole-species skip policy, protected-design encoding, model scales, and schema 2
outputs. Normalization and downstream aggregation retain their own definitions.
