## Overview

`amalgkit quant` estimates transcript abundance from `getfastq` outputs.

Supported backends:

| Backend | Use |
| --- | --- |
| `--quant_backend auto` | choose from metadata |
| `--quant_backend kallisto` | short-read RNA-seq |
| `--quant_backend oarfish` | long-read RNA-seq |

For GSA inputs, read-count checks can be deferred until getfastq measures the
original FASTQs. See [GSA native inputs](./GSA-native-inputs) for the measured
metadata snapshot and downstream handoff.

## Basic Use

Auto-select the backend using already prepared indices:

```bash
amalgkit quant --out_dir ./ --threads 8
```

`--threads` sets the total CPU budget. `quant` divides it among the eligible
runs after filtering metadata. A single run receives the full budget, up to
`--internal_cpu_budget`.

Build missing indices from FASTA files:

```bash
amalgkit quant \
    --out_dir ./ \
    --fasta_dir ./fasta \
    --build_index yes
```

Use an existing index directory:

```bash
amalgkit quant --out_dir ./ --index_dir ./index
```

Workflow integrations that have just validated the compressed FASTQ bytes can
pass a private, current-invocation receipt through `--verified_fastq_proof`.
AMALGKIT verifies the file identities before using the supplied digests and
rejects input changes. Use this option only with a receipt from the trusted
workflow that verified these files on the execution node. Ordinary CLI runs
calculate their own SHA-256 digests.

Force long-read quantification:

```bash
amalgkit quant \
    --out_dir ./ \
    --quant_backend oarfish \
    --oarfish_seq_tech ont-cdna
```

## Reference FASTA and Indices

When `--build_index yes` is set, AMALGKIT expects one reference transcriptome FASTA per species under `--fasta_dir`.

`--build_index` defaults to `no`; `quant` does not download reference FASTAs.
Use `--build_index yes` for a new workspace after supplying the references, or
provide existing indices compatible with the chosen backend. Automatic backend
selection also requires Oarfish when metadata identifies a long-read run.

If metadata contains `Mus musculus`, use a FASTA stem matching `Mus_musculus`,
for example `Mus_musculus.fa.gz`. The legacy stem
`Mus_musculus_for_kallisto_index` is also accepted. Extra assembly/version suffixes
are not matched: rename downloaded references to the species stem and retain
release/accession information separately. Keep only one matching reference per
species.

Accepted FASTA suffixes include:

- `.fa`
- `.fasta`
- `.fa.gz`
- `.fasta.gz`

Generated index suffixes depend on the selected backend:

- kallisto: `.idx`
- oarfish rammap: `.mmi`

Shared index-build locks prevent concurrent batch jobs from building the same species/backend index. Tune waiting with:

- `--index_lock_poll`
- `--index_lock_timeout`

## Backend Options

| Option | Use |
| --- | --- |
| `--kallisto_options` | extra shell-style options passed to `kallisto quant` |
| `--oarfish_options` | extra shell-style options passed to `oarfish` |
| `--oarfish_seq_tech` | long-read sequencing technology preset |
| `--clean_fastq yes/no` | remove processed FASTQ files after successful quantification |

`--oarfish_seq_tech auto` infers ONT/PacBio subtype from metadata when possible.

Extra backend options cannot override AMALGKIT-managed inputs, output paths,
indices, thread counts, layouts, or sequencing-technology flags.

Set `--kallisto_options="--rf-stranded"` only when the protocol establishes
that the first read is antisense to the transcript. Leave `--bias` off unless
you have validated it on comparable libraries. On four pure ERCC libraries
from two SEQC sites, it increased concentration and fold-change error in the
[short-read benchmark](https://github.com/kfuku52/amalgkit/blob/master/benchmarks/results/2026-11-11/README.md#short-read-ercc-controls).

### Compare placement models for ONT direct RNA

Oarfish 0.11.0 supports a [truncation model](https://combine-lab.github.io/oarfish/guides/models/)
that uses where reads land on candidate transcripts. On the two public direct
RNA SIRV mixes, it gave closer estimates of the known isoform concentrations
than the default score-only model and the logistic coverage model. The
[benchmark and inputs](https://github.com/kfuku52/amalgkit/blob/master/benchmarks/results/2026-11-11/README.md)
include an independent comparison on three SG-NEx mixed libraries and two
simulations where the default model gave lower mean log error. Compare on
representative libraries before choosing the model for a new protocol.

To try it on an ONT direct RNA workspace with a reference FASTA and processed
FASTQs, use a separate output workspace for each model:

```bash
amalgkit quant --out_dir ./work \
    --quant_backend oarfish --oarfish_seq_tech ont-drna \
    --build_index yes --clean_fastq no \
    --oarfish_options="--coverage-model truncation"
```

Keep the reads, reference and all other options identical for the comparison.
This option changes estimated counts. AMALGKIT records it in the run info and
requires `--redo yes` to replace results made with other options in the same
workspace.

### Compare Oarfish mapping speed and accuracy

With Oarfish 0.11.0 or newer, `--oarfish_options` can select the optional
[Spearfish mapper](https://combine-lab.github.io/spearfish/guide/quantification/).
Supply the same species FASTA as for index building:

```bash
amalgkit quant --out_dir ./work \
    --quant_backend oarfish --oarfish_seq_tech ont-drna \
    --clean_fastq no --oarfish_options="--mapper spearfish --coverage-model truncation"
```

If a matching `.sfi` is present in `--index_dir` (default `out_dir/index`),
AMALGKIT uses it. Otherwise Oarfish builds the index in memory from the
species FASTA. For example, with the standalone Spearfish tool installed:

```bash
mkdir -p ./work/index
spearfish index ./work/fasta/Test_species.fa.gz -o ./work/index/Test_species.sfi
```

Use a stem matching the species, with no sequencing preset suffix. AMALGKIT
checks the content of whichever reference is used before reusing quantification.
It does not generate `.sfi` files with `--build_index`. Additional `--annotated`
and `--novel` references cannot be passed through in Spearfish mode.

On the mixed SG-NEx direct RNA benchmark, Spearfish was faster and had higher
SIRV concentration error than rammap with the same truncation model. It used
more RAM when building from FASTA and substantially less with a prebuilt
index. Compare both mappers on representative libraries when choosing a method.

## Single-end fragment lengths

For single-end kallisto, supply the mean and standard deviation (SD) of the
sequenced **insert/fragment**, in bp. Read length, `spot_length`, summed mate
lengths and a fastp insert-size peak are not estimates of this mean/SD pair.
Instrument measurements should describe the insert after accounting for adapters.
The [kallisto manual](https://pachterlab.github.io/kallisto/manual) requires both
parameters in single-end mode; its 200/20 example is not a universal measurement.
In the same SEQC benchmark, parameters estimated from the original pairs
improved concentration estimates when quantifying with only the first mate.
This comparison does not estimate fragment lengths from single-end reads.

| Option | Default | Meaning |
| --- | --- | --- |
| `--fragment_length_file` | `None` | Run-specific TSV; highest priority |
| `--fragment_length_mean` | `None` | Common mean in bp; requires common SD |
| `--fragment_length_sd` | `None` | Common SD in bp; requires common mean |
| `--fragment_length_policy` | `assume` | `assume` warns and fills missing components; `error` stops |

Sources are selected as a pair in this order:

1. A row in `--fragment_length_file`.
2. Run-specific metadata `fragment_length_mean` / `fragment_length_sd`.
3. The common CLI mean/SD pair.
4. Metadata `nominal_length` / `nominal_sdev`, or a separate `mean_insert_size`
   candidate when nominal length is absent.

After selecting a source, `assume` fills only missing mean with **200 bp** and
missing SD with **20 bp**. For example, mean 150 with missing SD becomes 150/20;
mean 350 with missing SD becomes 350/20. Known values below 200 and independent
SD values are preserved. Every supplemented run emits a warning naming the
assumption. The SD is never silently calculated as 10% of the mean. Use `error`
when assumptions are unacceptable. These defaults are assumptions, not measured
values or a claim of accurate quantification; assess sensitivity when using them.

Non-numeric values, infinities, zero/negative values, ranges and conflicting
values are errors, not missing-data fallbacks. Blank metadata cells are missing.
For an SRA experiment record with no submitted nominal mean or alternative insert
mean, a zero nominal SD is an archive placeholder. The selected fragment-length
policy applies to that missing pair, and explicit run-specific zero values
remain invalid.
SRA nominal fields describe a submitted **expected paired-library insert size**
and its SD, not a verified run-level measurement. `mean_insert_size` remains
separate: disagreement with `nominal_length` requires an explicit override;
its mean cannot borrow an unassociated `nominal_sdev`.
During XML import, SAMPLE attributes named `nominal_length`, `nominal_sdev` or
`fragment_length_*` are kept as `sample_attribute_*` fields for review. They do
not overwrite EXPERIMENT library statistics or become run-specific overrides.
`getfastq` preserves raw fragment fields so invalid text cannot turn into a
missing-value assumption during read-statistic initialization.

Common values for runs without explicit fragment metadata:

```bash
amalgkit quant --out_dir ./ --fragment_length_mean 150 --fragment_length_sd 7
```

For mixed libraries, create `fragments.tsv` with literal tab separators:

```tsv
run	fragment_length_mean	fragment_length_sd	source	source_detail
SRR000001	150	7	measured	Library L1; insert assay after adapter subtraction
SRR000002	250	35	user	Library L2; specified from protocol P2
```

```bash
amalgkit quant --out_dir ./ --fragment_length_file fragments.tsv --fragment_length_policy error
```

File rows require both numeric values and nonempty `source` / `source_detail`.
Run IDs must be unique and present in the input metadata; the file may cover a
subset. Validation precedes batch selection so one full file can serve all array
jobs. File values override metadata explicitly; common CLI values do not override
run-specific fragment metadata. For metadata, use `fragment_length_source` and
`fragment_length_source_detail`; an omitted source means `user`. Non-user sources
such as `measured` require a detail explaining the measurement and library.
AMALGKIT records these declarations but does not independently certify them.
Components are not silently assembled from different source pairs.

`--kallisto_options` still rejects `-l`/`-s` and their long forms; use the dedicated
options above. Paired-end kallisto estimates its distribution from paired reads.
Common options are ignored with a warning for paired-end/Oarfish inputs; a file
row specifically targeting either is an error. The actual FASTQ layout governs
this decision, including runs whose metadata says paired but whose input is single.

## Fragment provenance and re-quantification

Each new kallisto `*_run_info.json` contains `amalgkit_fragment_length` schema 1:
actual and metadata layout, selected mean/SD with supplied values and sources,
assumed components, policy, extra kallisto options, executed command and kallisto version. Paired-end
entries identify kallisto estimation without inventing a measured mean/SD.
The abundance TSV schema is unchanged. Keep the run-info files with merged and
normalized results to retain this provenance.

Both backends record `amalgkit_quant_inputs` schema 1 in the run-info JSON.
It lists the Run ID and FASTQ filenames along with file sizes and SHA-256
digests for the FASTQs and reference. Input or reference changes during
quantification abort publication and preserve previous results.

### Run ID conflicts

The metadata `run` must match `amalgkit_quant_inputs.run` exactly as text,
including leading zeros and case. For example, `NA` and `na` are distinct.
Both `sanity` and `merge` reject a mismatch.

With `--redo no` (the default), `quant` checks ownership before tool and index
setup and again under the run lock. If valid provenance names another run,
`quant` stops before replacing outputs or cleaning FASTQs, even when
`<RUN>_abundance.tsv` is missing or damaged.

For `Run 0001: existing quant output belongs to run 1`, `0001` is the requested
run and `1` is the recorded run. Check `--out_dir` and compare the selected
`--metadata` row with `quant/<RUN>/<RUN>_run_info.json`. Keep the JSON intact.
Without valid provenance, `quant` can rebuild damaged output even with
`--redo no`. Correct the workspace path if needed. Back up any results you
want to keep before using `--redo yes`, which applies to all selected runs.

### Reuse and re-quantification

Downstream commands can still read otherwise valid legacy results without
`amalgkit_quant_inputs`. `quant` cannot verify their inputs or reference and
requires `--redo yes` to establish provenance. New fragment parameters,
run-specific fragment metadata or strict policy cannot certify a legacy
single-end fragment model. Updating AMALGKIT does not recalculate results.

Reuse requires matching inputs, reference, backend, input layout, resolved
distribution, fragment provenance and extra options. Changes such as enabling
`--single-overhang` require `--redo yes`. After FASTQ cleanup, every recorded
input needs a safe-removal marker. An unchanged metadata layout retains the
recorded layout correction.

For Oarfish, `quant` also checks the resolved sequencing-technology preset
and extra options in run-info. Changed settings or missing option provenance
require `--redo yes`, even after FASTQ cleanup.

Before re-quantifying, restore any safely removed FASTQs with `getfastq` using
the same extraction and filter settings. Run `quant` with the chosen parameters
and `--redo yes`, then rebuild affected merge and downstream normalization,
filtering and final outputs. An unchanged compatible reference index can be reused.
Changed normalization inputs can affect other runs sharing normalization factors.

The separate `rerun` command defaults to `--redo yes` and cannot recover prior
CLI or file overrides. Under the run lock, it checks surviving run-info for
conflicting backend or fragment settings even when the abundance table is
damaged. If this check fails or run-info is missing, pass the intended
settings to `quant` explicitly.

## Array Jobs

`--batch` processes one run by one-based index after `is_sampled=yes` filtering,
preserving metadata row order (unlike the species batches used by filters):

```bash
amalgkit quant --out_dir ./ --batch 3
```

SLURM example:

```bash
#!/bin/bash
#SBATCH --cpus-per-task=2
#SBATCH --array=1-100

amalgkit quant \
    --out_dir ./ \
    --threads "$SLURM_CPUS_PER_TASK" \
    --batch "$SLURM_ARRAY_TASK_ID"
```

## Main Outputs

Per-run outputs are written under `out_dir/quant/<RUN>/` and include:

- `<RUN>_abundance.tsv`
- `<RUN>_run_info.json`
- backend-specific auxiliary files

`<RUN>_abundance.tsv` is tab-separated, with columns `target_id`, `length`,
`eff_length`, `est_counts`, and `tpm`. Lengths are in bases; estimated counts
can be fractional. IDs are lexical tokens, including `0001` and `NA`.

For kallisto these are effective-length-normalized TPM values. For Oarfish,
`length` is the annotated transcript length, `eff_length=1` is a placeholder,
and `tpm` represents abundance per million without length correction (a supplied
backend `tpm` column is preserved; otherwise it is computed from counts).
Run-info records `length_model=none`, which `merge` propagates to a per-species
quant-model sidecar. Do not apply FPKM to these runs. For CSTMM plus Oarfish,
use `--norm log2p1-cpm` in `wsfilter`, `csfilter`, and `finalize`; TPM is also
incompatible with CSTMM. See [metadata and normalization](https://github.com/kfuku52/amalgkit/wiki/Metadata-and-normalization).

When selection columns are populated, only rows with `exclusion == no` and
`is_sampled == yes` are quantified. A run is complete only after its abundance
table and run-info JSON pass schema, row, finite-number, nonnegative-value, and
pseudoalignment-range checks. `--redo yes` builds in a staging directory and
replaces an existing valid result only after the new result validates.

With the default `--clean_fastq yes`, owned FASTQ entries are replaced by
`.safely_removed` markers after successful quantification. For private gzip
inputs linked by `getfastq`, only those managed links are retired; source files
are never removed. Cleanup failures restore the links/files and prior markers.
If restoration itself fails, the error names the preserved recovery directory.

## Next Steps

```bash
amalgkit merge --out_dir ./
amalgkit sanity --out_dir ./ --check quant
```
