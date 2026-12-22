## Overview

`amalgkit getfastq` turns selected metadata rows into processed FASTQ files. For SRA data, it downloads SRA objects and extracts FASTQ with `fasterq-dump`. For public GSA, it downloads FASTQ directly. For private data prepared by `integrate`, it stages local FASTQ files into the same workflow.

Private metadata flags are case-insensitive and ignore surrounding whitespace
(`yes`, `YES`, and ` Yes ` are equivalent). Relative private FASTQ paths are
resolved against the current working directory. Single-end input uses only
`read1_path`; `read2_path` is ignored. Paired-end input requires both paths.
Missing or non-file required inputs are rejected before staging any mate.


Startup checks require SeqKit. SRA and private-input runs also require
`fasterq-dump` from `sra-tools >= 3`; GSA-only runs do not. Fastp is required unless `--fastp no` is used. See
[installation and dependencies](https://github.com/kfuku52/amalgkit/wiki/Installation-and-dependencies).
After `integrate`, pass its generated output path explicitly with `--metadata`.

Optional processing includes:

- `fastp`
- MMseqs2 rRNA filtering
- MMseqs2 contaminant filtering

See [GSA native inputs](./GSA-native-inputs) for accession discovery, measured
metadata, selection, original FASTQ caching, and resume.

## Inputs

`getfastq` can start from:

- metadata from `metadata`, `integrate`, or `select`
- one BioProject, BioSample, or run accession through `--id`
- a file of accessions through `--id_list`

Use inferred metadata:

```bash
amalgkit getfastq --out_dir ./
```

Use an explicit metadata table:

```bash
amalgkit getfastq --out_dir ./ --metadata ./metadata/metadata.tsv
```

Generate FASTQ files for one accession:

```bash
amalgkit getfastq --out_dir ./ --id DRR461654
```

## Download Providers

By default, public downloads try enabled providers and continue to the next provider when one is unavailable or throttled.

| Provider | Option |
| --- | --- |
| NCBI cloud objects | `--ncbi yes` |
| AWS | `--aws yes` |
| GCP | `--gcp yes` |
| ENA | `--ena yes` |
| DDBJ for DRA accessions | `--ddbj yes` |
| Public GSA FASTQ | selected automatically by GSA metadata or GSA accession |

Provider concurrency caps use `--download_lock_dir`, which defaults to `out_dir/downloads/locks`.

| Provider cap | Meaning |
| --- | --- |
| `--ncbi_download_max_concurrency` | cap concurrent NCBI downloads across processes |
| `--aws_download_max_concurrency` | cap concurrent AWS downloads across processes |
| `--gcp_download_max_concurrency` | cap concurrent GCP downloads across processes |
| `--ena_download_max_concurrency` | cap concurrent ENA downloads across processes |
| `--ddbj_download_max_concurrency` | cap concurrent DDBJ downloads across processes |
| `--gsa_download_max_concurrency` | cap concurrent GSA downloads across processes (default 2) |

Set a cap to `0` or `auto` to disable throttling.

Provider-slot waits are bounded by `--sra_download_wait_timeout_seconds` (default 86,400 seconds),
and each transfer is bounded by `--sra_download_transfer_timeout_seconds` (default 21,600 seconds).
Downloaded files must be non-empty. Transfer, TLS, HTTP, or malformed-provider failures move on to the
next enabled source instead of aborting the entire fallback chain. ENA locations are taken from its
official filereport fields; AMALGKIT does not synthesize an `.sra` URL.

The default `--read_source_format auto` selects an advertised full-quality
SRA archive when available. If no SRA archive is advertised, AMALGKIT can
select ENA's original FASTQ. Use `--read_source_format fastq` to request
original FASTQ first, or `--read_source_format sra` to request an archive.
`--allow_read_format_fallback` defaults to `no`. With `--read_source_format auto`,
set `--allow_read_format_fallback auto` to use ENA FASTQ when no full-quality
archive is listed or every candidate returns a definitive unavailable response.
In this automatic fallback mode, if no full-quality archive is listed and
AWS is enabled with an empty link, AMALGKIT first checks the public AWS
archive for the SRR, ERR, or DRR accession. Only a confirmed, nonempty
object becomes a candidate. The same transfer failure rules apply to this
candidate.
The ENA accession and layout must match the selected run, and the download must
match the advertised file sizes and MD5 checksums. Timeouts, temporary server
errors and read-processing failures remain errors after their usual retries.
Set this option to `yes` to let a run
switch between original FASTQ and full-quality SRA upon failure, before its
reads have been processed. A format change starts with a fresh download;
it can change stored qualities or extraction details. An existing valid raw
or processed cache remains reusable under its acquisition policy.

Original FASTQ mirrors can share a partial file when their advertised size
and MD5 match. Without both, partial downloads stay with the source that
produced them. Each completed original FASTQ passes the available size and
MD5 checks and gzip integrity validation before publication. A complete staged
transfer is validated locally before contacting a provider again. A corrupt
response can move to another eligible source. This policy does not resubmit
scheduler jobs or skip runs.

For example, prefer original FASTQ and allow a fresh SRA download if needed:

```bash
amalgkit getfastq --metadata /shared/project/metadata.tsv --out_dir ./fetch-work \
  --read_stage prefetch --prefetch_dir /shared/project/raw-reads \
  --read_source_format fastq --allow_read_format_fallback yes
```

### Download and preprocess in separate jobs

Run both jobs against the same reviewed metadata. Give each job its own
`--out_dir` if its working directory is node-local.

```bash
amalgkit getfastq --metadata /shared/project/metadata.tsv --out_dir ./fetch-work \
  --read_stage prefetch --prefetch_dir /shared/project/raw-reads --threads 1
amalgkit getfastq --metadata /shared/project/metadata.tsv --out_dir ./process-work \
  --read_stage process --prefetch_dir /shared/project/raw-reads --threads 4
```

The prefetch stage caches completed public inputs by run and retains
resumable original FASTQ downloads for retry. Private FASTQs continue to come from their metadata paths. The cache
directory is private to the submitting user and must be accessible to both jobs.
For a run with missing or changed cached reads, retry prefetch before processing.
For SRA/ENA, use `--redo yes` on a prefetch restricted to the affected run to reacquire it.
Process mode reuses the cache without downloading the reads and writes the usual
getfastq outputs. The raw cache can serve more than one job and is retained on
completion. The standard combined mode remains `--read_stage all`.


Within the configured GSA transfer limit, getfastq can fetch both mates of a
single run concurrently when one run is using the available download workers.
The paired FASTQs are validated together before they are published. If a
transfer stops, the completed mate and partial transfer remain available for
retry.

## FASTQ Processing

Common options:

| Option | Default | Use |
| --- | --- | --- |
| `--layout single/paired/auto` | `auto` | choose library layout |
| `--treat_identical_paired_as_single yes/no` | `no` | sample up to 2,000 pairs across the FASTQ and remove read2 when at least 99% of the sample is identical |
| `--max_bp` | very large | approximate total target bases across runs; not a strict output cap |
| `--sampling_method` | `contiguous` | limited extraction by contiguous interval or opt-in `random` spot sampling |
| `--sampling_seed` | `0` | nonnegative random spot-sampling seed |
| `--sampling_private yes/no` | `no` | include private FASTQs in the random-sampling budget |
| `--min_read_length` | `25` | minimum read length forwarded through processing |
| `--fastp yes/no` | `yes` | run `fastp` |
| `--remove_sra yes/no` | `yes` | remove downloaded SRA files after extraction |
| `--remove_tmp yes/no` | `yes` | remove temporary files |

Identical-pair conversion is opt-in because it removes read2. For seekable FASTQ files, AMALGKIT
samples 16 distributed windows without scanning every record. Gzip inputs use deterministic reservoir
sampling across the compressed stream. A sampled identity rate of at least 99% triggers conversion;
there is no subsequent full-file identity check.

When input exceeds `--max_bp`, AMALGKIT can run a compensatory two-step extraction for public SRA/GSA data:

1. first-round extraction targets the requested size
2. a second round compensates for reads lost during extraction or filtering

Private inputs use this compensation only with `--sampling_method random --sampling_private yes`.
See [Read sampling and target sequence size](Read-sampling) for statistical interpretation,
paired-end behavior, I/O costs, provenance, and validation limits.

## Restarting an Interrupted Run

With the default `--redo no`, `getfastq` resumes independently for each SRA run. A run is skipped only
when its final FASTQ files, paired-record counts, `getfastq_stats.tsv`, saved processing phase, and an
execution fingerprint covering target size, filters, mate conversion, and relevant run metadata are consistent. Legacy
outputs produced by the same resumable format but interrupted before the state file was written are
fully validated once and then adopted.

Starting with 0.16.74, resume schema 3 includes
`--treat_identical_paired_as_single`. States from schemas 1 and 2 cannot prove
that option's setting and are invalidated; the first run after upgrading may
therefore reprocess FASTQs. Downloaded `.sra` files are retained. Unmarked legacy
outputs are not adopted when mate conversion is requested. Changing this option
on a completed run also triggers reprocessing instead of silently skipping it.

The first-round and complete phases are written atomically to `getfastq_run_state.json` inside each run
directory. An interrupted second round is deliberately restarted for that run because its FASTQ merge
may be partial. Changing a semantic option invalidates only affected run directories; downloaded `.sra`
files and valid outputs for other runs remain available. After every requested run reaches the complete
phase, `getfastq/getfastq_completion.json` records the validated run set for workflow-level checks.

When an ENA or GSA original FASTQ repeatedly disconnects during a resumable
download, getfastq retries with bounded byte ranges. It can shorten a range
after repeated transfer failures and verifies the returned coordinates and
the strong ETag when one has been observed. After a network interruption, a
matching partial range of at least 256 KiB can advance the private resume file.
The next request starts at the first missing byte. It also verifies the provider's
size and checksum when available, along with gzip integrity, before using
the completed file. For SRA metadata with a legacy NCBI AWS bucket link
matching the selected run, getfastq uses the current public HTTPS endpoint
for that accession.

For shared output storage that cannot provide a private directory, put the
public original FASTQ fallback's partial downloads and locks on a local disk:

```bash
amalgkit getfastq --out_dir /shared/work --public_fastq_resume_dir /local/scratch/my-fastq-resume
```

The scratch directory must belong to the current user and have mode `0700`.
Getfastq creates it with that mode if it is absent. Each canonical output run
directory has its own scratch entry. Repeat the same option when restarting
on that host, and keep the normal `--download_lock_dir` shared across jobs that
use the same output workspace. With the option omitted, existing partial
downloads are read from `getfastq/<RUN>/.amalgkit-original-fastq-resume` as usual.
This option applies to the original FASTQ fallback for SRA runs. Native GSA
downloads use the [GSA input cache](GSA-native-inputs).

Use `--redo yes` to discard the resumable products and reprocess every requested run.

### Resuming after a copy to another disk

Copy the run directories with the final `.amalgkit.fastq.gz` files, their
`getfastq_stats.tsv` and `getfastq_run_state.json` files, and any random-sampling
manifest. Keep the original workspace available. Before running normal getfastq
in the copy, use the same run selection, metadata and processing options with
`--rebind_resume_from` pointing to the original `--out_dir`:

```bash
amalgkit getfastq --out_dir /mnt/new/work --metadata /mnt/new/work/metadata/metadata.tsv --rebind_resume_from /mnt/old/work
amalgkit getfastq --out_dir /mnt/new/work --metadata /mnt/new/work/metadata/metadata.tsv
```

The first command checks the published first-round or complete state against the
original FASTQs and stats, then compares the copied files with SHA-256. It
updates the destination state for each verified run and exits. Runs must have
regular FASTQ files for the recorded layout, including both mates for paired-end
libraries. For GSA use the measured `getfastq/metadata.tsv` for verification.
If verification fails, the failed run's files are available for inspection.
After correcting the copy, the same command can verify already rebound runs
and continue. If the workspace has other runs that still need FASTQ generation,
repeat `--rebind_resume_run RUN` for each run you want to verify. Keep the original
metadata and base budget for that command. The normal command resumes processing
and writes the workspace completion manifest.

## Optional MMseqs2 Filters

```bash
amalgkit getfastq --out_dir ./ --rrna_filter yes
amalgkit getfastq --out_dir ./ --contam_filter yes --contam_filter_rank superkingdom
amalgkit getfastq --out_dir ./ --filter_order rrna,contam,fastp
```

`--rrna_filter yes` uses MMseqs2 with a SILVA database. After `mmseqs createdb`, AMALGKIT also runs
`mmseqs createindex` and reuses that search index across runs. Before every rRNA search it verifies the
index data, offset table, database type, and parameter marker. If any part is missing or incompatible,
one process acquires a shared index lock, checks again, and rebuilds it while other processes wait.

Large FASTQ inputs are searched in synchronized spot chunks (`--rrna_filter_chunk_spots`, default
5,000,000), so paired mates remain together and are removed together. Successful chunks are rewritten
immediately and their MMseqs query databases are deleted. `--rrna_filter_memory_limit` (default `32G`)
is forwarded to MMseqs `--split-memory-limit` for both index creation and search; this limits target-DB
splitting rather than imposing a hard whole-process RSS limit. Its value must be a positive integer with
an optional uppercase `B`, `K`, `M`, `G`, or `T` suffix, or `auto` to retain the MMseqs default.
`--rrna_filter_jobs` defaults to 1, accepts `1`, `2`, or `auto`, and caps the number of simultaneously
processed runs. On the first failed run, runs that have not started are not submitted.

`--contam_filter yes` uses MMseqs2 taxonomy against a database such as UniRef90. It also processes
synchronized chunks (`--contam_filter_chunk_spots`, default 5,000,000), bounding the in-memory set of
contaminant read IDs and avoiding a full-size combined paired FASTQ.

`--filter_order` accepts comma or `>` separators, such as `fastp,rrna,contam` or `rrna>contam>fastp`.

## Output Statistics

`out_dir/getfastq/<RUN>/getfastq_stats.tsv` contains one row per run, keyed
by `run`; it is not a single workspace-level summary. `merge` imports these
statistics into `merge/metadata.tsv`. The table contains count and base metrics. For paired-end libraries, count columns can use different units depending on stage:

- `num_dumped`, `num_written`, `num_rrna_in/out`, and `num_contam_in/out`: spot counts
- `num_fastp_in/out`: read counts reported by `fastp`
- `bp_*`: total bases

For stage-by-stage removal fractions, compare `bp_*` columns.
`percent_fastp_filtered`, `percent_rrna_filtered`, and `percent_contam_filtered`
are `100 * max(0, input_bp - output_bp) / input_bp` for that stage, not
percentages of original reads. They are missing when input bases are zero or
unavailable. `sec_*` values are elapsed seconds.

## Array Jobs

`--batch` selects one run by one-based index after `is_sampled=yes` filtering,
preserving metadata row order. Filter/finalize commands instead select species;
see [batch selection](https://github.com/kfuku52/amalgkit/wiki/Metadata-and-normalization#what-does---batch-select).

```bash
amalgkit getfastq --out_dir ./ --batch 3
```

SLURM example:

```bash
#!/bin/bash
#SBATCH --cpus-per-task=2
#SBATCH --array=1-100

amalgkit getfastq \
    --out_dir ./ \
    --threads "$SLURM_CPUS_PER_TASK" \
    --batch "$SLURM_ARRAY_TASK_ID"
```

For multi-process downloads on shared storage, keep `--download_dir` and `--download_lock_dir` shared across jobs.

## Next Steps

```bash
amalgkit quant --out_dir ./ --build_index yes
amalgkit sanity --out_dir ./ --check getfastq
```
