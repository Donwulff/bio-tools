# Liftover and Cross-Assembly QC

This guide records the reusable conclusions from the hs1/CHM13v2-with-Y and GRCh38 experiments.
Modern sample files, identifiers and results belong in an external analysis directory. For public
Iceman results and overall status, start at [the situation review](../SITUATION.md).

## Separate Conversion From Y Validation

`liftover_to_hg38_batch.sh` converts ordinary variant VCFs regardless of sex or assay. Y analysis is an
optional validation on informative male samples; it is not a prerequisite for exome conversion.
`run_y_dual_liftover_experiment.sh` tests both coordinate directions: hg38 markers lifted to hs1
against native calls, and sample variants lifted to hg38 against hg38 markers. Its optional sample
gVCF is read on the native hs1 branch; that driver does **not** lift the sample gVCF to hg38.
The dual driver requires an explicit [ranking mode](#rank-a-matched-panel).

The shared implementation is `reference_utils.py` / `check_reference.py` for reference validation,
`marker_schema.py` for allele interpretation, `lib_liftover.sh` for tool/sidecar preparation, plus
`y_haplo_from_markers.py` for marker states, `y_path_rank.py` for descriptive ranking, and
`ytree.py` for an explicit topology where one is provided. The batch and dual-Y drivers now share
reference discovery in `liftover_resources.py` and configuration loading in `lib_liftover.sh`.
`liftover_backend.py` supplies one backend selector/argument builder for both drivers and dictionary
creation; these changes do not add another scientific caller.

## References and Resources

- Keep the full competitive reference used for **mapping** distinct from the smaller target FASTA
  used for **liftover**. A chrY-only marker query does not justify chrY-only read alignment; the latter
  loses competing X/autosomal loci. See the [recovery-versus-specificity correction](../NOTES.md#the-chry-only-finding-measured-recovery-not-contamination-2026-07-27).
- Prefer the already-downloaded base `chm13v2.0_maskedY_rCRS.fa(.gz)` and an appropriate GRCh38
  analysis FASTA for liftover. The index builder also downloads
  `GCA_000001405.15_GRCh38_full_analysis_set_masked.fna.gz`; the no-alt version is another explicit
  choice. Do not silently substitute appended HLA/IMGT, oral or other mapping additions.
- Check the chain's assembly, direction, sequence names and target sequence content. A custom
  reference does not by itself require new chains if the relevant named sequences are unchanged;
  altered sequence, masking or mitochondrial choice requires locus-specific compatibility checks.
- Use explicit reference/marker/chain paths when reproducing a run. The liftover drivers, staging
  helper and fetch helpers share local configuration loading as described below. This is not a
  repository-wide resource registry; unrelated drivers can still have different defaults. Changing
  analysis directories without configuring resource locations can still trigger a second download.
- Save source URLs, retrieval/header dates, hashes, command lines and tool versions alongside a run.
  A copyright year is not a release date, and an old local fallback is not a successful refresh.
- YBrowse VCF and GFF3 are different exports. GFF3 carries ancestral/derived alleles and YFull
  labels missing or coarse in some VCF rows; unsorted rows and aliases need explicit handling.
  The current GFF3 resolver selects single-position SNP/point rows, so fetching GFF3 does not imply
  general indel support. Sanitize invalid VCF ALT definitions before strict Picard parsing.

Reference preparation needs a readable nonempty FASTA, usable `.fai`, and matching nonempty
dictionary containing `@SQ`. Compressed FASTA suffixes do not establish BGZF compatibility. For
random access, verify BGZF and its `.gzi` or stage an uncompressed FASTA. A `.gzi` is not a VCF
tabix index. Do not reuse byte-offset indexes after copying, decompressing or rewriting sequence
layout; regenerate indexes for the exact staged bytes.

For `x.fa.gz`, the canonical dictionary is `x.dict`. The shared helper also maintains the earlier
`x.fa.dict` alias. The original failure came from the script's suffix calculation; there was no
demonstrated need to explain it as inconsistent Picard behavior. The shared checker now rejects
empty/malformed indexes, incompatible names/lengths/order, conflicting dictionary aliases, ordinary
gzip and invalid GZI metadata, then probes indexed boundaries. Invalid existing sidecars are not
silently rebuilt. The helpers require Python/pysam as well as their existing generation tools.

These checks are deliberately cheaper than a full genome scan. They do **not** establish identity
of every sequence byte or every index position. Use `python3 annotate/check_reference.py REF
--check-md5` for an explicit full scan comparing sequence M5 values and actual FAI layout;
every dictionary entry must carry M5. This reads the full reference, retaining one FASTA line and
metadata rather than collecting whole sequences. Unwrapped chromosome-sized lines still cost
memory proportional to their line length. GZI validation remains structural/probe-based even with
this flag; it does not test every compressed offset.
The synthetic checks also cover CRLF and a final sequence without a newline: faidx can retain a
nominal EOL width for that final one-line sequence. The validator accepts this harmless EOF case
instead of mistaking it for a stale index.

`prepare_y_refs.sh` links/copies by default; `--primary-only` is required to extract canonical
contigs. Its output filename alone does not prove a subset was made. Use a fresh destination for
copies or changed subsets: existing targets and orphaned sidecars are refused, while unchanged
source symlinks can be reused. Relative source links are made absolute; unchanged BGZF copies reuse
their GZI, and subsets get new indexes rather than source byte offsets. Failed subset extraction
leaves no partial target FASTA. Staging does not automatically decompress ordinary gzip.

### Resource Configuration

**2026-10-29 follow-up:** reference selection now has one implementation for the batch and dual-Y
drivers. Neither driver splits search roots on whitespace. No broad filesystem search is performed.

Both drivers, `prepare_y_refs.sh`, `fetch_ybrowse_markers.sh` and `fetch_liftover_chains.sh` load
`${BIO_TOOLS_CFG:-./bio-tools.cfg}` before defaults and option parsing. The file is **trusted,
executable POSIX shell code**; do not use an untrusted analysis directory/config. A missing default
file is fine; an explicitly named missing `BIO_TOOLS_CFG` fails. Config assignments override inherited
values of the same variable, and CLI options override that setting. Relative paths remain relative
to the analysis working directory, not to the directory containing the config file. The Python batch
entry point uses this same shell loader and imports its environment without printing its contents.
Config code runs before VCF preflight and is outside the batch transaction guarantees.

For backend provisioning and a persistent mirrored-layout example, see
[SETUP.md](../SETUP.md). Example local config (keep private paths/configs external):

```sh
Y_RESOURCES_DIR=/path/to/analysis-resources
BIO_TOOLS_INDEX_DIR=/path/to/base-reference-index
PICARD_JAR=/path/to/picard.jar
PICARD_JAVA_OPTS='-Xms1g -Xmx8g'
```

Reference selection is:

1. `--ref-hs1` / `--ref-hg38`, otherwise `REF_HS1` / `REF_HG38`. A supplied path that is absent,
   empty or disallowed fails; it is not silently replaced with a discovered reference.
2. For discovery, the configured root is `--ref-root`, otherwise the first nonempty variable among
   `REF_ROOT`, `BIO_TOOLS_INDEX_DIR`, `INDEX_DIR`. Then search `$Y_RESOURCES_DIR/ref` if configured,
   `./resources/ref`, and repository `mapping/index`. An explicit per-assembly reference still wins
   over a root setting; setting a different root does not unset `REF_HG38`/`REF_HS1`.
3. Prefer recognized base names across all roots: `chm13v2.0_maskedY_rCRS.fa(.gz)` for hs1; the
   no-alt masked GRCh38 analysis `.fna(.gz)` and staged `hg38.fa(.gz)` for hg38. For each basename,
   uncompressed precedes compressed. A selected invalid file/symlink fails rather than falling
   through to another candidate; gzip/sidecar validation remains a separate step.
4. Only with `--allow-extended-ref` may recognized extended fallbacks be discovered, after base
   candidates in all roots. Known extended names on either an explicit path or its resolved symlink
   target are rejected without the flag. This is **not** a contig inventory or sequence identity
   check: renamed/custom references must still be checked by the analyst.

Resource defaults use `$Y_RESOURCES_DIR` or analysis-local `./resources`: marker files directly
inside it, chains under `chains/`, staged references under `ref/`. CLI paths win; `YMARKERS_OUT`,
`YMARKERS_GFF3_OUT`, and `YREF_OUT_DIR` provide more specific defaults. In the dual driver, an explicit
GFF3's existing sibling VCF remains preferred before resource discovery. Configured resource roots
are used for missing-marker downloads rather than falling back to a second analysis-local cache.
Downloads/sanitization are not made transactional by this change, and cache reuse is not a refresh
or evidence of the latest catalogue version.

Reference staging now defaults to the neutral GRCh38 name `hg38.fa`, not `hg38p14.H3630.fa`.
No old files are renamed or deleted; `--hg38-name` / `YREF_HG38_NAME` can retain an intentional name.
The staging label does not prove primary-only content, masking or assembly identity. Complete
run/resource hashing and publication safety of drivers other than the batch remain open.

### Backend Selection

**2026-10-29 follow-up:** the batch and dual-Y drivers and `prepare_y_refs.sh` now share
`liftover_backend.py` for `LiftoverVcf` and `CreateSequenceDictionary`. Use `--backend` or the
`LIFTOVER_BACKEND` setting (`auto` by default). CLI options override local config as above.

| Mode | Selection and JVM transport |
|---|---|
| `auto` | Supplied `--picard-jar` / `PICARD_JAR`, otherwise GATK on PATH, otherwise a repository-local Picard jar, otherwise `picard` on PATH |
| `picard-jar` | Explicit or discovered jar; invoke Java directly with an argument list |
| `gatk` | GATK wrapper on PATH; JVM options go through `--java-options` |
| `picard-cli` | Picard wrapper on PATH; JVM options go through child-scoped `JAVA_TOOL_OPTIONS` |

Explicit modes are authoritative: `--backend gatk` or `picard-cli` ignores a global `PICARD_JAR`.
In auto mode, a supplied invalid jar fails rather than silently choosing GATK. The local jar search
is limited to repository `mapping/tst/picard.jar`, `util/bin/picard.jar`, `mapping/picard.jar`; there
is no home-directory scan or automatic installation. A missing tool, rejected JVM value or failed
execution does not trigger another backend. Installing GATK can change `auto` selection when no jar
was explicitly supplied; select a mode and record its version for reproduction.
For the matched-panel regression use the [frozen versions and checksum check](../SETUP.md#frozen-comparison-baseline).

The batch/dual-Y drivers select once and reuse a pinned backend description for dictionary creation
and liftover. The batch records it in `manifest.json` and uses the existing log/process-group handling.
Reference staging selects before staging writes when a new dictionary will be needed; valid existing
dictionaries need no installed Java backend. Invalid mode/JVM syntax also fails before staging. Existing invalid sidecars
are still refused. Pinned executable/jar paths are not binary hashes or a guarantee that a wrapper's
internal jar, environment or dependencies have not changed.
Dangling dictionary links and directory-valued dictionary paths are rejected before writes, not
treated as reusable source files. Regular-file metadata contents still pass through the shared
validator; this is not transactional preflight of every staging operation.

JVM defaults are `-Xms1g -Xmx8g`, overridden by `--java-opts` or `PICARD_JAVA_OPTS`, now also honored
for dictionary creation. An explicitly empty value supplies no extra JVM options. Values use shell-like
quoting to form self-contained JVM arguments, but are **not** evaluated by a shell: globs and command
substitutions remain literal. Tool paths with spaces are preserved in every mode. Multi-token launcher
directives such as `-jar`/`-cp` are not JVM tuning options here and are rejected.

GATK's inspected launcher splits its JVM option string on whitespace, so this runner deliberately
refuses space-containing JVM values in GATK mode rather than silently corrupting them. Use direct
jar mode for, for example, a quoted `-Djava.io.tmpdir` containing spaces. This restriction does not
apply to input/output/reference paths. See the [GATK launcher source](https://github.com/broadinstitute/gatk/blob/master/gatk)
(checked 2026-10-29).

For Picard wrappers, existing `JAVA_TOOL_OPTIONS` is preserved and the requested initialization
options are appended for that child only. The JVM, not a shell, parses them. Mixed literal quote
characters in one value are refused; use direct jar mode. Wrapper-supplied command-line JVM flags
can override environment flags, and some launcher-only flags cannot go through this variable.
Prefer direct jar or GATK mode when exact heap control is required; no arbitrary wrapper contract
is assumed. See Oracle's [JAVA_TOOL_OPTIONS description](https://docs.oracle.com/javase/8/docs/technotes/guides/troubleshoot/envvars002.html).
Inherited Java/wrapper environment settings are not exhaustively captured in the manifest.

Tools now use `--INPUT`/`--OUTPUT` and other long option/value pairs rather than legacy `KEY=value`
syntax; see the primary [LiftoverVcf](https://gatk.broadinstitute.org/hc/en-us/articles/4414602424603-LiftoverVcf-Picard)
and [CreateSequenceDictionary](https://gatk.broadinstitute.org/hc/en-us/articles/360036712531-CreateSequenceDictionary-Picard)
argument references. This does not add gVCF block conversion or make other drivers transactional.

### Process Supervision

`prepare_y_refs.sh` and `run_y_dual_liftover_experiment.sh` now enter the shared
`process_supervisor.py` before loading config or starting tools. The public driver PID becomes the
supervisor; the working shell and its tools run in a separate process group. Existing command lines,
working directory, stdin/stdout/stderr and ordinary exit statuses are preserved.

- Ctrl-C or `kill -TERM "$driver_pid"` stops the working group, not just the outer shell. SIGINT,
  SIGTERM and SIGHUP are forwarded, with supervisor status `128 + signal` (130, 143, 129).
- Cleanup gives the working shell up to five seconds to exit, then sends SIGKILL to remaining group
  members, even if the shell already exited. Repeated stop requests cannot interrupt cleanup.
  Background stragglers are also stopped after a normal or failed driver exit.
- Nested supervised drivers stay in the owning group rather than creating an escaping session.
  Internal `_BIO_TOOLS_SUPERVISED_*` environment markers are implementation details, not user
  configuration or a security boundary. These drivers are for noninteractive tools, not terminal
  job-control sessions or intentionally persistent background jobs.
- The batch driver reuses the same startup/wait/cleanup runner, including SIGHUP handling. Its existing
  staged publication/failure manifest behavior is unchanged. Sourcing `lib_liftover.sh` alone does
  **not** supervise an arbitrary caller; the two entry points opt in explicitly. Signals are recorded
  rather than raised during spawning and cleanup, closing the prior batch startup race and avoiding
  loss of a first stop request during normal cleanup.

This cannot catch SIGKILL, a power failure or termination of the supervisor before it starts. A tool
that deliberately detaches into another session/process group is outside this process-group contract.
Use a service manager/container/cgroup when containment of such jobs is required. Only live-process
termination is promised; orphaned dead grandchildren may await the system's reaper.

Standalone cancellation does **not** roll back copied references, sidecars, temporary files or
partially written reports. Inspect retained files and use a fresh output/staging directory; no
automatic resume or atomic publication is added to those drivers. Dual-Y now requires a new or
empty output directory to avoid mixing runs. This is separate
from the [ordinary-VCF batch lifecycle](#what-the-existing-drivers-actually-do).

Synthetic coverage is in `test_process_supervisor.py` and `test_liftover_batch.py`: PID-targeted
signals during dictionary creation/liftover in all three backend modes, non-Java indexing, nested
drivers, pipelines, repeated requests, startup races and signal-ignoring descendants. Stand-in
backends do not validate real Picard/GATK conversion or any biological result.

## Picard gVCF Limitation

The earlier session explanation that millions of `IndelStraddlesMultipleIntevals` rejects were
merely expected chain-boundary losses was incomplete. **Picard 2.27.1 cannot be assumed to preserve
gVCF reference-confidence blocks.** Its source compares REF length with lifted interval length.
A block with a one-base REF and a multi-base `END` interval can fail that comparison even when
the interval maps without a gap. The filter's name therefore does not prove an indel or chain
discontinuity. Picard buffers accepted records for sorting while writing rejects during the scan,
which also explains delayed accepted output. See the pinned
[LiftoverVcf source](https://github.com/broadinstitute/picard/blob/2.27.1/src/main/java/picard/vcf/LiftoverVcf.java).

Keep native gVCFs for reference/no-call evidence. Treat existing lifted gVCFs as experimental
partial outputs; neither successful exit nor some accepted variants validates their block semantics.
Use a separately validated block-aware transformation, direct target-reference calling, or targeted
evaluation of lifted marker sites on the native assembly when reference-confidence evidence is
required. Lowering minimum match does not repair block semantics. No such replacement conversion
was validated in this review.

For ordinary VCF rejects, inspect FILTER, variant type, contig and source-to-target representation
separately. `NoTarget`, allele mismatch and interval-length rejection are different failure classes.
Reject coordinates remain in the source assembly. REF/ALT recovery must preserve the biological
ancestral/derived interpretation; auxiliary allele annotations need checking after allele swaps.

## What the Existing Drivers Actually Do

**2026-10-29 correction:** the former batch script distinguished `.vcf` and `.gvcf` names, but wrote
the report before all checks and could leave partial final products. The shell entry point now
delegates to one Python batch engine, with the following bounded safety contract. This fixes the
batch path only; it does not make the dual-Y or other drivers transactional.

- Full input streams are preflighted before output/report writes or reference-sidecar generation.
  Gzip is detected from bytes, not suffix. `<NON_REF>` or `<*>` ALT alleles (also mixed with actual
  alleles), and `ALT=.` plus `END` (including one-base intervals), fail as unsupported confidence
  records. An unused confidence header declaration is not enough to reject an ordinary VCF.
  Literal `*` spanning deletions and symbolic variants with `END` are not classified as reference
  blocks. Picard still decides whether those variants can actually be converted.
- All inputs must exist, be structurally readable and have distinct identities/output stems.
  Paths with spaces work; removing one known VCF suffix preserves dotted stems. Content, not a
  `.gvcf` suffix, decides this guard. Variant-only content uses ordinary `.hg38.vcf.gz` naming;
  supplying both VCF and gVCF with the same stem is now an error, not two conversions.
- The destination must be new or empty, not a symlink. Even an existing report, unrelated file or
  orphan index prevents the batch from starting. A sibling exclusive lock covers execution and
  publication. Final products are built in a hidden sibling `.<name>.staging-*` directory, ensuring
  the same filesystem for the final directory rename.
- Accepted/rejected records are decoded and queried through new tabix indexes. Sample names/order
  must be preserved, and accepted plus rejected counts must equal the preflight input count.
  Optional primary subsets are separately indexed and validated. Only after every input passes are
  report, manifest, logs and all products published with one directory rename. This is structural
  validation and count conservation, not proof of allele correctness, chain suitability or accuracy.
- Ordinary failures and SIGINT/SIGTERM leave an unpublished stage with logs and a failure manifest;
  active tool process groups are stopped on cancellation. The final directory is untouched (or
  remains empty if it was created in advance). There is no automatic resume: inspect retained logs
  and rerun with a new destination after correcting the cause. Another process populating the final
  directory prevents publication; its files are not overwritten.

The manifest records resolved input paths, sample names, stat snapshots, backend paths, JVM options
and per-input counts. Keep it external for private samples. Snapshots detect common in-flight input
changes, not all modifications. New [reject companions](#source-record-reject-evidence) add VCF
and chain hashes; reference hashes and tool versions are still separate work.
Reference preparation reuses `lib_liftover.sh`: missing metadata may be
created after successful batch preflight and is not rolled back with sample outputs. Invalid existing
sidecars are not replaced. Structural VCF preflight is not a complete VCF-spec validator; Picard and
staged-output decoding check the remaining semantics before publication.
Preflight and output/index validation make additional sequential passes over the VCFs. They do not
collect all records in memory, but these safety checks are not free in I/O or elapsed time.

Atomic publication is not a power-loss durability guarantee or a resumable checkpoint. SIGKILL or
a crash can leave a stage and stale lock without an updated failure status. Inspect them before
manual cleanup; never remove another live run's lock. A `complete` manifest in an unpublished stage
means validation finished before publication, not that final output exists. No truncation-tolerant
reading or confidence-block conversion bypass is offered.

`--primary-only` selects target canonical contigs **after** liftover; it does not restrict the
input scan or remove source-decoy processing beforehand.

Example template for ordinary VCF conversion (paths are user configuration):

```bash
REPO_ROOT=/path/to/bio-tools
ANALYSIS_DIR=/path/to/external-analysis
REF_HG38=/path/to/compatible-hg38.fa
CHAIN_HS1_TO_HG38=/path/to/hs1ToHg38.over.chain.gz

"$REPO_ROOT/annotate/liftover_to_hg38_batch.sh" \
  --chain-hs1-to-hg38 "$CHAIN_HS1_TO_HG38" \
  --ref-hg38 "$REF_HG38" \
  --picard-jar /path/to/picard.jar \
  --java-opts "-Xms1g -Xmx8g" \
  --out-dir "$ANALYSIS_DIR/liftover-run" \
  --primary-only \
  --sample "$ANALYSIS_DIR/input.vcf.gz"
```

This reflects current CLI options; it is not a claim that those paths or that heap fit every input.
Reference loading and VCF sorting are separate memory costs. Use `--backend gatk` instead of the jar
option to run through GATK, or choose another supported backend as above; record the actual version.

## Source Record Reject Evidence

Ask **which source record did the converter reject?** Do not ask a missing target ID to
answer that question. In a dual-Y run there are two independent checks. Run either command
on its own. Use a fresh output prefix per check.

For marker losses, a run with `--verified-panel` needs a **separate full-source resolution**.
Its ranked hg38 table uses a subset and cannot authenticate the original conversion input.
For an unaudited run, use `CATALOGUE="$RUN/hg38_from_sample_lifted.marker_status.tsv"` and
skip the first command. Match the original thresholds if set.

```bash
# RUN = completed dual-Y output directory. SAMPLE_VCF = original ordinary hs1 VCF.
python3 "$REPO_ROOT/annotate/y_haplo_from_markers.py" \
  --input "$RUN/sample_hg38_lifted.vcf.gz" --reference "$REF_HG38" \
  --markers "$RUN/markers_hg38.clean.vcf.gz" --site-filter-mode deepvariant \
  --out-prefix "$ANALYSIS_DIR/full-source"
CATALOGUE="$ANALYSIS_DIR/full-source.marker_status.tsv"

python3 "$REPO_ROOT/annotate/compare_marker_status_sets.py" \
  --input "catalogue=$CATALOGUE" \
  --reject-evidence catalogue "$RUN/markers_hg38.clean.vcf.gz" "$RUN/markers_hs1.reject.vcf.gz" \
  --out-prefix "$ANALYSIS_DIR/marker-loss"

python3 "$REPO_ROOT/annotate/compare_marker_status_sets.py" \
  --input "native=$RUN/hs1_from_markers_lifted.marker_status.tsv" \
  --reject-evidence native "$SAMPLE_VCF" "$RUN/sample_hg38_lifted.reject.vcf.gz" \
  --out-prefix "$ANALYSIS_DIR/sample-loss"
```

- **Marker hg38 to hs1:** the first table contains the *source marker definitions*, despite
  using lifted sample calls. Use the sanitized VCF actually passed to Picard, not the download
  or GFF3. Exact CHROM, POS, ID, REF and ordered ALT are required. A rejected marker is not a
  rejected sample variant. Sanitization losses, nonqueried contigs and aliases are not inferred.
- **Sample hs1 to hg38:** the second table uses the *source sample calls* with a lifted marker
  catalogue. Match the selected variant's CHROM, POS, REF and ordered ALT, not the marker's
  contrast or ID. Require uniqueness even across different variant IDs and check the reject ID
  against the source. A matched record can cover multiple markers and carry additional alleles;
  this does not prove a specific marker allele was present. A locus without a lifted marker has
  no row here. This is not a census of all sample rejects.
- For a batch, supply the original VCF, the corresponding full reject VCF and a source-side
  table from `y_haplo_from_markers.py --hash-input` on that same ordinary VCF. Dual-Y enables
  this option automatically on the native **VCF** only. The native gVCF cannot stand in for it.
  Primary-contig subsetting after conversion is not a rejection.

Both drivers share `liftover_rejects.py`. Each conversion writes
`<reject.vcf.gz>.provenance.json` (schema `bio-tools.liftover-rejects/v1`) after checking
ordinary-VCF structure, sample order and count conservation. It records direction, backend
settings, reference path, SHA-256 and sizes for the source, full accepted and reject VCFs and
chain, record totals and counts by literal reject FILTER. Output filenames are relative to the
companion. The batch manifest points to each companion. Keep them private and together.
These are conversion records, **not** workflow completion markers; use only completed runs.

The comparator verifies the source table's resolver binding, the matching source VCF and
reject bytes, scans both VCFs and checks selected reject keys against source multiplicities.
The comparison JSON includes the run record and companion hash. No authentication, accepted
file recheck, reference identity, chain validation, or target attribution is implied.
Do not backfill old runs from filenames. Hashing and scans cost extra sequential I/O; restrict
the selected marker set with `--id-list` to reduce memory, not to bypass verification.

One `--reject-evidence` per source dataset appends `<dataset>.marker_source_reject` or
`<dataset>.sample_source_reject` to the matrix. With `--expected-states`, the expected
report gains `reject_kind` and `source_reject`; unrequested datasets say `not_requested`.
Calls, reasons, ranks and agreement denominators are unchanged.

- A literal FILTER string means a unique exact source record matched. Preserve existing
  filters alongside Picard's reason: [HTSJDK filter() adds a tag](https://github.com/samtools/htsjdk/blob/master/src/main/java/htsjdk/variant/variantcontext/VariantContextBuilder.java).
  Recognized tags include `NoTarget`, `CannotLiftOver`, `MismatchedRefAllele` and both
  [2.27.1](https://github.com/broadinstitute/picard/blob/2.27.1/src/main/java/picard/vcf/LiftoverVcf.java)
  and [newer](https://github.com/broadinstitute/picard/blob/master/src/main/java/picard/vcf/LiftoverVcf.java)
  spellings of the interval failure. Unknown-only or PASS reject filters fail validation.
- `ambiguous_duplicate`: multiple source records share the key, even if only one was rejected.
- `not_assessable`: no source row, no explicit sample variant or unsupported allele representation.
  Only distinct literal uppercase A/C/G/T sequences are matched; no normalization or complement.
- `no_exact_reject`: no such match in this reject file. **Not proof of acceptance or callability.**

## Reciprocal chrY marker crosswalks

Use one unique literal VCF ID per line in `panel.ids`. Blank lines and lines beginning
with `#` are ignored. Choose a panel before inspecting calls. Keep the requested IDs
and all exclusions with the final reports. For the [public regression](../RUNLOG.md#fixed-public-panel),
use its `requested.ids` as `panel.ids` so excluded IDs remain in the denominator.
The driver does not infer a panel from successful conversions or sample calls.

### Rank a matched panel

For cross-assembly rankings, pass **`--verified-panel panel.ids`**. This selects the
matched catalogues before resolving any calls, choosing a clade or ranking. If no
markers qualify, the driver preserves the requested audit and stops before ranking.

**Migration for earlier commands.** The dual driver now requires exactly one ranking
mode. Omitting both flags or combining them stops the run before resource discovery
or conversion. Existing verified commands work unchanged. To reproduce the earlier
exploratory workflow with the full original catalogues, replace the panel option
and its filename with `--allow-unaudited-rankings`. Only this mode permits GFF3.
It can automatically include a full GFF3 catalogue even when the marker VCF is a subset.
An excluded marker can change the selected clade in this mode. Running a comparator
afterwards cannot repair the rankings. Rerun with a verified panel in a fresh directory.

```bash
RUN="$ANALYSIS_DIR/dual-matched"
sh "$REPO_ROOT/annotate/run_y_dual_liftover_experiment.sh" \
  --sample-vcf-hs1 "$SAMPLE_VCF" --markers-hg38 "$MARKERS_HG38" \
  --ref-hg38 "$REF_HG38" --ref-hs1 "$REF_HS1" \
  --chain-hg38-to-hs1 "$CHAIN_HG38_TO_HS1" --chain-hs1-to-hg38 "$CHAIN_HS1_TO_HG38" \
  --verified-panel "$ANALYSIS_DIR/panel.ids" --out-dir "$RUN"
CROSSWALK="$RUN/verified.crosswalk.tsv"
HG38_PANEL="$RUN/verified.hg38.vcf"
```

The example assumes a configured backend and unset quality thresholds. Optional
`--min-gq` and `--min-dp` apply to every branch. `--sample-gvcf-hs1` adds a native
resolution and comparison, without another ranking or block conversion. Matched mode
skips auto-discovered GFF3 and rejects explicit `--markers-gff3-hg38`.

| Output in the run directory | How to use it |
|---|---|
| `requested.crosswalk.tsv` | Full denominator and first failure per ID using the original clean and accepted VCFs. Preserve these VCFs, raw audit and rejects. |
| `verified.ids`, `verified.hg38.vcf`, `verified.hs1.vcf` | Coordinate-sorted sites-only VCFs for the same selected IDs. Both use the hg38 HG/ISOGG labels. Sample columns, filters and other annotations are omitted. |
| `verified.crosswalk.tsv` and its JSON companion | Second audit on the emitted definitions. Its `derivation` record contains the original audit metadata and hashes, label source and exact list of corrected hs1 IDs. |
| `verified-comparison.*` | Resolver bindings and selected definitions checked on both assemblies before ranking. Verified reverse complements are explicitly allowed. |
| `hs1.clades.tsv`, `hg38.clades.tsv` | [Path selection, votes and decisions](README.md#reading-the-clade-report) for each branch. An unaudited run with GFF3 also writes `hg38_gff3.clades.tsv`. |
| `hs1.paths.tsv`, `hg38.paths.tsv`, `top_paths.tsv`, `summary.tsv` | Check `ranking_panel` in the summary. Matched runs say `verified.crosswalk.tsv`. Exploratory runs say `unaudited`. Treat a missing field in older summaries as unverified. |

For explicit tree scoring add `--yleaf-data "$YLEAF_DATA"` with the verified
panel and automatic ranking. Use the frozen Yleaf data directory described in
[Choosing a topology](README.md#choosing-a-topology). Without that option the
driver uses an exploratory label approximation. It performed poorly on the
[public diagnostic](../RUNLOG.md#2026-12-30---path-scoring-replay).

Read `ranking_topology` and `ranking_decision` per branch before using the
summary. Only a uniquely supported automatic winner fills `selected_clade`,
`selected_path`, `path_score` and `derived_votes`. Other branches show dots and
keep the decision reason and tie count. Manual prefixes are recorded only as
`configured_clade_prefix`. The resolver totals still cover the whole input.
Older runs can report a selected clade without positive evidence. Preserve
their original files for comparison.

**Correction rule.** Besides already verified SNPs, retain a reverse-strand SNP only if
the sole failure is ancestral orientation, both references match, both chain projections
agree uniquely, the complemented allele pair matches, and the target AA exactly repeats
the valid hg38 AA. Write its complement only in the new hs1 catalogue. This also handles
palindromic pairs. Missing or duplicate AA, unrelated conflicts, forward-strand mismatches
and nonreciprocal hits stay out. The original evidence is unchanged.

The builder re-reads both derived VCFs and repeats verification using the same pinned
reference and chain inputs. An empty selection or a failed second audit stops the run.
The second TSV companion binds the two new VCFs and selected IDs. Its embedded
`bio-tools.matched-marker-panel/v1` record links back to the original denominator.
Keep both audits. Individual companions do not indicate completion of the whole driver.
Ranking weights are unchanged. In particular, the deamination heuristic uses REF to ALT,
so REF/ALT swaps can still change weights even when marker statuses agree.
Use the [fixed-call comparison](README.md#y_rank_sensitivitypy) to inspect the effects
of equal derived weights and one vote per locus per clade without rerunning liftover.
Review derived votes and the number of voting loci even when both builds agree.
In the [BigTree stress test](../RUNLOG.md#2026-12-30---bigtree-scoring-stress-test)
the same genotypes yielded matching winners across marker representations, often
with no derived evidence for the selected clade.

### Audit existing catalogues

`marker_crosswalk.py` also works without sample files. The following command audits
the original definitions only. Add `--panel-prefix "$ANALYSIS_DIR/verified"` to emit the
same matched files described above, then resolve each callset again against its new
catalogue before comparing or ranking. Never edit a historical status table.

Reserve `--panel-prefix` for an actual hg38-to-hs1 conversion. When comparing
separately sourced catalogues, omit it. A conflicting AA in another catalogue
requires evidence of ancestry before any correction. Check orientation separately
with [exact flanking sequence](README.md#check_marker_flankspy) on the same inputs.
Preserve both reports, including ambiguous windows and conflicting assignments.

Use the actual sanitized hg38 and accepted hs1 **marker** VCFs from the same completed run.
Use trusted, compatible FASTAs and chains in the indicated directions. Set the paths explicitly.
The audit uses pysam and the shared index checks (`.fai`, also `.gzi` for BGZF). Known extended
reference names require `--allow-extended-ref`. Keep the ID list, audit and all reports in
the external analysis directory. Choose fresh output names.

```bash
# For the original tables from an unaudited run only.
HG38_PANEL="$RUN/markers_hg38.clean.vcf.gz"
CROSSWALK="$ANALYSIS_DIR/panel.crosswalk.tsv"
python3 "$REPO_ROOT/annotate/marker_crosswalk.py" \
  --id-list "$ANALYSIS_DIR/panel.ids" \
  --markers-hg38 "$RUN/markers_hg38.clean.vcf.gz" --markers-hs1 "$RUN/markers_hs1.vcf.gz" \
  --ref-hg38 "$REF_HG38" --ref-hs1 "$REF_HS1" \
  --chain-hg38-to-hs1 "$CHAIN_HG38_TO_HS1" --chain-hs1-to-hg38 "$CHAIN_HS1_TO_HG38" \
  --out "$CROSSWALK"

# Review exclusions before comparing. Keep the whole requested denominator.
cut -f2,4 "$CROSSWALK" | tail -n +2 | sort | uniq -c
```

The TSV contains one row per requested ID in lexical order, both 1-based definitions where
unique, the first blocking `result`, the forward strand when established and an independent
`allele_check` when the forward projection reaches the target. A dot means unavailable.

| Check | Requirement for `verified` |
|---|---|
| Catalogue | Exactly one record with the literal ID in each full VCF scan. No alias expansion or GFF3 joins. Only distinct biallelic uppercase A/C/G/T SNPs on chrY qualify. |
| Reference | Each REF matches its indexed FASTA base. Chain chrY sizes agree with the corresponding indexes. |
| Coordinates | Exactly one aligned block covers the base in each direction, returning the other record's exact coordinate with the same strand. Gaps, competing hits (including other contigs) and nonreciprocal hits fail. Scores never break ties. |
| Alleles | After orienting hg38 to hs1, the allele pair and INFO/AA must agree. REF/ALT can swap. Missing, duplicate or out-of-pair AA fails. An A/T or C/G pair alone cannot resolve orientation. |

For example, `coordinate_mismatch_hs1` means that the hs1-to-hg38 chain did not return to
the source marker. It can coexist with `invalid_aa` or `ancestral_mismatch`. The
[public marker checks](../RUNLOG.md#2026-12-29---reciprocal-marker-crosswalks) found
reverse-strand records where Picard and GATK complemented REF and ALT while retaining the
source AA. The original audit excludes them. Only the separate matched catalogues can
recover eligible records.
`absent_hs1` alone says nothing about rejection. Use the [source-side check](#source-record-reject-evidence)
on the broader source panel to investigate losses.

Keep `$CROSSWALK.provenance.json` alongside the TSV. Schema `bio-tools.marker-crosswalk/v1`
records counts and SHA-256 byte bindings for the TSV, ID list, VCFs, chains, FASTAs and
used FASTA indexes. Budget for sequential reads of both whole references. The companion is
written last. An interrupted table without it cannot be used. A completed audit may have zero
verified rows. Verification describes consistency with the supplied resources, without
authenticating their origin, proving orthology in repeats or validating genotypes.

### Compare the verified panel

For the optional third input, resolve the direct hg38 callset against the **same marker
VCF bytes** as the lifted sample branch. Use `HG38_PANEL` and `CROSSWALK` from the
appropriate example above. A matched run requires the derived VCF and second audit.
Match filter settings and thresholds across all inputs.
The example uses the dual driver's default unset thresholds.

```bash
python3 "$REPO_ROOT/annotate/y_haplo_from_markers.py" \
  --input "$DIRECT_HG38_VCF" --markers "$HG38_PANEL" \
  --reference "$REF_HG38" --site-filter-mode deepvariant --out-prefix "$ANALYSIS_DIR/direct"

python3 "$REPO_ROOT/annotate/compare_marker_status_sets.py" \
  --key-mode id --crosswalk "$CROSSWALK" --allow-reverse-complement \
  --input "native=$RUN/hs1_from_markers_lifted.marker_status.tsv" --assembly native=hs1 \
  --input "lifted=$RUN/hg38_from_sample_lifted.marker_status.tsv" --assembly lifted=hg38 \
  --input "direct=$ANALYSIS_DIR/direct.marker_status.tsv" --assembly direct=hg38 \
  --out-prefix "$ANALYSIS_DIR/three-way"
```

Assign every input by its **marker coordinates**. Both builds must be represented.
`--crosswalk` implies `--require-provenance`. The comparator checks the table/companion
binding and counts, the resolver's VCF source hash and the exact chromosome, position, ID,
REF, ALT and AA of every selected row, even no-calls. It does not reread the builder's
resources. A stale audit, missing selected row, duplicate key or empty selection stops the
comparison. Reverse-strand selection also needs explicit `--allow-reverse-complement`.
The original GT and AD remain in each callset's orientation.

Only verified IDs enter these reports. An optional comparator `--id-list` must be a subset
of verified IDs. A regex can further narrow selection. Every `--expected-states` ID must
survive selection. Keep the audit alongside any narrower expected-path assessment so
excluded markers stay visible. The matrix appends `crosswalk_strand` and comparison JSON
records assembly assignments, the audit and its bindings, and the selected count.
Check filter settings separately. The crosswalk verifies marker definitions only.

## Comparing Native hs1, Lifted hg38 and Direct hg38

First match marker definitions, alleles, site filters and quality thresholds. Keep failed marker
liftover, missing sample records, explicit no-call, confident reference/ancestral calls and QC-rejected
calls separate. A variant-only VCF's missing row is not evidence for the reference allele. Native
gVCF helps, but its block-start REF alone does not give the base at an interior marker: resolving
that state needs the sample assembly's reference sequence. The resolver now takes `--reference`
and performs indexed lookup at the marker coordinate, checking the record's anchor REF against
the FASTA. A `0/0` block can be **derived** relative to a catalogue ancestral allele: reference
genotype is not synonymous with ancestral. Both `<*>` and `<NON_REF>` blocks are recognized.

For this lookup, install pysam and prepare the native FASTA's nonempty `.fai`; BGZF also needs
`.gzi`. Plain gzip is not a substitute. The resolver does not create reference indexes or load a
whole chromosome into memory. A missing reference leaves interior markers `nocall` with reason
`reference_required`; incompatible/masked bases remain no-calls with a diagnostic reason. Overlapping
reference blocks are rejected rather than arbitrarily choosing an interval. Block markers are
currently limited to single-base allele definitions, not indels or general symbolic variants.

`--min-gq/--min-dp` now filter before **all** state outputs and summaries, not just derived reports.
Failures are `filtered`, with raw GT/GQ and effective DP retained. Excluded FILTER records are kept
as filtered evidence, not discarded into "missing" or replaced by a covering reference block.
The appended 14th column records the reason; the original 13 columns retain their meaning/order.
The ranker treats filtered rows as no-calls (default weight zero); comparisons retain their status.
For blocks, effective depth prefers `MIN_DP` when present and falls back to DP only when MIN_DP
is absent. This is a conservative block bound, not an exact per-marker allele depth. Zero effective
block depth cannot supply a reference/ancestral call, even with thresholds unset. The block and
MIN_DP conventions follow the [GATK gVCF description](https://gatk.broadinstitute.org/hc/en-us/articles/360035531812-GVCF-Genomic-Variant-Call-Format).

Example for a **native** gVCF and a panel on that same assembly:

```bash
python3 "$REPO_ROOT/annotate/y_haplo_from_markers.py" \
  --input "$ANALYSIS_DIR/input.gvcf.gz" \
  --markers "$MARKERS_NATIVE" --reference "$REF_NATIVE" \
  --site-filter-mode deepvariant --min-gq 20 --min-dp 3 \
  --out-prefix "$ANALYSIS_DIR/y-qc"
```

Thresholds here are illustrative, not registered research changes. Synthetic regressions cover
lookup and filtering; existing sample outputs have not been regenerated or validated by this fix.
The dual driver passes the appropriate native/lifted reference automatically; the Iceman comparison
and compatibility modern drivers accept `--reference`. Preserve old outputs and use a fresh run
directory, especially because the Iceman driver's existing default thresholds now affect ranking.
This fixes native marker interpretation, **not Picard gVCF block liftover**.

`compare_marker_status_sets.py --key-mode locusid` is for a common coordinate system. For
hg38 and hs1 use the [reciprocal crosswalk](#reciprocal-chry-marker-crosswalks). Bare
`--key-mode id` relies on identity checks made outside the comparator.
The comparator rejects conflicting or duplicate keys, contradictory aliases and incompatible
biological allele definitions. Outside crosswalk mode an explicit policy allows collapsing
identical rows. Complemented SNP definitions need explicit ID-mode permission and still require
an independently verified identity/coordinate crosswalk; this is not general indel normalization.

Use the new `.pairwise.tsv` callable-on-both denominator alongside the retained legacy all-row
summary. Only derived/ancestral pairs are callable; zero callable evidence yields `NA`. Matching
no-calls or missing/missing rows can still dominate all-row agreement. The legacy global-union
counts also include keys seen only in a third dataset; global and per-pair unions are now explicit.
Per-key counts may include aliases; distinct coordinate-pair counts expose that duplication without
claiming to count independent molecules. Neither agreement statistic establishes accuracy.

Optional `--expected-states` takes a trusted ID/state panel and reports the entire panel per dataset,
including IDs missing from the input. Filtered/ambiguous/no-call states remain unresolved, not
ancestral conflicts. This is an explicit expected-panel comparison, not automatic tree/path
construction or proof of the expected states. Missing marker rows alone do not prove liftover
rejection: use [source record evidence](#source-record-reject-evidence) separately.
New resolver runs append raw AD/sample context and exact ancestral/derived components; the
comparator carries them into matrix/expected reports. It does not infer AD from legacy DP, turn
unavailable values into zero, normalize indel representations, or treat symbolic/block depths as
specific-allele support. All blocks retain raw anchor context but have no mapped per-marker AD,
including at the anchor. Filter/GT statuses and scores are unchanged by these descriptive counts.
See [AD policy and schema compatibility](README.md#allele_depthpy) and
[the comparator options](README.md#compare_marker_status_setspy).

New resolver runs automatically emit `.provenance.json` companions binding catalogue bytes,
effective emitted definitions and the status table. The comparator verifies discovered companions
before applying filters and records its exact selected/expected panel hashes and report bytes.
Use `--require-provenance` for newly resolved inputs when legacy/unverified tables are not acceptable.
Preserve the `.marker_status.tsv`/`.provenance.json` pairs. Native/lifted definitions can legitimately
hash differently; matching hashes or valid table bindings do not verify the coordinate crosswalk,
expected states, catalogue freshness or accuracy. See the [versioned contract and privacy limits](README.md#marker_provenancepy).
V2 resolver provenance declares the 21-column AD extension and policy; V1 14-column companions
remain verifiable, and definition hashes are unchanged. AD changes the complete table binding,
not the marker panel hash. Resolver hashes alone do not supply liftover evidence or
turn Picard gVCF conversion into a validated operation.

Within a trusted expected Y path, review ancestral/derived conflicts, equivalent-marker support,
DP, allele-specific AD, GQ and BAM-level MAPQ/strand evidence. Count unique loci and molecules rather
than every alias independently. Current `derived_dp_sum/mean/max` describe depth at derived marker
rows; they neither select the derived component of AD nor deduplicate molecules shared across loci.
The default deamination weight is a heuristic inherited from aDNA and is not a probability or an
appropriate automatic penalty for every modern transition.

The three callsets share underlying reads and are not independent truth sets. A known terminal
assignment supplies a limited expected-path control, not genome-wide ground truth. Neither direct
GRCh38 nor lifted CHM13 is automatically the winner; inspect discordant loci and callable regions,
and use independent truth data when making accuracy claims. External annotation tools' supported
assembly/contig sets must be checked for the particular tool and release.
