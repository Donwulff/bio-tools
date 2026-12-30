## annotate - VCF file annotation and manipulation

See [LIFTOVER.md](LIFTOVER.md) for the reference/conversion guide and known comparison limits, and
[the situation review](../SITUATION.md) for evidence status and the locally preserved Work assessments.
Current Iceman placement uses read-level pileups and the local tree. VCF label rankings remain exploratory.

### annotate_y.sh
Historical script used for annotating Tyrolean Iceman GRCH38 mapped Y-chromosome with ISOGG gbrowse data.
Illustrates liftover from Hg19 to Hg38 for features from gbrowse exported annotations tracks.
Finally, creates tabix file from genomic feature file and uses it to annotate sample variants.
Has not been tested with current output files.

### y_haplo_from_vcf.sh
Legacy chrY marker workflow for VCF input.
Current development uses `y_haplo_from_markers.py` + `y_path_rank.py` as the canonical engine.
Keep `y_haplo_from_vcf.sh` mainly for backward compatibility with older runbooks.

### y_haplo_from_markers.py
Python marker resolver for VCF/gVCF sample inputs and marker definitions from either VCF or GFF3.
Resolves marker rows to `derived|ancestral|nocall|ambiguous|filtered|other|unknown`,
and writes:
- `<prefix>.marker_status.tsv` (all marker statuses)
- `<prefix>.derived.tsv` (derived-only rows after filtering)
- `<prefix>.unplaceable_derived.tsv` (derived rows with unplaceable labels, with a header)
- `<prefix>.summary.txt`
- `<prefix>.provenance.json` (marker sources, emitted definitions and status-table binding)
Notes:
- For marker GFF3 input, `yfull_node` is preferred for `HG` when available (fallback: `ycc_haplogroup`).
- Marker/source ordering does not need to be pre-sorted.
- `--reference` supplies the sample assembly's indexed FASTA for interior gVCF block bases; it
  requires pysam and existing nonempty `.fai` (plus `.gzi` for BGZF). No reference index is created
  implicitly. Both `<*>` and `<NON_REF>` reference blocks are supported. Without a reference,
  interior block markers are `nocall` with reason `reference_required`, not copies of the anchor REF.
- `--min-gq/--min-dp` now apply before **all** output states and summaries. Missing or sub-threshold
  values and excluded site filters produce `filtered`, retaining GT/GQ/DP and the exclusion reason.
  The ranker counts these as no-calls (default weight zero); the comparator retains `filtered`.
- The original 13 columns remain in order; column 14 is `reason` (`.` for a resolved call).
  Columns 15-21 append allele-depth/context fields (see below). `marker_status.tsv` and `derived.tsv`
  remain headerless. Older 13/14-column tables remain readable by
  the ranker/comparator, but contain no new filter/reference validation and must not be relabelled.
- For blocks, DP reports conservative `MIN_DP` when present, otherwise DP. Zero effective block
  depth is not allele evidence; indel markers in blocks remain explicit no-calls. DeepVariant mode
  permits `FILTER=.` on reference blocks, but not on ordinary variant records.
- No sample analyses were rerun for this correction. Use a fresh output prefix for new results;
  see [LIFTOVER.md](LIFTOVER.md#comparing-native-hs1-lifted-hg38-and-direct-hg38).
- New provenance companions are emitted automatically, including when called through a driver.
  Keep each `.marker_status.tsv` with its matching `.provenance.json`; see the contract below.
- TSV writing now uses consistent CSV-style field quoting (tab delimiter, LF), preserving literal
  quotes in marker labels through the existing CSV readers. Ordinary unquoted field encoding and the
  first 14 column positions are unchanged; AD does not change marker/genotype classification rules.

Focused annotation tests use synthetic inputs. Indexed-reference checks need
pysam and placement checks need Biopython.

```bash
sh annotate/run_tests.sh
```

### allele_depth.py
Shared, descriptive FORMAT/AD projection used by the canonical resolver. New runs append these
seven columns to every status/derived/unplaceable row; no additional data file or CLI switch is needed:

| Column | Meaning |
|---|---|
| `sample_pos` | Position of the chosen sample record (the block anchor for a gVCF block) |
| `sample_ref`, `sample_alt` | Its original REF and ordered ALT strings |
| `ad` | Its raw FORMAT/AD value, not INFO/AD or DP |
| `ad_ancestral`, `ad_derived` | Exact allele-matched vector components, or `.` when unavailable |
| `ad_reason` | `.` for complete mapping, otherwise an AD-specific diagnostic |

AD is allele-indexed, with the reference component followed by ALT components; this follows the
[VCF specification's FORMAT/AD contract](https://samtools.github.io/hts-specs/VCFv4.5.pdf).
Policy `bio-tools.ad-exact-alleles/v1` requires a parsed `Number=R,Type=Integer` declaration, matching
vector length and nonnegative decimal counts or explicit missing entries. The declaration check
reads the original header, not a regional tool's potentially deduplicated/rewritten header.
Missing/unsupported or duplicate declarations, malformed FORMAT metadata, malformed vectors and
duplicate sample alleles preserve raw context but withhold mapped counts. This declaration check
is not full VCF validation. INFO/AD and local-allele
LAD are not substitutes. Raw AD comes from the selected sample/record, not a mixture of records.

Ancestral/derived components follow exact allele strings, not GT indices or an assumption that the
first sample ALT is derived. Sample REF/ALT swaps and multi-ALT records are supported. SNP projection
requires the same position and a one-base sample REF. Exact indels require both contrast alleles to
be present and sample REF to be one of them; a shared anchor across differing indel spans is not
enough. There is no implicit normalization, complementing, liftover or read recounting. The marker
resolver's existing ancestral/derived inference is unchanged. With `--reference`, AD projection also
checks the native sample REF independently of genotype/filter eligibility.

`0` is an explicit component value; `.` is unavailable. A partial vector can retain a known component
with `partial_ad`; an allele absent from the vector gets `ancestral_allele_absent` or
`derived_allele_absent`, never inferred zero. Symbolic placeholders do not represent a particular base.
Mapped counts are withheld for **all** gVCF blocks, even at the anchor (`gvcf_block`). Their raw AD and
anchor remain visible; neither block AD nor MIN_DP is expanded into per-marker support. This is our
conservative export policy, distinct from native block genotype lookup; see the
[GATK gVCF/block description](https://gatk.broadinstitute.org/hc/en-us/articles/360035531812-GVCF-Genomic-Variant-Call-Format).

Filtered, mixed or missing-GT records can still have descriptive AD. Their existing status/reason,
quality gates, ranking weights and expected-panel outcomes do not change. AD is caller-provided
depth, not independent molecules or a new confidence score. It need not sum to DP; see the
[GATK AD/DP discussion](https://gatk.broadinstitute.org/hc/en-us/articles/360035531692-VCF-Variant-Call-Format).
No DP substitution, new AD threshold, per-alias summation or derived-read total is introduced.

The comparator appends the same fields to its matrix and expected-state reports, without reordering
native AD vectors when complement permission is enabled. Legacy 13/14-column inputs get `.` counts
and `not_exported_legacy`; absent markers get `missing_marker`. The reserved 21-column layout is
recognized even without a companion (still unverified); other extra widths get
`unrecognized_extension`, not guessed AD. Existing report column prefixes and pairwise metrics stay
unchanged. Modern AD tables remain private analysis outputs outside git.

Synthetic projection/parser/CLI/ranker regressions: `python3 annotate/test_allele_depth.py`.

### marker_provenance.py
Shared, versioned fingerprint/JSON helpers for the resolver and comparator. This is artifact
integrity/provenance bookkeeping, **not** authentication, an official catalogue release label,
assembly validation or a new scientific result. No old results or expected panels are regenerated.

The resolver now writes schema `bio-tools.marker-resolution/v2` with:
- Raw SHA-256/byte counts for the supplied marker file and available `.tbi`/`.csi` companions.
  Compression bytes and headers count: two gzip representations of the same text can differ.
- An ordered hash/count of the definitions actually emitted, after the existing parser's chromosome,
  format and duplicate rules. GFF3 still emits point SNP records only and keeps the first `(POS,ID)`;
  this patch neither expands indel support nor changes that policy. VCF duplicates remain rows.
- A raw SHA-256/byte count binding the complete `.marker_status.tsv`, plus column schema, parser
  policy, filter thresholds, chromosome, input/sample selector and declared reference path.
  V2 declares the 21-column layout and known AD projection policy. The verifier still accepts V1's
  original 14-column schema; it checks observed widths before filtering rather than silently
  reinterpreting old columns. Empty tables are valid under either declared schema.
  Sample contents are hashed only with `--hash-input` (original file, before any temporary
  indexing). Reference contents are not hashed; paths are context, not identity proof.
  The full status table is bound, not every derived/summary output or the whole workflow.

Definition hash contract `bio-tools.marker-definitions/v1`:
1. Start SHA-256 with one ASCII JSON line containing `[schema, columns]`.
2. For each row, append one ASCII JSON line of the first eight string fields in order:
   `chrom,pos,id,ref,alt,aa,hg,isogg`. JSON uses `ensure_ascii=True`, separators `(',', ':')` and LF.
3. Preserve strings, row order, labels, allele representation and duplicate multiplicity. GT/GQ/DP,
   source/status/reason and the AD extension are excluded. These are definition hashes, not
   biological-equivalence hashes. This V1 definition hash is unchanged by the V2 status extension.

The comparator automatically verifies a discovered resolver companion's schema, status bytes and
full ordered definitions **before ID filters or duplicate collapsing**. Stale, malformed, dangling
or unsupported-version companions fail before reports open. The original marker source need not
still exist; verification checks the recorded binding, not the original catalogue again. A source
hash does not establish that the source was correct, current, official, complete or correctly indexed.
Tables without discoverable companions are accepted as `missing_legacy` with a warning; use
`--require-provenance` to fail instead. Do not invent historical provenance for an old table.

The comparator writes schema `bio-tools.marker-comparison/v2`, recording input and companion byte
hashes, verification states, ID-list/regex options, key/duplicate/complement policies, optional
expected-panel source and semantic hash, selected definition hashes/counts, and the bytes of every
TSV report. Selected definitions are ordered by the lexicographic **comparison key**, not source or
matrix row order. Compare these hashes under the same `key_mode` and schema. Reordering source rows
does not change the selected panel; filtering or collapsing changes the selected view as appropriate.
Expected-state hash `bio-tools.expected-states/v1` uses the same JSON-line framing with columns
`id,status` and sorted ID/state pairs. Alias IDs remain separate; none of these counts is molecules.

Known hashes can reveal a panel mismatch; they do not resolve it. Native versus lifted coordinates,
REF/ALT swaps, complements, label changes and different selected marker sets may legitimately hash
differently. `--require-provenance` requires verified bindings, **not equal panels**, a trusted
crosswalk, equal thresholds or biological accuracy. Inspect the recorded settings and definitions.

Hashing streams marker-source bytes and input tables; output hashes are accumulated while writing.
By default the resolver does not scan huge sample gVCFs or FASTAs solely for hashing. Its panel
hash is constant-memory; the comparator still holds tables in memory and sorts its existing keys.
Stat snapshots catch common concurrent changes, not malicious edits that preserve metadata. Input,
filter and companion files cannot be clobbered through report paths, symlinks or hardlinks. Inferred
input-companion names are reserved even when missing: a comparison cannot create an incompatible
manifest beside a legacy input by reusing its prefix.

Each JSON is published last with a same-directory temporary file/replace. This is **not** multi-file
atomic publication, durability, rollback, resumption or proof that the latest attempted run succeeded.
Use fresh prefixes. An interrupted rerun may leave older JSON and partial outputs; byte binding
detects changed status tables/reports, but no general workflow recovery is added.

These companions can contain modern sample paths/selectors, hashes and dataset labels. Keep them
outside the repository along with the private analysis. `*.provenance.json` is gitignored as a safety
net, not anonymization. Tests use only synthetic files: `python3 annotate/test_marker_provenance.py`,
plus resolver/comparator integration tests in the focused runner.

### y_clade_consistency.py
Scores candidate clades against derived marker tables (`*.derived.tsv`) and reports
support/conflict metrics per dataset. Intended for side-by-side comparison across
published/legacy/new analysis branches.

### y_path_rank.py
With `--auto-clade`, rank supported root-to-node paths from a marker status
table. Each compatible callable locus votes once at its assigned node. Derived
votes score 1 (0.5 for C>T and G>A), ancestral votes −1. A path includes its
endpoint and ancestors. An ancestral marker on a sibling or downstream branch
contributes nothing to that path. Conflicting callable aliases fail. Skip loci
assigned to incompatible paths. Filtered, missing and unassigned observations
cannot contribute support.

A winner needs **positive direct evidence at the endpoint, a positive total
path score and a unique highest eligible score**. Equal scores remain unresolved,
including ties within one clade. Parent support alone cannot nominate a child.
A resolved path is a scoring result. Its reliability depends on the marker map.

#### Choosing a topology

- **Explicit Yleaf tree.** For the matched cross-assembly workflow use the frozen
  Yleaf 4.1.4 data directory with `--yleaf-data`. The ranker checks the matched
  audit and resolver companion, uses the verified hg38 definitions for either
  assembly, and requires one hg38 Yleaf row at the position with a matching ID
  (including comma-separated aliases), ordered alleles and a known node. It uses
  the tree's actual parents. It never uses the T2T allele file or fills missing
  nodes with catalogue labels. See the [replay and release hashes](../RUNLOG.md#2026-12-30---path-scoring-replay).
- **Local tree.** With `--auto-clade --tree markers/tree_local.tsv`, rank defining
  markers on the supplied topology. Require support under the local tree's
  ancestor checks and a published or provisional endpoint. The independent
  per-node report still goes to `--tree-out` (default `<out>.tree.tsv`).
  Read its status, conflicts and ambiguity before interpreting the ranking.
- **Label approximation.** With neither tree, the automatic ranking uses complete
  HG/ISOGG hierarchy segments. For example, R1a2 and R1a20 are siblings. It
  excludes conflicting roots such as M241 beside J, skips incompatible paths,
  and does not synthesize nodes from IDs. Coarse labels can still group distinct
  branches together. **Do not use this mode for placement.** Its performance
  was poor in the [public control](../RUNLOG.md#2026-12-30---path-scoring-replay).
- **Manual exploration.** Without `--auto-clade`, the configured prefix limits
  the historical candidate table. That mode retains synthetic ID labels, alias
  counts and `--nocall-weight` for exploration. It declares no winning clade.
  A supplied local tree still produces its separate placement report.

#### Reading the clade report

```sh
python3 "$REPO_ROOT/annotate/y_path_rank.py" \
  --input "$RUN/hs1_from_markers_lifted.marker_status.tsv" --auto-clade \
  --yleaf-data "$YLEAF_DATA" --assembly hs1 --crosswalk "$RUN/verified.crosswalk.tsv" \
  --out "$ANALYSIS_DIR/check.paths.tsv" --clade-report "$ANALYSIS_DIR/check.clades.tsv"
```

In automatic mode the clade report shows a representative best path per clade,
prioritizing eligible paths. Its callable counts and derived and ancestral votes
cover distinct contributing loci on that path. The path table lists eligible
paths within the winning clade. Depth summaries count one representative per
locus and cannot establish independent molecules. Neither DP nor AD affects
path scores. Automatic scoring uses only callable observations.

Check `decision` before using any row. Only `resolved` produces `selected=1`.
Other outcomes are `no_callable_path`, `no_derived`, `nonpositive`, `tie`,
`tree_conflict` (local support check) and `manual`. The global
`score_tie_size` counts eligible leaders. An unresolved automatic run succeeds
with a header-only path table. The clade report includes a placeholder row
when no paths could be scored.

The damage discount uses marker REF and the first ALT. Complementing both preserves
the discount for a biallelic SNP. Swapping them can change the score even when the
ancestral allele and call are unchanged. For a sensitivity check, repeat with fresh
output names and `--deam-derived-weight 1 --normal-derived-weight 1`. See the
[controlled examples](../RUNLOG.md#2026-12-29---ranking-sensitivity-and-reporting)
and `python3 annotate/test_y_path_rank.py`. The default weights are unchanged.

### replay_bigtree_control.py

Replay the [frozen public overlap screen and aggregate scoring check](../RUNLOG.md#reproduce-the-aggregate-control)
with Biopython, pysam and bcftools. `prepare` writes only a public marker ID list.
After both marker audits, `score` reads the frozen Phase 3 genotypes and prints
aggregate counts. Use `score --yleaf-data "$YLEAF_DATA"` for explicit tree
paths, `score` for the label approximation, or `score --historical` for the
original pooled control. Keep all working files external. This test holds genotypes
fixed and changes marker representation. It cannot validate independent placements
or compare native callsets. Keep these samples out of any held-out evaluation
of changes motivated by the results.

### replay_placements.py and review_bigtree_control.py

[Reproduce the placement review](../RUNLOG.md#reproduce-the-placement-review)
in external directories. These are aggregate checks on specific frozen public
releases. `replay_placements.py ids` prepares the broader Yleaf marker list
for the two audits. `review_bigtree_control.py` compares the original control
with support removed, equal derived weights and a disjoint set of additional
Phase 3 sites. These extra sites come from the same callset and participants.

For the separate Hallast comparison use `replay_placements.py fetch` to stage
or verify the nine selected assemblies and `assemblies` to score them after
withholding the published terminal loci. These modes use openpyxl for study
metadata. Fetch needs curl for missing files. Keep the study files, assemblies
and all identifiers outside the repository. See the [outcome definitions and
limitations](../RUNLOG.md#held-out-results) before interpreting first letters
or comparing terminal depth. Two orientations of the same assembly do not
measure native callset agreement.

### replay_native_y.py

[Replay the native comparison](../RUNLOG.md#reproduce-the-native-comparison)
on the pinned public GRCh38 and CHM13v2 chrY releases. This takes the original
VCFs, Poznik supplementary ZIP, both pedigrees, earlier marker audits and
Hallast study inputs. Keep the data and scratch files external. The command
reports only aggregate results. Use the [frozen protocol](native_y_protocol.txt)
for cohort exclusions and thresholds.

`native` scores the callable sites on each build. `joint` uses each person's
intersection. `no_mapping` retains first-letter comparisons without a unique
published terminal node. Compare `terminal_mask` with `site_holdout` to see
how much of the result survives removing earlier study sites. A later
Hallast section counts direct support for previously selected deeper nodes,
including tied candidates separately. It never uses the native genotypes to
choose between them. See the [limits on interpretation](../RUNLOG.md#native-outcomes).

### review_y_divergence.py

[Reproduce the divergent branch review](../RUNLOG.md#reproduce-the-branch-comparison)
with the pinned native releases. `prepare` writes public marker IDs for the
two lineages below the split in the alternate FTDNA tree. Run the reciprocal
and exact-flank audits, then `review`. It locates the divergence separately
on each build, checks sensitivity to omitting Y88547, and summarizes
single-node markers separately from the rankings. An allele can be correctly
oriented across assemblies yet occur on multiple branches. Keep these
retrospective diagnostics external and the original panel unchanged.

### review_y_specificity.py

[Replay marker omissions](../RUNLOG.md#how-often-one-site-decides-the-endpoint)
on the frozen native cohort. The default uses branching assignments bundled
with Yleaf. For an alternate public FTDNA snapshot supply both `--ftdna-json`
and `--ftdna-sha256` from the [version ledger](../VERSIONS.md).
Only the flag set changes. Each flag requires the same ancestral and derived
allele on separate branches at the same positive hg38 position. The
`single_changes_winner` count measures distinct original winners affected
by any single omission. The `decisive_*` counts measure individual omissions.
The `above`, `below` and `exact` totals compare simultaneous omission with
the original winner. Ties remain separate. No exclusion policy is applied
by the production ranker.

### y_rank_sensitivity.py

Compare path scores and historical pooled votes on two fixed status tables. Start from
a completed [matched run](LIFTOVER.md#rank-a-matched-panel). Use a fresh output
prefix outside the repository. This reuses the saved calls.

```sh
python3 "$REPO_ROOT/annotate/y_rank_sensitivity.py" \
  --hg38 "$RUN/hg38_from_sample_lifted.marker_status.tsv" \
  --hs1 "$RUN/hs1_from_markers_lifted.marker_status.tsv" \
  --crosswalk "$RUN/verified.crosswalk.tsv" --allow-reverse-complement \
  --yleaf-data "$YLEAF_DATA" --out-prefix "$ANALYSIS_DIR/sensitivity"
```

The second audit and resolver companions must match both complete tables. The
tool checks marker source hashes, definitions, paired coordinates, HG/ISOGG
labels and equal resolver settings. Reverse markers need explicit permission.
Compare callability and discordance separately. Each build retains its own calls,
including any missing or conflicting states across builds.

| Choice | Effect |
|---|---|
| `path` | Current automatic rule. Use the same frozen Yleaf directory as the driver. Omitting it selects the label approximation. |
| `candidate` (historical) | Each row votes once per distinct candidate for its top-level clade. Parent paths and synthetic ID labels count. Each candidate gets one contribution per supporting or conflicting row. |
| `locus` (historical) | Each CHROM/POS votes at most once per top-level clade and once per distinct candidate within the clade. A site with labels in several clades can vote once in each. |
| `default` | Derived C>T and G>A score 0.5 by marker REF/ALT. Other derived votes score 1. |
| `equal` | Every derived vote scores 1. Both weight choices score ancestral votes at −1. Other states contribute zero. |

Within a build, incompatible REF/ALT/AA definitions or opposing callable states
at one position stop the comparison before reports are written. A missing or
filtered alias never borrows another row's call. Counts do not use DP or AD.
The tool leaves the production ranker and its reports unchanged.

- **`*.summary.tsv`** gives two path decisions and four historical diagnostics
  per assembly. Only `path` rows can declare a winner. Whole-input callable
  counts include unlabelled sites. `voting_loci` counts compatible mapped
  sites in path mode. Historical first rows appear only as `pooled_first` and
  `pooled_candidate`.
- **`*.scores.tsv`** shows automatic path scores, including ineligible endpoints.
  The historical clade and candidate rows retain their deltas from pooled
  candidate/default and their score and evidence tie counts.
- **`*.provenance.json`** uses `bio-tools.rank-sensitivity/v2`. It records the
  topology, settings, weights, pairwise counts and input and output hashes,
  including Yleaf files when supplied. Keep modern data external.

See the [fixed-call experiments](../RUNLOG.md#2026-12-29---fixed-call-scoring-comparison)
before interpreting changes. The experiments measure sensitivity and provide no
independent placement truth.

### ytree.py
Loader, validator and scorer for the local Y tree in `markers/tree_local.tsv` — the one
machine-readable statement of which node sits above which. Marker lists and coordinate
files never carried topology, so `G-Z6219` above `G-L166` and `G-Z6499` below it lived
only in prose until this existed.

- `load_tree()` validates on read and raises rather than guessing: one root, no cycles,
  every parent known, every status from the fixed vocabulary, every marker on exactly
  one node, every node with at least one defining marker.
- `TreeScorer` calls each node from its **defining** markers only. `equivalent` markers
  are counted and reported but can never deepen a placement. `refuted` nodes are scored
  and printed but never appear on a path.
- `status_from_call()` translates `ylib.site_call()`'s vocabulary. One ancestral read
  stays a nocall, as that function intends; it is counted separately and surfaces as a
  `weak_ancestral` caveat on any derived call it sits under.
- `to_newick()` exports the tree for external placement tools (pathPhynder/phynder).
  Branch lengths are counts of defining markers, not time.

Run directly to check the file or export it:
```bash
python3 annotate/ytree.py --newick tree.nwk --markers-out markers.tsv
```

### y_tree_place.py
Places samples on the local tree from read-level pileup tables (`y_markers_pileup.py`
output), rather than from VCF-derived label tables. This is the path used by the recent
Iceman/Oberbipp/Aesch work.

```bash
python3 annotate/y_tree_place.py --pileup iceman-y/results/testC/testC_*.tsv \
    --out iceman-y/results/placement/aesch_muttenz_placement.tsv
```
- columns are found by name; files without them are skipped with a note, so a whole
  results directory can be globbed
- `--sample NAME` for single-sample tables that carry no `sample` column
- rows are deduplicated on `(sample, marker)`. The block files overlap on purpose —
  `L166_defining` and `yfull_L166_defining` share ten positions — so without this every
  derived and ancestral total would be inflated by the overlap
- writes a per-node table and a one-row-per-sample summary carrying the terminal node,
  its status, what the sample is excluded from, and any caveats

### test_ytree.py
`python3 annotate/test_ytree.py` — no pytest, no fixtures on disk. Checks the real tree
file loads, that eight classes of malformed tree are refused, and that the scorer still
reproduces the placements this project made from reads (Iceman at `G-L166` while derived
at the refuted `G-Z6208`; Swiss Neolithic men at `G-Z6219`; Sardinians at `G-PF3239`).

### run_iceman_y_compare.sh
Single-command driver for reproducible multi-branch Iceman chrY comparison:
- runs marker-state extraction (`y_haplo_from_markers.py`)
- runs path ranking (`y_path_rank.py`)
- writes combined reports (`key_markers.tsv`, `subtree_status.tsv`, `top_paths.tsv`)
Defaults target:
- auto-detected local files (`./iceman.vcf`, `./iceman.gvcf`, `./chrY_called_Iceman_tst_hg38.vcf.gz`)
- marker fallback: `annotate/data/snps_hg38.vcf.gz`
- optional overrides via env vars: `YCOMPARE_MARKERS`, `YCOMPARE_ICEMAN_VCF`, `YCOMPARE_ICEMAN_GVCF`, `YCOMPARE_SOLID_VCF`

### run_modern_y_experiment.sh
Driver for modern chrY experiments with assembly-safety checks.
It compares `chrY` contig lengths between sample VCF and marker VCF and stops on mismatch
unless explicitly overridden.
Status: compatibility helper. Prefer `run_y_dual_liftover_experiment.sh`.

Practical use:
- For hs1/CHM13 calls + hg38 markers, do **not** run direct assignment.
- First liftover marker sites to hs1 (or use native GRCh38 calls), then run marker-state extraction.
- Default output path is under the caller's working directory: `./experiments/...`
- Treat modern sample IDs and outputs as private: keep runs outside the repo and do not commit per-sample artifacts.

### fetch_ybrowse_markers.sh
Fetches the YBrowse hg38 marker VCF (`snps_hg38.vcf.gz`) into a chosen path
(default `./resources/snps_hg38.vcf.gz`), with optional fallback to an
existing local mirror if network fetch fails (`--fallback` or env `YMARKERS_FALLBACK`).
The fetched file is sanitized to remove invalid ALT definitions that can break
strict VCF readers.
By default it also fetches marker GFF3 to the sibling path (`snps_hg38.gff3`);
use `--no-gff3` to skip.
If `./bio-tools.cfg` defines `Y_RESOURCES_DIR`, default output is
`$Y_RESOURCES_DIR/snps_hg38.vcf.gz`.

### sanitize_marker_vcf.sh
Cleans marker VCF allele fields:
- removes ALT alleles equal to REF
- removes duplicate ALT alleles within a record
- drops records left with no ALT alleles

### fetch_liftover_chains.sh
Fetches `hg38ToHs1` and `hs1ToHg38` chain files to `./resources/chains/`
or `$Y_RESOURCES_DIR/chains/`, using UCSC mirrors with MARBL chain-name fallback.

### lib_liftover.sh
Shared shell helpers used by liftover drivers (`prepare_y_refs.sh`,
`run_y_dual_liftover_experiment.sh`, `liftover_to_hg38_batch.sh`):
- shared backend selection and dictionary/liftover invocation
- standalone driver entry into shared process supervision
- FASTA sidecar preparation (`.fai`, `.dict`)
- compressed-FASTA dictionary alias handling (`ref.dict` and `ref.fa.dict`)

Reference discovery is shared through `liftover_resources.py`; backend selection/argument building
uses `liftover_backend.py`. The shell helpers also load trusted local config before CLI parsing.
Sidecar validation now uses the same `reference_utils.py` implementation as marker queries. Empty,
malformed or mismatching existing sidecars fail rather than being overwritten. Set `SCRIPT_DIR`
to the annotate directory before sourcing the library. See [LIFTOVER.md](LIFTOVER.md).

### liftover_resources.py
One selector for the batch and dual-Y drivers: explicit reference paths, configured index/resource
roots, analysis-local `resources/ref`, then repository `mapping/index`. Paths are not whitespace-split
and no recursive filesystem search or download is performed by discovery. Base analysis references
are preferred; extended filenames require `--allow-extended-ref` in either driver. This is a filename
safeguard, not verification of the assembly or every contig. See
[resource configuration](LIFTOVER.md#resource-configuration) for precedence, defaults and limitations.

Both drivers, reference staging and the two fetch helpers now share the `BIO_TOOLS_CFG` loader.
An explicitly named missing config is an error; absence of default `./bio-tools.cfg` is allowed.
The file is executable POSIX shell, not an inert settings file: use only trusted local configs.

### liftover_backend.py
One selector/argument builder used by the batch/dual-Y drivers and dictionary preparation.
`--backend` / `LIFTOVER_BACKEND` accepts `auto`, `gatk`, `picard-jar`, `picard-cli`. Auto prefers a
supplied jar, then GATK, a discovered local jar, and finally the Picard wrapper; failures do not cause
fallback. The batch records selected backend paths/options in its manifest. JVM options are parsed
consistently without shell eval/globbing, including dictionary creation. An explicit empty `--java-opts` adds
no options. GATK mode refuses space-containing JVM values; direct jar mode preserves them. Picard CLI
uses child-scoped `JAVA_TOOL_OPTIONS`; wrapper command-line flags can override those values.
See [backend selection and limits](LIFTOVER.md#backend-selection),
[setup and persistent storage](../SETUP.md), and tool-version provenance.

### process_supervisor.py
`prepare_y_refs.sh` and `run_y_dual_liftover_experiment.sh` use this shared supervisor before
config/tool execution. Terminating their public PID with SIGINT, SIGTERM or SIGHUP stops their
working process group, with bounded escalation to SIGKILL for stragglers. Nested drivers stay in
the owning group; normal/failed exits also clean up leftover background tools. The batch reuses the
same startup/wait/cleanup runner, so cancellation after child creation cannot bypass its cleanup.
Arguments, streams, cwd and ordinary exit status are preserved.

No standalone rollback, resumption or atomic publication is added. SIGKILL/power loss and tools
that deliberately detach into another group are not covered. See
[supervision and limits](LIFTOVER.md#process-supervision). Regressions:
`python3 annotate/test_process_supervisor.py` and `python3 annotate/test_liftover_batch.py`.

### check_reference.py / reference_utils.py
Read-only checks for FASTA format, FAI structure, BGZF/GZI compatibility, dictionary names/lengths/
order, dictionary-alias consistency and indexed boundary access. Requires pysam for indexed probes;
plain gzip is rejected, regardless of the filename suffix. The shell helper creates missing
sidecars with existing backends, then validates them; this checker never rebuilds an invalid one.

```bash
python3 annotate/check_reference.py /path/to/native.fa
python3 annotate/check_reference.py /path/to/native.fa --check-md5
```

Default checks do not prove whole-sequence identity. `--check-md5` explicitly scans every sequence
to verify dictionary M5 values and FAI byte layout, so it costs a full reference read. GZI validation
remains structural plus access probes, not an exhaustive compressed-offset check. The full scan
streams lines (memory is bounded by a FASTA line and metadata, not the total genome size). Marker
queries use the same index checks without requiring a Picard dictionary.
Canonical dictionary naming is shared here instead of duplicated in shell and Python.

### prepare_y_refs.sh
Stages hs1 and hg38 reference FASTAs into `./resources/ref/` and ensures
required sidecars exist (`.fai`, `.dict`). By default it symlinks source
FASTA files; use `--copy` to copy. Use `--primary-only` to build staged
FASTA files containing canonical contigs only (`chr1-22,chrX,chrY,chrM` by default).
Staging accepts relative source paths, preserves BGZF `.gzi` and canonical dictionary sidecars,
and does not replace an existing target except to reuse an unchanged source symlink. Use a fresh
output directory for a new copy/subset; orphaned sidecars are rejected. Subsets get fresh indexes
for their new byte layout rather than copied source offsets. Failed extraction does not leave a
partial target FASTA.
The default GRCh38 staging name is now `hg38.fa`; use `--hg38-name` if another label is needed.
`Y_RESOURCES_DIR` changes the default staging root to its `ref/` subdirectory; `--out-dir` wins.

### run_y_dual_liftover_experiment.sh
Two-branch experiment driver for modern Y analysis:
- branch A: liftover markers `hg38 -> hs1`, then call against native hs1 sample
- branch B: liftover sample `hs1 -> hg38`, then call against hg38 markers
- branch C (unaudited mode with GFF3 markers): rank hg38-lifted sample with hg38 marker GFF3 (`yfull_node` labels) for terminal-style naming
- branch D: path ranking with auto top-level clade (default) or manual `--clade-prefix`
- branch E: condensed `top_paths.tsv` summary (top positive-score rows per dataset)

For cross-assembly rankings, pass [`--verified-panel panel.ids`](LIFTOVER.md#rank-a-matched-panel).
This checks and selects both marker catalogues before resolution, automatic clade selection
and ranking. It excludes GFF3 and keeps the original marker conversion and rejects.
Commands without a ranking mode now stop before conversion. For exploratory runs only,
`--allow-unaudited-rankings` restores the previous behavior with the original catalogues.
It cannot be combined with `--verified-panel`. A later audit cannot change `top_paths.tsv`.
See the [clade report](#reading-the-clade-report) and
[per-branch summary fields](LIFTOVER.md#rank-a-matched-panel) before comparing rankings.

The optional sample gVCF is queried on the native hs1 branch only, not lifted. GFF3 interpretation
is an additional hg38 branch, so different panels can yield different evidence. Rerunning only one
ranker leaves other reports stale; save matching run/script/resource revisions when comparing.
Each extraction uses its matching hs1/hg38 reference through the common resolver; pysam is required.
Optional `--min-gq/--min-dp` apply to all branches' marker states (default: unset).

Use a new or empty output directory (default under the caller's working directory: `./experiments/...`).
The native ordinary VCF is hashed for [source-side reject checks](LIFTOVER.md#source-record-reject-evidence).
Both conversions emit reject companions. Neither conversion accepts gVCF confidence blocks.
Run it from a private working directory for sensitive sample data.
Supports `--java-opts` (or env `PICARD_JAVA_OPTS`) for LiftoverVcf heap sizing.
Uses `RECOVER_SWAPPED_REF_ALT=true` to retain loci where reference/alternate
alleles are swapped between assemblies.
Accepts `--markers-gff3-hg38` to force a specific GFF3 marker file.
References can be passed explicitly from the index build; prefer the compatible base assembly to
large appended mapping references. The script validates reference sidecars and indexed access, but
does not establish whole-sequence identity by default; sidecar/probe checks and optional full MD5 validation
are described above.
If refs are omitted, shared discovery searches:
- `--ref-root` or `REF_ROOT`/`BIO_TOOLS_INDEX_DIR`/`INDEX_DIR`
- `$Y_RESOURCES_DIR/ref` when configured
- `./resources/ref`
- `mapping/index` under the repo root
Base analysis references are preferred across these roots, even when extended fallbacks are allowed.
By default the script rejects references that look like extended H3630/decoy sets;
use `--allow-extended-ref` only when you explicitly want that behavior.

Hard-won operational notes:
- For routine Y analysis, prefer non-extended refs (`chm13v2.0_maskedY_rCRS.fa(.gz)` and
  `GCA_000001405.15_GRCh38_no_alt_analysis_set_masked.fna`) to avoid decoy-driven confusion.
- Picard liftover is strict about reference sidecars; shared validation now checks their contents.
- For `ref.fa.gz`, the canonical dictionary is `ref.dict`; the helper aliases the previously
  miscomputed `ref.fa.dict`. Do not infer validity from the presence of either filename.
Canonical usage:
- Male sample QC + assignment cross-check: use this script.
- It is the maintained modern Y entrypoint.

### liftover_to_hg38_batch.sh
Batch liftover helper for ordinary hs1/CHM13 sample VCF files to GRCh38.
Designed for generating GRCh38 callsets for downstream tools (Exomiser/PharmCAT).
The shell entry point delegates to `liftover_to_hg38_batch.py`; there is one batch implementation.
Full gVCF conversion is **unsupported**: a streaming content check rejects `<NON_REF>`, `<*>`,
and nonvariant `ALT=.` records with `END`, regardless of filename or gzip suffix. Unused header
declarations alone are allowed; literal spanning-deletion `*` is not the `<*>` confidence allele.
See the [Picard gVCF limitation](LIFTOVER.md#picard-gvcf-limitation).
Optional `--primary-only` emits a canonical-contig subset
(`chr1-22,chrX,chrY,chrM`) per lifted sample.
Supports `--java-opts` (or env `PICARD_JAVA_OPTS`) for LiftoverVcf heap sizing.
Uses `RECOVER_SWAPPED_REF_ALT=true` to retain loci where reference/alternate
alleles are swapped between assemblies.
Canonical usage:
- For non-Y pipelines (including female exome), use this script for hs1 -> hg38 conversion.
- `--ref-hg38` can be omitted if your index root is discoverable via `--ref-root` or `BIO_TOOLS_INDEX_DIR`.
  `REF_HG38` and trusted local config are also supported. Extended reference filenames now require
  `--allow-extended-ref`, matching the dual-Y driver; their presence does not authorize auto-selection.
- Supply a new or empty dedicated `--out-dir`; populated directories and destination symlinks
  are refused. All inputs are scanned before reference-sidecar creation or output/report writes.
  Duplicate inputs (including hardlinks), colliding stems and malformed/truncated streams fail early.
- Paths containing spaces and dotted stems are preserved. An ordinary variant-only file with a
  `.gvcf` suffix is treated as VCF, not as a validated gVCF conversion; same-stem inputs collide.
- Accepted/rejected VCFs, reject provenance companions, indexes, optional primary subsets, `liftover_report.tsv`, `manifest.json`
  and tool logs are staged in a hidden sibling directory. The batch is published with one directory
  rename only after decoding, indexed reads, sample-header checks and record conservation pass.
  `--primary-only` still filters after conversion, not before the source scan.
- Failed/interrupted stages are retained with logs and a failure manifest, without partial final
  products. No automatic resume or overwrite is provided. Run locks prevent cooperating runs from
  sharing a destination; inspect stale locks after a crash rather than blindly deleting them.
- Requires Python/pysam, a supported GATK/Picard backend, samtools, bcftools and tabix. Backend/lifecycle regressions:
  `python3 annotate/test_liftover_backend.py` and
  `python3 annotate/test_liftover_batch.py` (also in `sh annotate/run_tests.sh`). These use a stand-in
  backend and real indexing/subsetting tools, not production sample conversion. An optional Java
  runtime check verifies JVM environment-option quoting, not Picard's scientific behavior.

See [batch lifecycle and limits](LIFTOVER.md#what-the-existing-drivers-actually-do) for recovery and
the difference between atomic publication, reference metadata changes and power-loss durability.

### compare_vcf_runs.sh
General run-vs-run VCF comparator for the same sample/reference.
Useful for DeepVariant A/B checks such as small-model on/off.
Outputs:
- all-sites and PASS-only overlap counts (`summary.tsv`)
- shared-site GT concordance (`shared_gt_diff`)
- per-run private/shared VCFs
- optional per-position comparison (`--regions-file`) for marker checks.

### marker_crosswalk.py

Audit a requested chrY SNP panel against the two marker VCFs, both indexed FASTAs and
both chain directions. The TSV preserves every requested ID and records exclusions.
Use [the crosswalk and three-way comparison commands](LIFTOVER.md#reciprocal-chry-marker-crosswalks)
before drawing conclusions across hg38 and hs1. A successful marker conversion can still
carry an incorrectly oriented ancestral allele. Optional `--panel-prefix` writes two
matched VCFs and rechecks them. Only a separate hs1 catalogue receives eligible reverse
AA corrections. Run `python3 annotate/test_marker_crosswalk.py` for synthetic regressions.

### check_marker_flanks.py

Check strand from the reference sequences without consulting a chain. This is a
second check on a requested panel, including A/T and C/G SNPs. Use the same literal
IDs, marker VCFs and indexed FASTAs as in the [catalogue audit](LIFTOVER.md#audit-existing-catalogues).

```bash
python3 "$REPO_ROOT/annotate/check_marker_flanks.py" \
  --id-list "$ANALYSIS_DIR/panel.ids" \
  --markers-hg38 "$HG38_PANEL" --markers-hs1 "$HS1_PANEL" \
  --ref-hg38 "$REF_HG38" --ref-hs1 "$REF_HS1" \
  --width 51 --out "$ANALYSIS_DIR/panel.flanks.tsv"
```

The tool checks both REF bases and requires complete A/C/G/T flanks in each
assembly. It takes 51 bases per side by default, omitting the SNP itself. It
searches both chrY sequences for that hg38 context and its reverse complement,
counting all overlapping hits regardless of centre base. Each chromosome must
have one hit at the declared position. A symmetric context cannot resolve strand.
Only then does the tool use the crosswalk's allele check to compare REF/ALT and AA.

The TSV gives the first failure or `supported` per ID, strand when resolved, allele
check, 1-based positions and total hits per chromosome. A dot means unavailable.
For example, `coordinate_mismatch_hs1` here means a unique exact context elsewhere
on hs1. A nearby sequence difference can prevent any exact hit. The companion
`<out>.provenance.json` binds the width, input hashes, result counts and TSV bytes.
Use fresh paths. Budget memory for both chrY strings and reads of both complete
FASTAs for hashing.

This diagnostic leaves the panel unchanged. The comparator still requires the
reciprocal chain audit. Uniqueness is limited to the two supplied chrY sequences.
It cannot establish read mappability, orthology or which ancestral assignment is
correct. See the [reverse controls and exclusions](../RUNLOG.md#2026-12-29---reverse-strand-controls).

### compare_marker_status_sets.py
Comparator for `*.marker_status.tsv` outputs across multiple datasets.
Useful for side-by-side checks such as:
- hs1 native vs hs1->hg38 liftover vs direct hg38 callset
- filtered marker subsets (e.g. terminal/trunk SNP IDs)
Outputs:
- `<prefix>.matrix.tsv`: original status/GT/DP/GQ/HG columns plus per-dataset coordinates,
  marker alleles, source and reason; ID-mode rows therefore retain both assemblies' positions.
- `<prefix>.summary.tsv`: per-dataset status counts and the legacy global-union agreement/flip
  table; optional expected-panel totals precede that final table.
- `<prefix>.pairwise.tsv`: explicit global/pair unions, shared keys, jointly callable counts,
  callable agreement percentage, distinct callable locus-pair counts and allele-check diagnostics.
- `<prefix>.expected.tsv`: only with `--expected-states`, one row per expected ID and dataset,
  including missing panel markers, filtered calls and ancestral/derived conflicts.
- `<prefix>.provenance.json`: source/table bindings, selected/expected panel hashes, filter policies
  and report byte hashes; see [the provenance contract](#marker_provenancepy).

Use `--key-mode locusid` only on a common assembly. For hg38 and hs1, use `--key-mode id`
with `--crosswalk` and one `--assembly NAME=BUILD` per input. This requires resolver companions,
matching source VCFs and unique definitions. Bare ID mode assumes external identity checks.
Duplicate dataset names, malformed rows and duplicate comparison keys are rejected before
reports are opened. Outside crosswalk mode, `--duplicate-policy collapse-identical` permits
only exact duplicate rows, reports the collapse and never chooses between conflicting calls.
Conflicting alias calls for the same locus and ancestral/derived contrast are also rejected.

Allele checks use the same ancestral/derived rule as the resolver (`marker_schema.py`). REF/ALT
swaps preserving biological alleles are allowed. Complemented **single-base** definitions require
`--key-mode id --allow-reverse-complement`; this is not proof of cross-assembly coordinate identity.
Incompatible definitions fail even if their reported statuses agree. Callable rows with unknown
allele definitions are rejected; unresolved rows remain visible as unverified evidence.

`callable_both` includes only derived/ancestral states on both sides. Filtered, missing, ambiguous,
unknown and other states do not enter that denominator; zero callable pairs give `NA`, not 100%.
Counts are per comparison key and may include aliases; `callable_unique_locus_pairs` exposes the
number of distinct coordinate pairs, not independent molecules. All-row agreement still includes
matching no-calls and missing/missing pairs and must not be presented as accuracy.

For expected-path QC use a user-supplied TSV with `id` and `status` columns, where status is
`derived` or `ancestral`. The full supplied panel is the denominator, even when an ID is absent.
Ambiguous multi-locus IDs and expected IDs excluded by other filters are rejected. The tool does
not infer a path, decide equivalence, or validate the expected panel as ground truth. Expected
totals count supplied IDs, not independent loci: equivalent aliases can represent the same allele. Keep modern
expected panels and every per-sample report outside the repository.

For a two-way comparison after [building and reviewing the audit](LIFTOVER.md#reciprocal-chry-marker-crosswalks),
supply an expected panel limited to verified IDs and retain the full audit separately.

```bash
python3 "$REPO_ROOT/annotate/compare_marker_status_sets.py" \
  --input "native=$RUN/hs1_from_markers_lifted.marker_status.tsv" --assembly native=hs1 \
  --input "lifted=$RUN/hg38_from_sample_lifted.marker_status.tsv" --assembly lifted=hg38 \
  --key-mode id --crosswalk "$CROSSWALK" --allow-reverse-complement \
  --expected-states "$ANALYSIS_DIR/expected-path.tsv" --out-prefix "$ANALYSIS_DIR/comparison"
```

Existing reports are refused unless `--force` is explicit; input files can never be overwritten.
That protection includes resolver companions and hardlink aliases. `--require-provenance` requires
valid companions for all datasets; default legacy compatibility is explicitly labelled unverified.
An old expected-state report requires the matching option or a fresh prefix to prevent stale
partial reruns. Validation precedes report creation, but later I/O failure is not transactional.
New 21-column inputs also export raw/contextual/mapped AD in the matrix and expected report; old
tables remain explicitly unknown, not DP-derived.

Optional `--reject-evidence SOURCE_DATASET SOURCE_VCF REJECT_VCF` annotates **source** rows with
verified record-level reject evidence in matrix/expected reports. Requires driver and resolver
companions; sample matching also requires `--hash-input`. It never assigns a reason based on a
missing target ID. See [both dual-Y examples and limits](LIFTOVER.md#source-record-reject-evidence).

### genos_annotate.sh
Genos Research provided exome VCF's have weird format which cointains NT=Not Targeted Regions and NC=No Call.
This script is intended to merge the Genos Research VCF with the variants in dbSNP to fill in ref-calls.
Different bcftools have had different behavior for merging SNP's, so this needs to be tested.
Two different merges are attempted, one for multiallelic and one for separate calls.
After merging, output is annotated with CADD and MCAP pathogenity values.
This script has some additional bits to try to check concordance against DNA.Land imputed genomes to see if we got merging right.

### install_htslib.sh
Installs prerequisites, gets and runs Thomas Krahn's BigY2 (hg38) annotation script.
Tested on Windows 10 with Windows Store installed WSL Ubuntu.
This script assumes you have only one BigY VCF zip in your Windows download folder(s).

### combine_tests.sh

### yoruban_to_rcrs.sh - Yoruban YRI mtDNA reference VCF to rCRS calls converter
