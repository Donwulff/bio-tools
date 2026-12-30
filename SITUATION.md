# Repository Situation Review

## Compact Handoff

Updated **2026-12-30**. The first review covered the research record through 2026-10-28
at `43273c02ce4a0bd788118d4da6c2a46460894d29`. The current tooling includes the December
follow-ups below. The [version ledger](VERSIONS.md) records current releases and the frozen
inputs. The [December G-tree review](iceman-y/research/2026-12-30-tree-review.md)
updates the catalogue interpretation. Local placements, registered outcomes
and private sample results remain unchanged.

| Checkpoint | What can be used now |
|---|---|
| October research review | [Evidence and registration reconciliation](#registration-reconciliation), reviewed Work files in [iceman-y/research](iceman-y/research/) and the [case verdict](iceman-y/README.md). Both PRs remain open as of the December check. |
| October tooling | Native gVCF interior-base lookup, all-state QC, callable/expected comparisons, [panel provenance](annotate/README.md#marker_provenancepy) and descriptive [allele depth](annotate/README.md#allele_depthpy). V1 and V2 resolver companions remain supported. |
| Liftover drivers | [Shared resources, configuration, backend and supervision](annotate/LIFTOVER.md#references-and-resources). Ordinary VCF batch conversion adds preflight and staged publication. Standalone drivers lack that publication guarantee. Full gVCF block conversion remains unsupported. |
| December 11 and 24 | [Source-record reject tracking](annotate/LIFTOVER.md#source-record-reject-evidence) in `a381359`, [Java and storage setup](SETUP.md) in `400576b`, batch index rebuild in `ffa4804` and [identity-chain test](RUNLOG.md#2026-12-24---real-backend-smoke-test-and-index-regression) in `c3e9a50`. These earlier checks did not settle cross-assembly identity. |
| December 29 | [Reciprocal chrY SNP crosswalk and comparison](annotate/LIFTOVER.md#reciprocal-chry-marker-crosswalks) in `d5e8730`. The [public two-backend checks](RUNLOG.md#2026-12-29---reciprocal-marker-crosswalks) distinguish successful conversion from reciprocal coordinates and correctly oriented ancestral alleles. |
| December 29 follow-up | [Matched rankings](annotate/LIFTOVER.md#rank-a-matched-panel) in `9223eb0`. Both backends selected 2,709 of 2,806 public IDs after 39 AA corrections. See the [run ledger](RUNLOG.md#2026-12-29---matched-marker-panels-and-rankings) for exclusions, synthetic controls and reproduction steps. |
| December 29 ranking review | Automatic selection now expands every clade from its own root. [Per-branch reports](annotate/README.md#reading-the-clade-report) distinguish candidate votes, callable rows and loci. See the [sensitivity results](RUNLOG.md#2026-12-29---ranking-sensitivity-and-reporting) and [frozen backend versions](SETUP.md#frozen-comparison-baseline). |
| December 29 scoring comparison | [Fixed-call results](RUNLOG.md#2026-12-29---fixed-call-scoring-comparison) and [comparison tool](annotate/README.md#y_rank_sensitivitypy) separate weighting, counting and ties. No defaults changed. |
| December 29 reverse controls | [Chain-independent strand check](annotate/README.md#check_marker_flankspy) and [677-site synthetic comparison](RUNLOG.md#2026-12-29---reverse-strand-controls) include A/T, C/G, missing calls and deliberate conflicts. The tested Yleaf T2T table retained hg38 alleles. Five YBrowse ancestry conflicts remain unresolved. |
| December 30 scoring stress test | [899 BigTree matches](RUNLOG.md#2026-12-30---bigtree-scoring-stress-test) exposed automatic winners with zero derived votes in 580 cases. Shared sources, phylogenetic imputation and a single callset limit this to a diagnostic. |
| December 30 path ranking | [Path-local voting and abstention](annotate/README.md#choosing-a-topology) replace automatic pooled votes. The [899-tip replay](RUNLOG.md#2026-12-30---path-scoring-replay) with the explicit Yleaf tree resolved 850 and left 49 unresolved. Label-only inference performed poorly. |
| December 30 placement review | [Single-site review](RUNLOG.md#development-controls) found one weight-sensitive disagreement and one compound label with compatible local topology. [Nine held-out families](RUNLOG.md#held-out-results) yielded nine same-letter calls on 951 loci and eight plus a tie on the broader panel. Only one primary endpoint matched the published node exactly. |
| December 30 native calls | [308 new families](RUNLOG.md#native-outcomes) matched all first letters on both builds with terminal sites withheld. Removing prior study variants exposed two ties and a within-letter divergence on each build. [Hallast follow-up](RUNLOG.md#orthogonal-support-for-hallast-endpoints) found direct hs1 support for all deeper winners and both tied candidates. |
| December 30 divergent branch | [Branch review](RUNLOG.md#2026-12-30---divergent-branch-review) favors DF27. Y88547 is assigned on both sides of the split in the alternate catalogue. Omitting it leaves only an upstream placement on the strict holdout. Scores and original outcomes are unchanged. |
| December 30 specificity | [Reviewed all 38 assignments](RUNLOG.md#review-of-the-38-missing-endpoints). A [single flagged site](RUNLOG.md#how-often-one-site-decides-the-endpoint) determined 11 of 306 strict winners per build. Removing all flags moves 12 upstream and leaves two ties. |
| December 30 genotype | [Y12567](RUNLOG.md#y12567-and-competing-x-sequence) shows X/Y competition in paired whole-genome remapping. The original matching hs1 alignment remains unverified. |
| December 30 versions | [New backends](VERSIONS.md#liftover-engines) matched the controls. [YBrowse changes](VERSIONS.md#effect-of-the-new-ybrowse-export) exposed alias losses and two AA reversals. [FTDNA 8704](iceman-y/research/2026-12-30-tree-review.md) now puts the Z6219 pair above L166. |
| December 30 ancient evidence | [Both Ötzi extracts](iceman-y/results/ftdna8704/README.md) support the FTDNA L166 block. Three fragments carry L166, two also carry L167. I5118 also has three interior Z6134 reads. Aesch7's opposing bases share one fragment. |
| December 30 candidate source check | [YFull roster and archive metadata](iceman-y/research/2026-12-30-candidate-source-check.md) document the modern Cagliari exclusions, CGG017683's existing no-power result, and three untested ancient leads with BAM/BAI deposits. |
| December 30 FTDNA Discover | [Public roster JSON](iceman-y/research/2026-12-30-ftdna-discover.md) shows I48091 at L166, I22615 and I27840 at Z6209, and seven uncertain entries directly at Z6215. The corresponding archives are recorded for a bounded coverage check. |

Use **`--verified-panel panel.ids --yleaf-data "$YLEAF_DATA"`** for matched
automatic rankings with the frozen Yleaf tree. Check each `ranking_decision`.
The verified panel alone leaves the driver in label mode. The driver selects and rechecks
the catalogues before resolving calls and choosing a clade. The [driver now requires
an explicit mode](RUNLOG.md#2026-12-29---explicit-dual-y-ranking-mode). Earlier commands
without a panel must add it or specify `--allow-unaudited-rankings` for exploration.
A later comparison cannot change those rankings. Preserve the full conversion and
rejects alongside both audits.

### Next work in order

1. **Test an explicit historical name crosswalk.** Start with Page23 and
   2611 in the [38-case review](RUNLOG.md#review-of-the-38-missing-endpoints).
   Keep original and candidate mappings separate. Test alias selection against
   all 15 [changed YBrowse IDs](VERSIONS.md#effect-of-the-new-ybrowse-export).
   Keep Y66316 and YP3831 excluded pending polarity evidence. Recompute
   masks for any new coordinates. Report sole ambiguous support alongside
   the winner before evaluating any scoring change on new families.
2. **Check competing X sequence and callability.** Screen the verified
   panel for other hs1 X intervals mapping to hg38 Y. Prioritize callable
   sites and direct votes for whole-genome checks. Seek the original
   [Y12567 hs1 alignment](RUNLOG.md#y12567-and-competing-x-sequence).
   Compare equivalent filtering before attributing the six deeper hs1
   placements to alignment. Preserve both strict ties and the divergence.
   Treat the 899 controls, nine Hallast families and 308 native families
   as previously evaluated cohorts. Use new families for evaluating
   changes informed by them. Keep the original 49 unresolved results separate.
3. **Review marker definitions.** The [additional checks](RUNLOG.md#marker-definition-follow-up)
   give one historical ancestral allele for M9406 and longer unique flanks
   for CTS11670. Seek independently polarized alleles for M9406, Y8325,
   YP2257, YP2258 and YP2260. Check the displaced Y29390 repeat with
   independent alignments. Keep these out of the frozen panels.
4. **Keep private QC separate.** For a future authorized analysis use the [three-way
   comparison](annotate/LIFTOVER.md#compare-the-verified-panel) on native hs1, lifted
   hg38 and direct hg38 with the same verified panel and thresholds. Compare native
   gVCF evidence separately. Review missingness and source losses before conflicts.
   Keep every identifier, expected path, call, audit and report external. No private
   run or block conversion is implied here.

Run `sh annotate/run_tests.sh` and `git diff --check` after changes. Commit validated work
in focused batches. Leave pushes and remote merges to an explicit request. See
[TODO.md](TODO.md) for supporting engineering tasks and [remaining decisions](#remaining-decisions)
for separate research questions.

## Start Here

| Question | Record to use |
|---|---|
| What is the current Iceman Y interpretation? | [Case verdict](iceman-y/README.md), with the qualifications below |
| Which observations and placements are reproducible? | [Committed public results](iceman-y/results/), [local tree](markers/tree_local.tsv), [run ledger](RUNLOG.md) |
| How were the selected EAGER BAMs reconstructed and remapped? | [Methods](METHODS.md), [pairing and DeDup troubleshooting](NOTES.md) |
| What goes wrong with hs1/GRCh38 liftover and comparisons? | [Liftover guide](annotate/LIFTOVER.md) |
| Which scripts implement each operation? | [Annotation tools](annotate/README.md), [mapping tools](mapping/README.md), [utilities](util/README.md) |
| Which tests were registered, and which remain open? | [Registrations](iceman-y/prereg/), [extension protocol](iceman-y/PROTOCOL_extending_analyses.md), open-work table below |
| Where are the newer Work assessments? | PR inventory below and the locally preserved [candidate assessment](iceman-y/research/otzi_literature_candidates.md) / [priorities](iceman-y/research/priorities_and_source_watch.md) |
| Can the workflow be kept in a notebook? | [Jupyter template](notebooks/otzi_reanalysis_template.ipynb); templates are not evidence of execution |

`NOTES.md` and `RUNLOG.md` are chronological working records. An early statement is not current
merely because it appears first. Later corrections, dated outcomes and their tables take precedence;
this review points to those corrections without rewriting preregistrations after the fact.

## Branches and ChatGPT Work

The October review found the tooling branch, local master and remote master together
at `43273c0`. That equality was a historical checkpoint. By the start of the 2026-12-29
follow-up local `master` had reached `c3e9a50` and the local tracking ref `origin/master`
was at `a381359`. Neither is a claim about the current remote tip.

**Rechecked 2026-12-29.** GitHub reported both PRs open and unmerged at the same head
commits. A direct Git comparison found no differences between the three local research
files and the corresponding PR revisions. Their contents are already available locally.
Only the remote PR dispositions remain open.

| Work item | Verified state | Content and consequence |
|---|---|---|
| [PR #7](https://github.com/Donwulff/bio-tools/pull/7), `research/otzi-literature-candidates-2026-10-27` | Open; head `2663d4c74cb8ce1946d909caa65c55e2ddd2f1f3` | Literature assessment and accession TSV; no reads downloaded or genotypes tested in that work |
| [PR #8](https://github.com/Donwulff/bio-tools/pull/8), `docs/otzi-research-value-and-source-watch` | Open; head `fd7264d69dc72d73f61ec7e93ec95536dd1df323` | Research-value assessment and source-watch description; no changed placements or registered outcomes |

The two PRs add different documents from the July baseline; neither includes the other's full
assessment. Their exact reviewed source versions are
[candidate research](https://github.com/Donwulff/bio-tools/blob/2663d4c74cb8ce1946d909caa65c55e2ddd2f1f3/iceman-y/research/otzi_literature_candidates.md),
[accession crosswalk](https://github.com/Donwulff/bio-tools/blob/2663d4c74cb8ce1946d909caa65c55e2ddd2f1f3/iceman-y/research/otzi_literature_candidates.tsv), and
[priorities/source watch](https://github.com/Donwulff/bio-tools/blob/fd7264d69dc72d73f61ec7e93ec95536dd1df323/iceman-y/research/priorities_and_source_watch.md).
The continuation of this review copied all three documents unchanged into `iceman-y/research/`:
[candidate assessment](iceman-y/research/otzi_literature_candidates.md),
[accession crosswalk](iceman-y/research/otzi_literature_candidates.tsv), and
[priorities/source watch](iceman-y/research/priorities_and_source_watch.md). Source commits are
the PR heads above. This is local documentation integration, not a GitHub PR merge or a new
experimental result. Their source-date claims and inherited terminology are retained as historical
assessment text; the qualifications in this review and the current verdict govern interpretation.

PR #7's bounded shortlist is XAN027 (Y-capture manifest and filtering provenance first),
SEC002/I18968 (new versus previously merged library identity and target overlap), SP193 (shotgun
coverage gate), and I13517 (damage-selected data and locus callability). It also traces additional
Iceman tissue/water metagenomic deposits under PRJEB94382; retention of authentic host-Y reads is
unverified. None of these leads establishes a new branch, independent patriline or usable marker
depth. The PR records access gaps and stopping conditions rather than treating unavailable data
as absent. Its maternal literature update is a separate question from paternal placement.

PR #8 usefully separates value for Iceman, value for reusable tooling and feasibility. It reports a
monthly external source watch. The imported document preserves that report; this checkout contains
no verified scheduler configuration or watch
execution log; its current operation cannot be inferred from that prose. No separate completed
Z6499 discriminator-search result was located among the available PRs or committed tables.

## What Is Already Preserved

### Remapping and DeDup

The public D2049 checkpoints and final four-library totals are already recorded in
[METHODS.md](METHODS.md#current-experiment-snapshot-otzi-d2049-combined) and
[RUNLOG.md](RUNLOG.md#confirmed-counts):

| Checkpoint | Records |
|---|---:|
| Original D2049 BAM | 148,108,402 |
| Original merged `M_` records | 138,980,507 |
| Reconstructed input, including one synthetic mate per merged record | 287,088,909 |
| Primary alignments after remapping | 287,088,909 |
| D2049 primary-assembly, primary-alignment input to DeDup | 145,064,186 |
| D2049 output from DeDup | 138,328,921 |
| D2049 records removed by DeDup | 6,735,265 |
| Four-library merge before final DeDup | 668,715,804 |
| After final DeDup | 656,719,414 |
| Removed in final merged pass | 11,996,390 |

The reconstruction identity is `148108402 + 138980507 = 287088909`. Synthetic mates must be
removed before comparing with original molecule/read counts. The D2049 DeDup removals break down
as M=4,972,063, F=1,394,481, R=368,721; the name-join comparison reproduced the log. The reduction
between the original BAM and the final per-library output also includes assembly/alignment
selection, so that entire difference cannot be labelled duplicates.

Lessons retained from this session: establish F/R read-number flags before `samtools fastq`, disable
RevertSam sanitizing when preserving missing-mate records is required, restore prefixes/drop D
mates before DeDup, distinguish name grouping from coordinate order, and coordinate-sort actual
DeDup output rather than simply claiming it sorted in its header. Per-library deduplication followed
by merged deduplication was intentional; the algorithm's singleton behavior remains a caveat.

### DeepVariant

Both small-model-on and small-model-off Iceman calls completed. The committed
[A/B summary](iceman-y/results/iceman_smallmodel_compare.summary.tsv) gives 38,024 shared-record
GT differences out of 5,010,771 (0.758845%) over all records and 671 out of 3,969,848 (0.016902%)
over shared PASS records. M201, L91, L166 and Z6208 retained their genotypes in the
[marker comparison](iceman-y/results/iceman_smallmodel_compare.y_markers.tsv).

These are concordance measurements, not measured error rates or proof that either model is better
on aDNA. The actual runs differed in region scope; the on run traversed zero-read non-primary
contigs for gVCF output. The correction in
[RUNLOG.md](RUNLOG.md#deepvariant-ab-plan-small_model-onoff) distinguishes executed commands from
the cleaner templates that were initially documented. No matched modern truth-set benchmark was
completed in the available record.

The long CPU-only inference and protobuf-heavy postprocessing did finish. Persisting intermediates
allows manual restart at stage boundaries; the interrupted run was not demonstrated to resume
inference midway through a partially written TFRecord. Container storage, logs and process state
must be inspected before starting a duplicate run. Output compression must be checked from content,
since the original bare `.vcf` and `.gvcf` names contained compressed data.

### Y Interpretation and QC

February's label ranking established derived markers but did not establish their phylogenetic order.
The July read-level work supports the project's **G-L166 placement**. Z6208 remains derived; its
treatment as a distinct downstream terminal node is rejected in the **local tree**, not its allele
call. The provisional PF3239 -> Z6219 -> L166 structure and the proposed Z6499 split are recorded
with statuses and limitations in the [case verdict](iceman-y/README.md).
The [FTDNA comparison](iceman-y/research/2026-12-30-tree-review.md)
places FGC5696, S19530 and FT191098 above L166. The [individual review](iceman-y/results/ftdna8704/README.md#other-ancient-evidence)
found 13 uncovered and two single ancestral observations across the five
informative intermediates. Seek new coverage before changing any roles. FTDNA groups
Z6499 with Z6494. The local read evidence cannot determine their order.

The committed local tree covers this G subtree, not every Y haplogroup. A modern control on another
branch needs its own verified topology kept with the external analysis. February's preliminary
VCF comparison does not complete the July proposal to validate the newer read-level placement stack.

The seven positively placed Swiss men occur at three sites; that is not seven demonstrated
independent paternal lineages. I5118 has one read each at FGC5696 and L166,
none at L167 and three derived reads at Z6134. The placement tables also
return Aesch7 at L166 with `weak_ancestral=1;single_marker`, so a
claim that I5118 is literally the only other tool-returned L166 placement needs that qualification.
The local Z6499 direction still rests on parsimony. An unresolved child or
no-call cannot establish a universally basal terminal-star assignment.

An expected derived marker called confidently ancestral is a useful discordance to investigate;
no-call measures missing evidence, which is especially common in pre-filtered aDNA. Neither is
automatically a caller error: recurrence, catalogue mistakes, contamination, paralogues, low depth
and reference/filter bias must remain distinguishable. `DP` describes depth, `AD` allele depth;
the ranker's DP sums do not count independent supporting molecules. Equivalent SNP aliases and
overlapping result files can otherwise inflate apparent support.

### Liftover and Modern Controls

The session includes completed modern VCF/gVCF conversion attempts and a preliminary comparison
with direct GRCh38 calls. Per-sample evidence belongs outside this repository. What is preserved
here is the method and its limitations in [annotate/LIFTOVER.md](annotate/LIFTOVER.md).

The earlier recommendation to trust direct GRCh38 automatically was not established by that
comparison. Three callsets made from the same reads are correlated. Concordance at familiar Y
markers is a useful control, while agreeing no-calls over millions of catalogue records is not a
general accuracy score. The VCF and gVCF marker panels and callable denominators must be matched.
Picard's treatment of gVCF blocks is an implementation limitation, not just a difficult reference
transition. Validation/naming share one implementation across marker queries and shell preparation;
discovery/config and backend argument building are shared by the later follow-ups below.

The subsequent 2026-10-28 code follow-up adds indexed native-reference lookup and all-state
quality filtering to the marker resolver, with synthetic regression tests. Drivers use that same
engine; old sample outputs were not regenerated. This does not repair Picard gVCF block conversion,
validate the preliminary modern comparison, or alter registered read-level outcomes.

The 2026-10-29 follow-up adds comparator duplicate/allele guards, callable-only agreement, explicit
expected-panel QC and safe reference staging/validation. Default reference checks are metadata and
small probes; full M5/byte-layout verification is opt-in. Synthetic tests validate these operations,
not any sample placement or the correctness of a supplied expected panel.

The next 2026-10-29 tooling batch consolidates reference discovery and local config loading across
the batch/dual-Y drivers and resource helpers. It fixes whitespace-split roots, config overriding CLI
paths and inconsistent resource defaults. Selection remains filename/path-based, not proof of FASTA
assembly/content. Both drivers require explicit permission for known extended filenames. Backend
choice/invocation was still pending at that checkpoint; the backend follow-up below completes that
consolidation without regenerating scientific outputs or validating full gVCF conversion.

The backend follow-up uses `liftover_backend.py` for both tools across the batch, dual-Y and reference
staging paths, with explicit mode selection and consistent option handling. GATK cannot safely carry
space-containing JVM values through its inspected launcher, and Picard wrappers can override JVM
environment options; these limits are explicit rather than hidden by fallback. Version/resource
hash provenance and publication safety outside the batch remain open.

## Open Work, Without Reopening Completed Experiments

### Registration Reconciliation

This is a dated reading of existing records, not an amendment to their predictions or outcomes.
The original [Z6219 registration](iceman-y/prereg/Z6219_node.md) remains intact alongside the
separate [Test C registration and outcome](iceman-y/prereg/testC_aesch_muttenz.md).

| Question | What the existing records establish | What remains unresolved |
|---|---|---|
| Original P3 / Test C PC2: a split at Z6219 | Test C reports all five callable individuals derived, with no split; uniformity was explicitly registered as uninformative | Do not mark the original split prediction fulfilled by Test C's PC1 result |
| Test C PC1: intermediate state beyond Oberbipp | The recorded outcome reports four individuals callable at both markers, three documented kin groups at two additional sites | This is site replication, not demonstrated independent patrilines; FC3 remains not evaluable |
| Original F2: Z6219-derived but PF3239-ancestral or outside G | Test C reports no ancestral backbone calls and derived Z6043 in four of the five Z6219-callable men; their direct PF3239 rows are two uncovered and three one-read damage-prone no-calls | Z6043 is an equivalent block marker, not a direct PF3239 call; these no-calls cannot be turned into a completed per-person F2 test |
| Test B source membership | The committed marker list contains 22 resolved positions and the existing scan used those positions | Its title refers to 32 source groups; the complete authoritative source roster and ten unresolved groups are not reconciled by that title or a later live tree |

Any new independent-sample study, FC3 repair or protocol-D validation needs its own prospective
decision rules. A documentary cross-reference cannot supply the missing observation or repair a
rule after its outcome is known.

### Remaining Decisions

| Item | Current bounded status / next action |
|---|---|
| Work PRs #7 and #8 | Source documents preserved locally at the reviewed commits; remote merge/disposition remains pending, with no changed results |
| Z6219 registration P3/F2 | Documentary reconciliation above preserves both outcomes; any formal dated addendum must retain their distinct predictions and missingness |
| Test B source membership | 22-position execution exists; reconcile the authoritative 32-group source roster and ten unresolved groups before claiming an exhaustive test |
| Reverse mappability | Unrun: simulate non-Y/paralogue-origin reads accepted on Y; locus-origin recovery alone does not measure this |
| Z6499 direction | No completed search for derived Z6499 / ancestral L166 found; inspect the separate Work result if one becomes available before duplicating it |
| Z6135/Z6209 (protocol D) | Post-hoc observation; prospective validation or explicit disposition remains required |
| FC3, supplement parsing | FC3 repair needs a separate registration/rerun; independent spreadsheet-parser check remains unrecorded |
| Modern three-way QC | Repeat with identical marker definitions, native gVCF evidence, explicit missingness and trusted expected-path definitions; keep every result external |
| Liftover tooling | Reference checks, shared discovery/config/backend, standalone process supervision and ordinary-VCF batch preflight/staged publication implemented; tool/resource provenance and other drivers' publication safety remain open, as does gVCF block conversion |
| Marker comparator | Reciprocal chrY VCF SNP crosswalks, callable/expected reports, AD, panel hashes and source rejects. Matched catalogues recover eligible retained AA after a second audit. [Reverse controls](RUNLOG.md#2026-12-29---reverse-strand-controls) check orientation and synthetic states. Independent placement validation remains open. |
| Marker resolution/quality | Native-reference block lookup, all-state thresholds, source/emitted-panel hashes and status bindings implemented with synthetic tests; matched-panel sample QC and broader allele validation remain pending |
| Ranking output | Matched mode filters before clade selection. Prefix expansion and branch reporting fixed. Four scoring combinations evaluated on synthetic calls. Independent validation remains open |
| Novel scan and external callers | `y_novel_scan.py` is still absent. [Forward Yleaf and pathPhynder controls](RUNLOG.md#external-caller-controls) passed. [Reverse Yleaf controls](RUNLOG.md#deliberate-conflicts-and-omissions) exposed a T2T allele orientation problem in the tested revision. Real-data placement and installation from scratch remain untested here. |
| Broader analyses | Exomiser/PharmCAT, phenotype review and multi-platform modern integration were discussed, not completed in this record |

The tree tests check code and the local topology's encoded rules. The October review ran
the existing 40 checks and reproduced placements from the committed public pileups in
temporary storage. It did not remap samples, change thresholds or rerun claim-bearing
experiments. See the dated [review ledger](RUNLOG.md#2026-10-28--situation-review).
