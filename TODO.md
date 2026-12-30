# TODO

Status updated 2026-12-30. Follow the [ordered handoff](SITUATION.md#next-work-in-order)
for cross-assembly QC. [SITUATION.md](SITUATION.md) also tracks research and PR status.
These tooling tasks do not authorize changes to registered thresholds or new sample analyses.

1. Completed: `mapping/revert-bam.sh` includes fastp `--interleaved_out`. Keep the pairing regression
   checklist; this fix does not prove that mixed SE/PE chunk boundaries are safe.
2. Completed under a different option name: `ENABLE_MARKDUP=false` skips both duplicate markers;
   `ENABLE_ALIGN` also gates alignment. No additional `NO_MARKDUP` variable is needed.
3. `util/build_env.sh`: pass build flags explicitly on `make install` (use `sudo env CFLAGS=... LDFLAGS=... LIBS=...`). Avoid `sudo -E` which drops env and triggers rebuilds without zlib.
4. `util/build_env.sh`: standardize zlib linking across tools (bedtools/bwa/samtools/bcftools) when using `../zlib/libz.a`.
5. `util/build_env.sh`: Node build should pin a supported Python (`PYTHON=/usr/bin/python3.11` or `--python=...`) to avoid Python 3.13 configure failures.
6. Liftover: shared reference/index/dictionary validation, safe reference staging, reference discovery,
   local configuration loading and GATK/Picard backend selection/argument building are implemented
   with synthetic tests. The [version ledger](VERSIONS.md) covers the Y workflow.
   Extend tool and resource provenance to unrelated workflows. Batch preflight, content-based confidence-record rejection,
   staged validation and atomic directory publication are implemented with synthetic lifecycle tests.
   These publication guarantees do not yet cover other experiment drivers. Standalone reference/
   dual-Y drivers now share process supervision, with PID-targeted INT/TERM/HUP forwarding and
   bounded group cleanup (synthetic-tested); deliberately detached tools and SIGKILL/power loss
   remain outside that contract.
7. gVCF: ordinary batch conversion now refuses confidence records based on content. Picard block
   preservation remains unvalidated; require a block-aware implementation and meaningful fixtures before
   advertising that capability. See [annotate/LIFTOVER.md](annotate/LIFTOVER.md).
8. Comparator: duplicate/conflict safeguards, callable-only metrics and explicit expected-panel
   denominators are implemented and synthetic-tested. Raw/contextual/ancestral/derived AD now
   appends to status tables and matrix/expected reports, without changing calls/scores.
   [Source-side rejects](annotate/LIFTOVER.md#source-record-reject-evidence) and
   [reciprocal chrY SNP crosswalks](annotate/LIFTOVER.md#reciprocal-chry-marker-crosswalks)
   are implemented. The December 24 batch fix rebuilds backend-created tabix indexes.
   [Matched catalogues](annotate/LIFTOVER.md#rank-a-matched-panel) retain both audits
   and correct eligible reverse-strand AA only in a new hs1 VCF. The [public follow-up](RUNLOG.md#2026-12-29---matched-marker-panels-and-rankings)
   reconciled all 69 marker rejects and excluded all 21 nonreciprocal hits on the test panel.
   Versioned source/table bindings, exact selected/expected panel hashes and report byte hashes are
   now shared with the resolver (synthetic-tested). V1/V2 bindings remain verifiable; tables without
   companions remain explicitly unverified and old tables do not acquire invented AD.
9. Marker resolution: interior gVCF lookup and all-state quality filtering are implemented with
   synthetic regressions (`annotate/test_y_haplo_from_markers.py`). Existing sample outputs were
   not regenerated. Source/emitted-panel hashes and status companions are implemented.
   [Reverse controls](RUNLOG.md#2026-12-29---reverse-strand-controls) now cover
   677 strand-checked sites including 129 A/T or C/G SNPs. Review the five conflicting
   ancestral assignments separately. See the [native paired-call checks](RUNLOG.md#native-outcomes).
   Block-indel interpretation remains unsupported.
10. Dual-Y requires an [explicit ranking mode](annotate/LIFTOVER.md#rank-a-matched-panel).
    `--verified-panel` filters before ranking. [Sensitivity tests](RUNLOG.md#2026-12-29---ranking-sensitivity-and-reporting)
    now cover swaps, complements, aliases and clade expansion. The summary records each
    selected clade. [Four scoring rules](annotate/README.md#y_rank_sensitivitypy) were
    compared on fixed calls. The [899-tip control](RUNLOG.md#2026-12-30---bigtree-scoring-stress-test)
    exposed sparse clades winning with zero derived votes. [Path scoring](RUNLOG.md#2026-12-30---path-scoring-replay)
    now requires positive support and reports unresolved cases separately. The
    [single-site and held-out checks](RUNLOG.md#2026-12-30---single-marker-review-and-external-placements)
    cover sensitivity and nine external families. The [native replay](RUNLOG.md#reproduce-the-native-comparison)
    adds 308 families. The [Y88547 review](RUNLOG.md#2026-12-30---divergent-branch-review)
    found an ambiguous branch assignment. The [specificity replay](RUNLOG.md#how-often-one-site-decides-the-endpoint)
    measured the depth cost. Follow the [alias and X/Y checks](SITUATION.md#next-work-in-order)
    and preserve the [frozen baseline](SETUP.md#frozen-comparison-baseline).
    Extend comparator freshness and schema checks to other drivers. Separate descriptive
    label/marker scores from topology-based placement. Do not present DP sums as supporting-molecule
    counts or tune scores on a known sample and report that as independent validation.
