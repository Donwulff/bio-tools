# TODO

Status updated 2026-12-24. See [SITUATION.md](SITUATION.md) for research/PR status and unresolved
registered work. Items below concern reusable tooling; they are not authorization to change
registered thresholds or rerun sample analyses.

1. Completed: `mapping/revert-bam.sh` includes fastp `--interleaved_out`. Keep the pairing regression
   checklist; this fix does not prove that mixed SE/PE chunk boundaries are safe.
2. Completed under a different option name: `ENABLE_MARKDUP=false` skips both duplicate markers;
   `ENABLE_ALIGN` also gates alignment. No additional `NO_MARKDUP` variable is needed.
3. `util/build_env.sh`: pass build flags explicitly on `make install` (use `sudo env CFLAGS=... LDFLAGS=... LIBS=...`). Avoid `sudo -E` which drops env and triggers rebuilds without zlib.
4. `util/build_env.sh`: standardize zlib linking across tools (bedtools/bwa/samtools/bcftools) when using `../zlib/libz.a`.
5. `util/build_env.sh`: Node build should pin a supported Python (`PYTHON=/usr/bin/python3.11` or `--python=...`) to avoid Python 3.13 configure failures.
6. Liftover: shared reference/index/dictionary validation, safe reference staging, reference discovery
   local configuration loading and GATK/Picard backend selection/argument building are implemented
   with synthetic tests. Remaining: complete tool/resource provenance and a repository-wide resource
   registry for unrelated workflows. Batch preflight, content-based confidence-record rejection,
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
   Source-side reject evidence for exact ordinary-VCF records implemented with driver companions;
   missing table IDs are not rejected loci. Remaining: trusted coordinate/allele crosswalks
   and broader production/allele validation. Synthetic identity-chain ordinary-VCF smoke tests
   with real Picard 2.27.1 and GATK 4.6.2.0 passed on 2026-12-24; backend-created tabix indexes
   are rebuilt. See [reject checks](annotate/LIFTOVER.md#source-record-reject-evidence).
   Versioned source/table bindings, exact selected/expected panel hashes and report byte hashes are
   now shared with the resolver (synthetic-tested). V1/V2 bindings remain verifiable; tables without
   companions remain explicitly unverified and old tables do not acquire invented AD.
9. Marker resolution: interior gVCF lookup and all-state quality filtering are implemented with
   synthetic regressions (`annotate/test_y_haplo_from_markers.py`). Existing sample outputs were
   not regenerated. Source/emitted-panel hashes and status companions are implemented. Remaining:
   broader reference/allele-orientation validation,
   and matched-panel expected-path QC; block-indel interpretation remains unsupported.
10. Ranking/reports: comparator output/stale-report guards are implemented; other drivers still
    need stronger rerun freshness and schema tracking. Separate descriptive
    label/marker scores from topology-based placement. Do not present DP sums as supporting-molecule
    counts or tune scores on a known sample and report that as independent validation.
