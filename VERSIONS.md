# Y analysis versions and provenance

Last checked **2026-12-30**. Scope covers cross-assembly markers, placement
diagnostics and the public Ötzi tree comparison. For individual run inputs,
use the [run ledger](RUNLOG.md) and the original companions.

## What to freeze

* **Published or registered work** keeps its source roster, identities,
  nomenclature, definitions, missingness, thresholds, read selection and
  outcomes. Preserve the [local tree](markers/tree_local.tsv) with the
  analysis revision. Record later catalogue interpretations alongside it.
* **Regression tests** keep the exact references, chains, marker bytes,
  preprocessed panels, topology, software, options, callsets, families and
  masks from the named run. Keep both successful and rejected rows.
  A rolling URL cannot reconstruct a historical file by itself.
* **Exploration** uses a fresh dated directory. Prefer the checked December
  releases below for new experiments. Compare one changed input at a time
  against the frozen results. Rebuild indexes, aliases, reciprocal and
  flank audits, matched calls, masks and leakage checks where affected.
  Keep alternate trees separate until node mapping and specificity have
  been checked. Evaluate proposed rule changes on new families.

For each refresh record the retrieval date, release date or commit, source
URL, licence, raw byte hash, transformations and hashes of the outputs.
Record the code revision, JVM, actual launcher and jar, tool arguments,
reference assembly and sidecars. Keep private paths, sample identifiers and
per-sample output outside Git. Existing [status and comparison provenance](annotate/README.md#marker_provenancepy)
binds definitions and reports but does not freeze all upstream resources.

## Public marker snapshot

The [checksums](annotate/public-y-20261230.sha256) cover the public snapshot
layout. A local copy is under `/mnt/mirrored/bio-tools-public/2026-12-30`.
The mirror also has the original crosswalk and flank companions, with
run-specific paths. Its own `SHA256SUMS` includes those files. Set
`REPO_ROOT` and `SNAPSHOT` to absolute paths.

```sh
(cd "$SNAPSHOT" && sha256sum -c "$REPO_ROOT/annotate/public-y-20261230.sha256")
```

| Resource | Regression or historical input | December check |
|---|---|---|
| YBrowse [hg38](https://ybrowse.org/gbrowse2/gff/snps_hg38.vcf.gz) and [hs1](https://hs1.ybrowse.org/gbrowse2/gff/snps_hs1.vcf.gz) | Local hg38 VCF dated 2026-02-23 and hs1 dated 2024-09-12 | hg38 dated 2026-12-30 changed. hs1 is byte-identical. Header dates refer to the exports. Keep the YSEQ and Moritz Berger CC-BY-SA notices. |
| [Yleaf 4.1.4](https://github.com/genid/Yleaf/tree/a2368eaaf08c0af53063514ed435d9e844b0ac1e/yleaf/data) | Default hg38 positions and tree for voting, FTDNA and ISOGG tables for review | [4.1.9](https://github.com/genid/Yleaf/releases/tag/v4.1.9), December 18, [a230e4f](https://github.com/genid/Yleaf/tree/a230e4fdd0d86c2e2b0e222a014a9d9bfe1fe523/yleaf/data) has identical bytes for all three hg38 tables and all three corresponding trees. Snapshot flattens `hg38/` and `hg_prediction_tables/` into `yleaf/` for comparison. Pass the original directory layout to the tools. |
| [FamilyTreeDNA public tree](https://www.familytreedna.com/public/y-dna-haplotree/get) | Yleaf's bundled FTDNA files | JSON ID 8704, published 2026-12-18, 112,880 nodes. Preserve the decoded JSON before parsing. Use positive positions with matching oriented alleles for the [specificity review](RUNLOG.md#how-often-one-site-decides-the-endpoint). See the [G branch changes](iceman-y/research/2026-12-30-tree-review.md). |
| [YFull G-L91](https://www.yfull.com/tree/G-L91/) and [G-L166](https://www.yfull.com/tree/G-L166/) | Dated source lists and [Test B limitations](SITUATION.md#registration-reconciliation) | YTree 14.08.00, December 16. Saved HTML is a branch view, insufficient to reconstruct every historical block member. Page bytes can vary independently of the tree. |
| [ISOGG](https://isogg.org/tree/index.html) | Historical names and [bundled position file](https://github.com/genid/Yleaf/blob/a230e4fdd0d86c2e2b0e222a014a9d9bfe1fe523/yleaf/data/hg38/isogg_positions_hg38.txt) | The indexed [history](https://isogg.org/tree/ISOGG_YDNA_Version_History.html) describes 2019–2020. Direct G and SNP-index fetches returned HTTP 403. Current official G definitions remain unverified. |

### Ancient read comparison

The [five-block audit](iceman-y/results/ftdna8704/README.md) checks
FTDNA 8704 against the local July `resources/marker_index.tsv.gz`
(SHA-256 `e9b32009cd6ccc56f73af925b3d77f5f5b85429202a9a3c977a862f457a7606f`).
The extract key is [Wang et al. Table S1B–C](https://pmc-oa-opendata.s3.amazonaws.com/PMC10504632.1/mmc2.xlsx)
(`57dfe14c16ff34f51985cfb678db5975949d738b959ce2e1fff76d8fcd6011ae`).
The [run ledger](RUNLOG.md#2026-12-30---ftdna-8704-ancient-evidence)
identifies the BAMs, software and validation. The December YBrowse
refresh does not replace these historical marker definitions.

### Effect of the new YBrowse export

Replayed the [broad preparation](RUNLOG.md#reproduce-the-placement-review)
through both audits, changing only the hg38 VCF. On the fixed 131,444 IDs,
90,652 passed reciprocal verification and 88,555 passed the flank check.
88,416 passed both with matching strand. Exact default-tree mapping gave
**88,223 loci**, a subset of the original 88,238. No retained definition or
path changed. Across the 124 distinct published terminal names the literal
alias positions, alleles and AA were unchanged.

All 15 missing single IDs now occur in comma-separated alias strings at
the original coordinate and allele pair. Thirteen retain AA. **Y66316 and
YP3831 have flipped AA**. Keep those conflicts out even if matching is
extended to aliases. The literal selection step can otherwise hide such
changes as absent IDs. The five [previous ancestry conflicts](RUNLOG.md#marker-definition-follow-up)
also persist. Rechecking both pinned native VCFs found no qualifying
record at any of the 15 omitted loci on either build. This specific update
therefore leaves all 308 families' vote inputs intact. The original panel
hashes and the replay's required hg38 input stay fixed.

## Liftover engines

The [frozen regression](SETUP.md#frozen-comparison-baseline) uses standalone
Picard 2.27.1 and GATK 4.6.2.0. For exploratory runs use [Picard 3.5.0](https://github.com/broadinstitute/picard/releases/tag/3.5.0)
or [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0)
with explicit backend selection. GATK reports embedded Picard 3.5.0 and
HTSJDK 5.0.0. The newer pair shares a Picard version. These releases were
already identified in SETUP.md. The new check actually exercised both.

Use the [setup commands](SETUP.md#provision-one-annotation-backend) with a
separate tool directory and the newer versions. Keep the distribution ZIP.
The [new checksums](annotate/liftover-20261230.sha256) include the upstream
asset digests and observed unpacked files. Check each release in its own
shell and point `GATK_LOCAL_JAR` at the matching local jar.

```sh
(cd "$TOOL_DIR" && sha256sum -c "$REPO_ROOT/annotate/liftover-20261230.sha256")
```

Replayed the [2,806-ID synthetic case](RUNLOG.md#2026-12-29---matched-marker-panels-and-rankings)
at repository revision `2a51b65` with `--yleaf-data "$YLEAF_DATA"` on
all four engines, OpenJDK `25.0.5.1+2-1-26.04.1-Ubuntu`, 1 GiB heap,
DP 3 and GQ 20. Each verified 2,709 loci and selected G-PF3147 on both
branches. All 20 top-level TSVs matched byte for byte and all five VCF
record streams matched after omitting headers, including rejects.
This covers the tested ordinary SNP conversions and native gVCF query.
It does not establish gVCF block conversion, general variant equivalence
or placement accuracy. No installer, mapping default or ranking rule changed.

## References and callsets

* The [crosswalk run](RUNLOG.md#2026-12-29---reciprocal-marker-crosswalks)
  pins both chain directions. The [strand controls](RUNLOG.md#sources-and-original-controls)
  pin the extracted chrY FASTAs used for marker checks. Keep the checks
  separate from whole-genome alignment.
* [Y12567](RUNLOG.md#y12567-and-competing-x-sequence) used BWA-MEM
  0.7.19-r1273 and the full `GCA_000001405.15_GRCh38_no_alt_analysis_set_masked.fna`
  (SHA-256 `f745eedd96e12448fb96e89837316d1b9262f7b9707c364cfe414d1c4238e49c`)
  and `chm13v2.0_maskedY_rCRS.fa.gz`
  (`50cc19a6f7c722b8953acc951120150aef4e8692613b4fbb02d1f0db5831a060`).
  These are file hashes, without separate attestation of BWA index contents.
* [BigTree, GRCh37, Phase 3 and chain pins](annotate/replay_bigtree_control.py),
  [Hallast workbook and manifest](annotate/replay_placements.py) and
  [NYGC, T2T, pedigree and Poznik pins](annotate/replay_native_y.py) are
  release-specific. Follow the [native reproduction](RUNLOG.md#reproduce-the-native-comparison).
  A new reference, newer release or different filtering creates a separate
  experiment. Reusing the same people across releases cannot confer independence.
