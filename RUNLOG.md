# Run Log (Otzi Reanalysis)

This file is the operator-facing ledger for reproducibility. Keep methods in `METHODS.md`, interpretation in `NOTES.md`, and put exact run invocations/results here.

For the current branch/PR inventory and a reconciliation of older interpretations, see
[SITUATION.md](SITUATION.md). Entries below retain their original dates; planned commands and later
corrections must be read together.

## Scope
- Dataset: Otzi 2023 resequencing BAMs, EAGER-style prefixed reads (`M_/F_/R_`), published in filtered form.
- Goal: reconstruct PE semantics where possible, remap, evaluate duplicate handling, and compare variant-calling branches.

## Privacy Guardrail
- This file is for ancient/public runs only.
- Do not record modern/private sample IDs, direct file paths, or sample-specific call summaries here.
- For modern/private runs, store outputs outside the repo and keep only generalized commands/templates in tracked docs.

## Canonical Inputs
- Baseline BAM: `<raw_data_dir>/iceman.oetzi.UDG_D2049_combined.mapped_rmdup.bam`
- Reference (primary run): `mapping/index/hg38p14DH3630O.fa`

## Path Conventions
- `<raw_data_dir>`: original input BAM location.
- `<analysis_dir>`: run-specific BAM outputs used as DeepVariant input.
- `<legacy_data_dir>`: legacy SOLiD-era VCF/marker files.
- `<output_dir>`: final DeepVariant outputs and comparison reports.
- `<repo_root>`: checked-out path to this repository.

## Key Decisions Locked
- Keep `mapping/revert-bam.sh` stage-gated (`ENABLE_ALIGN`, `ENABLE_MARKDUP`).
- Use explicit `samtools fastq` split stream before `bwa mem -p` for mixed PE/SE handling.
- For DeDup, use primary-assembly slice for production branch.
- Treat DeDup output as one branch; singleton-heavy over-pruning is a documented caveat.
- For Y dual-liftover experiments, default to non-extended refs; only opt into H3630/decoy references intentionally.
- Treat compressed-reference dictionary naming (`ref.dict` vs `ref.fa.dict`) as a required preflight item.

## Confirmed Counts
### D2049 prefix counts
- Source BAM: `M=138980507, F=5545558, R=3582337`
- `pair.prim.bam`: `M=136687692, F=5138191, R=3238303`
- `pair.prim_rmdup.bam`: `M=131715629, F=3743710, R=2869582`

### D2049 DeDup removals (log-consistent)
- Merged removed: `4972063`
- Forward removed: `1394481`
- Reverse removed: `368721`
- Total removed: `6735265`
- Exact rate: `4.64%` (`6735265 / 145035948`)

### Final merged pass (D2049-D2052)
- Before final DeDup: `668715804`
- After final DeDup: `656719414`
- Removed final pass: `11996390` (`1.79%`)

## DeepVariant Status
- Both Iceman model branches subsequently completed; the A/B results are recorded below. This
  section originally described the first run while it was still active.
- Ancient DNA branch: long `postprocess_variants` tail observed.
- Evidence of progress: active `pread64` streaming + high CPU in protobuf `_message.so`.
- Runtime caveat: non-primary contig scope with gVCF can create heavy postprocess overhead even with zero-read contigs.

## Historical Next Commands (February shortlist)
These were proposed next steps, not an outstanding queue. In particular, finalization and the
small-model comparison are complete. See [the situation review](SITUATION.md#open-work-without-reopening-completed-experiments)
for the current queue; no completed no-final-DeDup calling branch is established by this list.
1. Finalize Ancient DNA DV outputs, then snapshot stats:
```bash
bcftools stats <output_dir>/iceman.vcf > <output_dir>/iceman.vcf.stats
```
2. Run comparison branch without final merged DeDup (same DV settings), then diff callsets.
3. WES/WGS modern runs: enforce `--regions` on primary assembly; keep shard count conservative on laptop.

## DeepVariant A/B Plan (small_model on/off)
Run both branches on the same BAM/reference and same region list.

Region syntax note:
- `run_deepvariant` accepts space-separated contig list after `--regions` (confirmed in current runs).

Primary contig list used:
```bash
REGIONS="chr1 chr2 chr3 chr4 chr5 chr6 chr7 chr8 chr9 chr10 chr11 chr12 chr13 chr14 chr15 chr16 chr17 chr18 chr19 chr20 chr21 chr22 chrX chrY chrM"
```

> **Correction (2026-07-26): the two commands below were never executed as written.**
> Reconstructed from `~/.bash_history` and the DeepVariant log directories, the runs that
> actually produced the files on disk were:
>
> | branch | `--output_vcf` | `--disable_small_model` | `--regions` | logs |
> |---|---|---|---|---|
> | A | `/output/iceman.vcf` | `false` | *(none)* | `~/logs/` |
> | B | `/output/iceman-nosmall.vcf.gz` | `true` | `"chr1 ..."` | `~/logs-nosmall/` |
>
> `iceman_sm_on.vcf.gz` / `iceman_sm_off.vcf.gz` never existed. Both runs used
> `...sort_rmdup.coord.bam`. DeepVariant wrote BGZF into the bare `.vcf` name for branch A, which
> is why `~/iceman.vcf` is compressed and unindexed while `~/iceman-nosmall.vcf.gz` has a `.tbi`.
> A third invocation targeted `iceman.vcf` with `--disable_small_model=true`; it aborted
> (`~/logs2/call_variants.log` is 0 bytes, timestamped ~2 h *after* `iceman.vcf` was written) and
> did not overwrite it. Identity of the surviving files is confirmed independently by chrY hom-alt
> `GQ` max (58 = small model on, 25 = off) and by the `438` count at `PASS,GT=1/1,DP>=5,GQ>=30`.
>
> The lesson is documentation drift, not renaming: what was committed here was the *intended*
> command, and the executed one differed. Record commands by capturing them at run time.

Branch A (`small_model` enabled):
```bash
/snap/docker/3377/bin/docker run --rm --user "$(id -u):$(id -g)" \
  -v <analysis_dir>:/input \
  -v <repo_root>:/repo \
  -v <output_dir>:/output \
  google/deepvariant:1.10.0 /opt/deepvariant/bin/run_deepvariant \
  --model_type=WGS \
  --ref=/repo/mapping/index/hg38p14DH3630O.fa \
  --reads=/input/iceman.oetzi.UDG_merge_combined.mapped_rmdup.pair.prim_rmdup.sort_rmdup.coord.bam \
  --output_vcf=/output/iceman_sm_on.vcf.gz \
  --output_gvcf=/output/iceman_sm_on.g.vcf.gz \
  --num_shards=8 \
  --vcf_stats_report=true \
  --disable_small_model=false \
  --logging_dir=/output/logs_sm_on \
  --haploid_contigs=chrX,chrY \
  --par_regions_bed=/input/GRCh38_PAR.bed \
  --intermediate_results_dir=/output/dv_tmp_sm_on \
  --regions $REGIONS
```

Branch B (`small_model` disabled):
```bash
/snap/docker/3377/bin/docker run --rm --user "$(id -u):$(id -g)" \
  -v <analysis_dir>:/input \
  -v <repo_root>:/repo \
  -v <output_dir>:/output \
  google/deepvariant:1.10.0 /opt/deepvariant/bin/run_deepvariant \
  --model_type=WGS \
  --ref=/repo/mapping/index/hg38p14DH3630O.fa \
  --reads=/input/iceman.oetzi.UDG_merge_combined.mapped_rmdup.pair.prim_rmdup.sort_rmdup.coord.bam \
  --output_vcf=/output/iceman_sm_off.vcf.gz \
  --output_gvcf=/output/iceman_sm_off.g.vcf.gz \
  --num_shards=8 \
  --vcf_stats_report=true \
  --disable_small_model=true \
  --logging_dir=/output/logs_sm_off \
  --haploid_contigs=chrX,chrY \
  --par_regions_bed=/input/GRCh38_PAR.bed \
  --intermediate_results_dir=/output/dv_tmp_sm_off \
  --regions $REGIONS
```

Minimal comparison commands:
```bash
bcftools stats <output_dir>/iceman_sm_on.vcf.gz  > <output_dir>/iceman_sm_on.vcf.stats
bcftools stats <output_dir>/iceman_sm_off.vcf.gz > <output_dir>/iceman_sm_off.vcf.stats

bcftools isec -p <output_dir>/iceman_sm_cmp \
  <output_dir>/iceman_sm_on.vcf.gz <output_dir>/iceman_sm_off.vcf.gz

wc -l <output_dir>/iceman_sm_cmp/0000.vcf \
      <output_dir>/iceman_sm_cmp/0001.vcf \
      <output_dir>/iceman_sm_cmp/0002.vcf \
      <output_dir>/iceman_sm_cmp/0003.vcf
```

### Implemented VCF comparator (small_model on/off)
Reusable script:
- `annotate/compare_vcf_runs.sh`

Example command:
```bash
cat > /tmp/iceman_y_markers.tsv <<'EOF'
chrY	12915617	M201
chrY	13776249	Z6208
chrY	19483669	L91
chrY	21843737	L166
EOF

annotate/compare_vcf_runs.sh \
  -a <output_dir>/iceman.vcf \
  -b <output_dir>/iceman-nosmall.vcf.gz \
  --label-a small \
  --label-b nosmall \
  --out-dir /tmp/iceman_smallmodel_compare \
  --regions-file /tmp/iceman_y_markers.tsv
```

Observed Iceman A/B results:
- all sites:
  - totals: `5011174 / 5011174`
  - shared: `5010771`
  - private: `403 / 403`
  - shared GT diff: `38024` (`0.758845%`)
- PASS-only:
  - totals: `3987840 / 3970147`
  - shared: `3969848`
  - private: `17992 / 299`
  - shared GT diff: `671` (`0.016902%`)
- Y marker check (`M201`, `Z6208`, `L91`, `L166`):
  - all four are `PASS` and `GT=1/1` in both runs.
  - notable confidence shift at `Z6208`: `GQ 39 -> 19`, `QUAL 38.5 -> 18.9`.

Saved result artifacts:
- `iceman-y/results/iceman_smallmodel_compare.summary.tsv`
- `iceman-y/results/iceman_smallmodel_compare.y_markers.tsv`

## Y Haplogroup Comparison Run
### Input branches compared
- Legacy SOLiD-era test VCF:
  - `<legacy_data_dir>/chrY_raw_Iceman_tst_hg38.vcf.gz`
- Illumina reanalysis DeepVariant VCF:
  - `<output_dir>/iceman.vcf` (gzip-compressed VCF without `.gz` suffix)
- Marker panel:
  - `<legacy_data_dir>/snps_hg38.vcf.gz`

### Commands used
```bash
# SOLiD branch (strict-quality pass used in comparison notes)
annotate/y_haplo_from_vcf.sh \
  -i <legacy_data_dir>/chrY_raw_Iceman_tst_hg38.vcf.gz \
  -o /tmp/iceman_solid_strict \
  --ann-vcf <legacy_data_dir>/snps_hg38.vcf.gz \
  --site-filter-mode any \
  --min-gq 30 --min-dp 10

# Illumina DeepVariant branch
annotate/y_haplo_from_vcf.sh \
  -i <output_dir>/iceman.vcf \
  -o /tmp/iceman_illum \
  --ann-vcf <legacy_data_dir>/snps_hg38.vcf.gz \
  --site-filter-mode deepvariant \
  --min-gq 20 --min-dp 3

# Candidate clade scoring across branches
annotate/y_clade_consistency.py \
  --input solid=/tmp/iceman_solid_strict.derived.tsv \
  --input illum=/tmp/iceman_illum.derived.tsv \
  --candidate G \
  --candidate G2a \
  --candidate G2a2a1a2a1a1b \
  --candidate G-Z6208 \
  --out /tmp/iceman_clade_compare.tsv
```

### Key outcomes recorded
- Illumina branch key marker states:
  - `M201` derived (`GT=1/1`, `GQ=42`, `DP=10`)
  - `L91` derived (`GT=1/1`, `GQ=23`, `DP=7`)
  - `L166` derived (`GT=1/1`, `GQ=14`, `DP=3`)
  - `Z6208` derived (`GT=1/1`, `GQ=39`, `DP=9`)
- SOLiD branch:
  - corresponding markers unresolved/no-call in current branch outputs.
- `y_clade_consistency.py` (from `/tmp/iceman_clade_compare.tsv`):
  - `illum` shows positive net support for `G`, `G2a`, `G2a2a1a2a1a1b`, `G-Z6208`.
  - `solid` shows strongly negative net support for same candidates under current filter regime.

### Marker-state/Path scoring extension (VCF+gVCF aware)
Added Python tools to keep both VCF and gVCF inputs supported while preserving `ancestral` and `nocall` evidence:
- `annotate/y_haplo_from_markers.py`
  - outputs `<prefix>.marker_status.tsv` with per-marker status:
    - `derived|ancestral|nocall|ambiguous`
  - outputs `<prefix>.derived.tsv` and `<prefix>.summary.txt`
- `annotate/y_path_rank.py`
  - root-to-tip style ranking from `marker_status.tsv`
  - weighted score terms:
    - derived support (`+1` default)
    - ancestral conflict (`-1` default)
    - nocall (`0` default)
    - derived `C>T` / `G>A` optional down-weight (`0.5` default)

Example commands:
```bash
annotate/y_haplo_from_markers.py \
  -i <output_dir>/iceman.vcf \
  --markers /tmp/markers_small.vcf.gz \
  -o /tmp/iceman_markers_vcf2 \
  --site-filter-mode deepvariant \
  --min-gq 20 --min-dp 3

annotate/y_path_rank.py \
  --input /tmp/iceman_markers_vcf2.marker_status.tsv \
  --out /tmp/iceman_markers_vcf2.path_rank.tsv \
  --clade-prefix G
```

Interpretation note:
- A candidate that appears only in gVCF top-path output can be caused by one or a few `nocall -> ancestral` state changes from non-variant blocks. Treat low-score gVCF-only additions as weak ranking shifts unless supported by additional derived markers.

## Terminal Y Placement Run (2026-07-25)

Goal: resolve the terminal node rather than confirm a published label. Uses read-level pileup
on the final BAM as primary evidence; caller output only as cross-check.

### Inputs
- BAM: `<analysis_dir>/dedup_out50/iceman.oetzi.UDG_merge_combined.mapped_rmdup.pair.prim_rmdup.sort_rmdup.coord.bam`
  (chrY: 5,642,643 mapped reads)
- Reference: `mapping/index/hg38p14DH3630O.fa`
- Markers: `resources/snps_hg38.vcf.gz` (YBrowse, 2,920,250 rows)
- Cross-check callsets: `<output_dir>/iceman.vcf` (small model on), `<output_dir>/iceman-nosmall.vcf.gz`

### Commands
```bash
# chrY slice of the callset
bcftools view -t chrY <output_dir>/iceman.vcf -Oz -o iceman.chrY.vcf.gz
bcftools index -t iceman.chrY.vcf.gz      # 33,546 chrY records

# marker states from the callset
annotate/y_haplo_from_markers.py -i iceman.chrY.vcf.gz \
  --markers resources/snps_hg38.vcf.gz -o iceman_vcf \
  --site-filter-mode deepvariant --min-gq 20 --min-dp 3

# G-branch marker positions -> reads -> pileup (54,823 positions)
awk -F'\t' '{gsub(/"/,"",$8); gsub(/"/,"",$7);
  if ($8 ~ /^G/ || $7 ~ /^G[-2]/) print $1"\t"($2-1)"\t"$2}' \
  iceman_vcf.marker_status.tsv | sort -k2,2n > gall.bed
samtools view -b -M -L gall.bed "$BAM" -o gall.reads.bam && samtools index gall.reads.bam
samtools mpileup -f "$REF" -l gall.pos -r chrY -q 25 -Q 20 -d 1000 --no-BAQ gall.reads.bam \
  > gall.mpileup.txt
```

Ops notes:
- `samtools mpileup -a` with `-r chrY` walks all 57 Mb regardless of `-l`; it does not subset. Drop `-a`.
- `bcftools mpileup` on this BAM splits into 36 samples by `@RG` `SM`. Pass `--ignore-RG` or use
  `samtools mpileup` when a single merged pileup is wanted.
- Extracting reads for the marker BED first (`samtools view -M -L`) makes the pileup ~12 s instead of minutes.

### Results
Panel-wide over 52,632 covered G-branch markers: `ancestral 51,569`, `DERIVED 450`, `mixed 436`,
`other 146`, `no_coverage 2,222`.

Node-defining SNP sets (YFull tree, checked 2026-07-25):

| node | SNPs tested | result |
|---|---|---|
| backbone | `P287/PF3140`, `L91/S285/PF3246`, `PF3239`, `Z6043` | all derived, 0 ancestral reads |
| `G-L166` | `L166`, `L167`, `Z6516/FGC5675`, `FGC5696`, `FGC5721`, `Z6208`, `Z6219`, `Z6287`, `S19530/Z6213` | all derived, 0 ancestral reads (5 transversions) |
| `G-Z6494` | `Z6494/FGC5674` (DP 10), `FGC5687` (DP 3), `Z6215` (DP 4) | all ancestral, 0 derived reads |
| `G-Z6494` subclades | `Z6211` (DP 11), `Z6495/FGC5722` (DP 10), `FT84409` (DP 2) | all ancestral |

Caller cross-check at the five G-L166 SNPs present as variants — identical in both DeepVariant runs
(`PASS`, `GT=1/1`): `8525805`, `13776249`, `16280455`, `19013205`, `21843737`.

gVCF cross-check (`bcftools view -t chrY <output_dir>/iceman.gvcf`, 192,020 chrY records):
- G-L166 SNPs: same five `PASS` / `GT=1/1` rows.
- G-Z6494 branch SNPs (`FGC5687`, `Z6215`, `Z6211`, `Z6494`): all fall inside non-variant blocks with
  `GT=0/0`, `GQ=50`. DeepVariant calls them homozygous reference, not no-call — so "ancestral" here is a
  positive call, not absence of data.
- Note `MIN_DP` on those rows (2) is the block minimum over a 500-1000 bp span, not the depth at the
  marker. Site depth comes from the pileup (e.g. `Z6494` DP 10). Use the pileup for per-marker depth.

**Assignment: `G-L166*` (ISOGG-style `G2a2a1a2a1a*`).**
`G-Z6494` is the only child of `G-L166` in the current YFull tree, and the sample is ancestral for
all three of its defining SNPs. The published `G2a2a1a2a1a1b (G-Z6208*)` label follows ISOGG's
provisional (`~`) placement of `Z6208`, which the read data contradicts. See NOTES.md.

Saved artifacts:
- `iceman-y/results/iceman_y_L166_evidence.tsv`
- `iceman-y/results/iceman_y_deep_G_subtree.tsv`

## FTDNA Block Tree Walk (2026-07-25)

Purpose: test blocks copied from FTDNA's Block Tree at read level, since ISOGG does not rank most of
these markers and the label-driven path could not reach them.

One-time index build (~2 min, 796 MB GFF3 -> 3,121,999 rows):
```bash
annotate/build_marker_index.sh          # -> resources/marker_index.tsv.gz
```

Per-block test (~6 s for 24 markers):
```bash
BAM=<analysis_dir>/dedup_out50/iceman.oetzi.UDG_merge_combined.mapped_rmdup.pair.prim_rmdup.sort_rmdup.coord.bam
REF=mapping/index/hg38p14DH3630O.fa
annotate/y_markers_pileup.py --bam "$BAM" --ref "$REF" \
  --marker-file block_pf3239.txt --label G-PF3239 --out results/block.tsv
```
Defaults: `-q 25 -Q 20 -d 1000 --no-BAQ`, 300 bp read-extraction flank. Markers absent from the
catalogue are reported as `not_in_catalogue`, not dropped.

Blocks tested (all reproduce the earlier hand-built pileups exactly):

| block | markers | derived | ancestral | mixed | verdict |
|---|---|---|---|---|---|
| `G-Z6488` | 3 | 3 | 0 | 0 | on path |
| `G-PF3238` | 5 | 5 | 0 | 0 | on path |
| `G-Z6128` | 2 | 2 | 0 | 0 | on path |
| `G-FT156872` | 1 | 0 | 1 | 0 | **excluded** (sibling) |
| `G-PF3239` | 24 | 22 | 0 | 2 | on path |
| `G-FGC2315` | 1 | 0 | 1 | 0 | **excluded** (sibling) |

Two `mixed` calls in `G-PF3239` are paralogous, not real heterozygosity: `Z6309` chrY:11265625 at
9 anc / 8 der on DP 17, `Z6312` chrY:11436604 at 2/4. Haploid chromosome — treat balanced sites as
collapsed-repeat artifacts.

Also re-ran the marker script to pick up the new `unplaceable_derived` output (49 s):
```bash
annotate/y_haplo_from_markers.py -i iceman.chrY.vcf.gz --markers resources/snps_hg38.vcf.gz \
  -o recheck --site-filter-mode deepvariant --min-gq 20 --min-dp 3
# total_markers: 2920250 / derived: 1569 / derived_unplaceable: 125
```

Saved artifacts:
- `iceman-y/results/iceman_y_ftdna_block_evidence.tsv`
- `iceman-y/results/iceman_y_unlabelled_derived_markers.tsv`

Still upstream of `L166` (`PF3239` = `G2a2a1a2a1`, `L166` = `G2a2a1a2a1a`). Open: what `G-L166` splits
into on FTDNA's tree.

## Swiss Neolithic L166 Test (2026-07-25)

Pre-registered in `iceman-y/prereg/swiss_neolithic_L166.md` before any read of this dataset was examined.
Tests whether the Oberbipp/Rapperswil Horgen-context males published as terminal `PF3239` are in
fact derived at `L166` — i.e. whether the "7 of 10 are Ötzi's clade" claim circulating online is
a real result or an aggregator relabelling one node too deep.

Staging (9 runs, 607 MB, MD5-verified against ENA):
```bash
annotate/fetch_ena_runs.sh PRJNA608699 /mnt/AncientDNA/SwissLN-2020 \
  '^(MX182|MX187|MX209|MX210|MX211|MX212|MX213|SX8|SX10)$'
```

> **Correction, 2026-07-26.** This command was recorded with accession `PRJEB36959`, which is
> **not** this study — ENA resolves it to *"Partial sequence of 16S Leptospira borgpetersenii and
> Leptospira interrogans"*, and it returns zero read runs. The staged files' accessions
> (`SRR111793xx`, preserved in `manifest.tsv`) belong to `PRJNA608699`, which is what the run
> actually used. The command as published would have failed outright rather than fetched the wrong
> data, so no result is affected — but it did not reproduce, which is the point of writing it
> down. Second instance of documentation drift in this file; see the DeepVariant filename note
> above. The staging directory's `manifest.tsv` is the authoritative record, not this block.

**Gate: tool validation before any Swiss read was mapped** (5.6 s, 21 sites):
```bash
BAM=<analysis_dir>/dedup_out50/iceman.oetzi.UDG_merge_combined.mapped_rmdup.pair.prim_rmdup.sort_rmdup.coord.bam
annotate/y_sites_pileup.py --bam "$BAM" --ref mapping/index/hg38p14DH3630O.fa \
  --sites markers/iceman_novel_candidates_all21.tsv --sample Iceman \
  > iceman-y/results/iceman_y_novel_candidates_regen.tsv
```
Reproduces `iceman-y/results/iceman_y_novel_branch_candidates.tsv` at **21/21 verdicts**, REJECT/MARGINAL
classification included. Five cells differed; all five were errors in the older hand-built table
and have been corrected in it. See `NOTES.md` for the specifics. The prereg commits to this gate
being blocking: a failure to reproduce would have been the finding, and nothing downstream would
have run.

Mapping (sequential, `-t 8`; bwa aln peak RSS ~4 GB, so one job at a time):
```bash
REF=$PWD/mapping/index/hg38p14DH3630O.fa \
  mapping/map_se_batch.sh /mnt/AncientDNA/SwissLN-2020 8
```
56 bp single-end 1240k capture, so `bwa aln`/`samse` at nf-core/eager 2.5.0 defaults
(`-n 0.01 -k 2 -l 1024`) rather than `bwa mem`. Same reference as the Iceman run. Dedup via
`samtools markdup -r` is mandatory here — the decision rules count independent reads.

Genotyping, once BAMs exist (marker sets committed under `markers/`):
```bash
REF=$PWD/mapping/index/hg38p14DH3630O.fa \
  annotate/y_genotype_batch.sh /mnt/AncientDNA/SwissLN-2020/bam iceman-y/results/swiss
```
Runs every marker set and the novel-site list across every BAM, adding the sample column neither
pileup tool emits on its own, and collates `swiss_coverage.tsv` with chrY DoC on the 12.57 Mb
callable denominator.

`backbone_control.txt` carries the positive control: Furtwängler 2020 reports these individuals
derived at `PF3239`, so independent recovery validates the whole chain before any `L166` call is
believed.

**Driver validated against the Iceman BAM before any Swiss BAM existed.** Run through the same
`y_genotype_batch.sh` with the BAM symlinked as `Iceman.rmdup.bam`, it reproduces the established
result exactly:

| set | markers | result |
|---|---|---|
| `L166_defining` | 9 | **9 DERIVED**, 0 ancestral reads at any (5 transversions, DP 2-10) |
| `Z6494_exclusion` | 3 | **3 ancestral**, 0 derived reads at any (DP 3-10) |
| `backbone_control` | 10 | **10 DERIVED**, 0 ancestral reads at any |

That is the whole G-L166-terminal finding recovered end to end by committed tooling, so a Swiss
sample's calls can be read against a chain that is known to work rather than one assumed to.

Verdict:
```bash
annotate/y_prereg_verdict.py --dir iceman-y/results/swiss
```
Applies the registered H1/H2/H0 rule per sample. Non-informative calls cannot produce H2 — only
≥2 ancestral reads at a site can — so an uncovered sample lands on H0 by construction rather than
by the reader's restraint. Checked against both known answers: Iceman → `H1_derived`, MX182 →
`H0_no_power`.

**Running `y_markers_pileup.py` on the first Swiss sample exposed that it did not implement the
registered call rules at all** — no depth threshold, no damage rule, so it reported `L166` as
*ancestral* off a single DP-1 read. Fixed in `1010ac0`; see `NOTES.md`. No Iceman conclusion
moves. This is the reason the validation gate is run against a known answer before new data.

### Extension to 15 samples (2026-07-26) — `Z6219` localisation and Family A pooling

Registered first, in `iceman-y/prereg/swiss_neolithic_L166.md` **Amendment 2**, sections C–E, written and
committed before any of the added BAMs existed.

Staging (6 runs, 132 MB, MD5-verified):
```bash
annotate/fetch_ena_runs.sh PRJNA608699 /mnt/AncientDNA/SwissLN-2020 \
  '^(MX150|MX183|MX204|MX219|MX299)$'
annotate/fetch_ena_runs.sh PRJNA608699 /mnt/AncientDNA/SwissLN-2020 '^MX203$'
```
`fetch_ena_runs.sh` was changed for this run: it previously wrote `manifest.tsv` with `>`, so
staging a second subset into the same directory would have **erased the provenance of the nine
files already there**. It now merges into the cumulative manifest, deduplicated on
`run_accession`, and downloads only the newly requested rows. `manifest.tsv` now carries all 15.

Reference table for who these are — from `haplogroup.info/all-ancient-dna.txt`, retrieved
2026-07-26 and kept as `/mnt/AncientDNA/all-ancient-dna.2026-07-26.txt` (the earlier session read
this file without saving a copy, so the queries behind the `NOTES.md` claims were not re-runnable;
the dated filename is the fix):

| sample | ISOGG2019 | YFull | autosomal | Family A? |
|---|---|---|---|---|
| `MX219` | `G2a2a` | `G-PF3147` | 0.048 | yes |
| `MX150` | `G2a2a1a2` | `G-L91` | 0.200 | yes |
| `MX204` | `G2a2a1a2a` | `G-Z6484` | 0.433 | **no (`n/a`)** |
| `MX183` | `G2a2a1a2a1` | `G-PF3239` | 0.808 | yes |
| `MX203` | *(none)* | *(none)* | 0.142 | yes (9th member) |
| `MX299` | *(none)* | *(none)* | 0.068 | **no (`n/a`)** |

Only `MX204` and `MX299` carry outgroup information; the other four are the same Y chromosome as
samples already genotyped. `MX204` at 0.433x autosomal and published `Z6488` is the one sample in
the study that can plausibly separate the two `Z6219` explanations.

Mapping (resumable; skips the nine existing BAMs):
```bash
REF=$PWD/mapping/index/hg38p14DH3630O.fa \
  mapping/map_se_batch.sh /mnt/AncientDNA/SwissLN-2020 8
```

### Unhedged `G-L166` set (2026-07-26)

Pre-registered in `iceman-y/prereg/unhedged_L166.md`, committed `e37b8ab` **before any read was staged**.
Five individuals from three unrelated studies, all carrying the *unhedged* ISOGG longhand
`G2a2a1a2a1a` with bare `G-L166` in the YFull and Y-Haplotree columns.

The compilation returns seven such rows; two of them are one man. `UNTA58_68Sk1`
(MittnikScience2019) and `E09538` (OlaldeNature2018) share radiocarbon lab number **MAMS-29075**
(3870±30 BP), mtDNA `J1c` and coordinates, and the Mittnik ID decodes to the Olalde colloquial
description ("Feature 68 Skeleton 1" = site UNTA58, feature 68, skeleton 1). `SX10` is the
seventh and was already genotyped in `iceman-y/results/swiss15/`. **Any tally over that list is one high
unless the duplicate is collapsed.**

Panel membership was settled before staging, from the panel definition rather than from the data
(`iceman-y/results/panel/1240k_marker_membership.tsv`):

```bash
annotate/panel_membership.py \
  --panel /mnt/MyGenome/Genos/FuQ/51.2.2M.snp \
  --markers markers/L166_defining.txt markers/Z6494_exclusion.txt markers/backbone_control.txt \
  --chain /mnt/GenomicData/OpenSNP/puller/hg38ToHg19.over.chain \
  --out iceman-y/results/panel/1240k_marker_membership.tsv
```

18 of 22 markers on-panel. `L166`, `L167`, `Z6219` and `PF3239` are deliberate targets; `Z6494`,
`Z6208`, `Z6488` and `FGC5687` are not. Matching is by lifted position, not by name — name
matching alone returns 5 of 22 and is **wrong**, because the panel carries synonyms (`P15` as
`PF3112`, `M3308` as `L1259`, `L91` as `S285`, `P287` as `rs4116820`). All 18 positional hits
agree on both alleles, which is what validates the liftover. Panel md5 `6389a9c8…`.

Staging (10 runs, 1.3 GB, MD5-verified, three studies into one directory; the manifest merge
added in the previous run is what makes that safe):
```bash
D=/mnt/AncientDNA/Unhedged-2026
annotate/fetch_ena_runs.sh PRJEB23635 $D '^I5118$'
annotate/fetch_ena_runs.sh PRJEB35980 $D '^(I15942|I14677|I14678)$'
annotate/fetch_ena_runs.sh PRJEB34400 $D '^UNTA58_68Sk1$'
```

Study accessions were **verified by ENA query before use, not assumed**. Two plausible guesses
made while locating these resolved to a *Medicago truncatula* rhizosphere GWAS (`PRJEB25849`) and
a feline cardiomyopathy study (`PRJEB27187`). This is the same failure mode as the `PRJEB36959`
correction above.

| sample | study | runs | total bases | autosomal | site, date |
|---|---|---|---|---|---|
| `I5118` | `PRJEB23635` | `ERR2207344`, `ERR2207549` | 375.5 Mbp | 1.631 | Mezőcsát-Hörcsögös, HU; 3300–3000 BCE |
| `I14678` | `PRJEB35980` | `ERR3800865`, `ERR3800866` | 848.8 Mbp | 3.867 | Serra Crabiles, Sardinia |
| `I14677` | `PRJEB35980` | `ERR3800863`, `ERR3800864` | 717.2 Mbp | 3.204 | Serra Crabiles, Sardinia |
| `I15942` | `PRJEB35980` | `ERR3800873`, `ERR3800874` | 315.0 Mbp | 0.957 | Anghelu Ruju, Sardinia |
| `UNTA58_68Sk1` | `PRJEB34400` | `ERR3518170`, `ERR3518171` | 166.6 Mbp | 1.040 | Augsburg, Bavaria |

`I14677` and `I14678` are from the same tomb at identical coordinates and count as **one**
independent observation unless their reads show otherwise — see the prereg's Independence section.

Mapping:
```bash
REF=$PWD/mapping/index/hg38p14DH3630O.fa \
  mapping/map_se_batch.sh /mnt/AncientDNA/Unhedged-2026 8
```

**`mapping/map_se_batch.sh` and `mapping/map_se_adna.sh` were fixed before this run** (`09754a8`).
Every sample here has two runs, and the batch driver keyed its work off individual FASTQs while
naming output `<sample>.rmdup.bam` and skipping when that file existed — so the second run of each
sample would have been silently dropped, no error and no log line. Glob order made the loss uneven:
for `UNTA58_68Sk1` the smaller run sorts first, so 2.54M of 3.30M reads (77%) would have gone
missing from the shallowest sample in the set. Runs are now grouped by sample and merged **before**
`markdup`, because PCR duplicates of one library are duplicates whichever run they were sequenced
in. Regression: re-running the batch over `/mnt/AncientDNA/SwissLN-2020` reports 15 samples, 1 run
each, `mapped=0 skipped=15 failed=0` — those results are untouched.

## Open Questions
- Quantify survivor vs removed read characteristics beyond prefix counts (MAPQ distribution, context near repetitive loci).
- Decide whether alt/decoy calls are retained only as technical appendix or excluded from variant interpretation entirely.
- Decide whether gVCF is required for all exploratory runs (skip when not needed).

### Marker sensitivity / mappability sweep (2026-07-26)

Tool: `annotate/y_mappability.py` (commit `e95244e`, contig-name fix `1a2b`-series). Answers "can a
read at this marker come back at all", which no site-level QC can see: `ylib.mapq_audit()` reports
MAPQ at the site and is therefore blind to reads that left for another contig.

    ./annotate/y_mappability.py \
      --markers markers/L166_defining.txt markers/Z6494_exclusion.txt markers/backbone_control.txt \
      --source mapping/index/hg38p14DH3630O.fa \
      --target working=mapping/index/hg38p14DH3630O.fa \
      --target noalt=mapping/index/GCA_000001405.15_GRCh38_no_alt_analysis_set_masked.fna \
      --target chm13=mapping/index/chm13v2.0_maskedY_rCRSDH3630O.fa \
      --target hs37d5=/mnt/GenomicData/hs37d5/bwa/hs37d5.fa \
      --read-lengths 35,45,60,90 --threads 4 \
      --out iceman-y/results/mappability/y_marker_mappability.tsv

Output: `iceman-y/results/mappability/y_marker_mappability.tsv` (352 rows), `run.log`. Runtime ~25 min under
load average ~10; four index loads, one per reference.

Reference notes recorded at the time:
- `chm13v2.0_maskedY_rCRSDH3630O.fa` carries T2T chrY at **62,460,029 bp** (GRCh38: 57,227,415) and
  zero `chrY_*` GRCh38 patch contigs. T2T-CHM13v2.0 is CHM13 — a hydatidiform mole with no Y — plus
  a finished chrY from **GIAB HG002/NA24385**, a different individual from GRCh38's BAC-derived Y and
  from a different haplogroup. A "reference allele" on that chrY is therefore one living man's
  genotype, which is why the `ref_matches_anc` column matters more for CHM13 than for GRCh38.
- `GCA_000001405.15_GRCh38_no_alt_analysis_set_masked.fna` is the reference the repo's own alt-contig
  list is built against, so it is an exact control for the custom build rather than an approximation.

Findings in `NOTES.md` under "Sensitivity Test: What Fraction Of Reads Can Even Come Back".

### Allele-aware mappability, damage forensics, reproducibility (2026-07-26, later)

All findings are in `NOTES.md`; this section records how to regenerate them.

**Reference composition audit** — no oral decoy present; chrY fix-patch alignment blocks:

    awk '{print $1}' mapping/index/hg38p14DH3630O.fa.fai | sed -E 's/[0-9]+$//' | sort | uniq -c
    awk -F'\t' '$3=="chrY"{...}' mapping/additional_hg38_p14_A3630_contigs.alt   # 4 blocks
    for b in .../I14677.rmdup.bam ...; do samtools idxstats "$b"; done            # reads/kb per contig

**Deposit provenance** — every ENA "fastq" is generated from a submitted BAM:

    curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR14752008&result=read_run\
&fields=run_accession,read_count,submitted_format,fastq_ftp&format=tsv"
    samtools view -H https://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14752008/CGG017683.bam
    for b in /mnt/AncientDNA/*/bam/*.rmdup.bam; do samtools idxstats "$b"; done   # unmapped fraction

**1000G phase 3 chrY membership** (`--sites` added to `panel_membership.py` for this):

    zcat /mnt/GenomicData/1KG/1KGchrY/ALL.chrY.phase3_integrated_v1a.20130502.genotypes.vcf.gz \
      | awk -F'\t' '!/^#/{printf "%s\t24\t0.0\t%s\t%s\t%s\n",($3=="."?"snp_24_"$2:$3),$2,$4,$5}' > 1kg_chrY.snp
    annotate/panel_membership.py --panel 1kg_chrY.snp \
      --sites markers/iceman_novel_candidates_all21.tsv \
      --chain /mnt/GenomicData/OpenSNP/puller/hg38ToHg19.over.chain

**Z6219 read forensics** (terminus positions and library damage rate):

    annotate/y_read_evidence.py --bam <bam> --ref mapping/index/hg38p14DH3630O.fa \
      --site chrY:13782251 --anc C --der T
    annotate/y_read_evidence.py --bam <bam> --damage-profile --region chrY --ends 8

**F6 recheck** — all L166 reads with no MAPQ floor, 15 Swiss BAMs:

    for b in /mnt/AncientDNA/SwissLN-2020/bam/*.rmdup.bam; do
      annotate/y_read_evidence.py --bam $b --ref mapping/index/hg38p14DH3630O.fa \
        --site chrY:21843737 --anc C --der A --min-mq 0
    done
    # 14 reads, 8 samples, all ancestral C, all MAPQ 37, all NM=0, zero derived at any MAPQ

**Allele-aware mappability** (F5, and the YFull L166 set):

    for al in anc der; do
      annotate/y_mappability.py --markers markers/yfull_L166_defining.txt \
        --source mapping/index/hg38p14DH3630O.fa \
        --target noalt=mapping/index/GCA_000001405.15_GRCh38_no_alt_analysis_set_masked.fna \
        --read-lengths 45,100,150 --threads 4 --allele $al --out tb_$al.tsv
    done

**MAPQ mechanism diagnostic** — single reads, ancestral vs derived, showing `XT:A:U X0=1 X1>=1`:
build a 45 bp read centred on each marker, substitute the derived base, then

    bwa aln -n 0.01 -k 2 -l 1024 <ref> multi.fq | bwa samse <ref> - multi.fq

**Reproducibility regression** — defaults must reproduce committed tables byte-identically:

    REF=mapping/index/hg38p14DH3630O.fa PREFIX=swiss \
      annotate/y_genotype_batch.sh /mnt/AncientDNA/SwissLN-2020/bam <outdir> markers
    diff iceman-y/results/swiss15/swiss_*.tsv <outdir>/swiss_*.tsv    # all 5 IDENTICAL, 2026-07-26

### Not done, and explicitly outstanding

- ~~**chrY-only pipeline emulation — NEVER RAN.**~~ **Run 2026-07-26 and the prediction confirmed;
  see "chrY-only emulation" below.** The reason it had not run was also recorded wrongly here: the
  note said `bwa index` "did not complete under load", but the log stops after 2 minutes at 53% of
  the BWT and no `bwa` process survived, so it was **killed when its parent shell exited**, not slow.
  Relaunched under `setsid` it finished in **199 seconds**. Load was never the problem.
- ~~**Test A (F1 check) — not run.**~~ **Run 2026-07-26; F1 does not obtain.**
- ~~**Test B (co-segregation scan) — not run.**~~ **Run 2026-07-26; F3 does not obtain**, on one
  marker (`FGC5671`), whose status as a shared branch marker was settled by E1.
- ~~**The registered outcome of `iceman-y/prereg/Z6219_node.md` has never been recorded.**~~ **Recorded
  2026-07-26 as `H1 supported`**; see §Registered outcome in that document.
- **`Z6219`'s YFull rank (26/32) is not reproduced** by anything measured here: it is 1.000 at both
  alleles at 35/45/60/100/150 bp with zero MQ0 and zero off-target in every reference tested, and
  E3 confirmed this holds under a uniqueness criterion as well.
- ~~**Uniqueness-based filtering is a proposal, not applied.**~~ **Tested and rejected 2026-07-26**
  (`iceman-y/prereg/uniqueness_filter.md`): it fails U1 and U2. `MAPQ >= 25` stands and the lower-bound
  caveat on every `L166`/`Z6208` derived count is now permanent.
- **F2 is untested, not passed.** `MX210`, `MX213` and `SX10` have no `PF3239` coverage. Closing it
  requires either deeper data at `PF3239` in those three or an explicit statement that it cannot be
  closed with the libraries in hand.
- ~~**Test C (21 hedged Aesch/Muttenz individuals) — not run**, and out of scope until it has its
  own power statement.~~ **Power statement written 2026-07-26**, `iceman-y/prereg/testC_aesch_muttenz.md`.
  The cohort is **15 individuals, not 21** — the other 6 hedged `G-L166*` are the Oberbipp men
  already in `iceman-y/results/swiss15/`. **No read has been staged.** Registered expectation: ~4.0 callable
  at `Z6219`, ~2.1 callable at both `Z6219` and `L166`, split power 0.79 at best and 0.23 at the
  lower bound of the marker-rate interval. Still the only registered test bearing on the
  single-site limitation of the current verdict.
- **Aesch has Oberbipp's kinship problem.** The 13 Aesch candidates fall into 4 documented families
  plus one unassigned man; `Aes1`, `Aes12`, `Aes19`, `Aes20`, `Aes21` and `Aes23` are all Family D.
  Seven kin groups across two sites is what Test C actually buys, not fifteen individuals.
- **Test C's cohort is not the set P3 named.** P3 says "published-`PF3239` males"; the registered
  cohort is defined by the compilation's re-derived `G-L166*` label. Furtwängler 2020 Supplementary
  Table 1 has **not** been re-read for Aesch, so the overlap is unknown. Listed as a required
  pre-staging check in `iceman-y/prereg/testC_aesch_muttenz.md` §7.

## Tests A and B of `iceman-y/prereg/Z6219_node.md` (2026-07-26)

**Test A — F1 check.** A read of already-committed tables plus the §8 read-terminus evidence.

    awk -F'\t' 'NR==1 || $3=="Z6219" || $3=="L166"' iceman-y/results/unhedged/unhedged_L166_defining.tsv
    awk -F'\t' 'NR==1 || $3=="Z6219" || $3=="L166"' iceman-y/results/swiss15/swiss_L166_defining.tsv

Evidence file `iceman-y/results/z6219_node/I5118_read_evidence.txt` regenerated by:

    REF=mapping/index/hg38p14DH3630O.fa
    BAM=/mnt/AncientDNA/Unhedged-2026/bam/I5118.rmdup.bam
    annotate/y_read_evidence.py --bam $BAM --ref $REF --site chrY:13782251 --anc C --der T
    annotate/y_read_evidence.py --bam $BAM --ref $REF --site chrY:21843737 --anc C --der A
    annotate/y_read_evidence.py --bam $BAM --damage-profile --region chrY --ends 8

**Test B — co-segregation scan.** `markers/yfull_L166_defining.txt` was already in `markers/`, so
the committed batch script picks it up with no new arguments:

    REF=$PWD/mapping/index/hg38p14DH3630O.fa PREFIX=swiss \
      annotate/y_genotype_batch.sh /mnt/AncientDNA/SwissLN-2020/bam iceman-y/results/testB markers
    REF=$PWD/mapping/index/hg38p14DH3630O.fa PREFIX=unhedged \
      annotate/y_genotype_batch.sh /mnt/AncientDNA/Unhedged-2026/bam iceman-y/results/testB_unhedged markers

    annotate/y_pool_family.py --genotypes iceman-y/results/testB/swiss_yfull_L166_defining.tsv \
      --members markers/family_a_members.txt --pool-name FamilyA \
      > iceman-y/results/testB/swiss_yfull_pooled.tsv

    annotate/y_cosegregation.py \
      --calls iceman-y/results/testB/swiss_yfull_L166_defining.tsv \
      --calls iceman-y/results/testB/swiss_yfull_pooled.tsv \
      --calls iceman-y/results/testB_unhedged/unhedged_yfull_L166_defining.tsv \
      --upstream MX210,MX213,SX10,FamilyA --outgroup I14677,I14678 \
      --ref-marker Z6219 --markers markers/yfull_L166_defining.txt \
      --also I5118,I15942 --out iceman-y/results/z6219_node/cosegregation_yfull32.tsv

Result: `splits_with_Z6219=2` (`Z6219`, `FGC5671`), `stays_with_block=3`, `uninformative=17`.

**`FGC5671` follow-up** — damage forensics, duplicate check and allele-aware mappability:

    for s in MX210 MX213 SX10 MX209; do
      annotate/y_read_evidence.py --bam /mnt/AncientDNA/SwissLN-2020/bam/$s.rmdup.bam \
        --ref mapping/index/hg38p14DH3630O.fa --site chrY:7784648 --anc G --der A
      annotate/y_read_evidence.py --bam /mnt/AncientDNA/SwissLN-2020/bam/$s.rmdup.bam \
        --damage-profile --region chrY --ends 10
    done
    samtools view /mnt/AncientDNA/SwissLN-2020/bam/MX210.rmdup.bam chrY:7784648-7784648

    printf 'FGC5671\nZ6219\nL166\nFGC5672\n' > /tmp/fgc_markers.txt
    for al in anc der; do
      annotate/y_mappability.py --markers /tmp/fgc_markers.txt \
        --source mapping/index/hg38p14DH3630O.fa \
        --target noalt=mapping/index/GCA_000001405.15_GRCh38_no_alt_analysis_set_masked.fna \
        --read-lengths 35,45,60 --threads 4 --allele $al --out fgc_$al.tsv
    done

`FGC5671` recovers 1.000 at both alleles at all three lengths, 0 MQ0, 0 off-target.

**F2 backbone check:**

    annotate/y_pool_family.py --genotypes iceman-y/results/testB/swiss_backbone_control.tsv \
      --members markers/family_a_members.txt --pool-name FamilyA \
      > iceman-y/results/z6219_node/familyA_backbone_pooled.tsv

**Reproducibility regression, both cohorts.** The Test B batch regenerated every previously
committed table; all ten are byte-identical:

    for f in L166_defining Z6494_exclusion backbone_control coverage novel_sites; do
      diff -q iceman-y/results/swiss15/swiss_$f.tsv     iceman-y/results/testB/swiss_$f.tsv
      diff -q iceman-y/results/unhedged/unhedged_$f.tsv iceman-y/results/testB_unhedged/unhedged_$f.tsv
    done

### Still outstanding after Tests A and B

- **`FGC5671` is not placed relative to `L166`.** It is derived in Oberbipp and ancestral in
  Sardinians, which does not distinguish "on the `Z6219` branch" from "a private Oberbipp variant".
  `I5118`, the only `L166`-derived man available, has **no coverage** at `FGC5671`. The claim that
  the node rests on two SNPs currently borrows YFull's block assignment for the second one.
- **F2 remains largely untested.** `MX210`, `MX213` and `SX10` have no `PF3239` coverage.
- ~~**The chrY-only pipeline emulation still has not run.**~~ Run 2026-07-26; see below.
- **Uniqueness-based filtering still not applied.** Unchanged; still needs its own registration.

## chrY-only pipeline emulation (2026-07-26) — prediction confirmed

Long outstanding, and the reason was misdiagnosed twice. `bwa index` was not slow: it was being
reaped with its parent shell. Detached properly it takes 199 s.

    SC=<scratchpad>
    setsid nohup bwa index $SC/chrYonly.fa > $SC/bwaidx.log 2>&1 < /dev/null &

    annotate/y_mappability.py \
      --markers markers/Z6494_exclusion.txt markers/L166_defining.txt \
      --source mapping/index/hg38p14DH3630O.fa \
      --target wholegenome=mapping/index/GCA_000001405.15_GRCh38_no_alt_analysis_set_masked.fna \
      --target chrYonly=$SC/chrYonly.fa \
      --read-lengths 45 --threads 4 \
      --out iceman-y/results/mappability/chrYonly_emulation.tsv

Result table committed as `iceman-y/results/mappability/chrYonly_emulation.tsv`.

## E1 — `FGC5671` in the Iceman (2026-07-26)

Registered in `iceman-y/prereg/Z6219_node.md` §Extensions before running; findings in `NOTES.md`.
One BAM only, fixed in the registration:

```bash
BAM=/mnt/mirrored/iceman-reanalysis/dedup_out50/iceman.oetzi.UDG_merge_combined.mapped_rmdup.pair.prim_rmdup.sort_rmdup.coord.bam
REF=mapping/index/hg38p14DH3630O.fa

annotate/y_markers_pileup.py --bam "$BAM" --ref "$REF" \
  --marker-file markers/yfull_L166_defining.txt --label Iceman \
  --out iceman-y/results/z6219_node/iceman_yfull_L166_defining.tsv
```

Read-level and library evidence, required by §8 at any decisive C>T/G>A site. Note that
`--damage-profile` is a **mode switch**, not an addition — it suppresses the per-read dump, so the
two are separate invocations:

```bash
annotate/y_read_evidence.py --bam "$BAM" --ref "$REF" --damage-profile --region chrY --max-reads 200000
annotate/y_read_evidence.py --bam "$BAM" --ref "$REF" --site chrY:7784648  --anc G --der A
annotate/y_read_evidence.py --bam "$BAM" --ref "$REF" --site chrY:13321379 --anc C --der T
# > iceman-y/results/z6219_node/iceman_E1_read_evidence.txt
```

Allele-aware mappability, run at `Z6499` because an unmappable derived allele produces the same
picture as a genuinely ancestral man:

```bash
printf 'Z6499\nFGC5671\n' > /tmp/e1_markers.txt
for al in anc der; do
  annotate/y_mappability.py --markers /tmp/e1_markers.txt \
    --source mapping/index/hg38p14DH3630O.fa \
    --target noalt=mapping/index/GCA_000001405.15_GRCh38_no_alt_analysis_set_masked.fna \
    --read-lengths 35,45,60,100 --threads 4 --allele $al --out iceman-y/results/z6219_node/e1_mappability_$al.tsv
done
```

The counting rule registered in advance, applied. Controls are the 9 markers of
`markers/L166_defining.txt`, already known derived in the Iceman and excluded as non-independent;
`site_qc pass` is required for a position to count either way, so the inherited 30% MQ0 threshold
is what makes the three high-MQ0 `DERIVED` calls untested rather than confirmed:

```bash
grep -v '^#' markers/L166_defining.txt | grep -v '^$' > /tmp/e1_control.txt
awk -F'\t' '
  NR==FNR{ctrl[$1]=1; next}
  FNR==1{for(i=1;i<=NF;i++)c[$i]=i; print "marker\tpos\tcall\tsite_qc\tE1_class"; next}
  {
    m=$c["marker"]; call=$c["call"]; qc=$c["site_qc"]; valid=(qc=="pass")
    if (m in ctrl) { klass="control(" (valid&&call=="DERIVED" ? "ok" : "FAIL") ")"; ctrlok+=(valid&&call=="DERIVED"); nctrl++ }
    else if (valid && call=="DERIVED")   { klass="block-confirmed"; conf++ }
    else if (valid && call=="ancestral") { klass="block-refuted";   ref++ }
    else                                 { klass="untested";        unt++ }
    printf "%s\t%s\t%s\t%s\t%s\n", m, $c["pos"], call, qc, klass
  }
  END{ printf "#\n# control: %d/%d DERIVED at site_qc pass (run valid iff 9/9)\n", ctrlok, nctrl
       printf "# block-confirmed=%d  block-refuted=%d  untested=%d  (of %d non-control)\n", conf, ref, unt, conf+ref+unt }
' /tmp/e1_control.txt iceman-y/results/z6219_node/iceman_yfull_L166_defining.tsv \
  > iceman-y/results/z6219_node/iceman_E1_classification.tsv
```

Result: `FGC5671` **DERIVED** 7/0 at 0% MQ0 — F3 does not obtain. Controls 9/9. Non-control
block-confirmed 7, **block-refuted 1 (`Z6499`, ancestral 10/0)**, untested 5.

## E2 — `CGG017683` (Crimea) at the YFull `L166` positions (2026-07-26)

Registered in `iceman-y/prereg/Z6219_node.md` §Extensions before running; result H0, findings in `NOTES.md`.
Stage 1 only — a remote indexed fetch against the deposited GRCh37 BAM. Stage 2 (full re-map) was
authorised only on >= 2 reads at a decisive position and is therefore **not** run.

The deposited BAM's index is fetched once and kept outside the repository (it is 6.6 MB of binary
and `.gitignore` excludes `*.bai`; it briefly sat in the repo root by accident and was moved):

```bash
SC=<scratchdir>/cgg017683
curl -o $SC/CGG017683.bam.bai \
  https://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14752008/CGG017683.bam.bai
```

Lift the hg38 marker set down to GRCh37. The two `FT*` markers land in no same-strand chain block
and are excluded rather than given a coordinate; the remaining 20 are checked against the hs37d5
reference base before they reach a pileup:

```bash
annotate/y_lift_markers.py \
  --markers markers/yfull_L166_defining.txt \
  --index resources/marker_index.tsv.gz \
  --chain /mnt/GenomicData/OpenSNP/puller/hg38ToHg19.over.chain \
  --target-ref /mnt/GenomicData/hs37d5/hs37d5.fa --target-chrom Y \
  --sites-out $SC/sites_b37.tsv \
  --report-out iceman-y/results/z6219_node/e2_cgg017683_lift_report.tsv
# 22 markers: 20 lifted and ref-checked, 2 excluded (FT91632, FT191098: unmapped)
```

Fetch the chrY slice by remote index — 17 s, no bulk download — and genotype:

```bash
samtools view -b -X https://ftp.sra.ebi.ac.uk/vol1/run/ERR147/ERR14752008/CGG017683.bam \
  $SC/CGG017683.bam.bai Y -o $SC/chrY.b37.bam
samtools index $SC/chrY.b37.bam
samtools idxstats $SC/chrY.b37.bam   # Y 59373566 54685 0

annotate/y_sites_pileup.py --bam $SC/chrY.b37.bam --ref /mnt/GenomicData/hs37d5/hs37d5.fa \
  --sites $SC/sites_b37.tsv --sample CGG017683 --min-mq 25 --min-bq 20 \
  > iceman-y/results/z6219_node/e2_cgg017683_pileup.tsv
```

The zeros at the decisive positions are absence of molecules, not filtering. Checked with every
filter off, because this deposit ran `samtools calmd -Erb` without `-A` and a BAQ-capped base
quality would mimic no coverage:

```bash
for p in 15894131 23989884 23989903 15433259; do   # Z6219, L166, L167, Z6499 in b37
  samtools view -c $SC/chrY.b37.bam Y:$p-$p; done   # 0 0 0 0
samtools depth -a -q 0 -Q 0 -r Y:23989884-23989903 $SC/chrY.b37.bam   # 0
```

Result: 3 of 20 covered (15.0% vs 17.5% expected at 0.192x), all single-read. `FGC5721` derived
(registered `DERIVED_1read_transversion`, but uninformative — the Iceman is derived there too),
`Z6134` and `S19530` single-read nocalls. `Z6219`/`L166`/`L167`/`Z6499` zero reads. **H0.**

## E3 — uniqueness filter vs `MAPQ >= 25` (2026-07-26)

Registered in `iceman-y/prereg/uniqueness_filter.md` before running; **rejected**, findings in `NOTES.md`.

`y_mappability.py` gained two **reported-only** columns, `n_unique` and `frac_recovered_unique`,
counting what `XT:A:U && X0 == 1` would have kept. They sit behind the same correct-contig and
exact-CIGAR gates as `n_mq_ge_min`, so the two criteria share a denominator. Existing columns are
computed exactly as before; no call changes by running this. `iceman-y/results/mappability/y_marker_mappability.tsv`
predates the new columns and was **not** regenerated — its values are unaffected and no claim needs it.

```bash
for al in anc der; do
  annotate/y_mappability.py \
    --markers markers/L166_defining.txt markers/Z6494_exclusion.txt markers/backbone_control.txt \
    --source mapping/index/hg38p14DH3630O.fa \
    --target working=mapping/index/hg38p14DH3630O.fa \
    --target noalt=mapping/index/GCA_000001405.15_GRCh38_no_alt_analysis_set_masked.fna \
    --read-lengths 35,45,60,100 --threads 4 --allele $al \
    --out iceman-y/results/mappability/e3_uniqueness_$al.tsv
done
```

U1 and U2 applied exactly as registered — thresholds 0.05 and "must not exceed", both fixed before
the run:

```bash
awk -F'\t' '
 NR==FNR{ if(FNR==1){for(i=1;i<=NF;i++)c[$i]=i; next}
          k=$c["marker"]"|"$c["read_len"]"|"$c["target"]
          A_mq[k]=$c["frac_recovered"]; A_un[k]=$c["frac_recovered_unique"]
          A_off[k]=$c["n_offtarget"]; next }
 FNR==1{next}
 { k=$c["marker"]"|"$c["read_len"]"|"$c["target"]
   du=A_un[k]-$c["frac_recovered_unique"]; if(du<0)du=-du
   if(du>0.05) u1++                                                  # U1
   if($c["frac_recovered_unique"]<$c["frac_recovered"]) u1b++        # U1, derived worse
   if(A_off[k]+0>0 && A_un[k]>A_mq[k]) u2++                          # U2, ancestral tile
   if($c["n_offtarget"]+0>0 && $c["frac_recovered_unique"]>$c["frac_recovered"]) u2++
 } END{print "U1 fails:",u1+0,"  U1 derived-worse:",u1b+0,"  U2 fails:",u2+0}
' iceman-y/results/mappability/e3_uniqueness_anc.tsv iceman-y/results/mappability/e3_uniqueness_der.tsv
```

Result over 176 marker/length/target cells: **U1 fails 18** (28 were asymmetric under MAPQ, so the
bias is reduced, not repaired; `L166` at 45 bp goes 0.156 → 0.689 against a 0.05 threshold),
**U1 derived-worse 0**, **U2 fails 29** — including `FGC5687` at 60 bp (0.000 → 0.250) and 100 bp
(0.160 → 0.890) with 23 and 5–6 off-target tile reads. Not adopted. U3 not run: the decision was
already determined by U1 and U2.

## Test C power statement (2026-07-26) — no read staged

Pre-registered in `iceman-y/prereg/testC_aesch_muttenz.md`, committed together with the tables below.
**Nothing here touches Aesch or Muttenz sequence data**; the whole estimate is built from read
counts, an external coverage proxy, and the marker rates already measured on the Oberbipp cohort.

Cohort enumeration from the All Ancient DNA compilation. The file is latin1 with bytes that make
`grep` treat it as binary, so `-a` is required or every count silently comes back empty:

    F=/mnt/AncientDNA/all-ancient-dna.2026-07-26.txt
    grep -ac 'L166' "$F"          # 37

    awk -F'\t' -v OFS='\t' 'NR==1{for(i=1;i<=NF;i++)c[$i]=i;next}
      $c["Location"] ~ /Aesch|Muttenz/ && $c["Y-Haplotree-Variant"]=="G-L166*" {
        id=$c["Object-ID"]; ena=id; sub(/^Aes/,"Aesch",ena); sub(/^RA/,"SNPRA",ena)
        print ena,$c["NRY"],"compilation_id="id";site="$c["Location"]";published_Y="$c["Y-DNA"] }' \
      "$F" | sort -t$'\t' -k1,1V > iceman-y/results/testC_power/candidates.tsv

Calibration proxy (same columns, `Location ~ /Oberbipp|Rapperswil/`) →
`iceman-y/results/testC_power/proxy_calibration.tsv`. `iceman-y/results/testC_power/candidates_lineage.tsv` is hand-
built from the compilation's `Kinship-Notes` and applies the §8 pooling rule: only the documented
1st-degree male–male pair `Aes12`–`Aes19` is merged.

ENA availability and protocol match, confirmed for all 15 candidates and all 97 runs:

    curl -s "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=PRJNA608699\
&result=read_run&fields=run_accession,sample_alias,read_count,library_strategy,instrument_model&format=tsv"

All 15 are present, all `Targeted-Capture` / `Hybrid Selection` on HiSeq 3000 — the same protocol
and instrument as the calibration cohort, which is what licenses transferring the marker rates.

Power:

    annotate/y_power_estimate.py \
      --calib-genotypes iceman-y/results/testB/swiss_yfull_L166_defining.tsv \
      --calib-coverage  iceman-y/results/swiss15/swiss_coverage.tsv \
      --candidates      iceman-y/results/testC_power/candidates_lineage.tsv \
      --proxy-calibration iceman-y/results/testC_power/proxy_calibration.tsv \
      --markers Z6219,L166 --out-prefix iceman-y/results/testC_power/testC_lineage

and once more over the unpooled 15 with all four markers that attract any reads, which is what
produces `iceman-y/results/testC_power/testC_{calibration,candidates,power}.tsv`:

    annotate/y_power_estimate.py \
      --calib-genotypes iceman-y/results/testB/swiss_yfull_L166_defining.tsv \
      --calib-coverage  iceman-y/results/swiss15/swiss_coverage.tsv \
      --candidates      iceman-y/results/testC_power/candidates.tsv \
      --proxy-calibration iceman-y/results/testC_power/proxy_calibration.tsv \
      --markers Z6219,L166,FGC5671,L167 --out-prefix iceman-y/results/testC_power/testC

Self-check — the same command with `--candidates` pointing at the calibration cohort predicts
**2.08** callable at `Z6219` (observed **2**) and **3.15** at `L166` (observed **4**).

Marker-rate interval bracket, which dominates every other uncertainty here:

    for s in 0.479 1.0 1.838; do ... --rate-scale $s ... ; done

giving expected callable at `Z6219` of **1.3 / 4.0 / 7.9** and split power at frequency 0.5 of
**0.23 / 0.79 / 0.98**.

**Gotcha recorded.** `y_power_estimate.py` first used a through-origin fit for the coverage proxy.
`MX182`'s compilation row carries `NRY = 2` against 9,148 mapped chrY reads — a defect noted in
`NOTES.md` on 2026-07-25 — and that one row alone raised the fitted ratio from 0.6514 to 0.7455, a
14% optimistic bias in every downstream power number. The tool now takes the median of per-sample
ratios and reports the through-origin value alongside it for comparison. No sample is dropped.

### Test C §7 pre-staging checks (2026-07-26) — still no read staged

    cd <scratch>
    curl -sL -o furtw_suppl.pdf "https://static-content.springer.com/esm/\
art%3A10.1038%2Fs41467-020-15560-x/MediaObjects/41467_2020_15560_MOESM1_ESM.pdf"
    pdftotext -layout furtw_suppl.pdf furtw_suppl.txt
    grep -n "Supplementary Table" furtw_suppl.txt     # Table 1 at l.220, Table 5 at l.454

25 pp., 631 lines of extracted text. Supplementary Table 1 (Y haplogroup for all male individuals)
and Table 5 (relatedness, first and second degree) are the two read. Outcome in
`iceman-y/prereg/testC_aesch_muttenz.md` §"§7 checks — completed" and `NOTES.md`: all three checks pass, the
cohort is a superset of the published-`PF3239` set, and the registered `Aes12`–`Aes19` pooling is
the only male–male first-degree pair the publication documents among the candidates.

The PDF is not committed — it is a publisher artefact reachable from the URL above, and the two
tables read from it are quoted where they are used.

### Test C staging and mapping (2026-07-26) — first reads of this cohort

Staged into the existing Swiss Late Neolithic directory rather than a new one: same study, same
project accession, and `fetch_ena_runs.sh` merges into `manifest.tsv` rather than overwriting it, so
the provenance of the 15 Oberbipp/Rapperswil runs already there is preserved. `manifest.tsv` now
carries 30 rows.

```bash
annotate/fetch_ena_runs.sh PRJNA608699 /mnt/AncientDNA/SwissLN-2020 \
  '^(Aesch1|Aesch4|Aesch6|Aesch7|Aesch12|Aesch13|Aesch14|Aesch17|Aesch19|Aesch20|Aesch21|Aesch22|Aesch23|SNPRA61|SNPRA62)$'
```

15 runs, 28,601,005 reads, 734.5 MB, all MD5-verified against the ENA-published sums
(`failures=0`). One run per sample, so the multi-run grouping defect fixed in `map_se_batch.sh`
(a sample sequenced across several runs having all but the first silently skipped) cannot apply to
this cohort.

```bash
REF=$PWD/mapping/index/hg38p14DH3630O.fa \
  mapping/map_se_batch.sh /mnt/AncientDNA/SwissLN-2020 8
```

The batch sees 30 samples and maps 15: the resume check skips every Oberbipp BAM already present,
so those are not rebuilt and their calls are untouched. Same reference and same `bwa aln`/`samse`
parameters as the Iceman and Swiss 15 BAMs, which is what makes the two cohorts comparable without
a liftover.

**Both commands were run detached (`setsid`) from a session runner rather than in the foreground.**
The staging download and the sequential mapping pass together exceed any single tool invocation's
timeout, and a fetch killed mid-file leaves a truncated FASTQ. That is recoverable — the MD5 resume
check refetches it — but it is recoverable only because the check exists, and it did happen once
here.

**Instrument check during mapping, no genotype read.** chrY yield of the first two finished BAMs,
against the registered prediction (`NRY` proxy times the fitted ratio 0.6514):

```bash
cd /mnt/AncientDNA/SwissLN-2020/bam
for s in MX210 SX10 Aesch12 Aesch13; do
  printf "%-8s " "$s"
  echo "$(samtools view -c -q 25 "$s.rmdup.bam" chrY) chrY@MQ25 / $(samtools view -c "$s.rmdup.bam" chrY) all"
done
```

| sample | proxy | predicted | observed @ MQ25 | all |
|---|---|---|---|---|
| `MX210` (fitted) | 38,316 | — | 30,629 | 31,737 |
| `SX10` (fitted) | 16,319 | — | 10,663 | 10,929 |
| `Aesch12` | 20,241 | 13,185 | 12,082 | 12,556 |
| `Aesch13` | 17 | 11 | **15,953** | 16,493 |

`Aesch12` is 8% under prediction, which validates the calibration out of sample. `Aesch13` is the
`MX182` defect repeating: a near-zero `NRY` against a normal library. See `NOTES.md`. §4 of the
pre-registration is **not** rewritten — the registered power stands as predicted, and is now known to
be conservative.

### Corroborating the `NRY` defect from the publication (2026-07-26) — still no genotype read

The machine-readable supplements were already in the scratchpad from an earlier session. `MOESM2` is
Supplementary Table 1 as a spreadsheet, with `SNPs 1240k`, `Mapped Reads after RMDup`, `sex`,
`1st degree relatives` and a `Y GH` column.

Read with a standalone parser rather than a dependency install (the box was out of swap at the time):

    cd <scratch>/swiss_supp
    python3 - <<'PY'
    import zipfile, re
    import xml.etree.ElementTree as ET
    NS = '{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
    def colnum(ref):                      # 'B3' -> 1. REQUIRED: xlsx omits empty
        n = 0                             # cells, so document order shifts rows left.
        for ch in re.match(r'([A-Z]+)', ref).group(1):
            n = n * 26 + (ord(ch) - 64)
        return n - 1
    z = zipfile.ZipFile('41467_2020_15560_MOESM2_ESM.xlsx')
    ss = [''.join(t.text or '' for t in si.iter(f'{NS}t'))
          for si in ET.fromstring(z.read('xl/sharedStrings.xml')).findall(f'{NS}si')]
    for r in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).iter(f'{NS}row'):
        row = {}
        for c in r.findall(f'{NS}c'):
            v = c.find(f'{NS}v')
            if v is not None and v.text is not None:
                row[colnum(c.get('r'))] = ss[int(v.text)] if c.get('t') == 's' else v.text
        print([row.get(i, '') for i in range(max(row) + 1 if row else 0)])
    PY

Columns of interest: 5 `ID`, 6 `1st degree relatives`, 13 `sex`, 15 `SNPs 1240k`, 23 `Y GH`.

Three results, all in `NOTES.md`: `Aes13` has **565,667** SNPs on the 1240k panel against a
compilation `NRY` of 17, which settles that defect; the spreadsheet's `Y GH` column contradicts the
PDF's Y-haplogroup table for eight of the fifteen candidates; and the `1st degree relatives` column
confirms `Aes12`–`Aes19` as the only within-cohort male–male first-degree pair, independently of
Supplementary Table 5.

`iceman-y/prereg/testC_aesch_muttenz.md` §7 check 3 was run against the PDF's Y table and **stands unamended**.
The `.xlsx` files are not committed, for the same reason the PDF is not: publisher artefacts,
reachable from the article's supplementary section, quoted where used.

### Test C §7 check 5 — backbone control, run alone before any `L166` table existed (2026-07-26)

Mapping finished `mapped=15 skipped=15 failed=0`. The 15 Test C BAMs were then exposed through a
symlink view so the Oberbipp BAMs in the same directory are not genotyped into Test C's tables:

```bash
cd /mnt/AncientDNA/SwissLN-2020 && mkdir -p bam-testC && cd bam-testC
for s in Aesch1 Aesch4 Aesch6 Aesch7 Aesch12 Aesch13 Aesch14 Aesch17 \
         Aesch19 Aesch20 Aesch21 Aesch22 Aesch23 SNPRA61 SNPRA62; do
  ln -sf "../bam/${s}.rmdup.bam" .; ln -sf "../bam/${s}.rmdup.bam.bai" .
done
```

The gate was run against a marker directory containing **only** `backbone_control.txt`, so that no
`L166`-defining call existed anywhere on disk at the moment the control was read:

```bash
G=<scratch>/markers_gate; mkdir -p "$G"; cp markers/backbone_control.txt "$G/"
REF=$PWD/mapping/index/hg38p14DH3630O.fa PREFIX=testC SITES= \
  annotate/y_genotype_batch.sh /mnt/AncientDNA/SwissLN-2020/bam-testC iceman-y/results/testC "$G"
```

150 cells (15 samples x 10 markers):

| call | n |
|---|---|
| `no_coverage` | 95 |
| `DERIVED_1read_transversion` | 23 |
| `DERIVED` | 17 |
| `nocall_damage_prone_1read` | 13 |
| `mixed` | 1 |
| `other_allele` | 1 |
| **`ancestral`** | **0** |

| marker | derived | ancestral | covered |
|---|---|---|---|
| `L91` | 10 | 0 | 10 |
| `M3308` | 9 | 0 | 9 |
| `P287` | 8 | 0 | 8 |
| `Z6043` | 7 | 0 | 8 |
| `P15` | 5 | 0 | 8 |
| `PF3147` | 1 | 0 | 3 |
| `PF3239` | **0** | 0 | 7 |
| `PF3148`, `PF3177` | 0 | 0 | 1 each |
| `Z6488` | 0 | 0 | 0 |

**Gate passes: 40 derived calls, zero ancestral calls anywhere.** The published path
`P15 > M3308 > ... > L91` is recovered independently in this cohort, and nothing contradicts it.

**But not via `PF3239`, which is what the marker file's own comment names as the positive control.**
`PF3239` is a C>T transition at chrY:15205748. Seven libraries cover it, every one of them with
**exactly one derived read and no ancestral read**; the other eight have no coverage. Under the
registered rules every one of those is `nocall_damage_prone_1read` and **is not evidence**. So the
chain is validated by `L91`, `M3308`, `P287`, `Z6043` and `P15`, and the specific marker the
publication assigns these men is uninformative here. That is a depth-rule consequence, not a
contradiction of the published call — 7 of 7 covered cells carrying the derived base with zero
ancestral reads is consistent with it, and is deliberately not counted as confirming it.

Two non-ancestral oddities, neither contradicting the chain: `Aesch21` at `PF3147` is `mixed`
(1 ancestral, 2 derived, C>T, `pct_mq0 = 0%`), and `Aesch4` at `Z6043` has a single read carrying
neither allele (`other_allele`, transversion, `pct_mq0 = 0%`).

### Test C genotyping (2026-07-27)

```bash
REF=$PWD/mapping/index/hg38p14DH3630O.fa PREFIX=testC \
  annotate/y_genotype_batch.sh /mnt/AncientDNA/SwissLN-2020/bam-testC iceman-y/results/testC
```

Four marker sets across 15 samples: `testC_L166_defining.tsv` (135 rows),
`testC_yfull_L166_defining.tsv` (330), `testC_backbone_control.tsv` (150),
`testC_Z6494_exclusion.tsv` (45), `testC_novel_sites.tsv` (120), plus coverage and params.

Damage evidence, required by §8 for the decisive C>T calls:

```bash
B=/mnt/AncientDNA/SwissLN-2020/bam-testC
R=/home/jsantala/src/bio-tools/mapping/index/hg38p14DH3630O.fa
for s in Aesch12 Aesch13 Aesch23 SNPRA61 SNPRA62; do
  annotate/y_read_evidence.py --bam "$B/${s}.rmdup.bam" --ref "$R" \
    --site chrY:13782251 --anc C --der T
  annotate/y_read_evidence.py --bam "$B/${s}.rmdup.bam" --ref "$R" \
    --damage-profile --region chrY --max-reads 200000
done
```

Outcome in `iceman-y/prereg/testC_aesch_muttenz.md` §"Registered outcome": PC1 met, FC1 and FC2 not triggered,
FC3 not evaluable, PC3 holds.

**Two gotchas, both mine, both recorded because each produced plausible output rather than an error.**

*The shell's working directory persists between tool calls.* A `cd iceman-y/results/testC` from an earlier
command was still in effect when a later block set `R=$PWD/mapping/index/...`, which expanded to a
path that does not exist. `samtools faidx` failed, `ref_base()` returned its `"?"` fallback, and the
run printed `ref=?` and silently dropped the damage-pattern tag from every verdict. The per-read
bases, positions and qualities come from the BAM and were unaffected, but the run was repeated with
an absolute reference path before anything was recorded from it. **Use absolute paths in these
commands; `$PWD` is not stable across calls.**

*Read-ID adjacency is not a duplicate signature here.* Every pair of derived reads at `Z6219` carried
consecutive SRA spot indices (`...1527837`/`...1527838` and so on) in all five samples, which looks
like undetected duplication. The control is to look at a site with more reads: `L166`'s ancestral
reads in the same libraries are consecutive too (`2687332`, `2687333`, `2687336`-`2687339`). ENA
regenerated these FASTQs from coordinate-sorted BAMs, so reads at one locus have adjacent spot
numbers by construction. The reads differ in length and strand and survive `samtools markdup -r`.

**`derived(damage-pattern)` in `y_read_evidence.py` output is mechanical**: it tags any C>T or G>A by
mutation class, not by how the read looks. It is not a damage assessment and carries no evidence on
its own; `dist_5p`/`dist_3p` against the library profile is what does.

## The tree gets a file — `markers/tree_local.tsv` and the placement tools (2026-07-27)

Topology had never been machine-readable. Marker infrastructure handled two things — named markers
resolved through the YBrowse index, and bare coordinates — and neither expresses which node sits
above which. That `Z6219` is above `L166` and `Z6499` below it existed only as prose in `NOTES.md`,
so no script could act on it and no script could be checked against it.

`markers/tree_local.tsv` now states it: one row per node, with a `status` column of
`published` / `provisional` / `putative` / `refuted`, a `defining` marker list (derived means this
node or below; a terminal call may rest only on these) and an `equivalent` list (block members no
sample here orders against the node — counted, reported, never decisive).

`annotate/ytree.py` loads and validates it, and carries `TreeScorer`, shared by both consumers for
the reason `ylib.py` exists. `annotate/y_tree_place.py` runs it against read-level pileup tables;
`y_path_rank.py --tree` runs it against VCF-derived marker_status tables alongside the existing
label ranking. The two are independent by construction — the ranking reads HG/ISOGG labels, the
scorer reads only marker names — so they can disagree, which is the point.

```bash
python3 annotate/test_ytree.py            # 40 checks, no pytest, no fixtures on disk

mkdir -p iceman-y/results/placement
python3 annotate/y_tree_place.py --sample Iceman \
  --pileup iceman-y/results/iceman_y_L166_evidence.tsv iceman-y/results/z6219_node/iceman_yfull_L166_defining.tsv \
  --out iceman-y/results/placement/iceman_placement.tsv
python3 annotate/y_tree_place.py --pileup iceman-y/results/swiss15/swiss_*.tsv \
  --out iceman-y/results/placement/oberbipp15_placement.tsv
python3 annotate/y_tree_place.py --pileup iceman-y/results/testC/testC_*.tsv \
  --out iceman-y/results/placement/aesch_muttenz_placement.tsv
python3 annotate/ytree.py --newick iceman-y/results/placement/tree_local.nwk \
  --markers-out iceman-y/results/placement/tree_local_markers.tsv
```

**The ladder now comes out of a tool instead of a paragraph.** The Iceman is `G-L166`, on two
derived transversions, with `G-Z6494`, `G-Z6211` and `G-Z6499` all ancestral below him; `G-Z6208` is
`DERIVED` and `refuted`, which is the published label's error in one line. Oberbipp gives `MX210`
and `SX10` at `G-Z6219` and nobody at `G-L166`; Aesch/Muttenz gives `Aesch12`, `Aesch13`, `Aesch23`,
`SNPRA61` and `SNPRA62` at `G-Z6219`. Those reproduce the registered outcomes of the Swiss run and
Test C, from the committed tables, without a human in the loop.

**Two defects the first live run exposed, both fixed before the tables above were written.**

*Overlapping block files double-counted.* `markers/L166_defining.txt` and
`markers/yfull_L166_defining.txt` share ten positions, so globbing a results directory fed the same
read in twice and every derived and ancestral total came out inflated. Rows are now deduplicated on
`(sample, marker)`, and a call that differs between two input files is reported rather than silently
resolved.

*`Aesch7` places at `G-L166`, and the tool has to say why that is thin.* He has one derived read at
`L167` (`DERIVED_1read_transversion`, a derived call under the standing rules) and one ancestral read
at `L166` (`low_power_1read_ancestral`, a nocall under the same rules). Both rules are correct and
together they produce a `G-L166` placement from one read. Test C reported the cohort aggregate — "24
ancestral against 1 derived" at `L167` — so this never surfaced per-sample. The scorer does not
change either rule; it counts low-power calls separately and prints `weak_ancestral=1` against the
placement. `Aesch7` is the only sample in either cohort carrying that caveat.

**`G-Z6208` is the reason the `refuted` status exists.** The published Iceman label
`G2a2a1a2a1a1b (G-Z6208*)` treats `Z6208` as a node below `L166`. The marker is real and the Iceman
is derived at it; the node is not. A `refuted` row keeps both facts — the call is scored and printed,
and the node can never appear on a path, be a terminal placement, or reach the Newick export.

## The investigation gets a directory, and a verdict page (2026-07-27)

The Iceman work had no home. Five pre-registrations, a protocol doc and eleven results directories
sat in the repository root beside `README.md`, `AGENTS.md` and `TODO.md`, which are tooling. That is
why a findings page had no good name: there was no context for it to sit in.

`iceman-y/` now holds the case-specific material — `prereg/` (the five registrations, `PREREG_`
prefix dropped since the directory says it), `PROTOCOL_extending_analyses.md`, and `results/` with
every table the verdict cites. Root `results/` keeps only the three QC PDFs, which are mapping-side.
`iceman-y/README.md` is the verdict, and needs no generic filename because the directory names it.

`NOTES.md`, `METHODS.md` and `RUNLOG.md` deliberately stayed at root. `AGENTS.md` describes them as
remapping methods and pairing/EAGER gotchas; they predate this investigation and are shared with the
mapping work. `NOTES.md` carries no `##` heading until line 1244. Splitting them would mean choosing
a boundary that is not there, across 110 cross-references, and the loss would be the mapping notes'
continuity rather than the Iceman notes' findability.

The move was `git mv` (history preserved by rename detection) plus a scripted rewrite of every path
reference across `*.md`, `*.py` and `*.sh` outside `DeDup/`. Root-relative paths were used
throughout rather than paths relative to each document, because every one of these references is a
backticked path or a shell command run from the repository root — there were **zero** markdown links
among them, checked before rewriting. 18 files, 199 lines.

Verified afterwards: no stale reference to any moved path remains; `annotate/test_ytree.py` passes
40/40; `y_tree_place.py` reproduces the Aesch/Muttenz placements from the new locations.

**One new table, and it closes the ladder.** The unhedged cohort had never been run through the
placement tool:

```bash
python3 annotate/y_tree_place.py \
  --pileup iceman-y/results/unhedged/unhedged_*.tsv \
           iceman-y/results/testB_unhedged/unhedged_*.tsv \
  --out iceman-y/results/placement/unhedged_placement.tsv
```

`I5118` places at `G-L166` — the only individual other than the Iceman that does. `I14677` and
`I14678` place at `G-PF3239` and `I15942` at `G-L91` on coverage, and **all three are excluded from
`G-Z6219` as well as `G-L166`**, which is stronger than the earlier prose, which only recorded the
`L166` exclusion. `UNTA58_68Sk1` returns no placement. Every rung of the ladder in
`iceman-y/README.md` now comes from a committed table through a committed script.

## 2026-07-27 — parked: open threads and two corrections

No analysis run. Session was review and course-correction; both corrections are recorded in place
(`NOTES.md`, `METHODS.md`) rather than only here.

**Corrections made**

- `NOTES.md`: the chrY-only emulation measured *recovery*, not *contamination*. `Z6215`/`Z6208`
  are not the same artifact as `FGC5687` — they show zero MQ0 and zero off-target under a
  whole-genome reference, so no read moved. The reverse simulation (tile reads from the paralogue,
  count how many land on chrY) has never been run and is the half that decides the question.
- `METHODS.md`: the "decoys can remove real signal" consequence is **aDNA-scoped**. The `-k101`
  collision filter plus a complete-Y reference plus a same-assembly collision index close the
  mechanism for modern saliva. Longer reads make the filter more conservative, not less.

**Open threads, roughly by value**

1. `iceman-y/prereg/Z6219_node.md` — registered outcome still reads "one site … no second
   population has been tested" and names P3 as unrun. Test C ran it at two further sites. The same
   amendment can discharge **F2**: across the five `Z6219`-derived Aesch/Muttenz men there is not
   one ancestral read anywhere on the backbone, and four are positively derived at `Z6043`
   (transversion). Caveat to state: `Z6043` is an `equivalent` marker on `G-PF3239`, so it
   establishes block membership rather than `PF3239` itself.
2. **Test B** — the co-segregation scan. Amendment 2 requires its marker set to come from YFull's
   32-SNP `L166` definition rather than `resources/marker_index.tsv.gz`; obtaining that list is a
   prerequisite and has not been done.
3. **Reverse mappability simulation** — see the NOTES entry above. Cheap, and it bounds a finding
   already committed.
4. **`Z6499` direction** — below vs parallel rests on parsimony alone; no sample derived at
   `Z6499` and ancestral at `L166` has been searched for.
5. **Protocol item D** (`Z6135`/`Z6209`) — post-hoc scan result, unregistered, needs its own
   document or an explicit decision to drop it.
6. **FC3 repair** — needs registration and a re-run; deliberately not patched into Test C.
7. **Furtwängler supplements via `openpyxl`** — check on the hand-rolled xlsx parser's numbers.
8. `annotate/y_novel_scan.py` — unbuilt. `WITH_HAPLOTYPERS=1` in `util/build_env.sh` untested past
   `bash -n`. `TODO.md` 1-5 unrelated mapping chores.
9. **Branch** — `tooling/se-adna-y-pipeline` sits well ahead of `master`, unpushed, with nothing
   else in flight. Recommended merging; not done.

**Self-control on a modern sample (planned, not started)**

The idea is a positive control: run the placement stack against a modern sample whose Y-SNP call is
already known from a commercial pipeline, at high coverage and with no deamination — the regime
where the call rules should be trivially right, which is what makes a failure informative. Design
notes that survive without reference to any particular sample:

- **What it does and does not exercise.** It tests `y_sites_pileup.py` -> `ylib.site_call()` ->
  `y_path_rank.py` end to end. It does **not** touch `ytree.py`: `markers/tree_local.tsv` is
  G-L166-only, so the tree machinery stays idle unless a second tree file is written for the
  sample's own branch. `y_tree_place.py --tree` already takes a path, so that costs nothing
  structurally; such a file names a living person's clade and belongs outside this repository.
- **Registrable prediction.** A commercial Y-only pipeline should disagree with a
  whole-genome-referenced call at X-homologous sites. The sites can be named in advance from
  `results/mappability/`, which makes this a real pre-registration rather than a comparison.
- **Reference mismatch is the practical obstacle.** Marker catalogues are GRCh38; a CHM13-based
  callset needs coordinate resolution first. No chain file is required — `y_mappability.py`
  discovers cross-build coordinates by modal implied position (`annotate/y_mappability.py:24`).
- **Archive the gVCF, not the VCF.** This method turns on ancestral and no-call states; a
  variants-only VCF discards exactly the rows that separate "tested and ancestral" from "never
  covered". `y_haplo_from_markers.py` reads gVCF for that reason.
- **Decoy cost measurement** (see METHODS.md) rides along on the same run at no extra cost.

Per-sample paths, identifiers and results stay outside this repository per AGENTS.md.

**Ideas parked**

- Custom metagenome decoy paper; eHOMD cherry-picking (`METHODS.md` records why the subset idea was
  rejected once already).
- Long-read data exists for at least one modern sample; **re-assembling parts of the Y scaffolding**
  from it is a separate project, noted so it is not lost.
- Broad/WARP vs nf-core/eager: still deferred, still awaiting a concrete trigger. `annotate/` is
  downstream of both and consumes BAMs and pileup tables, so nothing in flight is blocked.

## 2026-10-28 — situation review

Documentation review against `master` at `43273c0`, current source, committed public evidence,
the available session history, and read-only GitHub PR queries. The worktree was clean initially.
No modern sample files were opened for this review, and no modern identifiers, genotypes or
per-sample metrics were copied into tracked documentation.

**Repository / Work inventory**

- `master`, local `tooling/se-adna-y-pipeline`, the recorded `origin/master` and GitHub's live
  `master` agree at `43273c0`.
  The earlier "ahead, unmerged" branch note is obsolete as a current status description.
- Work [PR #7](https://github.com/Donwulff/bio-tools/pull/7) is open at `2663d4c`; its literature
  assessment and accession crosswalk remain on the research branch.
- Work [PR #8](https://github.com/Donwulff/bio-tools/pull/8) is open at `fd7264d`; its research-value
  note and source-watch description remain on the documentation branch.
- Neither PR changes genotypes or closes a registered test. No PR was merged or copied over the
  July results. Their revisions, bounded findings and unresolved prerequisites are indexed in
  [SITUATION.md](SITUATION.md).

**Documentation reconciliation**

- Added `SITUATION.md` as the dated entry point and `annotate/LIFTOVER.md` as the reusable
  conversion/reference/QC guide, linked from module and repository documentation.
- Preserved D2049 record reconciliation, per-library DeDup removals, the merged pass, and actual
  small-model comparison counts. Planned A/B command templates remain distinct from executed runs.
- Corrected the gVCF reject explanation using pinned Picard 2.27.1 source. Existing lifted gVCFs
  are not a validated substitute for native reference-confidence evidence.
- Recorded partial script consolidation, sidecar/compression checks, VCF/gVCF output collision
  history, marker-panel differences, DP-versus-AD semantics, duplicate-key comparison limitations,
  and the absence of an accuracy winner from preliminary direct-versus-lifted QC.
- Replaced the obsolete DeDup reheader-only option with coordinate-sorting guidance; fixed the
  Bash tab-delimiter example and recorded the QNAME-existence limitation of that comparison.
- Preserved the two-pass SE-first FASTQ compromise and residual chunk-boundary risk, the observed
  sort-memory/swap tradeoff, and the distinction between singleton terminology across tools.
- Marked TODO's interleaving and stage-gating work as already implemented; added specific remaining
  liftover/comparator/marker-resolution items. Registered research outcomes were not amended.

**Validation performed**

```bash
python3 annotate/test_ytree.py
```

All 40 checks passed. Re-executed the four placement commands documented in
`iceman-y/README.md` with outputs directed to temporary storage. Both detailed placement and summary
TSVs matched the committed files byte-for-byte for Iceman, Oberbipp15, Aesch/Muttenz and the
unhedged cohort. This verifies reproducibility of those tables under current code, not independent
validation of the tree's scientific assumptions. No sequence mapping, variant calling or new
claim-bearing genotype test was run.

Checked 60 local Markdown links/heading targets in the updated documents and the corrected Bash
tab-delimiter template. `git diff --check` passed. No scripts, marker definitions, registrations or
result tables were changed in this review.

### Continuation: Work documents and registration reconciliation

Preserved the three public Work documents in `iceman-y/research/`, unchanged from the reviewed
commits `2663d4c` (candidate assessment and accession crosswalk) and `fd7264d` (priorities/source
watch). Their source dates, access limitations and planning-only scope remain intact. This copies
documentation into the working tree; it does not merge or close either GitHub PR. The reported
external source-watch schedule is still not independently verified here.

Added a documentary crosswalk in `SITUATION.md` for original P3/F2, Test C's PC1/PC2 and Test B's
source roster. Test C's five callable Z6219 rows are all derived; their direct PF3239 rows are
two `no_coverage` and three `nocall_damage_prone_1read`. Four have derived Z6043, an equivalent
block marker, with no ancestral backbone reads. These existing table entries do not fulfill the
original split prediction or supply confident direct PF3239 calls. Neither registration nor its
recorded outcome was edited.

Clarified the case page's local-tree interpretation versus published nomenclature, Z6499's
parsimony-only direction, the defining/equivalent distinction for FGC5696, and the difference
between no-power deposits and genetic exclusions. Removed unqualified claims that the intermediate
lineages must be extinct or that every cohort member has the same callable placement. These are
presentation corrections, not new genotypes or a change to the encoded tree.

Validation repeated: all 40 tree checks passed; four placement tables and their summaries still
match the committed files byte-for-byte. All three imported Work files match their source commits
byte-for-byte. Checked 87 relative Markdown targets across 12 updated/imported documents; the
candidate TSV has 17 data rows with 31 columns each. No private sample inputs were used. No script,
marker definition, registration or result table changed, and no commit, push or PR merge was made.

## 2026-10-28 - native gVCF resolver and quality-filter regressions

Reusable tooling follow-up to the situation review. Tests use invented calls, tiny FASTAs and
temporary output directories only; no modern/private input or new claim-bearing sample was used.

- Reproduced the old anchor-REF and derived-report-only filtering failures with synthetic CLI
  tests before fixing them.
- Added `--reference` lookup with pysam for native interior block bases; existing nonempty `.fai`
  is required and BGZF also needs `.gzi`. No implicit reference-index writes or chromosome loading.
- Recognized `<*>`, `<NON_REF>` and END-bearing `.` reference blocks. Only homozygous/haploid
  reference genotypes resolve through a block; symbolic alleles, zero effective depth, unsupported
  block-indel markers and missing/incompatible reference evidence cannot become allele calls.
- Retained excluded site records as `filtered`; quality thresholds now affect all state tables,
  summaries and downstream ranking rather than only derived exports. Effective block depth prefers
  MIN_DP. An explicit filtered variant cannot fall back to a reference block.
- Preserved the first 13 output columns and appended a reason column. Old 13-column inputs remain
  readable by ranker/comparator; new filtered states count as no-calls in ranking and remain
  distinguishable in comparisons. Duplicate-key and callable-denominator limitations are unchanged.
- Wired native/lifted references into the dual driver and added optional thresholds. Iceman and
  compatibility modern drivers accept `--reference`; the Iceman driver's existing default
  thresholds now also affect its marker states and rankings. No sample output was regenerated.

Validation commands:

```bash
python3 annotate/test_y_haplo_from_markers.py
python3 annotate/test_ytree.py
sh -n annotate/run_iceman_y_compare.sh
sh -n annotate/run_modern_y_experiment.sh
sh -n annotate/run_y_dual_liftover_experiment.sh
git diff --check
```

All 41 new synthetic unittest cases and all 40 existing tree checks passed on Python 3.14.4 with
pysam 0.23.3. Coverage includes indexed/unindexed input parity, BGZF FASTA lookup, GFF3 and output
schema consistency, missing versus filtered evidence, ranker/comparator consumption, and a tiny
Iceman-driver run with an explicit sample name and an output path containing spaces. No complete
Picard liftover experiment was rerun, and block liftover remains unvalidated.
ShellCheck reports the same six existing warning/error diagnostics as `HEAD` across the three
drivers, with no new diagnostics. Invoked the installed binary directly because the Snap launcher
could not create its runtime directory inside the workspace sandbox.

### Comparator preflight

Prepared the next tooling decision without reading sample inputs or changing the comparator's
behavior. Two tiny synthetic runs reproduced its documented problems: a conflicting duplicate key
was accepted and its earlier state overwritten; a second example reported three matching no-calls
out of four keys while its only jointly callable marker disagreed. All temporary files were removed.
These are bug demonstrations, not sample-comparison findings or completed fixes. A compact restart
checklist is now at the top of `SITUATION.md`; implementation priority between comparator safeguards
and full gVCF block liftover was requested separately.

## 2026-10-29 - local commit checkpoint

The user clarified that the request was to commit the existing work, not to begin another tooling
implementation. Split the checkpoint into three scoped patches:

- `06f8b89` - native gVCF marker resolution, all-state quality filtering, driver forwarding and
  41 synthetic regression tests. Comparator behavior and full gVCF block liftover are not fixed.
- `3e929af` - the three reviewed public Work research snapshots, byte-for-byte identical to their
  source revisions. This is local preservation, not a remote PR merge or new sample evidence.
- The accompanying documentation commit reconciles methods, results, interpretation limits,
  registrations, remaining work and the compact handoff. It preserves historical corrections and
  does not amend registrations, marker definitions or sample result tables.

Rechecked all 41 synthetic tests, all 40 tree checks, shell syntax, local Markdown targets and
whitespace. The four public placement datasets and their summaries still reproduce byte-for-byte.
Added-text privacy/path checks passed; no private sample files were used. No changes were pushed
and no remote PR was merged. Comparator safeguards and gVCF block conversion remain open tasks.

## 2026-10-29 - comparator safeguards and shared reference validation

Resumed reusable-tooling work after the commit checkpoint. All inputs in the tests below are
fabricated tables/FASTA in temporary directories; no private sample files, large references or
new claim-bearing experiments were used. This follow-up was initially left uncommitted; the user
subsequently requested automatic local commits for finished, validated batches (checkpoint below).

**Comparator**

- Reproduced the old conflicting-key overwrite before changing it. Duplicate dataset names,
  malformed rows, duplicate keys, incompatible allele definitions and conflicting same-locus
  aliases now fail before report creation. Explicit `collapse-identical` accepts only exact rows.
- Added shared `marker_schema.py` so resolver and comparator use one derived-allele interpretation.
  REF/ALT swaps preserving ancestral/derived alleles are compatible. Reverse complements require
  explicit ID-mode permission and are limited to single-base definitions; coordinate identity
  still needs an independently checked crosswalk.
- Retained legacy matrix/summary columns and appended diagnostic context. Added `.pairwise.tsv`
  with explicit callable denominators, `NA` when no pair is callable, and distinct coordinate-pair
  counts so aliases are not mistaken for independent loci or molecules. Legacy all-row agreement
  is still available but is not an accuracy estimate.
- Optional expected-ID/state panels include absent/filtered/unresolved markers in their full
  denominator. Ancestral-versus-derived disagreements are conflicts, not generic no-calls. Panels
  are supplied by the analyst; no new tree, clade prior or expected private genotype was inferred.
- Output paths preserve dotted prefixes and refuse existing reports without `--force`; input
  files cannot be replaced. Stale expected reports require the option or a fresh prefix. Later
  I/O failure is not transactional. AD and actual reject provenance remain absent from this schema.

**References and staging**

- `reference_utils.py` and read-only `check_reference.py` now serve both marker queries and the
  shared liftover shell helper. Checks cover FASTA/BGZF format, FAI/GZI structure, dictionary
  names/lengths/order, alias M5 consistency and small indexed-access probes. Invalid existing
  metadata is not silently overwritten. Default checks are not proof of whole-sequence identity.
- `--check-md5` explicitly scans sequence bytes, compares dictionary M5 values and verifies actual
  FAI layout (GZI remains structural/probe-checked). It retains a FASTA line and metadata; an unwrapped chromosome
  line can still be large. Multi-block BGZF is included in the synthetic checks.
- `prepare_y_refs.sh` uses absolute source links, preserves GZI/canonical dictionaries for unchanged
  byte copies, and rebuilds metadata for subsets. Existing targets and orphaned sidecars are
  refused except unchanged source symlink reuse. Normalized output names cannot alias each other.
  Failed subset extraction leaves no partial target FASTA. No production reference was staged.
- Resource discovery, config handling and backend execution are still duplicated in drivers;
  Picard gVCF block conversion and batch-output transaction handling remain separate open work.

**Validation**

```bash
sh annotate/run_tests.sh
git diff --check
```

Passed 29 comparator, 27 reference and 41 resolver unittest cases, plus the 40 existing tree checks.
Reference preparation tests use a tiny stand-in GATK command backed by `samtools dict`, not a real
Java/Picard run. The suite also exercises both shell helper reuse and fresh subset index layout.
The last line-ending regression initially exposed an overly strict validator: faidx's nominal
EOL width at an unterminated final sequence is valid. Corrected the check without relaxing the
stale-layout tests; CRLF/EOF and multi-block BGZF cases now pass.
All four public placement datasets and their summaries still reproduce byte-for-byte. Markdown,
privacy/path and whitespace checks passed; no new ShellCheck diagnostics were introduced (the
batch driver retains one existing diagnostic). No result tables, marker definitions or registrations
were changed. The local commit checkpoint below records the completed batches; nothing was pushed.

### Automatic Commit Checkpoint

The user requested automatic local commits whenever a coherent batch is finished and validated.
Recorded this standing instruction in `AGENTS.md`; pushing and remote PR merges still require an
explicit request. Unfinished work and unrelated user edits must not be folded into those batches.

- `8164a88` - comparator safeguards, shared marker schema and callable/expected-panel reports.
  Validated an exported staged snapshot independently with 29 comparator tests, the 41 existing
  resolver tests and 40 tree checks; it does not depend on the later reference-validator code.
- `f66ae50` - shared reference/index/dictionary checks, safe staging, reference regressions and
  the focused runner. Its exported staged snapshot passes all 97 unittest cases and 40 tree
  checks from a temporary external working directory.
- The accompanying documentation patch records this standing instruction, the validated local
  checkpoint and remaining work. Partial staging kept the shared resolver/documentation edits
  with the appropriate feature; no working-tree edits were discarded to split the patches.

Full gVCF block conversion, remaining config/backend consolidation and AD/reject provenance are
still open. No private inputs, marker definitions, registrations, sample result tables or reviewed
research snapshots were added or altered by this commit checkpoint. No changes were pushed.

## 2026-10-29 - Ordinary VCF Batch Liftover Safety

Implemented the batch safety follow-up, not full reference-confidence conversion or a new sample
analysis. `liftover_to_hg38_batch.sh` is now a compatibility entry point for one Python engine.

- Preflight streams every input before reference-metadata or output/report writes. It detects gzip
  from content, checks VCF structure and rejects confidence alleles (`<NON_REF>`, `<*>`) and
  nonvariant `END` blocks even under ordinary filenames. Unused header declarations are allowed.
  A variant-only file named `.gvcf` is ordinary VCF content, not validated block conversion.
- Missing/malformed later inputs, aliases/hardlinks, colliding output stems and existing destination
  contents fail before starting tools. Dotted stems and paths with spaces survive argument handling.
  A destination must be new or empty; no overwrite/resume switch was added.
- A sibling lock and staging directory isolate the whole batch. Outputs are decoded, indexed and
  read via their new indexes; sample header names/order and accepted/rejected record conservation
  are checked. Optional canonical subsets, report, logs and manifest are published together with
  one directory rename, not one final file at a time.
- Backend/index/validation failures and SIGINT/SIGTERM retain the unpublished stage and diagnostics;
  cancellation stops the child process group. Existing output/report contents are never truncated.
  This does not promise power-loss durability, automatic crash recovery, biological correctness or
  transaction handling for other drivers. Missing reference sidecars may still be generated after
  input preflight; existing invalid metadata fails without replacement.

Validation:

```bash
sh annotate/run_tests.sh
/snap/shellcheck/current/usr/bin/shellcheck annotate/liftover_to_hg38_batch.sh annotate/run_tests.sh
git diff --check
```

Passed **26 new batch/scanner unittest cases**, including backend failure on a later input,
record loss/duplication, changed sample labels, corrupt/truncated data, input mutation, index
failure, all-rejected/header-only cases, primary subsetting, destination conflicts and cancellation.
Together with the existing suites this is **123 unittest cases and 40 tree checks**.
Batch tests use tiny synthetic VCF/FASTA fixtures, a stand-in Java/Picard backend and real
samtools/bcftools/tabix. No Picard jar was available for a real Java identity-chain smoke test;
successful production conversion or allele correctness is not claimed. No private inputs were
opened, no public result tables/markers/registrations/research snapshots were changed, and no
downloads or pushes were performed. Documentation records recovery limits and the remaining work.

## 2026-10-29 - Shared Liftover Resource Discovery And Config

Consolidated reference selection and trusted local configuration, not backend invocation, gVCF
block conversion, a catalogue refresh or a sample analysis.

- `liftover_resources.py` now selects references for both the Python batch and shell dual-Y
  drivers. Search roots retain spaces; CLI references override configured defaults, and supplied
  invalid paths fail rather than silently falling through. Base references across all roots precede
  explicitly permitted extended fallbacks. Known extended names, including resolved symlink target
  names, require `--allow-extended-ref` in both drivers. This remains a filename safeguard, not proof
  of contig inventory, sequence identity or chain suitability.
- `lib_liftover.sh` supplies one config loader for both drivers, staging and marker/chain fetchers.
  Config is trusted executable POSIX shell, loaded before defaults and CLI parsing; relative values
  stay analysis-directory relative. A missing explicit config fails. The Python entry point imports
  the loader's environment privately; it does not print the environment. Config execution is outside
  batch preflight/transaction guarantees. Active `bio-tools.cfg` files are ignored by git.
- `Y_RESOURCES_DIR` consistently directs marker, chain and staging defaults. The dual driver no
  longer falls back to another cache when the configured root lacks marker VCF data. More specific
  settings and explicit CLI options remain supported. Staging defaults to neutral `hg38.fa`, not a
  misleading `H3630` label. No existing reference files were renamed, replaced or removed.
- Backend discovery, JVM argument handling in older shell tool calls, transactional fetching/other
  drivers, complete resource hashes and full gVCF conversion remain separate work. The earlier
  chronological entries describe their own checkpoints, not a claim these remaining tasks are done.

Validation:

```bash
sh annotate/run_tests.sh
git diff --check
```

Passed **27 new resource/config unittest cases** and **28 batch cases** (two new batch regressions),
plus 29 comparator, 27 reference and 41 resolver cases: **152 unittest cases and 40 tree checks**.
Fixtures cover precedence, relative paths/spaces, exported/unexported config values and unsetting,
explicit config failures, extended fallback/symlink checks, neutral staged-name discovery, real
driver entry points, and configured fetch locations with stand-in download commands. No network
requests or private files are needed. Batch lifecycle tests still use a stand-in Java/Picard backend,
not validated production conversion. ShellCheck reports only the three inherited JVM-options
word-splitting diagnostics in the older backend calls, which this patch does not change.
The exported staged snapshot independently passed the same suites and ShellCheck with those
existing diagnostics excluded. Read-only review caught a remaining caller-directory dependency
in the signal test; its subprocess and reference-staging fixtures now isolate local config.
No scientific result tables, markers, preregistrations or reviewed research snapshots were changed;
no downloads, sample reruns or pushes were performed.

## 2026-10-29 - Shared Liftover Backend And JVM Options

Consolidated GATK/Picard dispatch for the ordinary-VCF batch, dual-Y driver and dictionary preparation.
This is reusable tooling, not a new sample run or validated gVCF conversion.

- `liftover_backend.py` owns backend selection, JVM option parsing and tool argument construction.
  Explicit modes are `gatk`, `picard-jar`, `picard-cli`; `auto` prefers a supplied jar, GATK, a
  discovered local jar, then Picard CLI. Supplied invalid jars and execution failures do not cause
  fallback. Both tools use modern long option/value pairs. No shell eval/globbing is used.
- Batch/dual-Y select a backend once and reuse it for dictionary creation and liftover, rather than
  independently using GATK for the dictionary and a jar for mapping variants. Batch manifests record
  selected executable/jar paths and parsed options. Existing stage validation, count conservation,
  child-group cancellation and atomic publication remain in place.
- `prepare_y_refs.sh` accepts the same backend/jar/JVM options. Its syntax check precedes staging;
  backend/transport selection precedes writes when a dictionary must be generated. Valid existing sidecars
  do not require a Java installation. Default heap options now also reach dictionary creation.
  An explicitly empty JVM-option value is preserved. Driver-local option variables no longer
  overwrite an inherited generic `JAVA_OPTS` used by external wrappers.
- The [GATK launcher](https://github.com/broadinstitute/gatk/blob/master/gatk) inspected on this date
  splits the JVM string on whitespace. GATK mode rejects space-containing JVM values before tools
  start; direct jar mode preserves them. Picard CLI uses child-scoped `JAVA_TOOL_OPTIONS`, preserving
  inherited values. Its wrapper can override environment options; exact heap enforcement is not
  claimed for arbitrary wrappers. Unsafe quote combinations fail instead of being silently rewritten.
  See [backend details and primary argument references](annotate/LIFTOVER.md#backend-selection).
- Pinned paths are not binary/resource hashes or exhaustive environment provenance. No production
  Picard/GATK executable or jar was available for a real identity-chain smoke test; no successful
  biological conversion, accuracy gain or gVCF block support is inferred from stand-in tests.

Validation:

```bash
sh annotate/run_tests.sh
/snap/shellcheck/current/usr/bin/shellcheck -x -P annotate \
  annotate/lib_liftover.sh annotate/prepare_y_refs.sh \
  annotate/run_y_dual_liftover_experiment.sh annotate/run_tests.sh
git diff --check
```

The focused runner passes **187 unittest cases and 40 tree checks**: 29 comparator, 30 reference,
27 resource/config, 26 backend, 34 batch/lifecycle and 41 resolver cases. New regressions cover all
backend policies, pinned metadata, spaced/literal argv, invalid options, inherited JVM environment,
dictionary/liftover consistency, failure without fallback, both cancellation signals on all three
backends, and end-to-end synthetic dual-Y execution. Stand-ins execute real samtools dictionary
creation, indexing/subsetting and marker resolution; an optional real Java check confirms environment
option quoting. They do not execute real Picard/GATK conversion. The three former ShellCheck JVM
word-splitting diagnostics are gone, without suppressing them. No private inputs, result tables,
marker definitions, preregistrations or research snapshots were changed. No sample/catalogue/reference
data was downloaded and nothing was pushed.

Read-only review found that staging could copy references before discovering a GATK-incompatible
JVM value; selection/transport checks now precede those writes when dictionary generation is needed,
with auto/explicit-mode regressions. Dangling dictionary links and directory-valued source/staged
dictionary paths are rejected before writes, rather than mistaken for reusable files. The review
also reproduced retained standalone-shell signal
forwarding limitations. That is documented as pending supervision work, not claimed fixed by the
batch cancellation tests or the shim's `execve`.

The exported staged snapshot independently passed all 187 unittest cases, 40 tree checks and
unsuppressed ShellCheck. Added-line privacy/path and local-documentation link checks also passed;
no protected scientific files changed.

## 2026-10-29 - Standalone Liftover Driver Supervision

Closed the retained standalone cancellation gap from the backend checkpoint. This is process
lifecycle tooling only; no sample data, reference/catalogue downloads or scientific reruns were used.

- `prepare_y_refs.sh` and `run_y_dual_liftover_experiment.sh` replace their public entry process with
  `process_supervisor.py` before loading config or launching tools. The worker shell, dictionary/
  liftover backend and other foreground/pipeline tools share a separate process group.
- PID-targeted SIGINT, SIGTERM and SIGHUP are forwarded to that group. The supervisor returns
  `128 + signal`, allows the worker up to five seconds to exit, then kills any group stragglers.
  Repeated stop requests cannot abort cleanup. Normal/failed worker exits also stop leftover
  background tools. A signal recorded during child startup cannot bypass subsequent cleanup.
- Nested drivers join the owning group; they do not start a new session that escapes outer cleanup.
  Internal environment markers are not configuration or a security boundary. Arguments, working
  directory, stdin/stdout/stderr and ordinary worker exit codes are preserved.
- Batch cancellation reuses the same startup/wait/cleanup runner instead of a second implementation, and
  handles SIGHUP as well as its previous INT/TERM handling. Batch staging/publication rules are
  unchanged. Sourcing the shell library alone does not opt an arbitrary caller into supervision.
- No standalone rollback, atomic publication or resumption was added. Partial references/sidecars/
  reports may remain for inspection. SIGKILL, power loss, deliberately detached tools and processes
  started before the supervisor are outside the contract. Dead orphaned grandchildren can await
  the system's reaper; the tests distinguish those from running processes. See
  [supervision details](annotate/LIFTOVER.md#process-supervision).

Validation:

```bash
sh annotate/run_tests.sh
/snap/shellcheck/current/usr/bin/shellcheck -x -P annotate \
  annotate/lib_liftover.sh annotate/prepare_y_refs.sh \
  annotate/run_y_dual_liftover_experiment.sh annotate/run_tests.sh
git diff --check
```

The focused suites contain **205 unittest cases and 40 tree checks**: 29 comparator, 30 reference,
27 resource/config, 26 backend, 14 supervisor, 38 batch/lifecycle and 41 resolver cases. New synthetic
tests target only the public driver PID during dictionary/liftover execution in every backend mode,
and during non-Java reference indexing. Supervisor tests cover original signal receipt, terminal
group Ctrl-C, startup races, pipelines, nested drivers, repeated cancellation, signal-ignoring tools,
ordinary status/stream/path preservation and cleanup after success/failure. An unrelated process
survives targeted cleanup. The fixture's repeated marker-index preparation was corrected to replace
its own generated test index; no production indexing policy was changed.

Read-only review found a lost first stop signal during normal cleanup and reproduced a pre-existing
batch startup race (child created before the cleanup-protected assignment). Both now use the shared
non-raising signal recorder throughout startup/wait/cleanup. Deterministic regressions verify the
cleanup-arrival signal status and real batch-child termination at that startup boundary for INT,
TERM and HUP. Stop signals are recorded, not ignored, during cleanup.

These checks use stand-in Picard/GATK commands and tiny synthetic references/calls. Real indexing,
marker extraction and existing public local-tree tests still run, but real Picard/GATK conversion
and biological correctness are not inferred. Private inputs, public result tables, marker
definitions, preregistrations and research snapshots are unchanged. Nothing was pushed.

The exported staged snapshot independently passed all 205 unittest cases, 40 tree checks and
unsuppressed ShellCheck. Python AST, local Markdown link/anchor, added-line privacy/path and
protected scientific-file checks passed. Follow-up read-only review found no remaining actionable
issue in the bounded supervision change after the two race fixes.

## 2026-10-29 - Marker Panel Provenance And Bindings

Added shared `marker_provenance.py` bookkeeping to the canonical resolver and marker comparator.
This is reusable tooling and synthetic validation; no historical outputs, private analyses,
expected-path panels, scoring rules or scientific outcomes were regenerated.

- Resolver runs automatically emit `<prefix>.provenance.json`. It records raw marker-file and
  available marker-index SHA-256/byte counts, the ordered definitions actually emitted after existing
  parsing rules, the status-table byte binding, column/parser schema and filter/sample/reference
  context. Sample VCF/gVCF and FASTA contents are explicitly **not** hashed. There is no new genome-
  wide scan solely for these fingerprints and no claim of complete run/tool/resource provenance.
- Definition schema `bio-tools.marker-definitions/v1` hashes JSON-line-framed first-eight-column
  strings, including labels, coordinates, allele representation, order and duplicate multiplicity;
  it excludes calls/depth/quality. Raw source hashes include compression/header bytes and records
  the parser does not emit. Neither hash proves that a catalogue is current, correct or official.
- The comparator verifies discovered resolver companions against the full source status table
  before ID filtering or duplicate collapsing. Missing companions remain visibly `missing_legacy`
  by default; `--require-provenance` rejects them. Present malformed, unsupported or stale companions
  fail before reports open. Verification binds artifacts; it does not authenticate their author or
  re-read/revalidate a possibly unavailable original catalogue.
- Comparison companions include input/companion fingerprints, selected panel hashes in comparison-
  key order, filter/duplicate/complement options, optional expected-state source and sorted semantic
  hash, and byte hashes for every TSV report. Output hashes accumulate during writing. Different
  assemblies, labels or REF/ALT representations can legitimately hash differently. Valid bindings
  do not enforce equal panels/thresholds or validate crosswalks, expected states or accuracy.
- JSON files publish last through temporary-file replacement, not multi-file atomic publication,
  rollback, durability or workflow resumption. Common input mutations are checked with stat
  snapshots. Output/input/companion aliases and hardlinks are guarded. The resolver's historical
  rerun behavior is otherwise retained; use fresh prefixes and inspect interrupted outputs.
- Companions can include private paths, sample selectors, dataset labels and fingerprints. Keep
  modern outputs external; `*.provenance.json` is gitignored as a safety net, not anonymization.
  The exact framing, legacy behavior and limitations are in the
  [provenance contract](annotate/README.md#marker_provenancepy).

Read-only review found two integration defects: literal quoted labels were hashed before an
inconsistent TSV encoding, and a legacy input's absent companion name could be reused for a
comparison-schema JSON. The resolver now uses tab-delimited CSV quoting with LF for all three
TSVs, preserving literal strings through the existing readers; ordinary unquoted bytes remain
unchanged. Inferred input-companion paths are reserved even when absent, with or without `--force`.
End-to-end regressions cover both. Follow-up review found no remaining actionable issue in scope.

Validation:

```bash
sh annotate/run_tests.sh
/snap/shellcheck/current/usr/bin/shellcheck -x -P annotate annotate/run_tests.sh
git diff --check
```

The focused suites contain **248 unittest cases and 40 tree checks**: 42 comparator, 20 provenance,
30 reference, 27 resource/config, 26 backend, 14 supervisor, 38 batch/lifecycle and 51 resolver cases.
Hash framing, call-independent definitions, source compression differences, duplicate/order policy,
filtered/expected panels, actual producer-to-consumer bindings, quoted labels, stale/malformed
companions, mutation detection, empty panels, aliases/hardlinks and failed JSON publication use
synthetic files only. Existing public local-tree tests remain unchanged. Real Picard/GATK conversion,
AD export, trusted crosswalks and exact reject provenance are not supplied by this patch.
No sample/catalogue/reference data was downloaded and nothing was pushed.

The exported staged snapshot independently passed all 248 unittest cases, 40 tree checks and
unsuppressed ShellCheck. Python AST, local Markdown link/anchor, added-line privacy/path and
protected scientific-file checks passed. Follow-up read-only review independently passed all
113 targeted provenance/resolver/comparator cases and both quoted-label/reserved-name probes.

## 2026-10-29 - Allele Depth Export

Added descriptive allele-depth export to the canonical marker resolver and comparator. No sample
analysis, expected-state panel, scoring model, marker definition or registered outcome was changed.

- `allele_depth.py` supplies the shared original-header check and exact-allele projection policy
  `bio-tools.ad-exact-alleles/v1`. Resolver tables preserve their first 14 columns and append
  `sample_pos,sample_ref,sample_alt,ad,ad_ancestral,ad_derived,ad_reason`; no separate large data file
  or new CLI mode is required. The selected sample/record supplies raw AD/context.
- A valid `Number=R,Type=Integer` declaration, vector cardinality and nonnegative decimal components
  permit exact allele mapping, including REF/ALT swaps and multiple sample ALTs. Partial components
  remain missing, not zero; known components can remain visible. Invalid vectors, ambiguous sample
  alleles or metadata, unknown marker contrasts and incompatible representations withhold counts.
  SNPs require a one-base sample REF; indels require the complete anchored contrast explicitly in
  the record. No normalization, complementing, INFO/AD, LAD, DP substitution or read recounting is added.
- All gVCF blocks, including their anchors, retain raw context but no mapped per-marker AD. This
  conservative policy avoids spreading block values across markers. Filtered/mixed/missing-GT records
  can retain descriptive AD without becoming callable or changing existing classification/ranking.
  Caller AD need not sum to DP and neither is independent molecules; the implementation does not
  aggregate AD across aliases. See the [policy and primary format references](annotate/README.md#allele_depthpy).
- Matrix and expected-state reports append the same fields. Legacy 13/14-column tables get unknown
  counts with `not_exported_legacy`, absent markers get `missing_marker`, and unrecognized extra
  widths are not guessed to be AD. Pairwise call metrics and existing report column prefixes are
  unchanged. Complement permission never reorders a source's raw vector in these reports.
- Resolver and comparison provenance advance to V2 for the new schema. The consumer still verifies
  V1 14-column companions; V2 requires 21 columns and the known AD policy. Observed widths are checked
  before ID filtering. First-eight-column marker-definition hashes remain V1 and unchanged by AD,
  while table/report byte hashes include the new evidence. Old outputs are not relabelled or rerun.

Review found that a malformed duplicate FORMAT declaration could be ignored after a valid one.
The invalid state is now sticky in either order. A further synthetic indexed probe found that
`bcftools view -r` can deduplicate/rewrite conflicting original declarations, hiding that state.
AD policy therefore reads the original header through one shared helper, before regional viewing;
plain, indexed and temporary `--bgzip-index-input` paths exercise the same check. These are
AD-specific fail-closed checks, not a claim of complete VCF validation. Follow-up review is recorded
with the final validation below.

Validation:

```bash
sh annotate/run_tests.sh
/snap/shellcheck/current/usr/bin/shellcheck -x -P annotate annotate/run_tests.sh
git diff --check
```

The focused suites contain **294 unittest cases and 40 tree checks**: 48 comparator, 24 provenance,
36 allele-depth, 30 reference, 27 resource/config, 26 backend, 14 supervisor, 38 batch/lifecycle and
51 resolver cases. Synthetic coverage includes zero versus missing/partial data, array order and
cardinality, multi-ALT/symbolic/indel representations, declaration ambiguity, sample/record selection,
block withholding, reference mismatch, filtered/mixed calls, V1/V2 binding/width checks, legacy
reports and byte-identical ranker output for corresponding 14/21-column evidence. Existing public
local-tree checks remain unchanged; no private sample files or new genomic results were used.
Real Picard/GATK conversion, general crosswalk validation and exact reject provenance remain outside
this patch. No sample/catalogue/reference data was downloaded and nothing was pushed.

The exported staged snapshot independently passed all 294 unittest cases, 40 tree checks and
unsuppressed ShellCheck. The original-header plain/indexed/temporary-index and tiny native-FASTA
regressions ran successfully, not skipped. AST, local Markdown link/anchor, added-line privacy/path
and protected scientific-file checks passed. Follow-up read-only review found no remaining
actionable issue after the sticky-state and original-header fixes.

## 2026-12-11 - Source Record Reject Evidence

The ordinary batch and dual-Y drivers now share the structural VCF scan, destination
check, LiftoverVcf invocation and conversion evidence in `annotate/liftover_rejects.py`.
Each reject companion binds source, accepted and reject bytes, chain, direction and
filter counts. The dual driver takes a fresh output directory and hashes the native
ordinary sample VCF via the resolver's opt-in `--hash-input`; this does not add a full
hash pass to native gVCF queries by default.

The comparator's optional `--reject-evidence` reports exact source-side matches in
matrix and expected reports. Marker evidence uses the sanitized marker catalogue;
sample evidence uses the selected sample variant, including its complete ordered ALT.
Keep site filters alongside the Picard reason. Duplicate source keys, unavailable
records and no exact reject are separate outcomes. No target absence, call status,
rank or accuracy inference follows. See [examples and limits](annotate/LIFTOVER.md#source-record-reject-evidence).

Validation used `sh annotate/run_tests.sh`, rerunning affected suites after refinements,
ShellCheck on the driver/helpers and `git diff --check`. Synthetic tests cover bindings,
mixed filters, missing IDs, duplicate records, changed files, direction/allele checks,
output protection, both drivers and all backend modes. Stand-in Java backends with real
indexing tools exercise the plumbing, not Picard/GATK conversion accuracy. No real
backend was available. No private inputs, scientific reruns or new data downloads.
Trusted cross-assembly mapping and gVCF block conversion remain separate work.

Final coverage: 317 unit tests (including 21 reject and 40 batch/lifecycle tests)
and 40 local-tree checks passed. ShellCheck and whitespace checks passed.

## 2026-12-24 - Real backend smoke test and index regression

Located existing mirrored tools without downloading or moving them. The Picard
jar was `/mnt/mirrored/iceman-tst/picard.jar` (17,417,423 bytes, SHA-256
`87e94cebeeeaaa19dd2a5ab2d76b9ac51b007fbe5926294f9bb83b6811513152`); the GATK
launcher was `/mnt/mirrored/iceman-tst/gatk-4.6.2.0/gatk`. Both selection-only
checks passed. Direct Picard 2.27.1 and GATK 4.6.2.0 `LiftoverVcf` runs on a
synthetic 64-base chrY reference, identity chain, and one ordinary VCF record
with sample label `SYNTHETIC` each exited 0, lifted 1/1 records, and wrote zero
rejects. The logs identified OpenJDK 25.0.5.1.

The first end-to-end batch run exposed a driver integration bug: Picard had
already created a `.tbi` beside its BGZF output, so the driver's subsequent
`tabix -p vcf` failed with "the index file exists". The conversion itself had
succeeded. `annotate/liftover_to_hg38_batch.py` now uses `tabix -f -p vcf` for
lifted, rejected, and primary-subset outputs, ensuring a fresh index in the
private staging directory. The new
`test_backend_precreated_indexes_are_rebuilt` regression failed before the
change and passed afterward.

After the fix, the actual batch entry point completed with both real backends
and `--primary-only`. Each manifest had status `complete`, backend-specific
validated input status, `lifted_records=1`, `rejected_records=0`, and
`primary_records=1`; lifted, reject, and primary indexes were all present.
The final invocations used the current long-option backend interface, for
example:

```bash
sh annotate/liftover_to_hg38_batch.sh \
  --chain-hs1-to-hg38 <identity.chain> --ref-hg38 <reference.fa> \
  --picard-jar /mnt/mirrored/iceman-tst/picard.jar \
  --backend picard-jar --java-opts=-Xmx1g \
  --out-dir <new-output-directory> --primary-only --sample <input.vcf>
```

The GATK run used the same arguments with
`PATH=/mnt/mirrored/iceman-tst/gatk-4.6.2.0:$PATH`, `--backend gatk`, and no
jar argument. Full validation was `sh annotate/run_tests.sh`: **318 unit tests
and 40 local-tree checks passed**. `git diff --check` also passed. Scratch
outputs were removed. No private sample input, production reference/chain
conversion, cross-assembly allele validation, or gVCF block conversion was
performed; these results do not establish biological accuracy or block-liftover
support.

## 2026-12-29 - Reciprocal marker crosswalks

Checked public YBrowse markers on two deliberately selected panels using Picard 2.27.1
and GATK 4.6.2.0. These are software checks. There was no private sample analysis,
read remapping, change to a registration or new placement. The December 24 identity
chain did not exercise these orientation or round-trip cases.

| Public input | SHA-256 of local bytes |
|---|---|
| YBrowse `snps_hg38.vcf.gz`, header dated 2026-02-23, Thomas Krahn / YSEQ | `35d610720c9f55da683ef997217a0a7cf0f1182e3cd3002c966601ac6630fc96` |
| `GCA_000001405.15_GRCh38_no_alt_analysis_set_masked.fna` | `f745eedd96e12448fb96e89837316d1b9262f7b9707c364cfe414d1c4238e49c` |
| `chm13v2.0_maskedY_rCRS.fa.gz` | `50cc19a6f7c722b8953acc951120150aef4e8692613b4fbb02d1f0db5831a060` |
| `hg38ToHs1.over.chain.gz` | `926d4583eda8f90c88434293859b06906573f2469630e898b8b475ac8751327a` |
| `hs1ToHg38.over.chain.gz` | `24fc084cacd12c78b52a6827f1e876eb4968174e2bac8646b4f12ad622829b5f` |

The first panel used the two public lists plus 12 records in a negative-strand
chain interval. The second targeted three reciprocal swaps and three reciprocal
negative-strand loci to isolate the allele check. Recreate the ID lists from the repo
root with `WORK` set to a fresh external directory.

```bash
awk '!/^#/ && NF {print $1}' markers/backbone_control.txt markers/L166_defining.txt > "$WORK/first.ids"
printf '%s\n' FTC39656 KHU7363 FT227640 C116887 Y294059 FTJ9861 FTH36385 FTG9878 \
  FTD82318 FTG29459 C224722 C135349 >> "$WORK/first.ids"
printf '%s\n' MF653669 MF653757 PF6110 TY100566 MF657049 C123454 > "$WORK/second.ids"
```

Reproduction template for either list. Set `IDS` to that list and `OUT` to a new directory.
The first panel used full references. Picard ran out of heap at 2 GiB while loading hs1.
Both backends completed with 6 GiB. For the second panel, use fresh chrY FASTAs extracted
with `samtools faidx` from the same references, index each, make the hs1 dictionary with
`samtools dict` and set `HEAP=1g`. This was a marker coordinate query only.

```bash
bcftools view -G --no-version -i "ID=@$IDS" -Ov resources/snps_hg38.vcf.gz -o "$OUT/subset.vcf"
sh annotate/sanitize_marker_vcf.sh --input "$OUT/subset.vcf" --output "$OUT/clean.vcf.gz"
for backend in picard gatk; do
  if [ "$backend" = picard ]; then
    set -- java "-Xmx$HEAP" -jar "$PICARD_JAR"
  else
    set -- gatk --java-options "-Xmx$HEAP"
  fi
  "$@" LiftoverVcf --INPUT "$OUT/clean.vcf.gz" --OUTPUT "$OUT/$backend.vcf.gz" \
    --CHAIN "$CHAIN_HG38_TO_HS1" --REFERENCE_SEQUENCE "$REF_HS1" \
    --REJECT "$OUT/$backend.reject.vcf.gz" --RECOVER_SWAPPED_REF_ALT true \
    --WARN_ON_MISSING_CONTIG true
  python3 annotate/marker_crosswalk.py --id-list "$IDS" \
    --markers-hg38 "$OUT/clean.vcf.gz" --markers-hs1 "$OUT/$backend.vcf.gz" \
    --ref-hg38 "$REF_HG38" --ref-hs1 "$REF_HS1" \
    --chain-hg38-to-hs1 "$CHAIN_HG38_TO_HS1" --chain-hs1-to-hg38 "$CHAIN_HS1_TO_HG38" \
    --out "$OUT/$backend.crosswalk.tsv"
done
cmp "$OUT/picard.crosswalk.tsv" "$OUT/gatk.crosswalk.tsv"
```

Both backends produced byte-identical audit TSVs per panel. The separate JSON companions
describe the actual resources for each build. These direct backend invocations did not
create driver reject companions.

| Panel | Requested | Exact hg38 records | Lifted | Verified | Other audit outcomes |
|---|---:|---:|---:|---:|---|
| First | 31 | 24 | 24 | 12 | Seven literal IDs absent from the source subset. All 12 reverse records mapped back elsewhere. Nine had invalid AA and three had an inverted ancestral assignment within an A/T or C/G pair. |
| Second | 6 | 6 | 6 | 3 | All three REF/ALT swaps passed. The three reciprocal reverse records failed only on AA. |

Both converters retained the original INFO/AA on these reverse records while complementing
REF/ALT. A permissive complement flag cannot fix this. See the [ordered follow-up](SITUATION.md#next-work-in-order).
These selected examples cannot estimate a genome-wide error rate.

Audit TSV SHA-256 values were `104d349a2b1906a803cf8f1e2242d22bdbbf80fb1c9f8abfd32a871e2faf7982`
(first) and `b6f6def0a43a0cbdc9458f42b82000da3f1386b0a028bb3e831e881285807c18` (second).
For each first-panel conversion, the resolver and [three-way comparator](annotate/LIFTOVER.md#compare-the-verified-panel)
also ran on synthetic calls. Two hg38 inputs and one hs1 input used a single haploid
ALT call at the respective PF3147 coordinate with DP 10 and GQ 40. Only one of the
12 verified markers was jointly callable per pair. The two matrices matched byte for
byte. This tests selection and reporting, without comparing real callers or samples.

Validation of `d5e8730` with `sh annotate/run_tests.sh` passed 338 unit tests
(including 20 crosswalk tests) and 40 tree checks. ShellCheck passed for the test
runner. The two-way and three-way documentation examples also ran against synthetic
calls with the first public panel and extracted chrY references. The fresh audit
matched the full-reference TSV. No private sample files were used.

## 2026-12-29 - Matched marker panels and rankings

Tested `9223eb0` with public marker definitions and synthetic calls. Repeating the
[original audits](#2026-12-29---reciprocal-marker-crosswalks) from the saved conversions
reproduced both TSV hashes. With `--panel-prefix`, panel one still retained 12 of 31.
All 12 nonreciprocal records stayed excluded. Panel two went from three to six of six
after correcting three retained reverse-strand AA values in a separate hs1 catalogue.
The three REF/ALT swaps retained their ancestral assignments.

### Fixed public panel

Use the preceding input hashes and two ID lists. From the repository root, add every
thousandth record whose ID passes the filter **at that row number**.

```bash
bcftools query -f '%ID\n' resources/snps_hg38.vcf.gz |
  awk 'NR%1000==0 && $1~/^[A-Za-z0-9]+$/ {print $1}' > "$WORK/every"
cat "$WORK/first.ids" "$WORK/second.ids" "$WORK/every" | LC_ALL=C sort -u > "$WORK/requested.ids"
bcftools view -G --no-version -i "ID=@$WORK/requested.ids" -Oz resources/snps_hg38.vcf.gz -o "$WORK/input.vcf.gz"
tabix -p vcf "$WORK/input.vcf.gz"
```

Used freshly extracted chrY FASTAs with `samtools faidx` and `samtools dict` for both
builds. No reads were remapped. Follow [Rank a matched panel](annotate/LIFTOVER.md#rank-a-matched-panel)
with `input.vcf.gz`, `requested.ids` and `calls.vcf`. Add `--sample-gvcf-hs1 blocks.gvcf
--min-gq 20 --min-dp 3 --java-opts "-Xmx1g"`. Use fresh directories for
`--backend picard-jar --picard-jar "$PICARD_JAR"` (2.27.1) and `--backend gatk` (4.6.2.0).

| First audit result | IDs | Disposition |
|---|---:|---|
| Verified | 2,670 | Retained |
| Reverse AA mismatch only | 39 | 31 invalid AA and eight inverted assignments corrected and reverified |
| Nonreciprocal | 21 | Excluded 18 reverse and three forward hits |
| Absent hg38 | 7 | Absent from the literal source ID set |
| Absent hs1 | 67 | 57 NoTarget and ten MismatchedRefAllele |
| hg38 REF mismatch | 2 | Masked N at chrY 893671 and 1681771, both MismatchedRefAllele |

Of 2,806 requested IDs, 2,799 survived source selection and sanitization. The converter
accepted 2,730. [Full-source reject evidence](annotate/LIFTOVER.md#source-record-reject-evidence)
with the same thresholds matched all 69 rejects to exact source records, including the
two masked positions where the reference check failed first. No duplicate, ambiguous or
unsupported first failures occurred. The second audit verified 2,709 distinct locus pairs.
The sampling scheme includes targeted examples and cannot estimate catalogue-wide rates.

| File | SHA-256 |
|---|---|
| `requested.ids` | `ad1dadd5c45b522997d6fa49fa6f073a284bd26697dd904c8d22a147f57d53d8` |
| `requested.crosswalk.tsv` | `fe32b1eee952854d60e8f8edba4a869b46f1302556b82958db242681db7d0940` |
| `verified.ids` | `31002fafcd7cfe0ff18f5f91acfcb1c7705faac4c720a36c6e5a22fb677ea66c` |
| `verified.crosswalk.tsv` | `06a96a98423403473337857b530e4baac165722602435bae7491db5d35cc5c09` |

### Synthetic dual-driver checks

The six haploid hs1 records in `calls.vcf` used chrY, PASS and missing ID, QUAL and INFO.

| POS | REF | ALT | GT:DP:GQ:AD | Test |
|---:|---|---|---|---|
| 2743299 | C | T | 0:12:60:12,0 | MF653669 swap |
| 7526014 | G | A | 1:8:40:1,7 | PF3147 |
| 10222283 | C | T | 1:10:50:1,9 | C123454 reverse |
| 10222877 | G | T | 1:2:40:0,2 | MF657049 low DP |
| 10223391 | C | T | 1:8:12:0,8 | TY100566 low GQ |
| 22628981 | A | G | 1:21:60:1,20 | FTC39656 nonreciprocal |

Both ordinary branches called three derived, filtered two and reported 2,704 no-calls.
MF653669 changed GT from 0 to 1 and C123454 changed base from T to A. Both remained
derived. FTC39656 never reached ranking. In `blocks.gvcf` the third record alone was
replaced by a PASS reference block at 10222282 with REF G, ALT `<NON_REF>`,
`END=10222284` and `GT:DP:GQ:MIN_DP` set to `0:15:50:11`. The native block correctly
gave ancestral at C123454 using depth 11. It was the only callable disagreement.
No blocks were lifted.

Both backends produced byte-identical audits, matched VCFs, ID lists, comparison
matrices, pairwise reports, path rankings and top paths. Companions describe the
individual inputs. Both ordinary rankers selected G automatically while the summary
showed the configured manual prefix R. A separate run of the guide examples with thresholds unset gave
five callable matches between the ordinary branches. A direct hg38 VCF containing
only PF3147 (G>A at 7870028, GT 1, DP 9, GQ 40) gave one match per direct comparison.
Both source reject commands also ran successfully.

In a separate synthetic driver regression, excluding an unmapped R marker changed
automatic selection to G. Two callable aliases represented just one locus pair.
`sh annotate/run_tests.sh` passed 346 unit tests including 28 crosswalk tests and
40 tree checks. ShellCheck passed for the driver with SC1091 excluded.

### External caller controls

Intersected the verified panel with Yleaf 4.1.4 (`a2368ea`) files
`yleaf/data/{hg38,t2t}/new_positions.txt`. Required one row at each coordinate,
the same literal ID, matching ancestral allele and the same two alleles on each build.
The sorted 156-ID list had SHA-256
`429993c247ffb67a1f01a027e6b53edb510ea26c9f0b97f560865c90854f3167`.
**Every shared site was forward-strand.** See the later [reverse strand
controls](#2026-12-29---reverse-strand-controls) for the separate T2T table check.

In ID order, alternate ancestral then derived states, encode each as a build-specific
haploid VCF call with PASS, QUAL 99, DP 20, GQ 60 and AD 20,0 or 0,20.
Used a scratch copy of the Yleaf package with local chrY FASTAs in its configuration.
Ran `Yleaf -vcf "$VCF" -rg "$BUILD" -tree yfull --ref-fasta "$REF" --no-ref-inference -t 1 -o "$OUT"`
for hg38 and t2t. Yleaf and the resolver matched all 78 ancestral and 78 derived
expectations on both builds.

For a separate pathPhynder 1.3.1 (`5f1a193`) and phynder 1.0 (`48b184f`) test,
use `((A:0.1,B:0.1):0.1,(C:0.1,D:0.1):0.1,(E:0.1,F:0.1):0.1);` as `six.nwk`.
Cycle through A, B, C, D, E, F, AB, CD, EF in the same ID order, assigning derived
alleles to those tips and ancestral alleles elsewhere in each haploid training VCF.
For each build, index a synthetic `query.bam` with five prepositioned copies of tip A's
base at each site (1M, MAPQ 60, BQ 40). List that BAM in `inputs.list`.

```bash
phynder -B -o branches.snp six.nwk six.vcf.gz
pathPhynder -s prepare -i six.nwk -p six -f branches.snp
for step in 1 2; do
  pathPhynder -s "$step" -i six.nwk -p tree_data/six -l inputs.list -r "$REF" -m no-filter
done
```

Both builds recovered all 156 query bases. Resolving tip A gave 121 ancestral and 35
derived calls. Both placements returned tip A (node 1) with 35 supporting markers
and zero conflicts. These designed controls check allele handling and software
interfaces. They cannot establish real-sample accuracy or validate ranking weights.
No private samples or Iceman analyses were run.

## 2026-12-29 - Ranking sensitivity and reporting

Checked `403e3b7` against `bd272f7` using public marker definitions and synthetic
calls. Automatic selection previously expanded parent paths only under the
ranker's configured prefix (G by default). For R1a2-M1 and R1a3, the old automatic
winner among paths was R1a3 at 0.500. Explicit R ranked their shared R1a at 1.000.
The same discrepancy occurred for I. Expanding each label from its own top-level
letter restored parity in these fixtures. This can change the winning clade because
each distinct candidate on a row still contributes a vote. Weights are unchanged.

Run `python3 annotate/test_y_path_rank.py` for the controlled comparisons.

| Perturbation with fixed marker state | Observed effect |
|---|---|
| Complement C>T to G>A or T>C to A>G | Identical candidate rows in both strand pairs |
| Swap C>T to T>C with ancestral C and derived T | Per-candidate score rose from 0.500 to 1.000. Against an unchanged R marker, the winner switched from R to G. Equal derived weights removed that switch. |
| Swap an ancestral call or a derived transversion | Scores unchanged in the fixtures |
| Repeat G2 in HG and ISOGG | One contribution per distinct candidate on the row |
| Add another ID at that G2 coordinate | G2 score rose from 0.500 to 1.000 and derived DP sum from 10 to 20, still one locus |
| Give R1a and G1a equal evidence | Both expanded equally and R won the existing lexical tie-break |

### Matched panel rerun

Repeated the [fixed public panel](#fixed-public-panel) and [six-call test](#synthetic-dual-driver-checks)
in fresh directories with the [frozen baseline](SETUP.md#frozen-comparison-baseline).
Verified the installed standalone Picard 2.27.1 jar, GATK 4.6.2.0 launcher and local
jar against the recorded checksums. GATK reported embedded Picard 3.4.0. No newer
converter was tested. The comparison holds conversion inputs and tools fixed.

Both backends reproduced the prior audits, selected IDs, comparison matrix,
individual path tables and top paths byte for byte. The new summaries and clade
reports also matched between backends. Both ranked branches recorded
`selected_clade=G` separately from `configured_clade_prefix=R`. Each reported
2,709 total markers, three derived, two filtered and 2,704 no-calls.
The synthetic driver regression also checks independent GFF3 selection and a
manual prefix with no candidates.

| Marker | Clade | Callable loci | Derived votes | hs1 score | Lifted hg38 score |
|---|---|---:|---:|---:|---:|
| PF3147 | G | 1 | 6 | 3.000 | 3.000 |
| C123454 | R | 1 | 4 | 2.000 | 2.000 |
| MF653669 | O | 1 | 2 | 1.000 | 2.000 |

The same derived allele at MF653669 received different weights because hs1 used
C>T and hg38 T>C. Among the 2,709 verified definitions, six swapped REF/ALT
after accounting for strand. Three would change the default discount if called
derived (MF653669, MF653757 and TY254873). Only MF653669 was called in this
fixture. The 39 reverse complements preserved the discount.

### Broader automatic ranking check

Reused the resolver tables from the [156-site external control](#external-caller-controls)
on the full matched panel. Exactly 156 rows were callable in each. For each build
run the [clade report example](annotate/README.md#reading-the-clade-report) on that
table, then repeat with `--clade-prefix E` in place of `--auto-clade` and fresh
output names. The old automatic ranker chose B on both builds. The corrected
ranker chose E on both, with 53 derived and 21 ancestral votes across 18 callable
E loci. E1b ranked first. All four new path tables matched byte for byte
(SHA-256 `681c7e45a1b0b36fd5a778874a47135ef9e7eb61b9c30d0e89df2c2ab74e206e`).
Alternating synthetic calls across many clades supplies no expected biological
placement. This demonstrates sensitivity to expansion and agreement with explicit
ranking. It cannot establish which scoring rule is more accurate.

`sh annotate/run_tests.sh` passed 355 unit tests and 40 tree checks. ShellCheck
passed for the dual driver and suite runner with SC1091 excluded. The setup
checksum/version commands and standalone report example ran successfully.
No private samples, research outcomes or tree definitions were changed.

## 2026-12-29 - Explicit dual-Y ranking mode

At `33bc6d6`, omitting `--verified-panel` still allowed unaudited markers into
automatic clade selection and rankings. Reproduced the effect with the synthetic
identity backend. The unmapped DROP marker changed the winning clade from G to R.
The separate comparator could not change those rankings.

The [dual-Y driver](annotate/LIFTOVER.md#rank-a-matched-panel) now requires
`--verified-panel IDS` or the explicit exploratory option
`--allow-unaudited-rankings`. Existing verified commands need no change.
Omitted and conflicting modes fail before resource lookup or conversion.
A synthetic request containing only DROP retained the first audit and produced
no paths, clade reports or summary. No scoring weights or marker rules changed.

Repeated the [six-call check](#synthetic-dual-driver-checks) on the same public
panel with the [frozen backends](SETUP.md#frozen-comparison-baseline).
Omitting the mode with otherwise valid arguments produced no output directory.
For each backend the matched run reproduced both audit TSVs, selected IDs,
comparison matrix, both path tables, both clade reports, top paths and summary
byte for byte against the preceding ranking review.

In the explicit Picard exploratory run, the original accepted hs1 catalogue
had 2,730 records and the clean hg38 catalogue had 2,799. C123454 was
`other / unrecognized_allele` on hs1 and derived on lifted hg38. The matched
run recovered derived on both. FTC39656 appeared in the original hs1 table
and was excluded by the reciprocal audit. The exploratory run also discovered
the full public `snps_hg38.gff3` (SHA-256
`21dde0eefa9a1f877f77373e64fceca51cb11a5b20d44df86a16feb2dbcfcda5`)
and resolved 3,074,448 GFF3 markers independently of the VCF subset.

`sh annotate/run_tests.sh` passed 356 unit tests and 40 tree checks. Reran all
29 crosswalk tests with the added empty-selection driver assertions. Shell syntax,
ShellCheck and `git diff --check` passed. Only synthetic calls were used.

## 2026-12-29 - Fixed-call scoring comparison

Ran the [four-way scoring comparison](annotate/README.md#y_rank_sensitivitypy)
on saved matched resolver outputs. Inputs were the [six-call fixture](#synthetic-dual-driver-checks)
from both [frozen backends](SETUP.md#frozen-comparison-baseline) and the
[156-site alternating control](#external-caller-controls) resolved on the same
2,709 verified definitions. Use the guide command with each matched directory.
For the alternating control substitute its two full resolver tables and the
corresponding second audit. No liftover, real sample analysis, weight change
or placement update was needed.

Each comparison held both tables fixed. Before scoring, reject inconsistent
REF/ALT/AA definitions or opposing callable states at a coordinate within a
build. Only callable rows contribute their own labels. In locus mode a coordinate
votes once per represented top-level clade and once per distinct candidate.
Report overlapping clades separately. The tests cover compatible aliases,
conflicts, unlabelled calls, filtered aliases and missing evidence. The two
public fixtures had no repeated callable coordinates or multi-clade voting loci,
so their change of counting unit isolates the effect of multiple labels per site.

### Winners and ties

Each cell gives the selected clade, its score and the size of the first-place
score tie including the winner. The alternating control matched between builds.

| Unit | Derived weights | Six-call hg38 | Six-call hs1 | Alternating control |
|---|---|---|---|---|
| Candidate | Default | G 3 (1) | G 3 (1) | E 22.5 (1) |
| Candidate | Equal | G 6 (1) | G 6 (1) | E 32 (1) |
| Locus | Default | O 1 (1) | R 0.5 (3) | B 1 (1) |
| Locus | Equal | R 1 (3) | R 1 (3) | R 2 (2) |

In the six-call fixture, three loci voted. One G locus generated six candidates,
one R locus four and one O locus two. Counting loci once exposed the MF653669
REF/ALT swap. It gave O a higher score on hg38 under the default discount.
With equal locus weights, G, O and R had identical evidence. Lexical order
chose R on both builds. The agreement supplies no evidence for R over G or O.

In the alternating control, 112 of 156 callable loci contributed labels across
15 clades. E led under both candidate rules, with 53 derived and 21 ancestral
votes from 18 loci. The same loci gave nine derived and nine ancestral votes
under locus counting. With default locus weights, B won from one derived site.
With equal locus weights, R and J both scored 2. R won the derived-vote
tie-break (16 derived and 14 ancestral versus 7 and 5). Top candidates were
E1b, E1b, B-Y150370 and R respectively, with score tie sizes 2, 2, 2 and 1.

### Changes relative to the automatic baseline

For the alternating control, equal weights alone changed nine clade scores
and 13 clade ranks. Each locus rule changed 14 clade scores and 14 ranks.
Within the 15 clades, changing the unit alone left all 2,652 candidate scores
and ranks unchanged. Equal weights changed 74 scores and 1,950 ranks. Of the
rank changes, 1,792 involved zero-vote labels displaced by other candidates.
A change in rank need not imply a change in supporting evidence.

All 12 checks against standalone `y_path_rank.py --auto-clade` matched clade
scores, vote counts, selections and ordered candidates in the selected clade
(three inputs × two builds × default or equal derived weights). Saved default
clade and path files matched byte for byte. Picard and GATK inputs yielded
identical summary and score TSVs for the six-call fixture.

These deliberately mixed calls test the implementation and reveal sensitivity
to weights, label depth and tie rules. They cannot select an accuracy winner.
Keep the existing defaults until a separate independent benchmark is available.

Validation passed 364 unit tests and 40 tree checks with `sh annotate/run_tests.sh`.
The documented command reproduced the six-call summary and score files.
Python compilation, local documentation links and `git diff --check` passed.

## 2026-12-29 - Reverse strand controls

The [earlier Yleaf intersection](#external-caller-controls) was forward only.
This follow-up checked reverse strand using reference sequence, compared two
dated marker catalogues and tested synthetic calls with known omissions and
disagreements. No reads were aligned, no private samples were used and no
scoring defaults or placements changed.

### Sources and original controls

Reused the [hg38 catalogue, references and chains](#2026-12-29---reciprocal-marker-crosswalks)
and their chrY FASTA subsets. Added the public [YBrowse hs1 VCF](https://hs1.ybrowse.org/gbrowse2/gff/snps_hs1.vcf.gz)
(about 17 MB, header dated 2024-09-12, CC-BY-SA Thomas Krahn YSEQ 2022 and
Moritz Berger 2024). The two YBrowse releases may share source data. The
[Yleaf regeneration record](https://github.com/genid/Yleaf/commit/b0fbeb2adb24082361eb4d8612d5e8399e7861f4)
describes lifting hg38 coordinates. The bundled forward chain matches ours
byte for byte. Treat Yleaf as a software control.

| Input | SHA-256 |
|---|---|
| YBrowse `snps_hs1.vcf.gz` | `2ce7e99ee2cd9601b8e3f77313987ca1d1e4db107b0a76f807f337044bc7af2c` |
| hg38 chrY FASTA | `c9749a1eb238d51e16430540ff5eee0c4cc793815e3ff118f4a06d2ee3163179` |
| hs1 chrY FASTA | `ab1971d4125fb7defd64e90ab180027a9bf31126bf150af5781bb06251463223` |
| Yleaf 4.1.4 `a2368ea` hg38 `new_positions.txt` | `c249a86420fb115e12348253d7bdaed061887eb5c093ab3795a1569d74c0df90` |
| Same revision, t2t `new_positions.txt` | `4afa629b439ecce5a276cd613b989907412309f777d6753f9a48be7c8417b59e` |

For each public catalogue subset, use `bcftools view -G --no-version -i "ID=@$IDS" -Oz "$VCF" -o "$OUT"`.
Run the [reciprocal audit](annotate/LIFTOVER.md#audit-existing-catalogues)
without `--panel-prefix` on separately sourced definitions. Run the
[flank check](annotate/README.md#check_marker_flankspy) at width 51. The sequence
check excludes the SNP base and considers both orientations across each whole
chrY. A unique match can support strand independently of the chain. The allele
check is shared. Ancestry and whole-genome read mappability remain separate questions.

Of the [39 corrected reverse IDs](#fixed-public-panel), 11 were present in the
public hs1 catalogue. All 11 passed the reciprocal audit against the matched
hg38 markers. The other 28 were absent. Checking the two original matched
catalogues by sequence supported 22 of 39, including six of the 11. Twelve had
multiple hg38 hits, one had multiple hs1 hits, three had no exact hs1 context
and one had a unique hs1 hit elsewhere. C123454 had seven hg38 and 42 hs1 hits.
Of the three forward REF/ALT swaps, MF653757 and PF6110 passed. MF653669 had
no exact hs1 hit. These are additional diagnostics on the saved panel.

### Selecting reverse sites

1. Read Yleaf `yleaf/data/{hg38,t2t}/new_positions.txt` as tab-separated rows.
   Require a unique literal ID and unique position independently on each build
   (columns 2 and 4). From hg38, 1,468 had a single reverse chrY hit using
   `marker_crosswalk.chain_hits`. Exclude 264 without the sole reciprocal return.
   Match the t2t row by ID and projected position. Require distinct single A/C/G/T
   alleles in columns 6–7 on each build and an alphanumeric ID (one exclusion).
   All 1,203 remaining t2t rows retained the hg38 ancestral and derived bases in
   their original order. Allele agreement was not a selection criterion.
2. Subset both YBrowse VCFs to these IDs. First failure counts were 45 absent on
   hg38, 460 absent on hs1 and five conflicting ancestral assignments. M9406,
   Y8325 (A/T), YP2257, YP2258 and YP2260 all had unique reverse flanks and
   reciprocal coordinates. Keep these five excluded. Strand cannot determine
   which catalogue has the correct AA.
3. Of 693 verified YBrowse pairs, FGC26742 mapped forward at different coordinates
   from the Yleaf pair. FGC36429 and Z13195 disagreed with the hg38 Yleaf
   contrast. Of the 690 remaining reverse pairs, 11 lacked an exact hs1 context,
   CTS11670 had multiple hg38 hits and Y29390 matched elsewhere on hs1.
   This left **677 unique reverse locus pairs**, including 67 A/T, 62 C/G
   and 548 other SNPs. This deliberately selected subset cannot estimate
   population error rates.

Sorted one-ID-per-line lists with LF had SHA-256
`807e8bfe4e55951cfdf36a363fd6297ac23b0052543afcff15d597ded2bdfd80`
for 1,203 requested and
`ff1efcf95c56f274a1c0f44bd6493cbc20f6a36ad882bd3019665b8fa2417cec`
for 677 retained. The 1,203-row flank TSV hash was
`e13a7700407a845f8922bed09259f1717a2ed0cab02567eb2b8e086b2bd5b35e`.

### Deliberate conflicts and omissions

Sort the 677 IDs lexically. Within each of the groups `AT`, `CG`, `other`,
cycle through `AA DD AD DA -D A- --` starting at `AA`. Each pair gives direct
hg38 then native hs1, with A ancestral, D derived and a dash for an omitted
record. The headerless tab-separated ID, group, hg38 state and hs1 state table
in global ID order with LF had SHA-256
`ad9509fdd2b6cd37dda92d1c2afdc5ae09b36b2640d1b89ef5b25cb984add30b`.
Encode each build independently from its own YBrowse REF, ALT and AA.
Use coordinate-sorted haploid SNPs with PASS, QUAL 99, DP 20, GQ 60 and
AD 20,0 for GT 0 or 0,20 for GT 1. Compress and tabix index both VCFs.

Run the [matched driver](annotate/LIFTOVER.md#rank-a-matched-panel) with
the 677-ID hg38 subset, native hs1 calls and both [frozen backends](SETUP.md#frozen-comparison-baseline)
in separate directories. Use `--java-opts "-Xmx1g" --min-gq 20 --min-dp 3`
and the chrY references. Resolve direct hg38 with the same thresholds and
`--site-filter-mode deepvariant` for the [three-way comparison](annotate/LIFTOVER.md#compare-the-verified-panel).

Both backends had zero marker and sample rejects. Both retained the original
AA in the initial hs1 conversion at all 677 sites, yielding 548 invalid AA
and 129 ancestral mismatches. After re-audit, every selected definition agreed
with the two YBrowse rows at both coordinates including REF, ALT and AA.
Both backends produced byte-identical requested and verified audit TSVs, ID
lists, matched VCFs, three-way matrices and pairwise reports.

| Pair | Both callable | Same callable | Opposite | First only | Second only | Both missing |
|---|---:|---:|---:|---:|---:|---:|
| Native hs1 and lifted hg38 | 486 | 486 | 0 | 0 | 0 | 191 |
| Native hs1 and direct hg38 | 390 | 196 | 194 | 96 | 96 | 95 |
| Lifted hg38 and direct hg38 | 390 | 196 | 194 | 96 | 96 | 95 |

All 677 statuses per branch matched the design, including `nocall / missing_record`
for omissions. The deliberate conflicts split 97 in each direction. The native
and lifted branches share one input. These fractions measure handling of the
fixture and cannot estimate placement accuracy.

Using the [same Yleaf invocation](#external-caller-controls) without reference
inference, both builds returned the intended called bases at all 486 present
sites and omitted the 191 absent sites. The hg38 table classified all 486 as
expected. With the bundled t2t table, 392 landed in `.fmf` as `Discordant genotype`
and the 49 A/T and 45 C/G calls in `.out` had reversed states. In a separate
scratch copy of the package, substitute only columns 5–7 (mutation `anc->der`,
ancestor and derived base) in t2t `new_positions.txt` at the 677 selected IDs
using the hs1 catalogue. The resulting file SHA-256 was
`85b497af2447c8362c4d10cae336fa3b78893d7825557dfe7ac5de7173c2a1af`.
The identical hs1 input then gave 486 expected states. This isolates the
table effect in this revision. The substitution shares the synthetic source
definitions. It provides no independent evidence of ancestral direction.

`sh annotate/run_tests.sh` passed 368 unit tests and 40 tree checks. The guide
command reproduced the full flank TSV byte for byte. A separate Biopython check
confirmed the assigned strands and AA comparisons for all 685 oriented rows
of the wider audit and 24 of the original controls with a resolved orientation.
Python compilation, local documentation links and `git diff --check` passed.

## 2026-12-30 - BigTree scoring stress test

**The 899 matches are useful for diagnosing scoring behavior. They cannot establish
independent placement accuracy.** The current automatic ranker can select a clade
with no derived votes when other clades accumulate more ancestral penalties. No
score, threshold, prior placement or registration changed. All modern data stayed
external. Only public releases and aggregate counts are used here.

### Independence and matching

[Martiniano et al., methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC8857924/)
describe a tree inferred with RAxML from 121,966 variable sites in 2,014 people,
including 1000 Genomes data. The local Phase 3 chrY VCF header describes genotype
replacement using likelihoods or phylogenetic imputation. It does not distinguish
those cases in the GT-only SNP records. The [pathPhynder changelog](https://github.com/ruidlpm/pathPhynder/blob/5f1a1934deabecce2c90b649e7ea7a93f842f6f1/CHANGELOG.md)
records the V2 nomenclature update toward ISOGG. Sharing a sample, a call source,
a marker and a labelling convention are separate sources of dependence.

Checked both Newick files and all three VCF headers in pathPhynder 1.3.1 at
`5f1a1934deabecce2c90b649e7ea7a93f842f6f1`. Both versions have one tip per
column. Removing just the final haplogroup suffix leaves the same column order
and all 2,013 rooted internal clades identical. The older GRCh38 VCF retains
legacy build metadata. Use its positions as an additional exclusion list.
The two GRCh37 VCFs had identical decompressed data rows.

Match the full subject field immediately before source and label to a Phase 3
column. Of 1,233 columns, 332 were absent and two matched both Polaris and Simons
tips. Exclude both ambiguous cases. The remaining 899 comprise 731 `1K-low-other`,
50 `1K-low`, 109 Polaris and nine Simons. Group the two 1K sources together
and the other two together. A source tag cannot certify a separately generated
call set. Only 21 full tip labels were unchanged between releases. The first
letter was stable in all 899. Use that letter for a descriptive comparison only.

For a consistency check on the join, take unique-position PASS biallelic A/C/G/T
SNPs with FORMAT GT on both GRCh37 inputs. There were 49,132 exact POS/REF/ALT
matches. Across jointly nonmissing GTs the two 1K groups differed at 538 of
36,942,031 pairs and the other groups at 251 of 5,793,591 pairs. Most comparisons
are reference matches. The counts with at least one ALT were 476,666 and 73,525.
The following screen excludes all BigTree variant positions, including mismatches
and non-SNP records.

### Site selection before scoring

Start with 60,457 Phase 3 SNPs passing the same uniqueness and type checks.
Require a unique reciprocal hg19/GRCh37 Y to hg38 chrY chain projection with
the same strand on return. Check GRCh37 REF against hs37d5 and orient the pair
to the hg38 reference, allowing REF/ALT swaps. Of 60,453 passing sites, 49,497
occur in BigTree and 10,956 occur in neither its GRCh37 nor GRCh38 variant list.
Only five of the [2,709 original matched loci](#fixed-public-panel) and 11 of the
[677 reverse controls](#selecting-reverse-sites) survive with matching alleles.
Neither small overlap provides broad tree coverage.

Expanding to the frozen hg38 YBrowse VCF matched 9,966 of the 10,956 positions
and yielded 10,128 literal IDs. Audit the two YBrowse releases without correcting
ancestral alleles. Of 7,642 verified IDs, 7,315 had unique 51-base flanks on each
side in the same orientation as the reciprocal chains. These represent distinct
coordinates, including 31 reverse sites. The initial exclusions were 2,364 absent
hs1, 102 ancestral conflicts, five contrast conflicts, 12 return coordinate
mismatches, two unmapped returns and one unsupported hs1 record.

The exclusion applies to the **released variant lists**. Tree construction also
considered invariant sequence. Shared samples, imputation, linked ancestry and
catalogue overlap remain. No independent hs1 or hg38 sample calls were available
for this comparison.

### Reproduce the aggregate control

Use a fresh external working directory with absolute paths. The
[replay script](annotate/replay_bigtree_control.py) checks SHA-256 digests of
the frozen public resources. Use the [pathPhynder data directory](https://github.com/ruidlpm/pathPhynder/tree/5f1a1934deabecce2c90b649e7ea7a93f842f6f1/data/BigTree_Y)
as `BIGTREE`, the 1000 Genomes `ALL.chrY.phase3_integrated_v1a.20130502.genotypes.vcf.gz`
as `PHASE3`, and indexed hs37d5.fa as `REF37` (contig Y). Use UCSC
[hg19ToHg38](https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz)
and the uncompressed [hg38ToHg19](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/liftOver/hg38ToHg19.over.chain.gz)
as `TO38` and `TO37`. Use the same [YBrowse VCFs and chrY references](#sources-and-original-controls)
and [hg38/hs1 chains](#2026-12-29---reciprocal-marker-crosswalks) as before.
Biopython 1.86 reads the trees. The marker checks require pysam. No read mapping,
Java conversion or per-sample reports are needed.

```bash
set -eu
cd "$WORK"
set -- --bigtree "$BIGTREE" --phase3 "$PHASE3" --to37 "$TO37"
python3 "$REPO_ROOT/annotate/replay_bigtree_control.py" "$@" prepare \
  --ref37 "$REF37" --ref38 "$REF_HG38" --markers "$YB_HG38" --to38 "$TO38"
bcftools view -G --no-version -i "ID=@eligible.ids" -Oz "$YB_HG38" -o hg38.vcf.gz
bcftools view -G --no-version -i "ID=@eligible.ids" -Oz "$YB_HS1" -o hs1.vcf.gz
(
  set -- --id-list eligible.ids --markers-hg38 hg38.vcf.gz --markers-hs1 hs1.vcf.gz \
    --ref-hg38 "$REF_HG38" --ref-hs1 "$REF_HS1"
  python3 "$REPO_ROOT/annotate/marker_crosswalk.py" "$@" \
    --chain-hg38-to-hs1 "$CHAIN_HG38_TO_HS1" --chain-hs1-to-hg38 "$CHAIN_HS1_TO_HG38" \
    --out disjoint.tsv
  python3 "$REPO_ROOT/annotate/check_marker_flanks.py" "$@" --width 51 --out flanks.tsv
)
python3 "$REPO_ROOT/annotate/replay_bigtree_control.py" "$@" score --historical
```

### What the four rules selected

Hold the Phase 3 haploid GT fixed. Assign ancestral or derived by orienting
the verified hg38 AA back to GRCh37. Keep missing GT as a no-call. There were
36,402 missing of 6,576,185 genotypes. No DP or GQ was inferred. Use hg38 HG
and ISOGG labels on both representations as in matched rankings. Only the
build-specific REF/ALT can change the transition discount. Of the 7,315 loci,
35 swapped REF/ALT after orientation. Of 2,883 voting loci, 19 contributed
to more than one top-level clade. The 20 clades had between one and 693 loci.

Compare only the top-level automatic selection. Keep the existing score, vote
and lexical tie-breaks. Count first-place score ties separately from ties that
also share derived and ancestral vote counts. The latter depend on lexical order.

| Unit | Derived weights | Same first letter as BigTree | Positive score | No derived votes | Score tie | Lexical tie-break |
|---|---|---:|---:|---:|---:|---:|
| Candidate | Default | 4 | 296 | 580 | 26 | 3 |
| Candidate | Equal | 4 | 296 | 580 | 26 | 3 |
| Locus | Default | 1 | 295 | 580 | 416 | 393 |
| Locus | Equal | 1 | 295 | 580 | 416 | 393 |

Each row covers 899 matches. Switching units changed three winners. Equal weights
changed none. The hs1 representation produced the same winners for each rule.
Among the 781 low-coverage 1K tips, 499 selections had no derived votes.
Among the 118 Polaris or Simons tips, 81 had none. The pattern persists in both
source groups.

In 895 cases the clade matching the BigTree letter had at least one derived
site. Yet a clade represented by just one site won 595 times. A clade with
one ancestral vote scores −1. A clade with ten ordinary derived votes and
20 ancestral votes scores −10. The ranker charges for ancestral markers
across the entire clade, including markers on other branches. The sparser
clade can therefore win without any derived support. Changing label weights
or counting units leaves that mechanism in place.

An exploratory check after the four comparisons traced 590 default selections
to M. Its only voting row, `Y6167,FGC31632`, carries `HG="M241,unknown"` and
`ISOGG="J,unknown"`. The parser expands the bare token `M241` under M and
also counts J. The same catalogue uses `J2-M241` elsewhere. A leading letter
alone cannot distinguish a marker name from a path. P also won 267 times.
An upstream label and a terminal label can have different first letters.

As a diagnostic, drop all 19 rows with more than one candidate root before
tallying the same hg38 calls. With default candidate scoring, 590 winners changed.
F, also represented by one site, won 402 times. Zero-derived winners increased
to 593. Treat this as a sensitivity check only. Removing ambiguous rows alone
does not address the penalty for broad clades.

This panel deliberately omits BigTree variants and can deplete informative
backbone markers. Do not extrapolate its letter agreement to other panels
or use it to pick weights. Keep the 899 as development controls. A placement
benchmark still needs independently established paths and comparable native
evidence. The [handoff](SITUATION.md#next-work-in-order) distinguishes reporting
fixes from that research.

The full replay using `y_rank_sensitivity.tally` agreed with a separate
matrix calculation using the same candidate parser and ranking rule across
all four rules and both source groups. The latter counted candidate or locus
votes per clade by matrix multiplication. Repeating the selection and audit
commands reproduced the ID list and both TSVs byte for byte. A mismatched
Phase 3 input and a truncated flank TSV both failed the replay's digest checks.
`sh annotate/run_tests.sh` passed 368 unit tests and 40 tree checks. The public
replay is separate from that suite. Compilation, local Markdown links and
`git diff --check` passed.

## 2026-12-30 - Path scoring replay

Replayed the [899-tip control](#2026-12-30---bigtree-scoring-stress-test) on
the same Phase 3 genotypes with the same 7,315 eligible loci and both marker
representations. The path scorer does not use BigTree labels for selection.
Only after scoring do we compare the first letter with the stable reference
letter. These samples have informed development. Agreement cannot establish
independent accuracy or validate terminal placements.

### Branch evidence and abstention

For the primary test use the explicit Yleaf tree from revision `a2368ea`.
Require the frozen hg38 marker file [listed above](#sources-and-original-controls)
and `hg_prediction_tables/tree.json` (SHA-256
`b8d6da25c4061cffbb276c3839369a2e046d9677a70b06214642ce460132ce86`).
Of the 7,315 eligible positions, 1,024 had one Yleaf hg38 row, 956 matched
a literal marker ID or comma-separated alias and 951 also had the same ordered
ancestral and derived alleles and a known node. These map to 548 nodes. Use
their actual parents on both builds. The T2T allele file is never consulted.

Count each compatible callable locus once at its assigned node. Sum the
weighted contributions of the endpoint and its ancestors. Neither ancestral
nor derived votes from another branch enter that sum. Require positive
net support at the endpoint itself, positive net path support and a unique
best eligible endpoint. A parent alone cannot carry an unsupported child.
Do not break ties with sample expectations, label order or depth.

| Explicit tree | Resolved | Same first letter | Different first letter | Unresolved |
|---|---:|---:|---:|---:|
| Default weights | 850 | 848 | 2 | 49 |
| Equal derived weights | 848 | 847 | 1 | 51 |

Each row covers 899 people. With default weights, 97 winners rested on one
derived locus and nine had at least one ancestral call on the winning path.
A positive net score can include contradictions. The 781 low-coverage 1K
matches split into 739 same-letter, two different-letter and 40 unresolved.
Among the 118 other matches, 109 had the same letter and nine were unresolved.

| Unresolved reason | Default | Equal |
|---|---:|---:|
| No callable mapped path | 0 | 0 |
| Callable sites but no derived support | 33 | 33 |
| Derived evidence but no eligible positive path | 12 | 12 |
| Tied best positive paths | 4 | 6 |
| Total | 49 | 51 |

There were no changes in winner node or unresolved reason between the hg38
and hs1 representations under either weighting. This is a fixed-call test.
A separate calculation summed direct node votes along each candidate's
ancestor list and reproduced the default 848 / 2 / 49 split.

### Label approximation and reproduction

The label approximation on the 7,315 loci could use 2,159 sites. Under
default weights, 16 selections shared the reference letter, 281 differed
and 602 were unresolved (12 without derived support, 588 nonpositive,
two ties). On just the 951 Yleaf-matched loci the label approximation could
use only 339. It yielded 31 same-letter selections and 868 unresolved.
Marker coverage and node assignments differ between modes. Broad labels can
pool distinct branches even with path-local arithmetic. Prefer the explicit
tree for this control and keep label results exploratory.

Use the [original preparation and both audits](#reproduce-the-aggregate-control)
in a fresh external directory. Set `YLEAF_DATA` to the frozen package's
`yleaf/data` directory. From the working directory run the following.

```bash
set -- --bigtree "$BIGTREE" --phase3 "$PHASE3" --to37 "$TO37"
python3 "$REPO_ROOT/annotate/replay_bigtree_control.py" "$@" score --yleaf-data "$YLEAF_DATA"
python3 "$REPO_ROOT/annotate/replay_bigtree_control.py" "$@" score
```

The [ranker](annotate/README.md#choosing-a-topology), matched sensitivity
comparison and dual-Y driver use the shared scorer. The legacy pooled control
is available with `score --historical`. No historical output or read-level
case result was replaced. The frozen Picard 2.27.1 synthetic reverse-panel
rerun reported a two-way positive tie on both branches. Both driver summaries
and sensitivity reports withheld a winner. The full annotation suite passed
371 unit tests and 40 local-tree checks.

## 2026-12-30 - Single-marker review and external placements

Kept the default scoring rule from `a1d795c`, including positive direct and
path evidence and abstention on ties. The [899-tip replay](#2026-12-30---path-scoring-replay)
still gives 848 same-letter, two different-letter and 49 unresolved results.
The single-marker subset overlaps one of the two disagreements.

### Development controls

The 97 single-marker selections depend on **26 distinct winning loci**.
One locus accounts for 23 selections. Of the 97, 67 are in the two low-coverage
1K groups, 38 use a discounted change, 15 have a missing genotype somewhere
on the selected path and 96 agree at the first letter. In 83 the winning
locus supplies the only derived call anywhere on the panel.

| Perturbation of the 97 | Result |
|---|---|
| Omit the sole derived locus on each winning path | 83 without derived evidence, 13 nonpositive, one different winner |
| Give all derived loci equal weight | 96 unchanged nodes, one tie |
| Use only 10,075 additional Phase 3 loci | 13 at the original node, 79 below, four above, one on a different branch |

For the last check, join the broad panel below to unique PASS haploid GT SNPs
by reciprocal GRCh37 projection, require GRCh37 REF and the oriented allele
pair to agree and remove every original locus. All 97 additional-panel
selections match the published first letter. **Separately**, the 33 with no
derived evidence, 12 nonpositive and four tied in the original 899 replay
also resolve to the published first letter on the additional panel. Keep all
49 unresolved in the original result. These extra loci can overlap BigTree
and share participants, linkage and phylogenetic imputation with the control.

The two disagreements have different explanations.

* **O versus R** depends on the weighting of two competing single-site paths.
  The R marker Z29150,Y12095 (A→G, one locus despite two aliases) gets 1.
  The O marker CTS10341 (G→A) gets 0.5. Equal weights tie them. Omitting
  the R site or scoring only the additional panel favors O. A weighting
  sensitivity does not establish a sequencing error or justify retuning.
* **NO versus K** exposes a limitation of comparing the first character.
  Both BigTree releases say `NO`. BigTree places that tip as sister to a group
  of 128 N and 273 O tips. In Yleaf the children of K-M2335 are K-Y28299
  and NO, and NO splits into N and O. The winner descends from K-Y28299.
  These local splits are compatible even though the labels differ. The exact
  node equivalence remains unverified. All 27 single-site removals retain the
  same winning node, as does the additional panel. Keep the original letter
  discrepancy in the ledger.

### Held-out placement protocol

Used [Hallast et al., Nature 2023](https://www.nature.com/articles/s41586-023-06425-6),
Methods, Construction and dating of Y phylogeny, and
[Supplementary Table S1](https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-023-06425-6/MediaObjects/41586_2023_6425_MOESM3_ESM.xlsx).
The study used high-coverage Illumina genotypes for the phylogeny and
reported ISOGG v15.73 labels and terminal markers. Compare those placements
with sequence from the released long-read Y assemblies. Of 43 study rows,
14 participants and another 20 fathers match BigTree subjects. Screen the
remaining families against the [1000 Genomes pedigree](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/working/20130606_sample_info/20130606_g1k.ped),
including recorded relatives. Neither father-proxy case survives. All nine
remaining families enter both tests. One FASTA is in the manifest's
`qc_assembly` subdirectory. This screen can only detect documented overlap.

The [test plan](annotate/hallast_protocol.txt) was fixed locally before assembly scoring (SHA-256
`a86a42f1c6da3d511f871d300a1aa145e0138d00464d3e889913ab5558377849`).
Use the first ISOGG letter and also compare the full winning path to the
terminal marker's node on the frozen Yleaf tree. All nine marker names map
to one node each. Check coordinates across the hg38 Yleaf, FTDNA, ISOGG and
YBrowse tables, including comma-separated aliases. Withhold the nine distinct
positions from **every** assembly, even when testing a different family.

* Primary panel uses the same 951 loci. None intersects a withheld site.
* Broader panel starts from 131,444 alphanumeric Yleaf names unique by
  name and position. Apply the same reciprocal and exact-context tests.
  90,667 pass the crosswalk and 88,570 pass the flank check considered
  separately. Joining both on strand and requiring the Yleaf node and allele
  match leaves 88,238 loci, including 943 of the original 951. Withholding
  five leaves 88,233. This panel has no Phase 3 or BigTree site exclusion.

Search all contigs of each assembly for exactly one pair of matching 51-base
flanks, counting both orientations and excluding the center. Never join across
a contig boundary. Call only a center in the oriented allele pair. Count absent
contexts, multiple hits and other bases separately as no-calls. Use each build's
own REF/ALT for weighting. Both representations query the same sequence.

### Held-out results

Each line counts nine families once. The hs1 representation produced the
same states, winning nodes and unresolved reasons as hg38. The last four
columns compare **resolved** endpoints to the published marker's Yleaf node.

| Panel | Same first letter | Different | Unresolved | Single support | Exact | Above | Below | Divergent |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Original 951 | 9 | 0 | 0 | 3 | 1 | 2 | 6 | 0 |
| Broader 88,233 | 8 | 0 | 1 tie | 0 | 0 | 0 | 8 | 0 |

Both tied leaders on the broader panel were descendants of the published
node and shared its first letter. The tie remains **one unresolved placement**.
The expected label never selects a winner.

After withholding the terminal sites, the primary panel had direct markers
at only four published nodes and markers at or below seven. Since a winner
needs direct evidence, two branches could never reach the published depth.
The seven exact or deeper calls account for every reachable branch. Both
shallower calls thus reflect gaps in marker coverage. The broader panel
represented eight nodes directly and all nine at or below the published
depth. Deeper endpoints follow the published branch but the additional
descent lacks independent confirmation. One broader-panel winner had
ancestral evidence on its path. None did on the primary panel.

| Panel | Callable / attempted | Absent context | Multiple hits | Other center |
|---|---:|---:|---:|---:|
| Original | 8,439 / 8,559 | 118 | 2 | 0 |
| Broader | 788,149 / 794,097 | 5,715 | 201 | 32 |

The nine selected families cover only four first letters (E, O, Q and R).
Even under an idealized binomial model,
nine matches out of nine give a two-sided exact 95% interval of roughly
66–100%. The selected families cannot establish a population accuracy rate.
The independence here lies in the held-out families relative to the 899 and
in the sequencing evidence relative to the published phylogeny. Some
participants or fathers occur elsewhere in Phase 3. Shared variant discovery,
linked sites, nomenclature and catalogue contributions remain possible.
These data do not test independently generated native hg38 and hs1 calls or
alignment differences. Reserve new families for evaluating any rule changes
suggested by these results.

### Reproduce the placement review

Use the [original preparation](#reproduce-the-aggregate-control), including
its frozen YBrowse VCFs, subset FASTAs and both audits in `$WORK`. Set
`YLEAF_DATA` as in the [path replay](#label-approximation-and-reproduction).
Use fresh external directories `BROAD` and `STUDY` and absolute paths.
Keep the crosswalk companions. The study commands additionally use openpyxl
(tested with 3.1.5) and curl. Save the linked S1 workbook as `tables.xlsx`,
the linked pedigree as `families.ped` and the
[HGSVC3 manifest](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/HGSVC3/working/20230412_sigY_assembly_data/MANIFEST_20230412_sigY_assembly_data.tsv)
as `manifest.tsv` under `$STUDY`. The scripts pin these inputs by SHA-256.
`fetch` downloads only the nine selected FASTAs (558 MB total) and checks
size and manifest MD5. It will also check pre-staged files without downloading
them again. Use a fresh directory after a partial download.

```bash
set -eu
cd "$BROAD"
tool="$REPO_ROOT/annotate/replay_placements.py"
python3 "$tool" ids --yleaf-data "$YLEAF_DATA"
bcftools view -G --no-version -i "ID=@broad.ids" -Oz "$YB_HG38" -o hg38.vcf.gz
bcftools view -G --no-version -i "ID=@broad.ids" -Oz "$YB_HS1" -o hs1.vcf.gz
set -- --id-list broad.ids --markers-hg38 hg38.vcf.gz --markers-hs1 hs1.vcf.gz \
  --ref-hg38 "$REF_HG38" --ref-hs1 "$REF_HS1"
python3 "$REPO_ROOT/annotate/marker_crosswalk.py" "$@" \
  --chain-hg38-to-hs1 "$CHAIN_HG38_TO_HS1" --chain-hs1-to-hg38 "$CHAIN_HS1_TO_HG38" \
  --out broad.tsv
python3 "$REPO_ROOT/annotate/check_marker_flanks.py" "$@" --width 51 --out flanks.tsv

set -- --original "$WORK" --broad "$BROAD" --yleaf-data "$YLEAF_DATA" --bigtree "$BIGTREE"
python3 "$REPO_ROOT/annotate/review_bigtree_control.py" "$@" \
  --phase3 "$PHASE3" --ref37 "$REF37" --to37 "$TO37" --to38 "$TO38"
python3 "$tool" fetch --study "$STUDY" --bigtree "$BIGTREE"
python3 "$tool" assemblies "$@" --study "$STUDY" --markers "$YB_HG38" \
  --ref-hg38 "$REF_HG38" --ref-hs1 "$REF_HS1"
```

## 2026-12-30 - Native chrY placement comparison

### Sources and frozen protocol

Used two public high-coverage 1000 Genomes releases. The
[NYGC GRCh38 callset](https://www.internationalgenome.org/data-portal/data-collection/30x-grch38)
has 3,202 sample columns on chrY. The [CHM13v2 release](https://github.com/marbl/CHM13)
in the 3,202-sample collection has 1,599 in its chrY file. Both are native
alignments and calls. They share the high-coverage sequencing source.
Reference choice, pipelines, joint calling and release filters can all
contribute to differences. Neither assembly representation is the answer key.

For expectations use [Poznik et al. 2016](https://www.nature.com/articles/ng.3559),
[Supplementary Data](https://static-content.springer.com/esm/art%3A10.1038%2Fng.3559/MediaObjects/41588_2016_BFng3559_MOESM283_ESM.zip),
file `3.haplogroups.txt`, column three. These published Phase 3 assignments
predate the high-coverage calls. Use the first letter and the most derived
reported ISOGG SNP. Of 1,244 subjects, 1,234 appear in both native headers.
Connect family IDs, parents and recorded relatives in the [earlier pedigree](#held-out-placement-protocol)
and parent links in the [3,202-sample pedigree](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/1kGP.3202_samples.pedigree_info.txt).
Exclude whole connected components touching any BigTree subject or any
of the 43 Hallast study rows. Require male entries in both pedigrees.
This leaves **308 distinct families across 14 first letters**. The screen
only covers documented relationships. These participants were outside the
899-person replay, though their Phase 3 records contributed to site discovery.

The [local protocol](annotate/native_y_protocol.txt) was fixed after screening
metadata and before scoring genotypes (SHA-256
`c20bfb57a23e55b19f36fa5ceed5e05d46aab9dab77db02627154b55cad72f39`).
Use the same frozen Yleaf tree and scorer. Of 308 placements, 270 have a
unique terminal position and node, 26 are ambiguous and 12 lack a mapping.
Keep all 308 for first-letter reporting. Assess depth only in the 270.

* **Terminal mask** removes all 124 identifiable hg38 coordinates of the
  cohort's published terminal names, including ambiguous matches, from both
  representations of the 88,238-site panel. This removes 33 panel sites.
  Of the 270 mapped placements, 142 have direct marker coverage and all
  have a marker in the expected subtree before genotype filtering.
* **Site holdout** additionally requires a unique reciprocal GRCh37 projection
  and excludes both Phase 3 chrY variant positions and Poznik supplementary
  section 5 SNV coordinates, including the coverage subset. This leaves 76,614
  sites with direct coverage for 105 placements and subtree coverage for
  all 270. Linkage, related catalogues and ascertainment remain possible.

Require exactly one record at the native position, FILTER PASS, matching
biallelic REF and ALT in order and a complete haploid or homozygous diploid
GT. Require DP ≥ 5 and GQ ≥ 20. These are evaluation choices only. Retain
mixed calls, missing evidence and absent records as no-calls. The native
comparison uses each release's callable loci. The joint comparison uses
only loci callable on both builds for that individual, preserving each
build's allele orientation and weight. Missing sites never imply reference
support. Resolve ties and nonpositive evidence by abstention.

### Native outcomes

Each row counts 308 families once. The last five columns cover the 270
mapped placements, including their unresolved cases. Above and below are
relative to the published marker's node. A deeper endpoint is compatible
with the reported branch but still needs evidence for the additional depth.

| Mask and calls | Same letter | Different | Unresolved | Exact | Above | Below | Divergent | Mapped unresolved |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Terminal, native hg38 | 308 | 0 | 0 | 4 | 5 | 261 | 0 | 0 |
| Terminal, native hs1 | 308 | 0 | 0 | 4 | 5 | 261 | 0 | 0 |
| Terminal, joint on each build | 308 | 0 | 0 | 4 | 5 | 261 | 0 | 0 |
| Site holdout, native hg38 | 305 | 1 | 2 | 12 | 25 | 230 | 1 | 2 |
| Site holdout, native hs1 | 306 | 0 | 2 | 12 | 24 | 231 | 1 | 2 |
| Site holdout, joint on each build | 305 | 1 | 2 | 12 | 25 | 230 | 1 | 2 |

Every unresolved result is a positive tie. With the terminal mask the
native builds select the same endpoint in 302 cases. In six cases hs1
selects a descendant of the hg38 call. On the site holdout 300 endpoints
match, six hs1 endpoints are deeper and two pairs are unresolved.
Restricting to jointly callable loci produces identical winners in all
308 and 306 resolved pairs respectively. This is a sensitivity check on
available evidence, with fewer opportunities to resolve a deeper branch.

| Mask | hg38 calls | hs1 calls | Jointly callable | Either derived among joint | Different states |
|---|---:|---:|---:|---:|---:|
| Terminal | 2,924,135 | 3,151,295 | 2,643,597 | 25,341 | 1 |
| Site holdout | 747,546 | 800,348 | 657,721 | 5,842 | 1 |

These are person-locus pairs in the 308 families only. The terminal mask
had 14,747 usable records on hg38 and 14,927 on hs1, with 14,742 in common.
The holdout had 3,857 and 3,960, with 3,854 in common. A release record can
still lack a passing genotype for an individual. An initial scratch count
of the two marginal call totals also included nine follow-up subjects.
The table and replay restrict both margins to the same 308 as the rankings
and joint counts. A separate tally reproduced those denominators. An indexed
pysam check at 32 positions per build agreed with the streaming reader for
20,288 genotypes, including no-calls, across both groups.

### Follow-up on discrepancies

The same single discordance appears on both masks, at Y12567. Both
definitions are forward C→T with ancestral C. Among 171 joint calls at
this marker, 164 were ancestral on both builds, six derived on both and
one ancestral on hg38 and derived on hs1. Both genotypes passed even
DP ≥ 10 and GQ ≥ 30. Dropping that marker for the discordant comparison
left both winning nodes unchanged on both masks. The VCFs alone cannot
explain the difference.

Rechecked the native records at the direct derived sites of deeper hs1
winners. Each of the six differences on each mask had one extra supporting
site. Five corresponding hg38 records failed FILTER and one was absent.
The releases therefore offer unequal evidence. The extra depth does not
establish a gain in accuracy.

On the site holdout the hg38 first-letter discrepancy is an **upstream
stop** supported by one derived locus. The divergent placement is a
different case within the expected first letter. On both builds only one
derived site lies beyond the common ancestor on the winning side and no
qualifying record remains on the path from the split to the published
node. Restoring the terminal-mask panel returns a descendant of the
published node. One tie spans an ancestor and a descendant of the published
node. The other ties two descendants. Keep both unresolved.

### Orthogonal support for Hallast endpoints

Replayed the nine [long-read placements](#held-out-results) separately.
For a deeper endpoint, look for a derived native genotype at a site supplying
direct assembly support to that node. Count the endpoint once even when
several SNPs support it. Also examine different, unique hg38 Yleaf SNPs
assigned directly to that node, excluding both original panels and the
nine published terminal positions. Require hg38 REF to be one of the
listed alleles and the same genotype filters. These extra loci are an
hg38-only check. They never enter either ranking.

| Deeper endpoints | Native hg38 support | Native hs1 support | Distinct hg38 marker support |
|---|---:|---:|---:|
| Original panel, six winners | 6 | 6 | 3 |
| Broader panel, eight winners | 7 | 8 | 3 |
| Broader panel, two tied candidates from one family | 1 | 2 | 0 |

All other direct checks lacked a passing call. All other distinct-site
checks lacked an eligible extra marker. No group had a callable ancestral
contradiction at the checked sites. **Both tied candidates have hs1
support.** The original placement remains unresolved. Panel rows overlap.
The native Illumina observations are separate from assembly sequencing,
but can share reads with the published phylogeny and with each other.
They corroborate SNP evidence without independently assigning a new
terminal branch.

### Marker definition follow-up

Projected the five excluded [ancestral conflicts](#selecting-reverse-sites)
to GRCh37 with the same reciprocal chains. In Poznik supplementary section 5
`snps.global.ancestral.alleles.txt`, only **M9406** had an entry. GRCh37 Y
24,377,975 maps forward to hg38 chrY 22,231,828. The published G agrees
with the hg38 assignment, implying C on the reverse hs1 strand where the
catalogue gives A. This is historical corroboration. The independent
origin of the catalogue assignment is unknown. Y8325, YP2257, YP2258 and
YP2260 lacked entries. Keep all five out of the verified panels.

Rechecked exact flanks in the two frozen reference subsets, omitting the
center, counting both orientations and overlapping hits. CTS11670 gives
two hits on each reference at 51 bases per side. At 75, 100, 150, 300,
500 and 1,000 it has one hit each. The 75 and 1,000 base windows recover
hg38 21,048,383 and reverse hs1 21,902,558. Y29390 instead matches hs1
23,151,019 uniquely at widths 25 and 51, four bases before the audited
23,151,023, and has no exact hs1 hit at the longer widths. Wider windows
cannot retroactively change the frozen 51-base controls. Neither site was
added or moved.

### Reproduce the native comparison

Start with the [placement review inputs](#reproduce-the-placement-review),
including the nine verified assemblies. Use a fresh external directory for
the native files. The [replay](annotate/replay_native_y.py) pins both compressed
VCFs, the supplementary ZIP and the second pedigree by SHA-256. It streams
the original VCF records and prints aggregates. Keep all files outside the
repository. No liftover of sample VCFs, Java backend or remapping is involved.

```bash
set -eu
cd "$NATIVE"
curl -fSL 'https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_chrY.recalibrated_variants.vcf.gz' -o hg38.vcf.gz
curl -fSL 'https://human-pangenomics.s3.us-west-2.amazonaws.com/T2T/CHM13/assemblies/variants/1000_Genomes_Project/chm13v2.0/all_samples_3202/1KGP.CHM13v2.0.chrY.recalibrated.snp_indel.pass.vcf.gz' -o hs1.vcf.gz
curl -fSL 'https://static-content.springer.com/esm/art%3A10.1038%2Fng.3559/MediaObjects/41588_2016_BFng3559_MOESM283_ESM.zip' -o poz.zip
curl -fSL 'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/1kGP.3202_samples.pedigree_info.txt' -o ped
python3 "$REPO_ROOT/annotate/replay_native_y.py" \
  --original "$WORK" --broad "$BROAD" --study "$STUDY" --yleaf-data "$YLEAF_DATA" \
  --markers "$YB_HG38" --bigtree "$BIGTREE" --ref-hg38 "$REF_HG38" --ref-hs1 "$REF_HS1" \
  --pedigree ped --poznik poz.zip --phase3 "$PHASE3" --to37 "$TO37" --to38 "$TO38" \
  --hg38 hg38.vcf.gz --hs1 hs1.vcf.gz
```

## 2026-12-30 - Divergent branch review

**The evidence favors the published DF27 branch.** The site holdout gave
one marker exclusive voting power on the U152 side of the split, although
another catalogue puts the same change on both sides. Preserve the
[original divergence and both ties](#native-outcomes). This retrospective
review changes neither the scorer nor the benchmark.

### What drove the divergence

Y88547 is hg38 chrY 9,251,783 G→A. Reciprocal lift, ordered alleles and
unique exact 51-base flanks agree. The G→T entry at the same coordinate
is a different contrast. The frozen Yleaf `new_positions.txt` assigns G→A
only to R-FT7270 under R-U152 and R-L2. The [FTDNA table bundled with the same Yleaf release](https://github.com/genid/Yleaf/blob/a2368eaaf08c0af53063514ed435d9e844b0ac1e/yleaf/data/hg38/ftdna_positions_hg38.txt)
places G→A at **two nodes**.

* R-FT9470 lies under R-U152 and R-L2. Its defining list includes FT7270.
* R-FT300434 lies under R-DF27 and R-FGC78763.

Thus, even a correct derived genotype cannot distinguish these branches on
its own. The separate [Z42772 curation](https://www.ytree.net/BlockInfo.php?blockID=2044)
also places the matching public entry on the DF27 side. This is a separate
interpretation of public 1000 Genomes data. It shares source material and
does not establish the exact endpoint or the origin of the repeated change.

In the 308-family comparison, Y88547 had only one passing derived call on
each build. No other marker at or below R-FT7270 had a qualifying record
in either panel. Other families could not nominate that subtree. For the
divergent outcome, removing Y88547 alone leaves the strict holdout above
the published branch on both builds. The less restrictive terminal mask
still reaches a descendant of DF27, including when Y88547 is omitted.
Removing the misleading vote cannot restore missing positive evidence.

### Checks outside the ranking

Queried the original competitive GRCh38 alignments at seven positions,
using the [high-coverage sequence index](https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/1000G_2504_high_coverage.sequence.index)
and indexed CRAM ranges. Checked chrY length and M5 against the frozen
reference. Required MAPQ and base quality ≥ 30, excluded flags 0xF04,
omitted gaps and counted overlapping mates once by read name. All seven
positions had support in both read orientations. Y88547 itself was well
supported. DF27, FGC78763 and FT300434 supported the published side,
while U152, L2 and FT7270 were ancestral. At U152 and L2, hg38 REF is
derived. The Phase 3 VCF also supports DF27 after reciprocal GRCh37
projection. The read check reuses the native sequencing and Phase 3
contributed to the published placement.

A separate audit started from both paths below their last common FTDNA
ancestor. At 88 hg38 positions, 100 YBrowse IDs gave 67 reciprocal
verifications and 64 supported flank checks, with 63 passing both on
the same strand. Require an exact hg38 position, allele pair and AA,
a literal name or alias and a single FTDNA node for that contrast.
Count each coordinate once. Keep all extra evidence outside the rankings.

Of 50 such coordinates, 31 gave derived support on both builds on the
DF27 side. These include 28 assigned to R-FT300434. The remaining 19
coordinates, including all 18 on the opposite side, lacked a passing
call in both VCFs. **Absence supplies no ancestral vote.** The original
read check was important for that distinction. In a separate indexed
check of the full release columns, each of the 28 had only one passing
derived carrier per build under the same filters. These linked variants
may have informed the catalogue itself. They cannot validate general
accuracy or count as 28 independent placements.

Across the original 88,238 loci, 3,645 have multiple FTDNA nodes at the
same hg38 position with matching AA and derived allele, including 2,978
on the strict holdout. This screen counts distinct nodes across aliases.
A separate ancestry check on both masks found at least one pair of nodes
with neither ancestral to the other at every flagged position. Trace all
parent links because the frozen alternate tree includes shortcuts above
some major clades. This catalogue disagreement cannot by itself establish
biological recurrence. Check whether such sites decide other placements
before proposing any general scoring change.

### Reproduce the branch comparison

Use the [native replay inputs](#reproduce-the-native-comparison) and frozen
Yleaf checkout. Set `FORK` to a new external directory. The [review script](annotate/review_y_divergence.py)
pins the FTDNA table and tree and both new audits. It finds the divergent
placement from the eligible cohort on each build and requires the same case
and sole distinguishing locus. It does not need a sample identifier.
The alignment, Phase 3 and release-wide carrier checks above were separate
follow-ups. The review command reproduces the ranking and two-build marker
checks, including the effect of omitting Y88547.

```bash
set -eu
cd "$FORK"
tool="$REPO_ROOT/annotate/review_y_divergence.py"
python3 "$tool" --yleaf-data "$YLEAF_DATA" --markers "$YB_HG38" prepare
bcftools view -G --no-version -i 'ID=@fork.ids' -Oz "$YB_HG38" -o fork.hg38.vcf.gz
bcftools view -G --no-version -i 'ID=@fork.ids' -Oz "$YB_HS1" -o fork.hs1.vcf.gz
set -- --markers-hg38 fork.hg38.vcf.gz --markers-hs1 fork.hs1.vcf.gz \
  --ref-hg38 "$REF_HG38" --ref-hs1 "$REF_HS1" --id-list fork.ids
python3 "$REPO_ROOT/annotate/marker_crosswalk.py" "$@" \
  --chain-hg38-to-hs1 "$CHAIN_HG38_TO_HS1" --chain-hs1-to-hg38 "$CHAIN_HS1_TO_HG38" \
  --out fork.tsv
python3 "$REPO_ROOT/annotate/check_marker_flanks.py" "$@" --width 51 --out fork.flanks.tsv
python3 "$tool" --yleaf-data "$YLEAF_DATA" --markers "$YB_HG38" review \
  --original "$WORK" --broad "$BROAD" --study "$STUDY" --bigtree "$BIGTREE" \
  --pedigree "$NATIVE/ped" --poznik "$NATIVE/poz.zip" --phase3 "$PHASE3" \
  --to37 "$TO37" --to38 "$TO38" --hg38 "$NATIVE/hg38.vcf.gz" --hs1 "$NATIVE/hs1.vcf.gz"
```

## 2026-12-30 - Terminal assignments and marker specificity

This retrospective check keeps the [native protocol](annotate/native_y_protocol.txt),
308 families, 270 mapped endpoints, both original masks and all scoring rules fixed.
The [version ledger](VERSIONS.md) distinguishes the two FTDNA snapshots and
the separate YBrowse refresh. None of these comparisons is a fresh validation cohort.

### Review of the 38 missing endpoints

There are **18 distinct published terminal names** behind the 38 placements.
The ambiguity concerns reference labels, independently of any winning path.
The [original mapping](annotate/replay_placements.py) unions literal alias
positions from four sources but takes candidate nodes only from the frozen
Yleaf default table. Each affected placement stays in first-letter results only.

| Literal lookup | Names | Placements | Finding |
|---|---:|---:|---|
| One position, multiple nodes | 12 | 22 | S201, M120, F2642, L485, L294, CTS10066, M356, Z2123, F1008, M2283, L133, M179. A shared spelling and position do not identify a branch. |
| Multiple positions | 2 | 4 | S211 matches hg38 14,675,659 A→G and 12,774,201 G→A. M370 matches 2,888,598 G→A and 3,020,557 C→G. Keep both positions for masking. |
| Position without literal default node | 2 | 8 | Page23 has a case variant PAGE23 and alias PAGES00023 at 13,887,364 G→A, both at O-PAGE23 in the default table. The public FTDNA tree assigns that change under O and R. L1307 at 21,334,510 A→G maps to L-M357 in FTDNA but lacks a default row at that coordinate. |
| No literal position | 2 | 4 | JST006841 resembles IMS-JST006841 at 6,868,113 C→T, which maps under D and E. The numeric 2611 needs historical context to restore its prefix. |

The [2013 ISOGG index](https://isogg.org/tree/2013/ISOGG_YDNA_SNP_Index13.html)
links the published O3a1c context to 002611 / IMS-JST002611, rs2075181.
The [2015 index](https://isogg.org/tree/2015/ISOGG_YDNA_SNP_Index15.html)
links IMS-JST006841 to Page3 and lists M370 under H. Forward and
reverse chain checks connect GRCh37 7,546,726, 6,736,154 and 2,888,598
to hg38 7,678,685 G→A, 6,868,113 C→T and 3,020,557 C→G respectively.
In particular, the second M370 hit at hg38 2,888,598 reuses the GRCh37
number with different alleles. Do not merge it into the H definition.

Of the 22 one-position multi-node cases, 19 have one candidate matching
the published first letter. S201 and L294 still have multiple candidates
within that letter. These are translation leads only. A possible historical
name translation and a branch-specific genotype are different questions.
Test Page23 and 2611 as a separate nomenclature crosswalk first. Check
new coordinates for leakage before recomputing either mask.
Never choose a candidate with the observed winner or silently give a
nonliteral alias a place in the frozen 270.

### How often one site decides the endpoint

Compare the oriented hg38 change across all aliases and require two nodes
with neither ancestral to the other. Follow all parent edges. The bundled
table flags 3,645 of 88,238 panel loci. The public FTDNA tree flags 4,100
using positive positions only. On the strict mask 2,946 flags overlap,
32 occur only in the bundle and 431 only in the public tree. The latter
still places Y88547 on both sides of the [DF27 split](#2026-12-30---divergent-branch-review).

Each row below applies separately to hg38 and hs1. Use the original native
calls on each build. Single omissions remove one flagged callable locus at
a time and count original winners that change at least once. The last three
columns remove **all** flagged sites together. Upstream and unchanged refer
to the original winner. Unresolved pairs count separately.

| FTDNA source and mask | Flagged | Single changes | Same endpoint | Upstream | Still tied |
|---|---:|---:|---:|---:|---:|
| Yleaf bundle, terminal | 3,645 | 7 / 308 | 300 | 8 | 0 |
| Public 8704, terminal | 4,099 | 8 / 308 | 299 | 9 | 0 |
| Yleaf bundle, strict | 2,978 | 11 / 306 | 294 | 12 | 2 |
| Public 8704, strict | 3,377 | 11 / 306 | 294 | 12 | 2 |

In each row, all decisive single omissions removed a sole derived vote at
the endpoint. One terminal-mask winner and five strict winners had just one
flagged derived site beyond the mapped published path. That narrower count
requires a mapped comparison and excludes evidence shared with the published
path. Ancestral votes on potential competitors were also tested. No single
ancestral omission changed a winner. No simultaneous removal gained or lost
a resolved call or switched to a sibling.

A separate comparison against the published nodes divided the 12 strict
retreats into four without a mapping, three still below the published node,
four moving from below it to above it and the divergent case moving above
it. Thus blanket exclusion sacrifices useful depth as well as preventing
the misleading winner. Flag dependence on ambiguous evidence for review.
Keep the original scores, divergence and two ties.

To reproduce, use the [native comparison arguments](#reproduce-the-native-comparison)
with `annotate/review_y_specificity.py`, omitting `--ref-hg38` and `--ref-hs1`.
Repeat with both options below for the public tree. The public snapshot
only defines the exclusion set. It cannot change the voting tree or expected
paths. The name-level alias review and retreat breakdown are follow-ups.

```sh
--ftdna-json "$SNAPSHOT/ftdna-8704.json" \
--ftdna-sha256 4e9904c75820cc755ae929346c4599cedc03fcaa184af50ed052b84711c091f0
```

### Y12567 and competing X sequence

The [one discordant joint genotype](#follow-up-on-discrepancies) is separate
from the DF27 divergence. The released haploid calls are opposite with
single-allele AD and GQ 99. A direct GRCh38 pileup contains **both C and T**
on both read orientations. AD is a caller annotation and cannot substitute
for a raw pileup. The original winners are insensitive to this marker.

* Identify the single differing pair among joint calls in the native replay.
  Check the [NYGC sequence index](https://1000genomes.s3.amazonaws.com/1000G_2504_high_coverage/1000G_2504_high_coverage.sequence.index),
  sample read groups and chrY length and M5. Query the original indexed
  whole-genome CRAM at chrY 3,849,782, excluding flags 0xF04 and requiring
  MAPQ and base quality ≥ 30. Collapse overlapping mates. The 32 distinct
  templates all had both primary mates within the ±3 kb query.
* Restore the original orientations and qualities from the CRAM. Run
  `bwa mem -p` (0.7.19-r1273) on the same interleaved pairs against each
  [complete reference](VERSIONS.md#references-and-callsets). Repeat with
  `-I 410,81,763,63` on both builds, using the rounded GRCh38 pairing
  estimates because automatic estimation on hs1 lacked enough unique
  pairs. Track the original base by query offset, accounting for strand.
* Both runs reproduce the same split. All 32 target bases return to the
  hg38 Y coordinate. On hs1 every C-bearing read goes to chrX 88,723,400
  and every T-bearing read to chrY 3,526,975. With fixed pairing, all
  target reads form proper pairs at MAPQ ≥ 57. Automatic pairing on hs1
  gave lower confidence and no proper pairs. The hs1 X and Y reference
  windows differ at only two bases in 103. The hs1→hg38 chain also maps
  that X base to the same hg38 Y coordinate. The reciprocal Y and exact
  chrY-flank checks cannot detect this competition by themselves.

This supports reference-dependent X/Y read placement as a plausible
explanation. The [T2T release](https://github.com/marbl/CHM13) provided the
VCF for the comparison. I could not verify an original matching hs1
alignment. These pairs were selected on GRCh38, so this check cannot
recover all native hs1 reads, reproduce the genotyper or establish a
definitive allele. Keep individual alignments and genotypes external.

## 2026-12-30 - FTDNA 8704 ancient evidence

[Results, interpretation and replay](iceman-y/results/ftdna8704/README.md)
for the [registered extract comparison](iceman-y/prereg/ftdna8704.md)
(`33772fe`) and read follow-up (`fe8892e`). The branch definitions and
extract key are in [VERSIONS.md](VERSIONS.md#ancient-read-comparison).
The two extracts support G-L166 and exclude G-Z6215. The local pair
uses three templates across two extracts, including two spanning both
markers in D2051. I5118 also has three interior derived Z6134 reads.
Aesch7's L167 observation is terminal on the same fragment as ancestral
L166. Five informative Swiss intermediates give no decision on the
three markers moved to the parent. All existing local calls stand.

The Ötzi input was the same `dedup_out50/` whole-genome alignment as
[the July E1 run](#e1--fgc5671-in-the-iceman-2026-07-26). Its full name is
`iceman.oetzi.UDG_merge_combined.mapped_rmdup.pair.prim_rmdup.sort_rmdup.coord.bam`.
The two additional BAMs are the original hg38 `rmdup` files for I5118
(Test B unhedged) and Aesch7 (Test C). The script uses Python 3.14.4,
pysam 0.23.3 and samtools 1.24-3-gdf68f20a. The BAM header records
BWA-MEM 0.7.19-r1273 and the historical extended mapping reference
`hg38p14DH3630O.fa`. No new mapping, deduplication or liftover.

* Reconciled all 36 RGs and matched all 51 distinct positions shared
  with the earlier L166, YFull, FTDNA block and exhaustive subtree
  tables. Both extract and four library partitions recover the pooled
  counts, including raw MQ0 and ceiling reads. Replayed all five TSVs
  byte-identically. The profile helper uses the first 200,000 eligible
  chrY reads per extract and the existing MD-based damage calculation.
* The original mapping FASTA was absent at its recorded path. The
  comparison uses literal pileup bases with BAQ off. Cross-checked all
  66 positions, including the two independently located local-only sites,
  with the usual reference-backed marker tool and GRCh38 base lookup.
  All depths, allele counts, calls and site QC match. This checks these
  sites and does not establish whole-reference identity.

```sh
cut -f2 "$OUT/otzi.tsv" | tail -n +2 | sort -u > "$OUT/names"
python3 annotate/y_markers_pileup.py --bam "$OTZI_COORD_BAM" \
  --ref "$INDEX/GCA_000001405.15_GRCh38_no_alt_analysis_set_masked.fna" \
  --marker-file "$OUT/names" --out "$OUT/canonical.tsv"
```

SHA-256 of the indexed alignment inputs used here

```text
19c31264259daa67fa7be68110305c0109eeecc24f421c6e876e9b1f79085477  iceman.oetzi.UDG_merge_combined.mapped_rmdup.pair.prim_rmdup.sort_rmdup.coord.bam
9a3cc897f6f3c122fd97f3b821195b96b013da471b1035231d919c20c1741c15  I5118.rmdup.bam
2d20b33534a7f1e348774c0869b55476826dc351916cba4bf09628cd985cf202  Aesch7.rmdup.bam
```

**Input distinction.** The [historical post-DeDup total](METHODS.md#final-merge-snapshot-d2049-d2052)
of 656,719,414 refers to `...sort_rmdup.bam`. A full sequential
`samtools idxstats` scan of `...sort_rmdup.coord.bam` matched its index
exactly at 656,609,714 mapped and 109,692 unmapped, or 656,719,406
total. This is eight mapped records fewer than the earlier file's saved
flagstat. The cause of the global difference remains unverified.
To compare the actual panel, scan the pre-sort input sequentially and
query the indexed coordinate input. Compare full records with
multiplicity, including reads below the pileup thresholds.

```sh
awk -F '\t' '$7=="pooled" { print "chrY\t" ($4-1) "\t" $4 }' "$OUT/otzi.tsv" |
  sort -k2,2n > "$OUT/sites.bed"
samtools view -L "$OUT/sites.bed" "$OTZI_PRESORT_BAM" -o "$OUT/before.sam" --no-header
samtools view -M -L "$OUT/sites.bed" "$OTZI_COORD_BAM" -o "$OUT/after.sam" --no-header
LC_ALL=C sort "$OUT/before.sam" > "$OUT/before.sorted"
LC_ALL=C sort "$OUT/after.sam" > "$OUT/after.sorted"
cmp "$OUT/before.sorted" "$OUT/after.sorted"
```

Both files yielded **690 identical alignment records** at the 66 sites.
The sorted SAM records have SHA-256
`c681a6c01fc8fbd2e1bc3cb688854f49d482444c641fc42ebe3083df1968e922`.
The global count difference does not change this panel. Do not treat
these BAMs as interchangeable for an untested region.

The first test run hit a temporary storage quota. After releasing the
large scratch copies and using `TMPDIR=/var/tmp`, all 397 annotation
tests and 40 tree checks passed. The four additional offline comparison
checks passed. The local tree data rows are unchanged.
