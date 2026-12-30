# Ötzi and the December 18 FTDNA tree

**Ötzi still reaches G-L166. Both DNA extracts support that block and
exclude the downstream G-Z6215 branch.** Only one extract gives two or more
reads at the local defining sites themselves. The other contributes one
L166 read and strong support at other sites that FTDNA groups with it.
These are two extracts of one man, sharing a final deduplication pass.

This [registered comparison](../../prereg/ftdna8704.md) applies the
[December 18 tree](../../research/2026-12-30-tree-review.md) to existing
evidence. The pooled result and several exceptions were already known.
Here the branch labels refer to FTDNA 8704. The [local case](../../README.md)
keeps its own defining markers, names and statuses.

## Ötzi by extract

[Wang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC10504632/) used
two successive extracts of sample 1412. [Table S1B–C](https://pmc-oa-opendata.s3.amazonaws.com/PMC10504632.1/mmc2.xlsx)
maps D2049 and D2050 to 1412E2, D2051 and D2052 to 1412E3. All four
libraries have nine read groups each. Their four published post-deduplication
counts also match [ENA PRJEB56570](https://www.ebi.ac.uk/ena/browser/view/PRJEB56570)
runs ERR11837082–85. The analysis partitions retained reads in the
project's whole-genome remap. It never adds the combined deposit to them.

The table counts **distinct passing sites** with at least two reads in
the expected direction and none in the opposite direction. Parentheses
give the transversion subset. No block has a strong opposite call in
either extract or the pool. Each extract must pass its own and pooled
site QC. The pool is rescored, so its counts need not equal the sum.

| FTDNA block | Direction | Positive positions | 1412E2 | 1412E3 | Pooled |
|---|---|---:|---:|---:|---:|
| G-PF3239 | derived | 22 | 11 (3) | 16 (3) | 16 (3) |
| G-PF3178 | derived | 12 | 6 (2) | 8 (2) | 8 (2) |
| G-Z6209 | derived | 7 | 5 (1) | 6 (1) | 6 (1) |
| G-L166 | derived | 14 | 4 (2) | 7 (4) | 8 (4) |
| G-Z6215 | ancestral | 9 | 3 (2) | 6 (3) | 6 (3) |

The [full table](otzi.tsv) includes two more entries with negative positions.
Z6483 and Z6208 use separately documented project coordinates only.
Of the 64 positive entries, 38 are strongly derived in the pool and six
strongly ancestral. Five more pass QC with mixed bases and 15 fail QC.
The QC-passing mixtures are Z6309, Z6312, Z6123, BY49943 and Y38112.
The last two are in G-L166, with 3 ancestral and 6 derived, and 2 ancestral
and 4 derived respectively. They do not vote. FT191100 and FT191096
are also mixed and fail mapping QC. No source of admixture or alignment
error can be inferred from these counts alone.

### Which reads carry the conclusion?

Counts below are observations of the stated allele. The other allele
has zero reads in each of these rows. A zero here gives no call.

| Site and allele | 1412E2 | 1412E3 | Interpretation |
|---|---:|---:|---|
| Z6043 derived | 4 | 5 | Supports the newly distinguished PF3178 block. PF3178 itself has 0 and 3. |
| Z6219 derived | 2 | 5 | Local parent marker, C→T |
| FGC5671 derived | 2 | 5 | Local parent marker, G→A |
| FGC5696 derived | 2 | 3 | Transversion support for the parent under 8704 |
| S19530 derived | 4 | 6 | Also moves to the parent |
| FT191098 derived | 0 | 1 | Rejected, pooled MQ0 4/7 |
| L166 derived | 1 | 2 | One-read transversion in E2 |
| L167 derived | 0 | 2 | Both E3 templates also carry L166 |
| FGC5675 (Z6516) derived | 4 | 5 | G-L166 transversion, local equivalent |
| FGC5721 derived | 3 | 5 | G-L166 transversion, local equivalent |
| Z6134 derived | 1 | 1 | C→T, neither extract makes a call here alone |
| Z6208 derived | 2 | 7 | Local coordinates only. E2 fails MQ0 at 1/3, E3 passes and the pool passes at 1/10. |
| FGC5674 (Z6494) ancestral | 3 | 7 | G-Z6215 exclusion |
| FGC5712 (Z6499) ancestral | 5 | 5 | Same exclusion block in 8704 |
| Z6215 ancestral | 0 | 4 | Only E3 covers the namesake site |
| FGC5687 ancestral | 1 | 2 | Pooled MQ0 2/5 fails. Do not count as a third QC-passing local exclusion. |

[Template overlap](templates.tsv) resolves the apparent five observations
at L166 and L167 into **three distinct templates**. One D2049 fragment
covers L166 only. Two D2051 fragments on opposite strands span both
sites, 19 bp apart. D2050 and D2052 add no reads at that pair. All three
pass at MAPQ 60 and BQ 37–38. The local transversions alone give strong
support in 1412E3 and thin support in 1412E2. Both extracts have strong
FGC5675 and FGC5721 support under the FTDNA grouping. Z6206 and Z6287
also pass in both. The local scorer still treats these four as equivalents.

At Z6219 and FGC5671 all 14 observations lie at least four bases from
either end, with both strands represented per extract at each site.
The [extract profiles](damage.tsv) give first-base 5′ C→T and 3′ G→A
mismatch fractions of 0.11% and 0.08% in E2, 0.12% and 0.10% in E3.
Both fractions are at most 0.03% at offsets 4 through 9. These are
the marker project's descriptive rates over the first 200,000 eligible
chrY reads per extract, with no adjustment for sequence context.
See [read details](reads.tsv) and the [original pooled profile](../z6219_node/iceman_E1_read_evidence.txt).
Neither placement nor exclusion depends solely on a damage-prone transition.
The two extracts have similar support for Z6499 and Z6494. Ancestral
at both cannot establish their relative order. Nor does derived Z6208
establish a separate downstream node or a terminal star.

## Other ancient evidence

The [individual matrix](ancient.tsv) joins 24 assayed positions per
individual across the 35 Test B, unhedged and Test C rows. The comparison
is restricted to the five blocks. No new sample is placed.

**I5118.** The earlier shorthand about one L166-specific read applies
only to the two transversions in the original comparison. Of those,
FGC5696 now supports the parent and L166 itself has one derived read.
L167 is uncovered. The [expanded panel](../testB_unhedged/unhedged_yfull_L166_defining.tsv)
also has **three derived Z6134 reads** in the FTDNA G-L166 block.
[Read inspection](reads.tsv) found three distinct starts, both orientations,
BQ 36, MAPQ 37 and no additional mismatches. The nearest ends are 15,
15 and 6 bases away. The [library profile](../z6219_node/I5118_read_evidence.txt)
reports a 5′ C→T mismatch fraction of 0.0067 at offset zero and 0.0006
at six. These are descriptive fractions of reads, not genotype error
probabilities. The Ötzi T reads are 14 and 16 bases from the nearest
end, both forward. The observations strengthen the shared block comparison.
Z6134 remains an equivalent locally. No intermediate orders it relative
to L166 itself. I5118's single Z6219 transition remains a no-call.

**Aesch7.** The single ancestral L166 C and derived L167 A are on
**the same 69-base alignment**, MAPQ 37. The C is internal at BQ 41.
The A is its very last base at BQ 32. There is also a mismatch four
bases before it. This warrants caution despite the transversion.
The two observations do not constitute separate votes from independent
templates. Retain the weak local result and its warning. One fragment
cannot establish a split or identify the cause of the discordance.

**Swiss intermediates.** Five of the seven local parent placements have
both a strong derived Z6219 or FGC5671 call and strong ancestral L166
or L167 within the same individual. They are MX210, Aesch12, Aesch13,
Aesch23 and SNPRA62. SX10 lacks both transversions and SNPRA61 has
one ancestral read at each, below threshold separately. This distinction
preserves the original seven placements and the earlier cohort totals.

The test of the **three moved markers has no power**. Of 15 individual
site comparisons across those five men, 13 have no coverage. Aesch23 has
one ancestral FGC5696 read and SNPRA62 one ancestral S19530 read. Neither
is a call. No intermediate covers FT191098. Aesch14 has two ancestral
FGC5696 reads but lacks Z6219 and FGC5671 support. Extending the set
through S10301 (Z6135) would bring in Aesch1, Aesch4, Aesch20, Aesch21
and Aesch22 with ancestral L166. Aesch22 also has derived Z6209.
These are descriptive observations from the post-hoc markers. Aesch20
has single ancestral FGC5696 and S19530 observations. Test D remains
unregistered. No new independent patriline follows.

One correction to the [historical Test C discussion](../../prereg/testC_aesch_muttenz.md).
The [Oberbipp table](../testB/swiss_yfull_L166_defining.tsv) has two
Z6135 reads, one each in MX187 and MX210. Both are damage-prone
single-read no-calls. The original classification as uninformative
stands. The earlier description of zero reads was incorrect.

**Sardinia.** Z6043 now points to G-PF3178 in I14677 (three derived,
one other) and more weakly I14678 (one derived transversion). Both
have ancestral Z6219 and FGC5696. I14678 also has a mixed S10301
observation (6 ancestral, 1 derived). At FGC5671, I14678 has three
ancestral reads and I14677 only one, a low-power observation.
I15942 has no Z6043 call and
has ancestral FGC5671 and L166. The local placements and exclusions
stand. An inferred path through Z6043 cannot fill in missing direct
PF3239 calls for the earlier F2 test. UNTA58_68Sk1 has no passing
decision here. The separate Crimean no-power screen remains closed.

## Reproduction and limits

For an offline check of the counts, original tables and fragment
overlaps, run `python3 iceman-y/research/test_reconcile_8704.py`
with pysam installed. This check needs no BAM or external tree.

Use [the version ledger](../../../VERSIONS.md), July marker index and
the original indexed BAMs. From the repository root, run

```sh
python3 iceman-y/research/reconcile_8704.py \
  --tree "$SNAPSHOT/ftdna-8704.json" --bam "$OTZI_COORD_BAM" \
  --i5118 "$UNHEDGED/I5118.rmdup.bam" --aesch7 "$TESTC/Aesch7.rmdup.bam" \
  --out "$OUT"
```

[The script](../../research/reconcile_8704.py) checks the tree digest,
parent IDs and July SNP index. It matches chromosome, position and
ancestral→derived substitution before joining tables. It does not flip
signed coordinates. It checks read-group assignment, reconciles each
library pair and both extracts against the pool, and checks the 51
overlapping historical sites. Literal-base mpileup uses MAPQ ≥25,
BQ ≥20, depth cap 1000 and BAQ off. Site QC follows the marker tool,
including the unfiltered primary MAPQ audit, at least one ceiling read
and MQ0 below 30%. The marker tool skips strand QC. Template keys
combine the read group and full read name after removing the M/F/R
prefix. Template numbers in the read table are local to each person.
End distances are zero-based. The [input audit](../../../RUNLOG.md#2026-12-30---ftdna-8704-ancient-evidence)
found eight fewer mapped records globally than the earlier post-DeDup
flagstat. All 690 records overlapping the panel match exactly between
the two BAMs.

In the matrix, the five block columns list passing observations. D and A
are strong, thin_D is a one-read transversion, mixed has both alleles.
A dash in a block means no such observation. A dash in a marker column
means unassayed. Assayed cells give ancestral/derived/other counts,
original call and QC, including zero coverage. The signed sites are kept
outside the block tally. Other bases remain visible under the original
call rule. No alias, repeated panel row or nested grouping adds votes.

**Next evidence needed.** Seek an intermediate with direct parental
markers and ancestral L166/L167 that also covers the moved sites.
For Z6499 versus Z6494, seek a callable contrast in a downstream
comparator. Keep the two questions separate from tests of Z6134 order
and from any proposed changes to the local scoring tree.
