# FTDNA 8704 and the existing ancient evidence · 2026-12-30

**Prior state.** This is a retrospective reconciliation with a prospective
extract check. The [tree review](../research/2026-12-30-tree-review.md),
[case](../README.md) and local tree already describe the pooled placement,
exclusions, E1, FT191098 QC failure, I5118 and weak contrary observations in
Aesch23, SNPRA62 and Aesch7. I inspected the branch roster, table schemas,
BAM header and [Wang Table S1B](https://pmc-oa-opendata.s3.amazonaws.com/PMC10504632.1/mmc2.xlsx)
before this check. I have not examined the split calls or fragment overlap.
This is neither new replication of Test C nor registration of Test D.

**Prediction.** Both 1412E2 (D2049, D2050) and 1412E3 (D2051, D2052)
support the G-Z6209 → G-L166 path and exclude G-Z6215. I expect no
strong discordance with that order. In men with a passing derived Z6219
or FGC5671 and a passing ancestral L166 or L167, the catalogue predicts
derived FGC5696, S19530 and FT191098. A passing ancestral call there
would challenge treating the entire parent block as equivalent.

**Counting and no power.** Use all variants of G-PF3239, G-PF3178,
G-Z6209, G-L166 and G-Z6215 in the pinned December 18 tree. Keep signed
or unverified records separate. Match hg38 position and directional SNP,
including aliases, once per site. For signed entries only show separate
project evidence at independently documented positions. Use the existing
whole-genome final merged Ötzi DeDup BAM, stratified by RG, without
re-deduplication. Reconcile pooled and partitioned counts and report
shared read templates across L166 and L167. Apply the existing marker
pileup and ylib rules per partition (MAPQ ≥25, BQ ≥20, no BAQ, depth
1000, MQ0 <30%, site_qc pass). Report only concordant ≥2-read calls
as strong support or conflict. Retain one-read transversions explicitly
as thin evidence. Keep mixed calls visible. Failed QC, no coverage,
absent assays and single ancestral or transition observations give no
decision. Require the same site to pass pooled QC for an extract to
support a claim. Show damage-prone support separately where decisive,
with no new claim resting on it alone.

**Decision.** For Ötzi check each block separately for at least one
strong call in the expected direction and flag any strong opposite call.
Identify whether L166 or L167 itself supports each extract. Disclose
any shortfall or conflict without forcing an endpoint. For other men
cross-reference the committed Test B, Test B unhedged and Test C
individual tables, including backbone and exclusions. No pooling to
rescue power. Report translated support, contrary calls and gaps, keeping
previous no-power screens closed. Preserve the local scorer, tree,
registrations and historical outcomes. Investigate contradictions before
proposing any change.

**Status.** RUN 2026-12-30, registered in `33772fe`.
[Both extracts](../results/ftdna8704/README.md) meet the block prediction.
1412E2 has only a single read at L166 and none at L167. Five confirmed
intermediates give no decision on the three moved sites, with two weak
ancestral observations and 13 uncovered comparisons.

## E1 · Template and transition checks, 2026-12-30

**Prior state.** The main comparison found three passing derived C→T
reads at Z6134 in I5118, one in each Ötzi extract, and two or more
ancestral in Aesch12, Aesch21, Aesch22, SNPRA62 and I14678. I have seen
the earlier I5118 damage summary and the Aesch7 L166/L167 counts, and
the shared templates at those two positions in Ötzi. I have not examined
the Z6134 read ends or Aesch7 template identity.

**Prediction.** I expect at least two distinct I5118 Z6134 templates
with the T more than two bases from either end. Terminal-only support
would weaken its interpretation. Aesch7 may show both observations on
one fragment, which would place the discrepancy within one sequence.

**No power.** Fewer than two such interior I5118 templates, incomplete
end information, or failure to reproduce the pileups leaves the damage
question open. Ambiguous fragment identity leaves linkage open.

**Decision.** Report all passing Z6134 bases, orientations, qualities,
distances and library damage context for I5118 and Ötzi. Compare Aesch7
template names, coordinates and qualities at both sites. Interpret
alongside the original calls without changing them, promoting Z6134 to
a local defining marker or inferring a new branch from Aesch7.

**Status.** RUN 2026-12-30, registered in `fe8892e`.
[Three I5118 templates](../results/ftdna8704/reads.tsv) meet the interior
criterion. Aesch7 has both observations on one fragment with the
derived L167 base at its 3′ terminus. No local role or call changes.
