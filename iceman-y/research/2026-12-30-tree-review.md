# December 30, 2026 tree and literature check

**Ötzi still reaches G-L166.** The current FamilyTreeDNA tree now shows
a branch between PF3239 and L166 containing both of the local G-Z6219
defining markers. This changes what we can say about published trees.
It adds no reads or demonstrated independent lineages. This review uses
existing public tables and [dated snapshots](../../VERSIONS.md#public-marker-snapshot).
The original registrations, local scoring tree and results stand.

## Comparing the blocks

The [public FTDNA JSON](https://www.familytreedna.com/public/y-dna-haplotree/get)
returned ID 8704 with publication date 2026-12-18. Compare its
`allNodes` parent IDs and variants with the [bundled hg38 table](https://github.com/genid/Yleaf/blob/a230e4fdd0d86c2e2b0e222a014a9d9bfe1fe523/yleaf/data/hg38/ftdna_positions_hg38.txt).
The new path is **G-PF3239 → G-PF3178 → G-Z6209 → G-L166 → G-Z6215**.
This dates the observation. It does not date the first appearance of the
split or establish which data the curators used.

* [G-Z6209](https://discover.familytreedna.com/y-dna/G-Z6209/tree), node
  113889, contains Z6209, FGC5671, FGC5696, FT191098, S10301, S19530 and
  Z6219. The bundled FTDNA file places all seven at G-L166 within G.
  S10301 is the same hg38 7,657,979 C→T site as Z6135. Thus the new block
  includes both local defining markers and both post-hoc equivalents.
  It also assigns three local L166 equivalents upstream. These blocks
  overlap but are not interchangeable. PF3178 also carries Z6043.
* [G-L166](https://discover.familytreedna.com/y-dna/G-L166/tree), node 1563,
  retains L166 and L167. It lists Z6208 in the block with a negative position.
  Use this only for membership. No sign conversion or coordinate inference
  enters the audit. The [project evidence](../results/z6219_node/iceman_yfull_L166_defining.tsv)
  still supports a derived Z6208 allele without a separate terminal node.
* [G-Z6215](https://discover.familytreedna.com/y-dna/G-Z6215/tree) groups
  FGC5712 (Z6499, 13,321,379 C→T) with FGC5674 (Z6494, 17,131,187 G→T),
  Z6215 and FGC5687. The bundled table already groups them at G-FGC5712.
  The alternative G→A record at 17,131,187 is a different change.
  [Ötzi is ancestral](../results/iceman_y_L166_evidence.tsv) at the three
  exclusion sites and [ancestral 10/0 at Z6499](../results/z6219_node/iceman_yfull_L166_defining.tsv).
  The [mapping audit](../results/ftdna8704/README.md) removes FGC5687
  from the usable evidence at 40% MQ0.
  The catalogue favors a shared downstream block. Those observations cannot
  order the sites or establish a distinct local G-Z6499 branch.
* [YFull G-L91](https://www.yfull.com/tree/G-L91/) and [G-L166](https://www.yfull.com/tree/G-L166/)
  showed YTree 14.08.00 dated December 16. The displayed route still goes
  directly from G-PF3239 to G-L166, with G-Z6494 underneath. The page
  collapses some SNP lists. Do not use it to reconstruct the historical
  Test B roster.

## What changes in interpretation

The local [G-Z6219 registration](../prereg/Z6219_node.md) and
[Test C](../prereg/testC_aesch_muttenz.md) concern observations in ancient
men. FTDNA may share source data. Its agreement cannot establish a second
paternal lineage or upgrade the post-hoc markers to registered evidence.

For I5118, the [two transversions](../results/unhedged/unhedged_L166_defining.tsv)
still each have one derived read. Of this pair, only L166 distinguishes
the child. FGC5696 supports its parent or a descendant. **Correction after
the [full read comparison](../results/ftdna8704/README.md)** — the earlier
one-read statement was too broad. Three derived Z6134 reads also support
the G-L166 block in 8704. The local scorer treats both Z6134 and FGC5696
as equivalents.

The [Test C table](../results/testC/testC_yfull_L166_defining.tsv) also
cautions against copying the entire new block. Aesch23 has two derived
reads at Z6219 and one low-power ancestral read at FGC5696. SNPRA62 has
two derived reads at Z6219 and one low-power ancestral read at S19530.
Keep both weak observations weak. The [earlier pooled review](../results/z6219_node/cosegregation_yfull32.tsv)
has no upstream coverage at those two sites. FT191098 failed the Iceman's
mapping QC. The [subsequent test](../prereg/ftdna8704.md) found no
decisive call in 15 comparisons of these three markers in five informative
intermediates. The full block remains unresolved by these men.

## Scope of the source search

A PubMed search for Ötzi, Otzi or Tyrolean Iceman in titles or abstracts
with 2026 publication dates returned five entries, including a [microbiome
study](https://pubmed.ncbi.nlm.nih.gov/42231509/), a [viral study](https://pubmed.ncbi.nlm.nih.gov/42000811/),
its [correction](https://pubmed.ncbi.nlm.nih.gov/42527454/), an [ancestry
method](https://pubmed.ncbi.nlm.nih.gov/41993422/) and an [injury report](https://pubmed.ncbi.nlm.nih.gov/41729224/).
The [FTDNA living-relative report](https://blog.familytreedna.com/otzi-the-iceman-dna/)
concerns maternal DNA. The [All Ancient DNA text endpoint](https://haplogroup.info/all-ancient-dna.txt)
returned a 2021-08-27 Last-Modified header, insufficient to establish
freshness of the [map](https://haplotree.info/maps/ancient_dna/). Direct
ISOGG G retrieval was blocked. I found no new human Y read release changing
the verdict in this bounded search. There was no exhaustive archive scan.
Keep the [October candidate shortlist](otzi_literature_candidates.md) open.
The [subsequent roster check](2026-12-30-candidate-source-check.md) documents
YFull's age annotations and three additional ancient ENA deposits.
