# December 30, 2026 candidate source check

The [October shortlist](otzi_literature_candidates.md) remains XAN027,
SEC002/I18968, SP193 and I13517. Three additional ancient individuals have
indexed nuclear BAMs in ENA and are queued for a marker coverage check.
This review examined public tree pages, sample annotations and archive
metadata. No sequence files or alleles were examined.

## Scope and evidence record

Ötzi is the starting point for the investigation. Keep ancient samples in
the source inventory when they can clarify other Y branches, marker
assignments, or the limits of an assay. A useful refinement can improve
the wider tree and give us a better comparison for Ötzi. The current phase
records sources, checks and open questions. Coverage and allele work stays
in the handoff for a later phase.

| What was checked | How and where to find it |
|---|---|
| Published placement and sample identity | Read the YFull subtree HTML and Sardinian study table, and compare the tree snapshot byte for byte. For FTDNA, use the public Time Tree and report JSON to distinguish the assigned branch, shared ancestor and uncertainty flags. Trace aliases, assay and library composition to the study supplements where available. See the [October candidate review](otzi_literature_candidates.md) and [Discover review](2026-12-30-ftdna-discover.md). |
| Archive availability | Join study and sample aliases to ENA `read_run` records. A submitted BAM/BAI listing confirms the published file pair. Record any remaining header, extract identity, reference and filtering questions with the accession. |
| Previous read checks | Cite the existing per-sample tables and registrations when an individual has been assayed. Record the loci and distinguish uncovered sites, inconclusive reads and supported ancestral or derived states. See the [Ötzi and ancient comparison](../results/ftdna8704/README.md) and the [earlier exclusions and no-power cases](../README.md#who-is-ruled-out-and-why). |

## YFull roster and exclusions

The [G-L166 subtree](https://www.yfull.com/tree/G-L166/) returned YTree
14.08.00 and matched the [saved December snapshot](../../VERSIONS.md#public-marker-snapshot)
byte for byte. The only sample explicitly tagged ancient was **CGG017683**.
The two entries marked new under G-Z6285 had no ancient tags. Ötzi was not
listed by name or known alias in this subtree. The roster reflects YFull's
inclusions and age annotations. Each branch's SNP list records the markers
YFull assigns to that branch. Resolving a disputed order requires observations
of the individual alleles, including which sites were callable.

| Entry or group | Evidence and disposition |
|---|---|
| CGG017683 | **Already tested, insufficient coverage.** The public deposit had zero reads at Z6219, L166, L167 and Z6499 even with filters off. Three covered Ötzi novel sites were ancestral. Reopen for a genuinely new input or an evidence correction. See the [verdict](../README.md#who-is-ruled-out-and-why). |
| Two Cagliari entries, one at G-Z6494 and one at its descendant G-Z6036 | **Excluded from the ancient comparison.** Both appear at those nodes in the current HTML and in the [YFull Sardinians table](https://www.yfull.com/sardinians/), which lists the modern Francalacci cohort. The July 25 [working note](../../NOTES.md) already discussed the G-Z6494 entry as a low-pass lead and recorded conflicting historical tree displays. No project read check was located for either entry. ENA run lookups by the two sample accessions returned no public rows. The cohort has a [controlled-access EGA study](https://ega-archive.org/studies/EGAS00001000532). |
| Two new G-Z6285 entries | **No verified ancient provenance.** The live page supplies branch assignments and no sample age tags. Keep out of the ancient candidate queue unless sample provenance is established. |
| Three excavated Sardinians, I14677, I14678 and I15942 | **Excluded from L166 by reads.** Their ancestral transversion evidence is documented separately in the [verdict](../README.md#who-is-ruled-out-and-why). |

## Additional ancient leads

All three carry the legacy annotation `G2a2a1a2a1a` in the AADR v66.p1
records reproduced by Admixture.io, which displays G-Z6494. ENA's
`read_run` reports returned the expected aliases and submitted `BAM;BAI`
pairs. The mean coverage below is for 1240K targets and cannot establish
coverage at an individual Y SNP.

| Individual and date | Study and annotation | ENA run and BAM | Mean 1240K coverage |
|---|---|---|---:|
| I10390, North Macedonia, 410–378 cal BCE | [Lazaridis et al. 2022](https://doi.org/10.1126/science.abm4247), [AADR record](https://admixture.io/aadr/id/I10390) | [ERR10043208](https://www.ebi.ac.uk/ena/browser/view/ERR10043208), PRJEB54831, `I10390.bam` | 4.094× |
| I26767, Croatia, 601–654 cal CE | [Olalde et al. 2023](https://doi.org/10.1016/j.cell.2023.10.018), [AADR record](https://admixture.io/aadr/id/I26767) | [ERR12121279](https://www.ebi.ac.uk/ena/browser/view/ERR12121279), PRJEB66422, `I26767.1240k.bam` | 3.340× |
| I24196, Tunisia, 750–350 BCE (contextual) | [Ringbauer et al. 2025](https://doi.org/10.1038/s41586-025-08913-3), [AADR record](https://admixture.io/aadr/id/I24196) | [ERR14666786](https://www.ebi.ac.uk/ena/browser/view/ERR14666786), PRJEB86313, `I24196.bam` | 0.991× |

Use the [ENA report endpoint](https://www.ebi.ac.uk/ena/portal/api/filereport?accession=ERR10043208&result=read_run&fields=run_accession,study_accession,sample_alias,library_strategy,submitted_format,submitted_ftp&format=tsv)
with each run accession to retrieve the exact paths. Archive availability,
target coverage and marker callability are separate checks. Check headers,
capture targets and locus depth before prioritizing the leads by power.
The useful contrasts are Z6499 versus Z6494 within the downstream block,
and Z6219/FGC5671 or the other FTDNA G-Z6209 markers versus L166/L167
in a possible intermediate. Apply the [extension protocol](../PROTOCOL_extending_analyses.md)
before examining alleles for a new claim.

## Other sources already checked

* **FTDNA public haplotree.** The December 18 JSON (8704) puts Z6219 and
  FGC5671 in G-Z6209 above G-L166, and groups Z6499 with Z6494 below it
  under G-Z6215. The [tree review](2026-12-30-tree-review.md) and
  [ancient read comparison](../results/ftdna8704/README.md) cover this
  topology. The [subsequent Discover check](2026-12-30-ftdna-discover.md)
  recovered the sample roster and preview and uncertainty flags from the
  public JSON. The October Discover attempt could not verify those labels.
* **Primary studies, ENA and literature.** The [October review](otzi_literature_candidates.md)
  records accessions, prior screens and unresolved assay provenance. The
  [December literature check](2026-12-30-tree-review.md#scope-of-the-source-search)
  found no new Ötzi Y-read release in its bounded search.
* **ISOGG, Yleaf, YBrowse and All Ancient DNA.** The
  [version ledger](../../VERSIONS.md#public-marker-snapshot) records the
  marker catalogues already compared and the gap in direct ISOGG access.
  The December review records the freshness limit of the All Ancient DNA
  endpoint. This check queried three named AADR records. A release-wide
  AADR candidate screen remains open.
