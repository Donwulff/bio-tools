# December 30, 2026 FTDNA Discover review

The public [G-L166 report JSON](https://discover.familytreedna.com/resources/y-dna/G-L166.json)
identifies its tree as 2026.12.20. The HTML for the Time Tree is an app shell.
Its public [G-Z6209 tree JSON](https://discover.familytreedna.com/resources/y-tree/G-Z6209.json)
contains 23 ancient entries on that node and below it, including 16 on
[G-L166 and below](https://discover.familytreedna.com/resources/y-tree/G-L166.json)
and 15 on [G-Z6215 and below](https://discover.familytreedna.com/resources/y-tree/G-Z6215.json).
Ötzi appears under G-L166 as a notable entry in the Time Tree and as
`Oetzi` in the report's ancient list.

Use the nested Time Tree's `node.ancient` for direct attachments and the
report's `ancient[].haplogroup_y` for each sample's assigned branch.
`haplogroup_mrca` is the branch shared with the selected report. For
example, from the L166 report I5118 has `haplogroup_y=G-Z6215` and
`haplogroup_mrca=G-L166`. Deduplicate by sample code across reports and
retain `uncertain_placement`, `preview`, study and date. The report's
`variants` lists branch markers and their positions, alleles and aliases.
The ancient entries inspected expose neither per-marker reads nor
per-marker calls. The marker lists guide queries against primary deposits.

## What the entries add

**I48091** is the sole ordinary ancient entry directly at G-L166. Discover
flags it as both preview and uncertain. [Akbari et al. 2026](https://doi.org/10.1038/s41586-026-10358-1)
[Tables 1 and 3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41586-026-10358-1/MediaObjects/41586_2026_10358_MOESM3_ESM.xlsx)
give a mean of 2550 BP (about 600 BCE), broad region Southwest, and two
new partial-UDG double-stranded Twist1.44M libraries, `S48091.Y1.E1.L1`
and `S48091.Y1.E2.L1`. The table withholds detailed site metadata.
The 0.9643× combined figure is mean depth at autosomal targets.
[ERR16136913](https://www.ebi.ac.uk/ena/browser/view/ERR16136913) in
PRJEB106907 lists a merged `S48091_Pickle.28_SQ.TW.bam` and BAI under
SAMEA120980329. Check whether read groups retain extract identity before
planning an extract-specific comparison.

**G-Z6209** has two new Akbari leads directly on the node without Discover's
uncertainty flag. **I22615** (4450 BP, [ERR16132155](https://www.ebi.ac.uk/ena/browser/view/ERR16132155))
and **I27840** (5300 BP, [ERR16134938](https://www.ebi.ac.uk/ena/browser/view/ERR16134938))
are both Southwest, with 1240K capture and indexed BAMs. Mean autosomal
target depths are 6.1443× and 1.7578×. These are leads for testing the
intermediate state at Z6219/FGC5671 and L166/L167 and ordering FGC5696,
S19530 and FT191098. The other five direct entries are SP193, Aes22, MX210,
MX187 and E09538. The [October review](otzi_literature_candidates.md)
already documents SP193 and the no-power E09538 alias UNTA58_68Sk1.

**G-Z6215** has seven direct entries, all flagged uncertain. Its child
branches account for eight further entries.

| Discover placement | Sample and source disposition |
|---|---|
| G-Z6215 | I5118, already [tested](../results/ftdna8704/ancient.tsv). L166 and Z6134 have derived support. The existing matrix shows one transition read at Z6215, classified as a no-call, and no coverage at Z6494 or Z6499. The Discover assignment raises a specific follow-up question about downstream support. |
| G-Z6215 | I13517 and I10390, already queued. Preserve the [damage-selection caveat for I13517](otzi_literature_candidates.md) and the [I10390 accession](2026-12-30-candidate-source-check.md#additional-ancient-leads). |
| G-Z6215 | New Akbari capture deposits with BAM and BAI. I2760, I15717 and I24466 use 1240K ([ERR16136907](https://www.ebi.ac.uk/ena/browser/view/ERR16136907), [ERR16134909](https://www.ebi.ac.uk/ena/browser/view/ERR16134909), [ERR16134444](https://www.ebi.ac.uk/ena/browser/view/ERR16134444)). I47575 uses Twist1.44M under the alias `S47575_Fluffle.19_SQ.TW` ([ERR16133906](https://www.ebi.ac.uk/ena/browser/view/ERR16133906)). |
| G-FTB38820 and G-FTF6504, below G-Z6495 | CGG017683 retains its [no-power result](2026-12-30-candidate-source-check.md#yfull-roster-and-exclusions) at the decisive loci. I26767 is already queued. |
| G-FT118104 and G-Y232754, below G-FT84409 | I35977 ([ERR16135466](https://www.ebi.ac.uk/ena/browser/view/ERR16135466), Akbari Twist1.44M) and I26746 ([ERR12121249](https://www.ebi.ac.uk/ena/browser/view/ERR12121249), Olalde 1240K). |
| G-BY197654 and its descendant G-FTJ51364 | XAN027 is directly at G-BY197654. The child contains I24196, already queued, and two Akbari Twist1.44M deposits, I32044 ([ERR16132813](https://www.ebi.ac.uk/ena/browser/view/ERR16132813)) and I40498 ([ERR16127384](https://www.ebi.ac.uk/ena/browser/view/ERR16127384), release alias `I40498_preQC.TW`). |

## Handoff

When analysis resumes, the first coverage candidates from this roster are
I48091, I22615 and I27840 alongside the prior shortlist. For the downstream
question compare coverage of Z6499
and Z6494 in the same individual. The directly attached G-Z6215 entries
and the descendants may provide different informative contrasts. Check
archive reference, filters and target overlap. Register any claim-bearing
allele comparison under the [extension protocol](../PROTOCOL_extending_analyses.md).
The [source and evidence record](2026-12-30-candidate-source-check.md#scope-and-evidence-record)
defines the current documentation scope. The roster and accession checks
added no marker calls. Captures without adequate target coverage remain
unresolved.

Provenance for the primary inputs retrieved on December 30:

| Input | SHA-256 |
|---|---|
| G-Z6209 Time Tree JSON | `81a54ff2024189ff9b3b807b81696659dab37ed3a7bc2a3f061181bd9e94c327` |
| G-L166 Time Tree JSON | `47604474901f1285bb9e6d89729ceb172bed862669845786ce8ad641311717b1` |
| G-Z6215 Time Tree JSON | `19f96bb7d882f18f085639053a44c51acad4c1e732a093fcb3ce46ef971e4e3c` |
| G-L166 Discover report JSON | `eef3723fe938c3c3d9aceae586730fe8cb4e72c515bf614babae065d66df46f3` |
| Akbari et al. Tables 1–5 | `0f1ffa445752d37c2df5a2686b972a9d6092c6b8e1e3767c7132702819a1a0c1` |
