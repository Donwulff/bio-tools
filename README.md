# bio-tools
Bioinformatics tools and snippets

Start with [the current handoff](SITUATION.md#compact-handoff) for evidence, Work PRs,
workflow limits and the next tasks. See the [version and provenance ledger](VERSIONS.md)
for frozen resources and exploratory updates. For hg38 and hs1 Y-marker comparisons, follow the
[reciprocal SNP crosswalk guide](annotate/LIFTOVER.md#reciprocal-chry-marker-crosswalks).
The dual-Y driver now requires a ranking mode. Use
[`--verified-panel panel.ids`](annotate/LIFTOVER.md#rank-a-matched-panel) for matched rankings.
Methods and run history are in
[METHODS.md](METHODS.md), [NOTES.md](NOTES.md) and [RUNLOG.md](RUNLOG.md).
For local Java backend provisioning, resource locations, and persistent output
paths, see [SETUP.md](SETUP.md).

## [annotate](annotate) - VCF file annotation and manipulation

## [mapping](mapping) - Tools for producing analysis-ready BAM files

## [util](util) - Random utilities

## [iceman-y](iceman-y) - Ötzi's Y-haplogroup: the public case these tools are developed against

Not a module. It is the worked example that drives the tooling, kept in one directory so the
analysis's paperwork stays out of the repository root. Start at
[iceman-y/README.md](iceman-y/README.md) for the verdict.
