## util - Random utilities

### build_env.sh

Builds the native tools and optional haplotypers; it does not install Picard or
GATK. See [SETUP.md](../SETUP.md) for explicit Java backend provisioning and
persistent storage guidance.

### eager_repair_bam.py - repair EAGER/AdapterRemoval prefixed BAMs, optional pseudo-pairing for merged reads

### is_stats.py - summarize insert-size distribution from `samtools stats`

### samtools_if.sh - run a samtools subcommand only if output is missing/stale (writes `<bam>.<subcmd>`)

### bindex.pl - writes BAM file metadata into SQL database, work in progress

### cigar-hist.pl - generates various analysis histograms from BAM file

### dbSNP_changes.pl - list changes between two dbSNP versions in a way that could be parsed to update dbSNP file
