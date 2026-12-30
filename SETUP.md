# Local setup: Java backends, resources, and persistent storage

This is a reusable setup note, not a record of a sample run. Replace the path
placeholders with your own locations. Do not commit active configuration files,
tool downloads, reference indexes, or modern sample outputs.

## What installs what

| Entry point | Java backend behavior |
|---|---|
| `util/build_env.sh` | Builds the native bioinformatics tools and optional haplotypers. It has no Picard or GATK installation step. |
| `annotate/` liftover drivers | Do not download or install a Java backend. `liftover_backend.py` only discovers or accepts an existing executable/jar and fails if none is usable. |
| `mapping/revert-bam.sh` | If `picard.jar` is absent in the **current working directory**, downloads Picard 2.27.1 there. With the default `GATK_SPARK=4.6.2.0`, it can also download and unpack GATK 4.6.2.0 there when its launcher is absent. |
| `mapping/BQSR.sh` | If `gatk-4.1.3.0` is absent in the current working directory, downloads and unpacks GATK 4.1.3.0 there. |

The mapping downloads are relative to the caller's working directory, not to
`/tmp` and not necessarily to the directory containing the script. They are not
an annotation-backend installer. In particular, running `build_env.sh` does not
explain how the annotation liftover tools obtain Picard or GATK.

## Provision one annotation backend

Choose one backend and pin it for reproducibility. The versions below also
serve as the [frozen comparison baseline](#frozen-comparison-baseline).
Other annotation workflows can select their own versions.

### Direct Picard jar

Use a fresh, persistent tool directory rather than overwriting an existing
installation:

```sh
TOOL_DIR=/path/to/persistent-tools
PICARD_VERSION=2.27.1
mkdir -p "$TOOL_DIR"
wget -O "$TOOL_DIR/picard.jar" \
  "https://github.com/broadinstitute/picard/releases/download/${PICARD_VERSION}/picard.jar"
```

Then configure direct jar mode, either on the command line or in a trusted
local config:

```sh
PICARD_JAR=/path/to/persistent-tools/picard.jar
LIFTOVER_BACKEND=picard-jar
```

Java must be on `PATH` and must be a version supported by the selected Picard
release. The old mapping-script comment saying Java 1.8+ is not a universal
version pin. An earlier session used Picard 2.27.1 with OpenJDK 21. Record the
actual `java -version` and jar hash alongside each run.

A selection-only check is available, but it does not perform a conversion:

```sh
python3 annotate/liftover_backend.py \
  --backend picard-jar --picard-jar /path/to/persistent-tools/picard.jar \
  --describe
```

### GATK

The GATK release used by the default mapping workflow can be unpacked into a
persistent tool directory in the same way:

```sh
TOOL_DIR=/path/to/persistent-tools
GATK_VERSION=4.6.2.0
wget -O "$TOOL_DIR/gatk-${GATK_VERSION}.zip" \
  "https://github.com/broadinstitute/gatk/releases/download/${GATK_VERSION}/gatk-${GATK_VERSION}.zip"
unzip -q "$TOOL_DIR/gatk-${GATK_VERSION}.zip" -d "$TOOL_DIR"
export PATH="$TOOL_DIR/gatk-${GATK_VERSION}:$PATH"
```

Select it explicitly with `LIFTOVER_BACKEND=gatk` or `--backend gatk`. Use the
Java version required by that exact GATK release. A Picard CLI installation is
also supported: put its `picard` wrapper on `PATH` and select
`LIFTOVER_BACKEND=picard-cli`.

Do not install all three merely to make `auto` work. In `auto` mode the order is
an explicitly supplied jar, GATK on `PATH`, a repository-local jar, then the
Picard wrapper. A missing or failing backend does not trigger a download or a
fallback. The repository jar search is limited to `mapping/tst/picard.jar`,
`util/bin/picard.jar`, and `mapping/picard.jar`; an external `PICARD_JAR` is
usually clearer when files have been moved to a mirror.

### Frozen comparison baseline

For the [ranking regression](RUNLOG.md#2026-12-29---ranking-sensitivity-and-reporting)
keep **standalone Picard 2.27.1** and **GATK 4.6.2.0** fixed. The latter reports
embedded Picard 3.4.0 and HTSJDK 4.2.0. Both used OpenJDK
`25.0.5.1+2-1-26.04.1-Ubuntu` for this check. These are observed versions for
reproduction. Newer releases include [Picard 3.5.0](https://github.com/broadinstitute/picard/releases/tag/3.5.0)
and [GATK 4.7.0.0](https://github.com/broadinstitute/gatk/releases/tag/4.7.0.0).
The [December upgrade comparison](VERSIONS.md#liftover-engines) tested both
newer releases separately. Keep the original pair for reproducing historical
results. Use the newer pair for exploratory work with its own checksums.

For a two-backend rerun, use the directory layout above and absolute paths.
Run the following in a fresh shell with `REPO_ROOT` and `TOOL_DIR` set.

```sh
set -eu
(cd "$TOOL_DIR" && sha256sum --check "$REPO_ROOT/annotate/liftover-baseline.sha256")
export PICARD_JAR="$TOOL_DIR/picard.jar"
export PATH="$TOOL_DIR/gatk-4.6.2.0:$PATH"
export GATK_LOCAL_JAR="$TOOL_DIR/gatk-4.6.2.0/gatk-package-4.6.2.0-local.jar"
java -version
# This Picard release exits 1 after printing its version. Check the exact line.
version=$(java -jar "$PICARD_JAR" LiftoverVcf --version 2>&1) || [ "$?" -eq 1 ]
printf '%s\n' "$version" | grep -Fx 'Version:2.27.1'
gatk LiftoverVcf --version
```

Check the version output and preserve it with the logs. Run once with
`--backend picard-jar --picard-jar "$PICARD_JAR"` and once with `--backend gatk`,
using fresh output directories. Check the GATK launch log for the local jar actually
used. The [checksum list](annotate/liftover-baseline.sha256) covers the observed jars
and launcher. It does not cover the JVM, OS, reference data or local configuration.
The driver does not enforce this baseline for general use.

## Keep final outputs off scratch filesystems

Individual annotation tools use different temporary-directory mechanisms.
Some legacy tools use `mktemp`/`tempfile` scratch directories, while the current
batch liftover stages beside its requested output directory. Neither kind of
scratch directory is a durable results archive. `/tmp` can be tmpfs and can be
cleared on reboot.

| Tool | Scratch behavior | Where final output must go |
|---|---|---|
| `run_iceman_y_compare.sh` | Defaults to `/tmp/iceman_y_compare_YYYYmmdd_HHMMSS` | Pass `--out-dir /path/to/persistent-analysis/run` |
| `y_haplo_from_vcf.sh` | Uses `mktemp -d` for normalized input and intermediates; cleans it unless `--keep-tmp` | Use a persistent prefix with `-o` |
| `y_genotype_batch.sh` | Uses and removes a `mktemp -d` scratch directory | The required second positional `OUTDIR` must be persistent |
| Python marker/pileup tools | May use `TemporaryDirectory` for indexes or extracted reads | Use the explicit output prefix/path |
| `liftover_to_hg38_batch.sh` | Stages beside `--out-dir`, not in a per-run `/tmp` directory | Choose a new, empty persistent `--out-dir` |

For modern/private data, use a private analysis directory outside the repository
and keep final VCFs, tables, manifests, provenance companions, and logs there.
`TMP` in the mapping scripts controls Java temporary files; it is not a contract
that every annotation scratch directory is relocated or retained. `--keep-tmp`
only preserves scratch until the operating system or a later cleanup removes it.

## Configure moved or mirrored resources explicitly

The liftover tools do not recursively search `/mnt/mirrored`, the home
directory, or arbitrary subdirectories. A moved reference, marker, chain, or
backend is not discovered merely because it exists somewhere below a mirror.
Configure the exact roots or pass explicit paths.

For example, a mirrored layout can be represented like this (substitute your
actual paths):

```sh
# Trusted <private_analysis_dir>/bio-tools.cfg; keep this file external.
Y_RESOURCES_DIR=/path/to/mirror/private-analysis/resources
BIO_TOOLS_INDEX_DIR=/path/to/mirror/index-2026
PICARD_JAR=/path/to/persistent-tools/picard.jar
LIFTOVER_BACKEND=picard-jar
```

Here `Y_RESOURCES_DIR` is the directory containing marker files directly, with
`chains/` and `ref/` below it. `BIO_TOOLS_INDEX_DIR` is a root containing the
reference FASTAs and their sidecars. On this machine, `/mnt/mirrored` is an
example of such a mirror, but it is not a repository-wide default.

The shared loader reads `${BIO_TOOLS_CFG:-./bio-tools.cfg}` as **trusted,
executable POSIX shell code**. CLI options override config assignments, config
assignments override inherited values of the same variable, and relative paths
remain relative to the analysis working directory, not the config file's
directory. Keep the active config out of git. See
[LIFTOVER.md](annotate/LIFTOVER.md#resource-configuration) for reference
precedence and validation limits.

Final outputs should likewise be explicit, for example under
`/path/to/mirror/private-analysis/runs/<run_name>`, rather than left in a
per-tool temporary directory.

## Why the session exports are not the setup documentation

`codex-session*.md` files are ignored historical exports and can contain private
paths, sample identifiers, and sample-specific commands. They are useful for
reconstructing what was actually run, but they are not canonical setup
documentation and should not be copied wholesale into git. The download URLs
above come from the current mapping scripts; no sample data is needed to use
them.

This note does not perform installation or conversion. A separate synthetic
identity-chain smoke test is recorded in
[RUNLOG.md](RUNLOG.md#2026-12-24---real-backend-smoke-test-and-index-regression);
it does not establish production conversion, biological correctness, or gVCF
block support.

The later [public marker checks](RUNLOG.md#2026-12-29---reciprocal-marker-crosswalks)
used the full hs1 reference with a 6 GiB heap after Picard exhausted 2 GiB. Heap
needs depend on the target reference even for a handful of markers. Both backends
left reverse-strand ancestral alleles unchanged in those checks. Follow the
[reciprocal crosswalk guide](annotate/LIFTOVER.md#reciprocal-chry-marker-crosswalks)
before comparing across builds. For matched rankings, supply [`--verified-panel panel.ids`](annotate/LIFTOVER.md#rank-a-matched-panel)
to the dual-Y driver. Omitting a ranking mode now stops before conversion.
Use `--allow-unaudited-rankings` only for exploration with the original catalogues.
