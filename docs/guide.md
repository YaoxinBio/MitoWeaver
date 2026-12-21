<img src="mitoweaver.png" width="56" align="right" alt="">

# MitoWeaver user guide

[Quick start](../README.md#run-one-sample) · [Output files](outputs.md) · [Column definitions](../mitoweaver/COLUMNS.md)

- [Prebuilt Conda bundle](#prebuilt-conda-bundle)
- [Build from source](#build-from-source)
- [Prepare a sample](#prepare-a-sample)
- [Resume a run](#resume-a-run)
- [When recruitment stops early](#when-recruitment-stops-early)
- [Graph QC](#graph-qc)
- [Compare samples](#compare-samples)
- [Cohort analyses](#cohort-analyses)

## Prebuilt Conda bundle

Follow the [installation commands](../README.md#install) for Linux x86-64 or macOS on Apple silicon. Keep the extracted platform directories together and run the commands from the directory that contains `check-install.sh`. The `file://` channel tells Conda where to find the MitoWeaver package. Conda downloads dependencies such as minimap2, samtools, HMMER, hifiasm and BLAST+ from conda-forge and bioconda.

The archive includes Python 3.11 builds of MitoWeaver, the graph builder, a pinned Oatk fork installed as `mw-oatk` and indexed OatkDB angiosperm profiles. To verify its contents from the extracted directory, use `sha256sum -c SHA256SUMS` on Linux or `shasum -a 256 -c SHA256SUMS` on macOS.

## Build from source

Download and extract the [source archive](https://github.com/YaoxinBio/MitoWeaver/releases/download/v1.0.0/MitoWeaver-1.0.0.tar.gz).
Use a dedicated Conda environment on macOS or Linux. Install a C compiler and a C++17
compiler first. On macOS the Xcode Command Line Tools provide both. On Linux use a
recent GCC toolchain. The source installer builds the native tools, checks the bundled
OatkDB profiles, creates the HMMER indexes and installs the Python package.

From the extracted release directory, run

```bash
conda env create -f environment.yml
conda activate mitoweaver
bash install.sh
mw --version
mw-build --version
mw-oatk --version
bash check-install.sh
```

The first two commands that report versions should print `mw 1.0.0` and
`mw-build 1.0.0`. The Oatk fork has its own version. A standalone `pip install`
omits the native tools and profiles. The [Conda recipe](../recipe/meta.yaml) is also
provided for local package builds.

The installation check needs no sequencing data.
Run `python -m pytest -q` in the source directory for the complete test suite.

## Prepare a sample

Replace `reads.fq.gz` with your PacBio HiFi reads and `S1` with your sample name.
Use FASTA or FASTQ reads, optionally gzip-compressed. Use trusted inputs in paths
without spaces or shell metacharacters. The examples use eight threads. Large
nuclear assemblies can require substantial memory and storage.

```bash
mw assemble -i reads.fq.gz -o S1_asm -s S1 -t 8
mw -i reads.fq.gz -g S1_asm/S1.asm.fa -o S1 -t 8
mw samples S1 > samples.tsv
```

If you already have a nuclear assembly **from the same reads**, skip the first
command and pass that FASTA to `-g`. A different plant, even of the same cultivar,
can carry different NUMTs and change read assignments. The default hifiasm option
is `-l0` for inbred lines. For a heterozygous sample, consider
`mw assemble --hifiasm-opts=-l3` with the same input and output options.

See [the first results to check](../README.md#read-the-results) and the [full output guide](outputs.md).

## Resume a run

Use `mw -h` to see all options. Repeat the same command to resume an interrupted run.
For pre-recruited `--reads`, plain and gzip-compressed FASTA are supported.
Allow temporary disk space for an uncompressed copy during the evidence build.
Keep original inputs in place. Start a new output directory for each independent sample.

For a run interrupted in the evidence stage, you can also make a separate snapshot
with `mitoweaver.checkpoint.prepare(old_out, new_out, raw, nuclear, sample)` in Python.
Stop the original job first. This requires the completed stages through the bubble
audit, internally generated bait, the original inputs, and a new directory outside
the run. By default the copy leaves 60 GiB of free space. On the same filesystem
the raw file is hard-linked, so keep both paths read-only. Resume with
`--resume-evidence-checkpoint NEW/resume_checkpoint.json`, using the returned
`output`, `raw`, `nuclear` and `sample` values for `-o`, `-i`, `-g` and `-s`.
Keep the original scientific settings. Unfinished native work restarts.

## When recruitment stops early

MitoWeaver stops before graph construction with `candidate_inflation` if the recruited sequence exceeds the limit for that sample.

| Nuclear depth | Default limit | Setting |
| --- | --- | --- |
| Known | 200 Mb per 1× nuclear coverage | `--max-candidate-mb-per-x` |
| Unknown | 6% of input bases | `--max-candidate-fraction` |

When mitochondrial DNA is scarce, Oatk’s lowest coverage floor can admit high-copy nuclear repeats into the bait. In barley this can extend graph construction by days. Review the candidate set before using `--allow-candidate-inflation` to turn the stop into a warning.

The [calibration summary](../mitoweaver/candidate_qc.py) covers 741 completed runs across seven species and three additional stalled runs. Individual sample records are not distributed.

The `mt_signal_weak` flag means Oatk assembled the mitochondrion only at its lowest coverage floor. The run continues. The background evidence graph uses `-t` threads and produces byte-identical output to the single-threaded build in the test suite.

## Graph QC

The default `--graph-min-kb 300` uses rice as a reference. Choose a lower bound appropriate for your species. A naturally smaller mitochondrial genome can trigger a short-graph alert.

A short graph or an excess of old, diverged NUMT hits in the nuclear assembly can flag incomplete assembly or nuclear contamination. Inspect `results.graph_qc` in `mitoweaver.json`. A strong alert marks the run `PROVISIONAL` in its README and in `mw samples`. All data are retained.

For each junction, `min_detectable_minor` in `junctions.tsv` gives the smallest minor share its spanning reads can detect.

## Compare samples

```bash
mw samples S1 S2 > samples.tsv
mw compare --states S1 S2 states-comparison.tsv
mw circuit S1 C12 C40 > circuits.fa
mw chimeric -r normal.txt S1 S2 > chimeric.tsv
```

Replace `C12` and `C40` with IDs from `S1/circuits.tsv`. List one reference output
directory per line in `normal.txt`. Both `mw compare` and `mw chimeric` use BLAST+.

## Cohort analyses

Each assembly uses one sample. The analyses below compare outputs across samples.

### Chimeric and CMS-like ORFs

Choose reference cytoplasms from the targets’ own lineage. Population divergence alone can explain why a distant reference lacks an ORF.

`mw chimeric -r REFERENCE_LIST OUT...` retains read-supported target ORFs when at least 60 bp lack a match at 95% identity or higher, or when no reference graph contains the complete ORF.

- **Chimeric candidates** have at least 60 bp homologous to the normal mitochondrial genome and at least 60 bp without homology.
- **Rearranged candidates** have homologous parts but lack a complete match in the references.

MitoWeaver checks the references’ own reads and groups candidates into families. For each reference it reports the ORF as present, not detected or unchecked. See the [column definitions](../mitoweaver/COLUMNS.md). Identifying known CMS genes requires downstream annotation.

Target and reference checks retain short overlapping ORF alignments with minimap2 `-N 200 -p 0`. Each ORF is assessed independently. Support does not establish a unique molecular assignment to near-identical variants. See the [mapping method and regression scope](orf_read_mapping.md).

### NUMT insertion sites across samples

This suggested workflow requires your own scripts.

1. Select `numt_catalogue.tsv` rows with `support_class` equal to `both`. Keep each sample’s `cohort/numt_flanks.fa` and `cohort/numt_seq.fa`.
2. Align each sample’s flanks to every other sample’s assembly using minimap2 with the `asm10` preset and secondary alignments retained.
3. Use the positions of both flanks and the intervening sequence to call each site present, empty or unknown.
4. Group NUMTs into loci when their flanks land around each other. Estimate age from lineage distribution and divergence between each NUMT and mitochondrial sequence.
5. Look for repeat pairings preserved in a NUMT in each sample’s mitochondrial reads (`source` equal to `mt` in `reads.tsv`).
