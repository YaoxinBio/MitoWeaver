<img align="right" src="docs/mitoweaver.png" width="112" alt="MitoWeaver logo">

# MitoWeaver

[**Download 1.0.0**](https://github.com/YaoxinBio/MitoWeaver/releases/tag/v1.0.0) · [Run one sample](#run-one-sample) · [Changelog](CHANGELOG.md) · [Output columns](mitoweaver/COLUMNS.md) · [MIT license](LICENSE)

MitoWeaver reconstructs a plant mitochondrial graph from PacBio HiFi reads. It uses the
same sample's nuclear assembly to identify nuclear insertions of mitochondrial DNA
(NUMTs). No published mitochondrial or nuclear reference genome is required.

Start with the graph and the reads supporting each junction. The circuit catalogue
shows which closed walks fit those observations. Several walks can explain the same
junctions, so a circuit alone cannot establish a complete physical molecule.

## Install

### Prebuilt Conda packages

For **Linux x86-64** and **macOS on Apple silicon**, download the
[1.0.0 Conda bundle](https://github.com/YaoxinBio/MitoWeaver/releases/download/v1.0.0/MitoWeaver-1.0.0-conda.zip).
It includes the Python 3.11 package, the graph builder (`mw-build`), the project's
Oatk fork (`mw-oatk`) and indexed angiosperm OatkDB profiles. You do not need a
compiler or a separate Oatk installation. Conda needs internet access to fetch
runtime dependencies including minimap2, samtools, HMMER, hifiasm and BLAST+.

Run these commands in the directory containing the download. Keep the extracted
subdirectories together so Conda can select the package for your platform.

```bash
unzip MitoWeaver-1.0.0-conda.zip
cd MitoWeaver-conda-1.0.0
conda create -n mitoweaver-1.0.0 --override-channels --strict-channel-priority \
  -c "file://$PWD" -c conda-forge -c bioconda python=3.11 mitoweaver=1.0.0
conda activate mitoweaver-1.0.0
bash check-install.sh
```

The check runs without sequencing data. Look for
`MitoWeaver 1.0.0 installation checks passed`. Then switch to the directory
containing your reads and [run one sample](#run-one-sample).

### Build from source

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
```

The first two commands that report versions should print `mw 1.0.0` and
`mw-build 1.0.0`. The Oatk fork has its own version. A standalone `pip install`
omits the native tools and profiles. The [Conda recipe](recipe/meta.yaml) is also
provided for local package builds.

To check the installation without sequencing data, run `bash check-install.sh`.
Run `python -m pytest -q` in the source directory for the complete test suite.

## Run one sample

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

### Read the results

1. Read `S1/README.md` and the `check` column in `samples.tsv`. If you see
   `PROVISIONAL`, check the [graph quality alerts](#graph-qc) before drawing conclusions.
2. Open `S1/mt_graph.gfa` and check junctions against `S1/pairings.tsv` for read support.
3. Use `S1/circuits.tsv` to explore possible closed walks. See the
   [output guide](#output-per-sample) for the evidence behind each result.

### Resume a run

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

## Compare samples

```bash
mw samples S1 S2 > samples.tsv
mw compare --states S1 S2 states-comparison.tsv
mw circuit S1 C12 C40 > circuits.fa
mw chimeric -r normal.txt S1 S2 > chimeric.tsv
```

Replace `C12` and `C40` with IDs from `S1/circuits.tsv`. List one reference output
directory per line in `normal.txt`. Both `mw compare` and `mw chimeric` use BLAST+.

## Output (per sample)

| File | What |
|---|---|
| `README.md` | run summary, supported structures, unresolved choices and warnings |
| `mitoweaver.json` | version, command, inputs, parameters, every step (status, seconds, result), key numbers, warnings |
| `COLUMNS.md` | every column and name of the tables |
| `mt_graph.gfa` | the mitochondrial (mt) graph |
| `junctions.tsv` | every junction unit: repeat regions R, zero-length junctions Z, long stems L, tips T, rare nodes N, variants V, rare links J |
| `pairings.tsv` | reads per pairing of each unit |
| `states.tsv` | entry x exit tables of the repeats (major share, Cramer's V, odds ratio) |
| `linkage.tsv` | whether the choices at two junctions one read passes are linked |
| `circuits.tsv`, `circuits.fa` | candidate sub-conformations (closed walks); sequences of the layer-0 ones |
| `catalogue_groups.tsv`, `catalogue_cells.tsv`, `catalogue_coverage.json` | exact observed-cell coverage, full routes, proven obstructions and bounded-search witnesses |
| `catalogue_structures.tsv`, `catalogue_variants.json` | structural groups, supported local allele choices and unresolved representation cases |
| `core_genes.tsv`, `core_gene_hits.tsv`, `core_genes.json`, `core_gene_scan/` | final-graph core-profile homology, structural dead ends and retained scan evidence |
| `bait_candidates.json`, `bait_candidates.tsv`, `supplemental_baits.fa` | sample-derived supplemental recruitment bait and accepted/rejected candidate evidence, when Oatk runs |
| `projection.fa`, `projection.tsv` | a linear copy-number projection: a coordinate system, not a molecule, not the master circle, and its length is not a genome size ([what it is](docs/projection.md)) |
| `reads.tsv` | the source of every candidate read (mt, nuclear, unexplained) |
| `plastid.fa`, `plastid.gfa` | the plastid as Oatk assembled it |
| `numts.tsv` | NUMTs of the nuclear assembly per mt node (the audit behind `pairings.tsv`'s expected NUMT reads) |
| `numt_catalogue.tsv` | the NUMT list to count and compare: plastid-explained bases removed, organelle contigs set apart, reads across each boundary |
| `orfs.tsv` | DNA ORFs (>= 70 codons) of the mt graph, also across links, with the reads that carry each ORF's structure and a TM-like score (RNA editing not modelled) |
| `cohort/` | NUMT flanks and sequences for cohort steps; keep with the results |
| `evidence/` | observed landmark paths and carried graph paths, their decoding maps and checksums; retain with the results |
| `evidence/bubbles/` | per-pop observed support, complete path spans, read/ZMW conflicts, event relationships and actual carry records |
| `work/` | intermediates for resuming a run. Keep candidate reads for both targets and references when using `mw chimeric` |

`evidence/` covers the mt graph input reads, not all candidate or raw reads.
`evidence/observed/read_paths.tsv` records retained landmarks before bubble carrying and path filling.
`evidence/carried/read_nodes.tsv` is a projection onto the simplified graph: a weak branch may have been
replaced by the local heavier branch. Do not use carried paths to count observed sequence alleles or infer
their phase. The observed paths are landmark observations, not raw base calls; retain the original reads
for base-level validation. Keep the entire `evidence/` directory, including the maps and `manifest.json`,
when removing `work/`. Before any audit, require the manifest and check all its file sizes and SHA-256
checksums: an interrupted export may be incomplete. These paths do not use the final `mt_graph.gfa` node names.

## Cohort steps (outside a sample run)

A sample run uses only that sample. Questions about many samples are separate steps on the MitoWeaver outputs:

- **Chimeric / CMS-like ORFs**: `mw chimeric -r REFERENCE_LIST OUT...` keeps each target's read-supported ORFs
  that a user-chosen set of normal cytoplasms lacks, as local sequence (>= 60 bp without a >= 95 % hit) or as a whole
  (no reference graph has the complete ORF). It flags chimeric ORFs (>= 60 bp homologous to the normal mt and >= 60 bp
  with no homology) and rearranged ones (every part homologous, the whole absent), checks the references' own reads,
  and groups the candidates into families (`COLUMNS.md`). The output is a candidate list: for each reference, an ORF is
  present, not detected, or unchecked. Choose a reference of the targets' own lineage: population divergence alone makes ORFs absent from a
  distant reference. Naming known CMS genes is downstream annotation, not part of MitoWeaver.
  Target ORF support and reference-read checks both retain short overlapping ORF alignments with minimap2
  `-N 200 -p 0` ([method and regression scope](docs/orf_read_mapping.md)). Support is assessed independently
  per ORF and does not establish unique molecular assignment to near-identical sequence variants.
- **NUMT insertion sites across samples** (recommended workflow; scripts not bundled): take each sample's
  `numt_catalogue.tsv` rows with `support_class` both, its `cohort/numt_flanks.fa` and `cohort/numt_seq.fa`; align every
  sample's flanks to every other sample's assembly (minimap2 asm10, secondaries kept); call per site present / empty
  site / unknown from where the two flanks land and whether the stretch between them holds the NUMT; join NUMTs whose
  flanks land around each other into loci; date loci by which lineages carry them and by NUMT-mt divergence. Repeat
  pairings a NUMT spans (fossil pairings) can then be searched in every sample's mt-typed reads (`reads.tsv` source mt).

## When recruitment stops early

After recruitment, before any graph, a run stops with `candidate_inflation` when the recruited candidate set is far
larger than a mitochondrion can explain: more than 200 Mb of candidate sequence per 1 x nuclear coverage
(`--max-candidate-mb-per-x`; when the nuclear depth is unknown, more than 6 % of the input bases,
`--max-candidate-fraction`). This happens when a library carries little mt DNA and Oatk's low coverage floor lets
high-copy nuclear repeats into the bait (seen in barley); the graph stages would otherwise run for days. The threshold
was calibrated on 741 completed runs across seven species. The
[calibration summary](mitoweaver/candidate_qc.py) records sample counts, observed
ranges and three additional stalled runs. Individual sample records are not distributed.
`--allow-candidate-inflation` turns the stop into a warning. `mt_signal_weak` (Oatk assembled the mitochondrion only
at its lowest coverage floor) is reported as a flag, not a stop. The background evidence graph builds in parallel
with `-t` threads (byte-identical to the single-threaded build in the test suite).

## Graph QC

The default `--graph-min-kb 300` uses rice as a reference. For another species,
set this lower bound according to the expected mitochondrial graph size. A naturally
smaller graph can trigger a short-graph alert at the default setting.

Every run checks the final mt graph for nuclear contamination and completeness: a mass of old, diverged NUMT hits in
the sample's own assembly, or a graph shorter than expected (`mitoweaver.json` results.graph_qc; `COLUMNS.md`). A strong
alert marks the run PROVISIONAL in its README and in `mw samples`; no data are dropped. `junctions.tsv`
min_detectable_minor gives, per unit, the smallest minor share its spanning reads can detect.

## Principles

- Only the sample's own reads and assemblies decide anything.
- A candidate closed walk requires every structural transition in at least 3 mt reads. Local passage support does
  not establish a whole molecule or its allele phase; molar shares are model reference values. Compare structural
  layer-0 walks and transitions with their evidence limits. Concrete allele choices can multiply sequence paths
  without adding structures, and total candidate counts also grow with depth.
- Read depth only separates read sources (mt, nuclear, plastid); it never decides structure.

## Citation and license

Cite [MitoWeaver 1.0.0](CITATION.cff) and the tools used in your analysis. Retain
`mitoweaver.json` to identify program versions, inputs and settings. MitoWeaver
uses the [MIT License](LICENSE).

Third-party components in `third_party/` retain their own licenses.
See the [Oatk fork notice](third_party/oatk/NOTICE.md) and
[MIT license](third_party/oatk/src/LICENSE) for Chenxi Zhou's Oatk, and the
[OatkDB notice](third_party/oatkdb/NOTICE.md) and
[MIT license](third_party/oatkdb/LICENSE) for the bundled profiles.
Please also cite Oatk (Zhou et al.).

## Contributing

Read the [project rules for contributors and maintainers](CONTRIBUTING.md)
before submitting an issue, pull request or review.
