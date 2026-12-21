<p align="center">
  <img src="docs/mitoweaver-banner.png" width="100%" alt="MitoWeaver">
</p>

<p align="center">
  <strong>Plant mitochondrial genome graphs from PacBio HiFi reads</strong>
</p>

<p align="center">
  <a href="#install">Install</a> ·
  <a href="#run-one-sample">Run</a> ·
  <a href="docs/guide.md">Guide</a> ·
  <a href="docs/outputs.md">Outputs</a> ·
  <a href="#citation-and-license">Cite</a>
</p>

**MitoWeaver** reconstructs a plant’s mitochondrial genome as a graph. It shows which reads span each repeat and which paths those reads support. To identify nuclear insertions of mitochondrial DNA (NUMTs), it uses a nuclear assembly from the same sample. No published reference genome is required.

## Install

**[Download the 1.0.0 Conda bundle](https://github.com/YaoxinBio/MitoWeaver/releases/download/v1.0.0/MitoWeaver-1.0.0-conda.zip)** for Linux x86-64 or macOS on Apple silicon.
It includes `mw-build`, `mw-oatk` and indexed angiosperm profiles. No compiler or separate Oatk installation is needed.

With Conda and internet access, run these commands in your download directory.

```bash
unzip MitoWeaver-1.0.0-conda.zip
cd MitoWeaver-conda-1.0.0
conda create -n mitoweaver-1.0.0 \
  --override-channels \
  --strict-channel-priority \
  -c "file://$PWD" \
  -c conda-forge -c bioconda \
  python=3.11 mitoweaver=1.0.0
conda activate mitoweaver-1.0.0
bash check-install.sh
```

The check runs without sequencing data and prints `MitoWeaver 1.0.0 installation checks passed`.

[Build from source](docs/guide.md#build-from-source) · [All downloads and checksums](https://github.com/YaoxinBio/MitoWeaver/releases/tag/v1.0.0) · [Changelog](CHANGELOG.md)

## Run one sample

Switch to the directory containing your reads. Replace `reads.fq.gz` with your HiFi FASTA or FASTQ
file and `S1` with your sample name. Use paths without spaces or shell metacharacters.

```bash
# Assemble the nuclear genome
mw assemble -i reads.fq.gz \
  -o S1_asm -s S1 -t 8

# Build the mitochondrial graph
mw -i reads.fq.gz \
  -g S1_asm/S1.asm.fa -o S1 -t 8
mw samples S1 > samples.tsv
```

**Already have a nuclear assembly from these reads?** Skip the first command and
pass your FASTA to `-g`. For heterozygous samples, see [assembly settings](docs/guide.md#prepare-a-sample).

## Read the results

Start with `S1/README.md` and the `check` column in `samples.tsv`. If the run is
marked `PROVISIONAL`, review the [quality alerts](docs/guide.md#graph-qc) first.

| Question | Files in `S1/` |
| --- | --- |
| How do the sequences connect? | `mt_graph.gfa` |
| Which repeat pairings do reads support? | `pairings.tsv` and `states.tsv` |
| Which closed walks fit the evidence? | `circuits.tsv` |
| Which sequences appear in the nuclear assembly? | `numt_catalogue.tsv` |

> [!NOTE]
> Several closed walks can explain the same junctions. A candidate circuit alone
> cannot establish a complete physical molecule. Use [the linear projection](docs/projection.md)
> for coordinates. Use the graph and supporting reads to interpret structure.

[All output files](docs/outputs.md) · [Column definitions](mitoweaver/COLUMNS.md) · [Compare samples](docs/guide.md#compare-samples) · [Resume a run](docs/guide.md#resume-a-run)

## Citation and license

Cite [MitoWeaver 1.0.0](CITATION.cff), Oatk (Zhou et al.) and the other tools you used.
Keep `mitoweaver.json` with your results to record versions, inputs and settings.

MitoWeaver uses the [MIT License](LICENSE). The bundled fork of [Chenxi Zhou’s Oatk](third_party/oatk/NOTICE.md) and the [OatkDB profiles](third_party/oatkdb/NOTICE.md) retain their respective [Oatk](third_party/oatk/src/LICENSE) and [OatkDB](third_party/oatkdb/LICENSE) licenses.

Read the [contribution guidelines](CONTRIBUTING.md) before submitting an issue, pull request or review.
