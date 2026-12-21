<img src="mitoweaver.png" width="56" align="right" alt="">

# MitoWeaver output files

[Quick start](../README.md#run-one-sample) · [User guide](guide.md) · [Column definitions](../mitoweaver/COLUMNS.md)

Paths are relative to one sample’s output directory. Start with the run summary,
then inspect the graph and the reads supporting each junction.

## Run summary and graph

| File | Contents |
|---|---|
| `README.md` | run summary, supported structures, unresolved choices and warnings |
| `mitoweaver.json` | version, command, inputs, parameters, every step (status, seconds, result), key numbers, warnings |
| `COLUMNS.md` | every column and name of the tables |
| `mt_graph.gfa` | the mitochondrial (mt) graph |

## Junctions and repeats

| File | Contents |
|---|---|
| `junctions.tsv` | every junction unit: repeat regions R, zero-length junctions Z, long stems L, tips T, rare nodes N, variants V, rare links J |
| `pairings.tsv` | reads per pairing of each unit |
| `states.tsv` | entry x exit tables of the repeats (major share, Cramer's V, odds ratio) |
| `linkage.tsv` | whether the choices at two junctions one read passes are linked |

## Candidate structures

| File | Contents |
|---|---|
| `circuits.tsv`<br>`circuits.fa` | candidate sub-conformations (closed walks); sequences of the layer-0 ones |
| `catalogue_groups.tsv`<br>`catalogue_cells.tsv`<br>`catalogue_coverage.json` | exact observed-cell coverage, full routes, proven obstructions and bounded-search witnesses |
| `catalogue_structures.tsv`<br>`catalogue_variants.json` | structural groups, supported local allele choices and unresolved representation cases |

## Gene and recruitment checks

| File | Contents |
|---|---|
| `core_genes.tsv`<br>`core_gene_hits.tsv`<br>`core_genes.json`<br>`core_gene_scan/` | final-graph core-profile homology, structural dead ends and retained scan evidence |
| `bait_candidates.json`<br>`bait_candidates.tsv`<br>`supplemental_baits.fa` | sample-derived supplemental recruitment bait and accepted/rejected candidate evidence, when Oatk runs |
| `projection.fa`<br>`projection.tsv` | [linear coordinates](projection.md) for annotation. The projection does not establish a master circle or a physical molecule. Its length cannot be used to infer genome size |

## Read assignments and annotation

| File | Contents |
|---|---|
| `reads.tsv` | the source of every candidate read (mt, nuclear, unexplained) |
| `plastid.fa`<br>`plastid.gfa` | the plastid as Oatk assembled it |
| `numts.tsv` | NUMTs of the nuclear assembly per mt node (the audit behind `pairings.tsv`'s expected NUMT reads) |
| `numt_catalogue.tsv` | the NUMT list to count and compare: plastid-explained bases removed, organelle contigs set apart, reads across each boundary |
| `orfs.tsv` | DNA ORFs (>= 70 codons) of the mt graph, also across links, with the reads that carry each ORF's structure and a TM-like score (RNA editing not modelled) |

## Files to retain

| File | Contents |
|---|---|
| `cohort/` | NUMT flanks and sequences for cohort steps; keep with the results |
| `evidence/` | observed landmark paths and carried graph paths, their decoding maps and checksums; retain with the results |
| `evidence/bubbles/` | per-pop observed support, complete path spans, read/ZMW conflicts, event relationships and actual carry records |
| `work/` | intermediates for resuming a run. Keep candidate reads for both targets and references when using `mw chimeric` |

## Read evidence

`evidence/` covers the mt graph input reads, not all candidate or raw reads.
`evidence/observed/read_paths.tsv` records retained landmarks before bubble carrying and path filling.
`evidence/carried/read_nodes.tsv` is a projection onto the simplified graph: a weak branch may have been
replaced by the local heavier branch. Do not use carried paths to count observed sequence alleles or infer
their phase. The observed paths are landmark observations, not raw base calls; retain the original reads
for base-level validation. Keep the entire `evidence/` directory, including the maps and `manifest.json`,
when removing `work/`. Before any audit, require the manifest and check all its file sizes and SHA-256
checksums: an interrupted export may be incomplete. These paths do not use the final `mt_graph.gfa` node names.

## Interpreting candidate structures

- Only the sample's own reads and assemblies decide anything.
- A candidate closed walk requires every structural transition in at least 3 mt reads. Local passage support does
  not establish a whole molecule or its allele phase; molar shares are model reference values. Compare structural
  layer-0 walks and transitions with their evidence limits. Concrete allele choices can multiply sequence paths
  without adding structures, and total candidate counts also grow with depth.
- Read depth only separates read sources (mt, nuclear, plastid); it never decides structure.
