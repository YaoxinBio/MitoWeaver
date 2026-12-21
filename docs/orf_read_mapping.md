# ORF read mapping

`orfs.map_reads` is shared by target ORF support and `chimeric.reference_reads`.
It runs `minimap2 -c -x map-hifi -N 200 -p 0`, replacing `-p 0.5`.
The existing identity, CIGAR, junction, source, minimum-read and dose rules are unchanged.

The secondary/primary score ratio is unsuitable for counting independent ORF structures:
a short ORF can align fully to a read but overlap a longer ORF's higher-scoring alignment.
The old ratio filter removes the short alignment before MitoWeaver can evaluate its support.
`-p 0` retains these alignments for MitoWeaver's structural checks.
See the official [minimap2 manual](https://lh3.github.io/minimap2/minimap2.html) (`-p`, `-N`).

The `-N 200` audit distinguishes the positive-ratio case from `-p 0`.
In minimap2's [`mm_select_sub`](https://github.com/lh3/minimap2/blob/v2.31/hit.c),
the whole secondary-selection block, including `best_n` (`-N`), is conditional on
`pri_ratio > 0`. Thus `-p 0` also bypasses that cap in this implementation; the retained
`-N 200` is not a claim that 200 alignments suffice. The real-minimap2 regression uses
205 competing targets: a positive ratio retains at most 201 targets, whereas the shared
mapper and explicit `-p 0 -N 1` must retain all 205. This executable audit should be run
when changing the minimap2 version.

`tests/test_orf_mapper_regression.py` uses a reproducible synthetic 333 bp query and constructs
ten representative carrier read sets with a 3,132 bp competitor overlapping 201 bp of the query.
It checks the old failure, recovery in singleton and expanded/reordered libraries, unchanged
source and dose requirements, and the shared reference-read scanning path. These simulated
reads test the mapping mechanism. They do not establish sensitivity on real samples.

This repairs one mapping filter, not all sensitivity limits. Minimap2 minimizer frequency,
seeding, chaining and absolute alignment-score thresholds remain; adding many related
sequences can still change those heuristics. Graph ORF enumeration is bounded by window
length, path count and depth and does not model RNA editing. A negative screen is therefore
not proof of biological absence. A read may support multiple similar graph sequences under
the identity/CIGAR rule; exact allelic coexistence requires diagnostic-base and flank evidence.

## Completed-stage provenance and migration

`mw chimeric` accepts a target's `orfs.tsv` only when `mitoweaver.json` records its ORF stage
as `done`, and the stage key, result and content provenance agree. SHA256 fingerprints
bind that table to the current `mt_graph.gfa`, `reads.tsv` and the exact recorded candidate
read file. The output hash, complete column/row structure and row counts are checked too.
A failed stage may leave its earlier ORF table on disk for inspection; that file cannot
be consumed as a successful result. Modified outputs are also excluded from cache reuse.

For a run without valid provenance, regenerate the ORF table with the original inputs.
Keep the candidate reads at their recorded path. Use a new output directory to preserve
the original results. Editing stage status by hand invalidates the audit trail.

Reference-only directories do not have to provide an ORF table. Their recorded ORF
candidate path, when present, takes precedence over a retained `work/candidates.fa`;
if that recorded file is missing or malformed, the read check is marked unchecked.
There is no silent fallback to a potentially unrelated old candidate file. These checks
establish input/output correspondence, not diagnostic-SNP support or biological absence.
