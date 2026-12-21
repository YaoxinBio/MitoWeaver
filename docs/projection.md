# Interpreting projection.fa

`projection.fa` is one linear sequence in which every mt graph node is written as many times as its copy number.
It is a **coordinate system**, not a molecule. It exists because annotation tools, genome browsers and readers
expect one sequence; the sample's structure itself is in `mt_graph.gfa`, `junctions.tsv`, `pairings.tsv`,
`states.tsv` and `circuits.tsv`.

## How it is made (mitoweaver/projection.py)

1. Nodes below 0.2 copies of per-copy coverage are rare branches: listed in `projection.tsv`
   (`rare_branch`), not written. Components the walk cannot reach are listed as `unplaced_K`.
2. Copy targets are set per chain (nodes joined without a branch), not per node, because single-copy depth drifts
   along the genome (0.6-1.6 x in rice): target = 1, or more only when the chain's coverage is clearly near a
   larger integer (>= 1.75 -> 2).
3. Integer copies as close as possible to the targets, subject to the graph: at every node end the links used add
   up to the node's copies, and the used links are connected. A node gets more copies than its coverage says only
   when the walk needs it (`copies_by` = topology). Coverage above the written copies is reported as
   `fractional_excess` (copies carried by a share of the molecules).
4. Only structural links (>= 3 mt reads and >= 2 % at both ends) are used, so every join in the projection is a
   join that reads make. An Euler path through the chosen link multiplicities spells the sequence, in as few
   linear pieces as the graph allows.

## What its length means

The projected length adds the lengths of all placed node copies and subtracts link
overlaps. A repeated node contributes more than once. Rare branches and unplaced
components do not contribute. A different traversal can therefore change the length
without adding distinct sequence.

Report the sum of distinct placed node lengths alongside the copy counts in
`projection.tsv` and the supported alternatives in `states.tsv`.

## Use it for

- coordinates: annotating genes and features, browsing, mapping reads for display, citing positions;
- per-node copy numbers (`projection.tsv`);
- a reference-like sequence for tools that need one, with the caveats below.

## Do not use it for

- **the molecule or the "master circle".** The order of nodes is one walk among the many the graph allows; the
  sample's molecules carry other orders at repeats (`states.tsv`, `circuits.tsv`). Every join in the projection is
  read-supported; the combination of joins is not.
- **the most common conformation.** The walk is chosen to cover every node with the fewest pieces, not by abundance.
- **comparing structure between samples.** Two samples with the same graph can give different projections, and
  two projections can differ only in the order chosen at repeats. Compare graphs and states (`mw compare`).
- **calling ORFs or chimeric genes.** A join absent from the projection can carry an ORF, and the projection can
  place two nodes next to each other where no single read does over a longer span; MitoWeaver calls ORFs on the graph
  (`orfs.tsv`).
- **genome size, or the size of a sample relative to a published reference** (above).
- rare or nuclear-derived sequence: rare branches are not written, and NUMT-explained links are not structural.
