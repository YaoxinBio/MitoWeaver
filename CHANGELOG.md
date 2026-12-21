# MitoWeaver 1.0.0

First public source release for plant mitochondrial genome structure analysis from HiFi reads.

- Build the mitochondrial graph from a sample's own reads and use its nuclear assembly
  to distinguish nuclear insertions from mitochondrial sequence.
- Review supported junction pairings, repeat states, candidate circuits, core-gene
  checks and ambiguous assignments alongside read-level evidence.
- Keep observed paths separate from paths carried through graph simplification.
- Detect unusually large candidate sets before graph construction. Build background
  evidence in parallel and verify saved results before reuse.
- Compare samples, catalogue nuclear insertions and screen graph ORFs with checks
  that tie results to the input graph, read assignments and candidate reads.

## Installation and scope

Follow the [source installation instructions](docs/guide.md#build-from-source). The Python package
alone does not install the two native executables or the profile database.

Start a fresh output directory for runs made with development builds. A closed
walk represents a candidate structure. The linear projection provides coordinates.
Neither establishes the physical structure of an entire mitochondrial molecule.
