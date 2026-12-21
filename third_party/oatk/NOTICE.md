# Oatk (vendored)

MitoWeaver carries Oatk in `src/` so that it builds and runs with MitoWeaver alone: upstream c-zhou/oatk
(https://github.com/c-zhou/oatk) is no longer maintained. MIT License, copyright (c) 2023 c-zhou
(`src/LICENSE`). Please cite Oatk (Zhou et al.) when using MitoWeaver.

`src/` = the maintenance fork YaoxinBio/oatk at commit fb4ba411 (`REVISION`), based on upstream f489f878.
Changes of the fork over upstream (see `src/UFG.md`):
  9593a74  `-c 0` = OATK_C_FACTOR x the nuclear homozygous k-mer peak (the het peak is ignored);
           builds report `1.0-ufg+<commit>` from `oatk --version`
  2a9766f  `--ec-cov`: pre-correction coverage separate from graph coverage (legacy default kept)
  d683d18  fail when mitochondrial annotation yields no bait segment
  fb4ba41  fix uninitialised alignment workers on small assembly inputs
Changes made when vendoring into MitoWeaver:
  - `src/fork_version.h` is part of the source; the Makefile rule that regenerated it from `git` is removed
    (inside MitoWeaver's repository `git rev-parse` would report MitoWeaver's commit)
  - `.github/` not copied; `build.sh` here builds `src/` (C compiler, make, zlib) into `build/oatk`
  - `.w1` (REVISION fb4ba411...w1): the k-mer peak search skips the last histogram bin, which pools every count
    >= 1000 (organelle and repeat k-mers). A heterozygous wild rice (case H: het peak 47) had that bin above both
    nuclear peaks, got peak_hom 1000 and a floor of 5000, and assembled no mitochondrion. The right-hand search
    already skipped the bin. Only samples where the bin was the highest change.
  - `.w2` (REVISION fb4ba411...w2): fix parentheses in the protected-tip competitor guard in `graph.c`.
    Deleted arcs and the tip's own reverse arc must be skipped before comparing competing branch length
    and coverage. The previous expression compared a logical OR's 0/1 result to a vertex ID, allowing a tip
    to compete with itself. In case D this deleted the 10,353 bp unitig carrying cox2 homology because its
    overlap-adjusted tip length was 9,977 bp. Tip thresholds and the length/coverage comparisons are unchanged.
  - `.w3` (REVISION fb4ba411...w3) uses portable 64-bit output formats, counts gaps between
    strictly increasing positions without signed conversion before subtraction, and sizes path labels
    without narrowing integer indices. The scoring formula and thresholds are unchanged.
    Pipe inputs use POSIX spawn. Malformed GFA segment records with missing fields now fail consistently.
    Removed unused counters and limited the iteration counter to debug builds.
  - `.w4` (REVISION fb4ba411...w4) fixes command-length narrowing in the pipe reader.
    It counts arguments with size_t and checks allocations before splitting a command.
    File input and graph calculations are unchanged.

MitoWeaver calls it as: `oatk -k 1001 -c 0 -t T --nhmmscan nhmmscan -m <mito.fam> -p <pltd.fam> -o PREFIX reads`
with OATK_C_FACTOR=5 (mitoweaver/oatk.py).
