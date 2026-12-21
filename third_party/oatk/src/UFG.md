# UFG thin maintenance fork

Base: c-zhou/oatk `f489f878d1be84a69ecfa1af5faf8caa50cd6b7e` (MIT).
This branch supplies mitochondrial/plastid recruitment bait; its topology is not a final result.

Build a Git checkout on macOS arm64 or Linux: `./build.sh` (C compiler, make, zlib).
Annotation additionally requires HMMER/nhmmscan and pressed OatkDB profiles.
`./oatk --version` reports `1.0-ufg+<full Git hash>` with `-dirty` for tracked edits.

- `-c 0`: `OATK_C_FACTOR` (default 10) times the pre-correction nuclear hom peak;
  the heterozygous peak is ignored, exactly as in the earlier UFG patch.
- `-c` controls post-correction graph coverage. Without `--ec-cov`, its resolved
  value also controls error correction, preserving the old code path.
- `--ec-cov N`: independent pre-correction kmer/arc threshold; the maximum error
  candidate count remains `10*N`. `--ec-cov 0` uses `3*peak_hom`, the existing UFG
  low correction rule. It does not estimate a universal pre/post coverage ratio.
- With a mitochondrial profile requested, no mitochondrial output segments is
  fatal, including a plastid-only annotation result.

Issue #22: the reporter's 940-contig input is unavailable. An analogous assembly
input reproduced a segmentation fault with `--no-read-ec` and multiple threads.
Alignment initialized only the occupied worker slots but launched/collected all
requested slots. The one-line fix limits workers to the initialized slots; it
preserves the original chunk boundaries. This is not proof that the reporter's
earlier error-correction crash has the same cause.
Regression: `python3 tests/small_assembly.py`.
