# OatkDB profiles (vendored)

Source: c-zhou/OatkDB (https://github.com/c-zhou/OatkDB), commit 75e8db0, release v20230210;
files `angiosperm_mito.fam` and `angiosperm_pltd.fam`, unchanged (gzip-compressed here; SHA256 of the
uncompressed files in `SHA256`). MIT License, copyright (c) 2023 c-zhou (see LICENSE).

MitoWeaver uses them only through Oatk, to annotate mitochondrial and plastid segments of the sample's own Oatk
graph (bait for read recruitment). `build.sh` unpacks them, checks the checksums and runs `hmmpress`.
Please cite Oatk (Zhou et al.) when using MitoWeaver.
