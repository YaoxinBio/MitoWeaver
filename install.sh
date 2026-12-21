#!/usr/bin/env bash
# Install from a source checkout into the active project environment.
set -euo pipefail
cd "$(dirname "$0")"
: "${CONDA_PREFIX:?Activate the MitoWeaver conda environment first}"
export PREFIX="$CONDA_PREFIX"
export PYTHON="$PREFIX/bin/python"
export CC="${CC:-cc}" CXX="${CXX:-c++}"
export CFLAGS="${CFLAGS:-} -I$PREFIX/include"
export CXXFLAGS="${CXXFLAGS:-}"
export LDFLAGS="${LDFLAGS:-} -L$PREFIX/lib -Wl,-rpath,$PREFIX/lib"
for tool in make "${CC%% *}" "${CXX%% *}" hmmpress hmmstat nhmmscan minimap2 samtools hifiasm blastn makeblastdb; do
    command -v "$tool" >/dev/null || { echo "Missing required tool: $tool" >&2; exit 1; }
done
"$PYTHON" -c 'import numpy, scipy, setuptools, wheel'
bash recipe/build.sh
"$PREFIX/bin/mw" --version
"$PREFIX/bin/mw-build" --version
"$PREFIX/bin/mw-oatk" --version
