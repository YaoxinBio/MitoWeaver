#!/bin/sh
# Build the Oatk fork vendored in src/ (MIT, see NOTICE.md): ./build.sh [out_dir]. Needs a C compiler, make, zlib.
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
out=${1:-$here/build}
revision=$(cat "$here/REVISION")
grep -q "1.0-ufg+$revision\"" "$here/src/fork_version.h" || { echo "src/fork_version.h does not match REVISION" >&2; exit 1; }
make -C "$here/src" -j "${JOBS:-4}" oatk
mkdir -p "$out"
cp "$here/src/oatk" "$out/oatk"
rm -f "$here/src/oatk"
"$out/oatk" --version
