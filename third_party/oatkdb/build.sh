#!/bin/sh
# Unpack and press the vendored OatkDB profiles (MIT, see NOTICE.md): ./build.sh [out_dir]. Needs HMMER (hmmpress).
set -eu
here=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
out=${1:-$here/build}
mkdir -p "$out"
while read sum name; do
    gzip -dc "$here/$name.gz" > "$out/$name"
    got=$( (command -v sha256sum >/dev/null && sha256sum "$out/$name" || shasum -a 256 "$out/$name") | cut -d' ' -f1)
    [ "$got" = "$sum" ] || { echo "checksum mismatch: $name" >&2; exit 1; }
    rm -f "$out/$name".h3?
    hmmpress "$out/$name" >/dev/null
done < "$here/SHA256"
echo "OatkDB profiles ready in $out"
