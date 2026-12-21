#!/usr/bin/env bash
# Exercise the installed package away from the source tree.
set -euo pipefail
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
(
    cd "$work"
    for exe in mw mw-build mw-oatk minimap2 samtools hifiasm hmmpress hmmstat nhmmscan makeblastdb blastn; do
        command -v "$exe" >/dev/null || { echo "Missing $exe" >&2; exit 1; }
    done
    test "$(mw --version)" = 'mw 1.0.0'
    test "$(mw-build --version)" = 'mw-build 1.0.0'
    mw -h >/dev/null
    mw assemble -h >/dev/null
    mw chimeric -h >/dev/null
    mw compare -h >/dev/null
    mw samples -h >/dev/null
    python - <<'PY'
import csv
import json
import subprocess
from importlib.metadata import version
from pathlib import Path

from mitoweaver import VERSION, oatk, tools

assert version("mitoweaver") == VERSION == "1.0.0"
assert (Path(tools.HERE) / "COLUMNS.md").is_file()
print(oatk.identity(tools.OATK)["version"])
db = Path(tools.oatk_db())
for target in ("mito", "pltd"):
    profile = db / f"angiosperm_{target}.fam"
    for ext in ("", ".h3f", ".h3i", ".h3m", ".h3p"):
        assert Path(str(profile) + ext).stat().st_size > 0
    subprocess.run(["hmmstat", str(profile)], check=True, stdout=subprocess.DEVNULL)

# A simulated run record checks the command and TSV interface without any sample files.
run = Path("demo")
run.mkdir()
record = {"sample": "demo", "mitoweaver": {"version": VERSION},
          "stages": {"build": {"status": "failed"}}, "results": {}}
(run / "mitoweaver.json").write_text(json.dumps(record))
lines = subprocess.check_output(["mw", "samples", str(run)], text=True).splitlines()
row, = csv.DictReader(lines, delimiter="\t")
assert (row["sample"], row["status"], row["mitoweaver"]) == ("demo", "failed", VERSION)
print("MitoWeaver", VERSION, "installation checks passed")
PY
)
