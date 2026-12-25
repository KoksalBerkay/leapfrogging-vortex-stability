#!/bin/sh
set -eu
cd "$(dirname "$0")"
export LEAN_NUM_THREADS=2
tool="${LEAN_OVERRIDE:-lean}"
"$tool" --version
"$tool" --version | grep -F 'version 4.36.0,' >/dev/null
log=$(mktemp)
trap 'rm -f "$log"' EXIT
"$tool" -DwarningAsError=true Certificate.lean > "$log" || { cat "$log"; exit 1; }
cat "$log"
diff -u AXIOMS.txt "$log"
node --version
node verify.js
