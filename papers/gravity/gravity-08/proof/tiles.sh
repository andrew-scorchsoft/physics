#!/bin/bash
# tiles.sh 6 [cores] checks s=1/3. Use 5 for s=1 or g0.6 etc. for table rows.
set -euo pipefail
cd "$(dirname "$0")"
case_id=${1:?provide a case}
jobs="jobs$case_id.txt"
output="rerun_$case_id.txt"
exe=sharp3
if [[ $case_id == 6 || $case_id == 5 ]]; then exe=sharp2; fi
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
# Keep each worker's command and output together even when running in parallel.
awk 'NF {print ++n,$0}' "$jobs" | xargs -r -P "${2:-2}" -L1 bash -ec '
    dir=$1; exe=$2; id=$3; shift 3
    result=$("./build/$exe" "$@")
    printf "%s | args: %s\n" "$result" "$*" > "$dir/$id"
' worker "$tmp" "$exe"
total=$(awk 'NF {n++} END {print n+0}' "$jobs")
((total > 0))
for ((i=1;i<=total;i++)); do cat "$tmp/$i"; done > "$output"
passed=$(grep -c ': CERTIFIED' "$output" || true)
echo "$passed of $total tiles certified"
((passed == total))
"${PYTHON:-python3}" cover.py "$case_id" "$output"
