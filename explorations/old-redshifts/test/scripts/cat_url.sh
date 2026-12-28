#!/bin/bash
# Print a large file to standard output in 128 MB pieces, retrying each piece. Usage: cat_url.sh URL TMPDIR
set -e; n=$(curl -sfSI --retry 5 "$1" | tr -d '\r' | awk 'tolower($1)=="content-length:"{x=$2} END{print x}'); s=134217728; t=$(mktemp -p "$2"); trap 'rm -f $t' EXIT
for ((a=0; a<n; a+=s)); do b=$((a+s-1)); ((b>=n)) && b=$((n-1))
 for try in 1 2 3 4 5 6 7 8; do curl -sf -m 600 -r $a-$b -o "$t" "$1" && [ $(stat -c %s "$t") = $((b-a+1)) ] && break; [ $try = 8 ] && { echo "piece at $a failed" >&2; exit 1; }; sleep $((try*3)); done
 cat "$t"; done
