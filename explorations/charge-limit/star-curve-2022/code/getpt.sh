# usage: getpt.sh file index -> "s0 A0"
grep "^pt" $1 | sed -n "$2p" | awk '{print $3,$5}'
