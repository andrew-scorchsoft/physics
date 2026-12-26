#!/bin/bash
# Rerun the tiles for one case into rerun_CASE.txt: tiles.sh 6 [cores] is the exact limit at s = 1/3; tiles.sh g0.6 is the cap 0.6; tiles.sh 5 is s = 1.
# CPU time: about 5 minutes for case 6, and 3 to 16 minutes for a cap.
cd "$(dirname "$0")"; E=sharp3; [ "$1" = 6 ] || [ "$1" = 5 ] && E=sharp2; rm -f rerun_$1.txt
xargs -P ${2:-2} -L 1 -a jobs$1.txt sh -c './build/'$E' "$@" >> rerun_'$1'.txt' x
echo "$(grep -c ': CERTIFIED' rerun_$1.txt) of $(wc -l < jobs$1.txt) tiles certified"
