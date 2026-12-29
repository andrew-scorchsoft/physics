d=$1;x="$2 $3 $4";shift 4
for R in $@; do o=$(./uneven $d $x $R 5000); echo "R=$R $o"; x=$(echo $o|sed -E 's/.*phi0 (\S+) L0 (\S+) k (\S+) c.*/\1 \2 \3/'); done
