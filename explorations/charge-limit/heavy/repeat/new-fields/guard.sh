# keeps my two runs under 3 GB together: stops the n=12 run (my own pid) if needed
A=$1; B=$2; mx=0
while kill -0 $A 2>/dev/null && kill -0 $B 2>/dev/null; do
 s=$(ps -o rss= -p $A,$B | awk '{s+=$1} END{print s}'); [ "$s" -gt $mx ] && mx=$s && echo "$(date +%T) $mx" >> guard.log
 [ "$s" -gt 3000000 ] && kill $B && echo "stopped $B at $s" >> guard.log; sleep .5
done
