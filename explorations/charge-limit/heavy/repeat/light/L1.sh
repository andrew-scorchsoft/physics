while kill -0 12305 2>/dev/null; do sleep 1; done
for a in 9.5 11. 9. 12. 8.5; do python3 qs.py $a 1. A$a "nmax=22" > A$a.log 2>&1; done
