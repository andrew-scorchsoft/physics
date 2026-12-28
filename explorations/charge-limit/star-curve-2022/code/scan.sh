for e in $*; do
A=$(./s_ld $e 1e-14 7 solve 0.1 1.40 1.425 | awk '/^sol/{print $5}')
QUIT=1 WID=0.8 LOGA=1 timeout 80 ./s_ld $e 1e-14 7 trace 0.1 $A 0 0.03 0.12 1e-7 160 1 1 > s_$e.txt 2>/dev/null
echo "e $e npts $(wc -l < s_$e.txt) $(grep ^pt s_$e.txt | tail -1 | awk '{print "s0",$3,"A0",$5,"Om",$13,"M",$15,"QN",$17,"Nmin",$21,"rmin",$23,"sig0",$27,"cons",$33}')"
done
