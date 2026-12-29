# averages seen by the blurred detectors: Ml = rho^(-1/4)
O=${1:-.}
for r in 1 4 8 16; do ml=$(python3 -c "print($r**-.25)"); for c in const switch drift; do python3 blur.py $ml 8 $c .05 > $O/avg_r${r}_T8_$c.txt; done; done
for T in 12 16 20; do for c in const switch drift; do python3 blur.py 1 $T $c .05 > $O/avg_r1_T${T}_$c.txt; done; done
