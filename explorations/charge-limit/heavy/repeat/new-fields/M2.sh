while kill -0 11722 2>/dev/null; do sleep 1; done
for i in 014 017; do python3 rg.py s_B6_$i.npz M6_$i "hs=.05,nc=50,nmax=0,ximax=1e-2" > M6_$i.log 2>&1; done
