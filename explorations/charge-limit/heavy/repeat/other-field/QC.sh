while pgrep -f "t6.py 3 30" >/dev/null; do sleep 1; done
for i in 018 021; do python3 rg.py s_T3102_$i.npz M3102$i "hs=.05,nc=50,nmax=1,ximax=1e-2" > M3102$i.log 2>&1; python3 rg.py s_T3102_$i.npz F3102$i "hs=.042,nc=60,nmax=1,ximax=1e-2" > F3102$i.log 2>&1; done
