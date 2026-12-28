while kill -0 16155 2>/dev/null; do sleep 1; done
for i in 008; do python3 rg.py s_T3120_$i.npz M3120$i "hs=.05,nc=50,nmax=1,ximax=3e-2" > M3120$i.log 2>&1; python3 rg.py s_T3120_$i.npz F3120$i "hs=.042,nc=60,nmax=1,ximax=3e-2" > F3120$i.log 2>&1; done
