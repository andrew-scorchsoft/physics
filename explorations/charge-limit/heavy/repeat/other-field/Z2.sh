while kill -0 14937 2>/dev/null; do sleep 1; done
for i in 006; do python3 rg.py s_U3105_$i.npz M3105$i "hs=.05,nc=50,nmax=1,ximax=1e-2" > M3105$i.log 2>&1; python3 rg.py s_U3105_$i.npz F3105$i "hs=.042,nc=60,nmax=1,ximax=1e-2" > F3105$i.log 2>&1; done
python3 rg.py s_T3102_021.npz F3102021 "hs=.042,nc=60,nmax=1,ximax=1e-2" > F3102021.log 2>&1
