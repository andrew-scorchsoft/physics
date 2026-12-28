while kill -0 1173 2>/dev/null; do sleep 1; done
for i in 004 010; do python3 rg.py s_P112_$i.npz M112$i "hs=.05,nc=50,nmax=1,ximax=1e-2" > M112$i.log 2>&1; done
