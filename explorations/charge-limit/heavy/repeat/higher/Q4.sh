while kill -0 2274 2>/dev/null; do sleep 1; done
python3 rg.py s_C116_016.npz F116016 "hs=.042,nc=60,nmax=1,ximax=1e-2" > F116016.log 2>&1
for i in 004 010; do python3 rg.py s_P112_$i.npz F112$i "hs=.042,nc=60,nmax=1,ximax=1e-2" > F112$i.log 2>&1; done
