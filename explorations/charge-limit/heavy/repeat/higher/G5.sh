while kill -0 30708 2>/dev/null; do sleep 1; done
for i in 003 005; do python3 rg.py s_N120_$i.npz F120$i "hs=.042,nc=60,nmax=1,ximax=1e-2" > F120$i.log 2>&1; done
for i in 008 012 016; do python3 rg.py s_C116_$i.npz M116$i "hs=.05,nc=50,nmax=1,ximax=1e-2" > M116$i.log 2>&1; done
for i in 008 012; do python3 rg.py s_C116_$i.npz F116$i "hs=.042,nc=60,nmax=1,ximax=1e-2" > F116$i.log 2>&1; done
