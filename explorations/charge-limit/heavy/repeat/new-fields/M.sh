# second, finer grid at the same central lapse; one at a time to keep memory down
while kill -0 10755 2>/dev/null; do sleep 1; done
for i in 005 009 012 014 017; do [ -f s_B6_$i.npz ] && python3 rg.py s_B6_$i.npz M6_$i "hs=.05,nc=50,nmax=0,ximax=1e-2" > M6_$i.log 2>&1; done
for i in 010 011 013 014 016; do python3 rg.py s_B12_$i.npz M12_$i "hs=.05,nc=50,nmax=0,ximax=1e-2" > M12_$i.log 2>&1; done
