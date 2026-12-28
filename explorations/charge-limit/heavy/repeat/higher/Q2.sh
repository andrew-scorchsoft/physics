sh G4c.sh
for i in 003 005; do python3 rg.py s_N120_$i.npz F120$i "hs=.042,nc=60,nmax=1,ximax=1e-2" > F120$i.log 2>&1; done
for i in 008 012 016; do python3 rg.py s_C116_$i.npz M116$i "hs=.05,nc=50,nmax=1,ximax=1e-2" > M116$i.log 2>&1; done
for i in 008 012; do python3 rg.py s_C116_$i.npz F116$i "hs=.042,nc=60,nmax=1,ximax=1e-2" > F116$i.log 2>&1; done
cd ../x
for q in 1.20 1.16 1.12; do python3 run.py O8_$q 8 $q "res=.8,nmax=14,amax=9.6,dlim=.8,cut=.4,knot=3.,K_max=2e5,av=[5.,5.5,6.,6.5]" > O8_$q.log 2>&1; done
