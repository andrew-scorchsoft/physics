while kill -0 3554 2>/dev/null; do sleep 1; done
python3 rg.py q_H_1.2000.npz J120 "dl=.12,dlmax=.12,hs=.05,nc=50,nmax=5,ximax=1e-2" > J120.log 2>&1
cd ../x
python3 run.py O10_1.20 8 1.20 "res=1.,nmax=14,amax=9.6,dlim=.8,cut=.4,knot=3.,K_max=2e5,av=[5.5,6.]" > O10_1.20.log 2>&1
