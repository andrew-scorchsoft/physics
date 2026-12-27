while kill -0 30127 2>/dev/null; do sleep 1; done
python3 rg.py q_H_1.1600.npz C116 "dl=.3,dlmax=.35,lmin=1e-16,amax=45.,hs=.06,nc=40,chm=.8,nmax=70,ximax=1e-2" > C116.log 2>&1
