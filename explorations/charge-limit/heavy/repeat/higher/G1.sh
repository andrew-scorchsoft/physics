python3 rg.py s_V120_000.npz M120 "dl=.25,dlmax=.8,lmin=1e-6,amax=45.,hs=.05,nc=50,chm=.8,ximax=1e-2" > M120.log 2>&1
python3 rg.py q_H_1.1600.npz C116 "dl=.2,dlmax=.8,lmin=1e-13,amax=45.,hs=.06,nc=40,chm=.8,nmax=60" > C116.log 2>&1
